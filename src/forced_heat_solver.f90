! Forced heat equation solver on D = [0,1)^2 (periodic in x, zero Dirichlet at z=0,1):
!   u_t = d * Laplace(u) + f
! Discretizes Duhamel's volume heat potential by direct time quadrature using
! target-clipped adaptive MOI-FGT (moi_adaptive:adaptive_heat, MOI_CLIP), with zero FMM calls
! and near-wall short-time asymptotic quadrature deficit correction (wall_bl_corr).
module forced_heat_solver
    use moi_cheb, only: rk, nq, np, pi
    use moi_tree, only: box_geom, tree_split, tree_norms, tree_valid, &
        tree_nleaves, tree_max_level, tree_find, uniform_box_count, tree_capacity_limit
    use moi_adaptive, only: adaptive_heat, adaptive_heat_vec, adaptive_stats, MOI_CLIP, &
        ADAPTIVE_OK, ADAPTIVE_CAPACITY, ADAPTIVE_BAD_TREE, UNIT_PERIODIC, MOI_FULL
    use forced_tree_ops, only: pfield, space_time_fun, ops_init, field_uniform, &
        field_build_adaptive, field_valid, field_lincomb, field_coarsen, prolong_to_children, box_l2_diff
    use forced_wall_bl, only: BL_M_MAX, bl_slice, bl_hist, bl_init, bl_hist_reset, &
        bl_hist_insert, bl_hist_valid, bl_slice_valid, bl_hist_find_slice, &
        bl_extract_slice_fun, bl_extract_slice_pfield, bl_near_wall_max_lev, &
        field_balance_prolong, bl_extrapolate_slice, bl_compute_alpha, bl_apply_to_field
    use iso_fortran_env, only: int64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    ! Single-step & multistep quadrature method selectors.
    integer, parameter, public :: METH_TRAP = 1      ! 2nd-order Trapezoidal / EAM2
    integer, parameter, public :: METH_GL1 = 2       ! 2nd-order Midpoint (1-pt Gauss-Legendre)
    integer, parameter, public :: METH_SIMPSON = 3   ! 4th-order Simpson (3-pt Gauss-Lobatto)
    integer, parameter, public :: METH_GL2 = 4       ! 4th-order 2-pt Gauss-Legendre
    integer, parameter, public :: METH_GL3 = 5       ! 6th-order 3-pt Gauss-Legendre
    integer, parameter, public :: METH_EAM3 = 6      ! 3rd-order Exponential Adams-Moulton
    integer, parameter, public :: METH_EAM4 = 7      ! 4th-order Exponential Adams-Moulton

    ! Semilinear nonlinear treatment selectors for f(u,x,z,t) = gamma*u*(1-u) + g(x,z,t)
    ! (SEMI_PC_EAM treats f(u) as a general forward black-box operator with s-1 FGT calls/step).
    integer, parameter, public :: SEMI_IMPLICIT_PT = 1
    integer, parameter, public :: SEMI_PC_AB_AM = 2
    integer, parameter, public :: SEMI_PC_EAM = 3

    type, public :: solver_cfg
        real(rk) :: d = 0.2_rk
        real(rk) :: eps_fgt = 1.0e-10_rk
        real(rk) :: tol_tree = 1.0e-11_rk
        integer :: route = MOI_CLIP
        integer :: min_lev = 2
        integer :: max_lev = 8
        integer :: extra_levels = 1
        integer :: max_phys_boxes = 65536
        integer :: max_ext_boxes = 262144
        integer :: uniform_lev = 0     ! if > 0, sample sources on uniform_lev
        logical :: merge_un = .true.   ! merge u_n + w_1 * f(t_n) into 1 H(dt) call
        logical :: coarsen_step = .true.
        logical :: wall_bl_corr = .true.
        logical :: clamp_at_max_lev = .false.   ! opt in to capped, approximate results
        ! Optional (x,z) columns on [0,1]^2 for adaptive initial/source sampling.
        ! Finite probes cannot certify arbitrary black-box fields.
        real(rk), allocatable :: probes(:,:)
    end type solver_cfg

    type, public :: step_stats
        integer(int64) :: fgt_calls = 0_int64
        integer(int64) :: work_sum(6) = 0_int64
        real(rk) :: fgt_kernel_ms = 0.0_rk
        real(rk) :: fgt_total_ms = 0.0_rk
        real(rk) :: tree_ops_ms = 0.0_rk
        real(rk) :: wall_bl_ms = 0.0_rk
        real(rk) :: step_total_ms = 0.0_rk
        integer :: nleaf_out = 0
        integer :: max_lev_out = 0
        integer(int64) :: fgt_retries = 0_int64        ! additional attempts after capacity failures
        integer(int64) :: fgt_clamped = 0_int64        ! success with clipping allowed, not proof of clipping
        integer(int64) :: fgt_underresolved = 0_int64  ! attempts with unresolved FGT wall traces
        integer(int64) :: source_underresolved = 0_int64  ! source builds failing the child check
        integer(int64) :: wall_underresolved = 0_int64    ! wall corrections failing the child check
        integer(int64) :: reaction_underresolved = 0_int64 ! capped nonlinear solves or history evaluations
        integer(int64) :: fgt_attempts = 0_int64       ! includes failures before entering the kernel
    end type step_stats

    type, public :: fgt_history
        type(pfield) :: f_old(4)   ! f_old(1) = f(t_n), f_old(2) = f(t_{n-1}), ...
        real(rk) :: t_old(4) = 0.0_rk
        integer :: count = 0
    end type fgt_history

    type, public :: adapt_dt_cfg
        real(rk) :: atol = 1.0e-7_rk
        real(rk) :: rtol = 1.0e-7_rk
        real(rk) :: dt_init = 0.01_rk
        real(rk) :: dt_min = 1.0e-5_rk
        real(rk) :: dt_max = 0.10_rk
        integer :: max_steps = 4096
    end type adapt_dt_cfg

    integer, parameter, public :: DT_UNATTAINABLE = 6  ! no admissible step or tolerance not met at dt_min

    integer, parameter, public :: DT_ERROR_REJECTED = 7, DT_ESTIMATE_FAILED = 8
    type, public :: dt_trace_entry
        integer :: attempt = 0
        integer :: step_id = 0
        logical :: accepted = .false.
        real(rk) :: t_n = 0.0_rk
        real(rk) :: dt = 0.0_rk
        real(rk) :: err_est = 0.0_rk
        real(rk) :: r_n = 0.0_rk
        integer :: nleaf = 0
        integer(int64) :: fgt_calls = 0_int64
        real(rk) :: step_ms = 0.0_rk
        integer :: status = 0
        logical :: estimate_valid = .false.
        integer(int64) :: fgt_attempts = 0_int64
    end type dt_trace_entry

    public :: build_source_field, apply_moi_fgt, apply_moi_fgt_pair
    public :: adams_weights_var, lagrange_extrap_weights
    public :: step_single_quad, step_multistep_eam
    public :: solve_forced_linear, solve_forced_semilinear
    public :: solve_forced_linear_varstep, solve_forced_semilinear_varstep, solve_forced_adaptive_dt
    public :: accum_stats, set_legacy_timeslice

    logical, save :: legacy_timeslice = .false.

contains

    real(rk) function elapsed_ms(t0, t1, hz)
        integer(int64), intent(in) :: t0, t1, hz
        elapsed_ms = 1000.0_rk * real(t1 - t0, rk) / real(hz, rk)
    end function elapsed_ms

    subroutine accum_stats(total, part, commit_output)
        type(step_stats), intent(inout) :: total
        type(step_stats), intent(in) :: part
        logical, optional, intent(in) :: commit_output
        total%fgt_attempts = total%fgt_attempts + part%fgt_attempts
        total%fgt_calls = total%fgt_calls + part%fgt_calls
        total%fgt_retries = total%fgt_retries + part%fgt_retries
        total%fgt_clamped = total%fgt_clamped + part%fgt_clamped
        total%fgt_underresolved = total%fgt_underresolved + part%fgt_underresolved
        total%source_underresolved = total%source_underresolved + part%source_underresolved
        total%wall_underresolved = total%wall_underresolved + part%wall_underresolved
        total%reaction_underresolved = total%reaction_underresolved + part%reaction_underresolved
        total%work_sum = total%work_sum + part%work_sum
        total%fgt_kernel_ms = total%fgt_kernel_ms + part%fgt_kernel_ms
        total%fgt_total_ms = total%fgt_total_ms + part%fgt_total_ms
        total%tree_ops_ms = total%tree_ops_ms + part%tree_ops_ms
        total%wall_bl_ms = total%wall_bl_ms + part%wall_bl_ms
        total%step_total_ms = total%step_total_ms + part%step_total_ms
        ! A failed trial has no output. Preserve the last committed mesh.
        if (present(commit_output)) then
            if (.not. commit_output) return
        end if
        if (part%nleaf_out > 0) then
            total%nleaf_out = part%nleaf_out
            total%max_lev_out = part%max_lev_out
        end if
    end subroutine accum_stats

    integer function config_status(cfg) result(rc)
        type(solver_cfg), intent(in) :: cfg
        integer :: nboxes
        rc = 1
        if (.not. all(ieee_is_finite([cfg%d, cfg%eps_fgt, cfg%tol_tree]))) return
        if (cfg%d <= 0.0_rk .or. cfg%eps_fgt < 1.0e-15_rk .or. cfg%eps_fgt >= 1.0_rk) return
        if (cfg%tol_tree < 0.0_rk) return
        ! A zero tolerance disables the wall probe. Never allow a checked
        ! solve to silently omit that probe, even with fixed source boxes.
        if (cfg%tol_tree <= 0.0_rk .and. (cfg%wall_bl_corr .or. cfg%uniform_lev == 0)) return
        if (cfg%min_lev < 0 .or. cfg%max_lev < cfg%min_lev .or. cfg%max_lev > 18) return
        if (cfg%extra_levels < 0 .or. cfg%max_phys_boxes < 5 .or. cfg%max_ext_boxes < 5) return
        if (cfg%max_phys_boxes > tree_capacity_limit .or. cfg%max_ext_boxes > tree_capacity_limit) return
        if (cfg%uniform_lev < 0 .or. cfg%uniform_lev > cfg%max_lev) return
        if (allocated(cfg%probes)) then
            if (size(cfg%probes, 1) /= 2) return
            if (.not. all(ieee_is_finite(cfg%probes))) return
            if (any(cfg%probes < 0.0_rk) .or. any(cfg%probes > 1.0_rk)) return
        end if
        if (cfg%uniform_lev > 0) then
            nboxes = uniform_box_count(cfg%uniform_lev)
            if (nboxes <= 0) return
            if (nboxes > cfg%max_phys_boxes) then
                rc = ADAPTIVE_CAPACITY
                return
            end if
        end if
        if (cfg%route /= MOI_CLIP .and. cfg%route /= MOI_FULL .and. cfg%route /= UNIT_PERIODIC) return
        if (cfg%route == UNIT_PERIODIC .and. cfg%wall_bl_corr) return
        rc = ADAPTIVE_OK
    end function config_status

    integer function input_status(fld, cfg) result(rc)
        type(pfield), intent(in) :: fld
        type(solver_cfg), intent(in) :: cfg
        rc = ADAPTIVE_BAD_TREE
        if (.not. field_valid(fld, cfg%route == UNIT_PERIODIC)) return
        rc = ADAPTIVE_CAPACITY
        if (fld%tr%nbox > cfg%max_phys_boxes .or. tree_max_level(fld%tr) > cfg%max_lev) return
        rc = ADAPTIVE_OK
    end function input_status

    integer function method_bl_mmax(method) result(m_bl)
        integer, intent(in) :: method
        select case (method)
        case (METH_TRAP, METH_GL1)
            m_bl = 1
        case (METH_EAM3)
            m_bl = 2
        case (METH_SIMPSON, METH_GL2, METH_EAM4)
            m_bl = 3
        case (METH_GL3)
            m_bl = 5
        case default
            m_bl = 1
        end select
    end function method_bl_mmax

    ! Use only an exact window/source match. The caller owns a trial history,
    ! so an extraction failure can never leave a half-updated committed cache.
    subroutine source_slice(f_st, tau, dt, cfg, m_bl, lev_hint, sl, status, cache)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tau, dt
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: m_bl, lev_hint
        type(bl_slice), intent(out) :: sl
        integer, intent(out) :: status
        type(bl_hist), optional, intent(inout) :: cache
        logical :: found

        status = 0
        if (present(cache)) then
            call bl_hist_find_slice(cache, tau, m_bl, max(lev_hint, cfg%uniform_lev), found, sl, &
                d=cfg%d, dt=dt, from_pfield=.false., f_st=f_st, uniform_lev=cfg%uniform_lev, max_lev=cfg%max_lev)
            if (found) return
        end if
        call bl_extract_slice_fun(f_st, tau, cfg%d, dt, cfg%uniform_lev, cfg%max_lev, &
            m_bl, sl, min_lev_hint=lev_hint)
        if (.not. bl_slice_valid(sl)) then
            status = 1
            return
        end if
        if (present(cache)) call bl_hist_insert(cache, sl, status)
    end subroutine source_slice

    subroutine build_source_field(f_st, t, cfg, fld, tree_ms, status, source_underresolved)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: t
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: fld
        real(rk), intent(inout) :: tree_ms
        integer, intent(out) :: status
        integer(int64) :: t0, t1, hz
        integer(int64), optional, intent(inout) :: source_underresolved
        integer :: b
        logical :: missed

        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) return
        status = 1
        if (.not. ieee_is_finite(t)) return
        call system_clock(t0, hz)
        if (cfg%uniform_lev > 0) then
            call field_uniform(f_st, t, cfg%uniform_lev, fld, status, cfg%max_phys_boxes)
            if (status /= ADAPTIVE_OK) go to 900
            do b = 1, fld%tr%nbox
                if (fld%tr%child(1, b) == 0) then
                    if (.not. all(ieee_is_finite(fld%val(:, b)))) then
                        status = 1
                        exit
                    end if
                end if
            end do
        else
            call field_build_adaptive(f_st, t, cfg%tol_tree, cfg%min_lev, cfg%max_lev, &
                cfg%max_phys_boxes, fld, status, unresolved=missed, probe_vertices=.true., &
                periodic_z=cfg%route == UNIT_PERIODIC, probes=cfg%probes)
            if (status == ADAPTIVE_OK) then
                if (missed) then
                    if (present(source_underresolved)) source_underresolved = source_underresolved + 1_int64
                    if (.not. cfg%clamp_at_max_lev .or. .not. present(source_underresolved)) status = ADAPTIVE_CAPACITY
                end if
            end if
        end if
900     call system_clock(t1)
        tree_ms = tree_ms + elapsed_ms(t0, t1, hz)
    end subroutine build_source_field

    ! One resolution policy for linear, semilinear and embedded corrections.
    subroutine checked_wall(u_in, lev_x, alpha_c, cfg, dt, n_q, s_nodes, w_nodes, m_max, &
        adaptive_refine, do_coarsen, u_out, st, status)
        type(pfield), intent(in) :: u_in
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: lev_x, n_q, m_max
        real(rk), intent(in) :: alpha_c(:, 0:, 0:, 0:), dt, s_nodes(n_q), w_nodes(n_q)
        logical, intent(in) :: adaptive_refine, do_coarsen
        type(pfield), intent(out) :: u_out
        type(step_stats), intent(inout) :: st
        integer, intent(out) :: status
        logical :: missed

        call bl_apply_to_field(u_in, lev_x, alpha_c, cfg%d, dt, n_q, s_nodes, w_nodes, m_max, &
            cfg%tol_tree, cfg%min_lev, cfg%max_lev, cfg%max_phys_boxes, adaptive_refine, do_coarsen, &
            u_out, status, unresolved=missed)
        if (missed) then
            st%wall_underresolved = st%wall_underresolved + 1_int64
            if (status == ADAPTIVE_OK .and. .not. cfg%clamp_at_max_lev) status = ADAPTIVE_CAPACITY
        end if
    end subroutine checked_wall

    subroutine set_legacy_timeslice(flag)
        logical, intent(in) :: flag
        legacy_timeslice = flag
    end subroutine set_legacy_timeslice

    subroutine build_legacy_quad_slices(f_st, tn, dt, cfg, m_bl, lev_hint, has_right, &
        n_int, c_int, n_sl, use_sl, wall_hist, status)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tn, dt, c_int(:)
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: m_bl, lev_hint, n_int
        logical, intent(in) :: has_right
        integer, intent(out) :: n_sl, status
        type(bl_slice), intent(out) :: use_sl(m_bl + 1)
        type(bl_hist), intent(inout) :: wall_hist
        type(bl_slice) :: sl_tmp
        real(rk) :: taus(6), tau_q
        integer :: nt, j

        nt = 1 + n_int
        taus(1) = tn
        taus(2:nt) = tn + c_int(1:n_int) * dt
        if (has_right) then
            nt = nt + 1
            taus(nt) = tn + dt
        end if
        do j = 1, nt
            call source_slice(f_st, taus(j), dt, cfg, m_bl, lev_hint, sl_tmp, status, wall_hist)
            if (status /= 0) return
        end do
        ! Older nodes can have been sampled with another dt. Rebuild those
        ! samples on demand instead of including their stale coefficients.
        n_sl = 0
        do j = 1, wall_hist%count
            tau_q = wall_hist%sl(j)%tau
            if (tau_q > tn + dt) cycle
            call source_slice(f_st, tau_q, dt, cfg, m_bl, lev_hint, use_sl(n_sl+1), status, wall_hist)
            if (status /= 0) return
            n_sl = n_sl + 1
            if (n_sl >= m_bl + 1) exit
        end do
        if (n_sl < nt) status = 1
    end subroutine build_legacy_quad_slices

    subroutine lobatto_times(tn, dt, m_bl, tau, status)
        real(rk), intent(in) :: tn, dt
        integer, intent(in) :: m_bl
        real(rk), intent(out) :: tau(m_bl+1)
        integer, intent(out) :: status
        integer :: r
        status = 1
        if (m_bl < 1 .or. m_bl > BL_M_MAX) return
        tau(1) = tn + dt
        do r = 1, m_bl - 1
            tau(r+1) = tn + 0.5_rk * (1.0_rk + cos(pi * real(r,rk) / real(m_bl,rk))) * dt
        end do
        tau(m_bl+1) = tn
        if (.not. all(ieee_is_finite(tau))) return
        if (any(tau(2:) >= tau(:m_bl))) return
        status = 0
    end subroutine lobatto_times

    subroutine build_lobatto_step_slices(f_st, tn, dt, cfg, m_bl, lev_hint, use_sl, wall_hist, status)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tn, dt
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: m_bl, lev_hint
        type(bl_slice), intent(out) :: use_sl(m_bl + 1)
        type(bl_hist), intent(inout) :: wall_hist
        integer, intent(out) :: status
        integer :: r
        real(rk) :: tau(m_bl+1)

        call lobatto_times(tn, dt, m_bl, tau, status)
        if (status /= 0) return
        do r = 1, m_bl+1
            if (r == 1 .or. r == m_bl+1) then
                call source_slice(f_st, tau(r), dt, cfg, m_bl, lev_hint, use_sl(r), status, wall_hist)
            else
                call source_slice(f_st, tau(r), dt, cfg, m_bl, lev_hint, use_sl(r), status)
            end if
            if (status /= 0) return
        end do
    end subroutine build_lobatto_step_slices

    ! Refresh alpha_{0,q}^{(w)}(x) (0 <= q <= m_bl) using exact wall trace c_0(x,tau) = g_fun(x,z_w,tau)
    ! sampled on m_bl + 1 Chebyshev-Lobatto time nodes in [tn, tn + dt] (0 FGT calls).
    subroutine refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, lev_x_target, alpha_c, status)
        procedure(space_time_fun) :: g_fun
        real(rk), intent(in) :: tn, dt
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: m_bl, lev_x_target
        real(rk), intent(inout) :: alpha_c(:, 0:, 0:, 0:)

        type(bl_slice) :: g_sl(BL_M_MAX + 1)
        real(rk), allocatable :: alpha_g(:,:,:,:)
        integer, intent(out) :: status
        real(rk) :: tau(m_bl+1)
        integer :: r, lx_g

        call lobatto_times(tn, dt, m_bl, tau, status)
        if (status /= 0) return
        do r = 1, m_bl+1
            call bl_extract_slice_fun(g_fun, tau(r), cfg%d, dt, lev_x_target, lev_x_target, 0, &
                g_sl(r), min_lev_hint=lev_x_target)
            if (.not. bl_slice_valid(g_sl(r))) then
                status = 1
                return
            end if
        end do
        call bl_compute_alpha(m_bl + 1, g_sl(1:m_bl + 1), tn + dt, cfg%d, dt, m_bl, lx_g, alpha_g, status=status)
        if (status /= 0) return
        alpha_c(:, 0, 0:m_bl, :) = alpha_g(:, 0, 0:m_bl, :)
    end subroutine refresh_alpha_k0_from_gfun

    ! adaptive_stats counts kernel entries separately from preflight failures.
    subroutine record_fgt_attempt(st, q, status, clamp, ms)
        type(step_stats), intent(inout) :: st
        type(adaptive_stats), intent(in) :: q
        integer, intent(in) :: status
        logical, intent(in) :: clamp
        real(rk), intent(in) :: ms
        st%fgt_total_ms = st%fgt_total_ms + ms
        st%fgt_attempts = st%fgt_attempts + 1_int64
        if (q%wall_underresolved) st%fgt_underresolved = st%fgt_underresolved + 1_int64
        st%fgt_calls = st%fgt_calls + q%calls
        if (status /= ADAPTIVE_OK) return
        st%work_sum = st%work_sum + q%work
        st%fgt_kernel_ms = st%fgt_kernel_ms + q%kernel_ms
        if (clamp) st%fgt_clamped = st%fgt_clamped + 1_int64
    end subroutine record_fgt_attempt

    subroutine apply_moi_fgt(in_fld, s_lag, cfg, out_fld, st, status)
        type(pfield), intent(in) :: in_fld
        real(rk), intent(in) :: s_lag
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: out_fld
        type(step_stats), intent(inout) :: st
        integer, intent(out) :: status

        type(adaptive_stats) :: q
        integer(int64) :: t0, t1, hz
        integer :: nlp, nadd
        logical :: do_clamp

        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) return
        status = 1
        if (.not. ieee_is_finite(s_lag) .or. s_lag <= 0.0_rk) return
        status = input_status(in_fld, cfg)
        if (status /= ADAPTIVE_OK) return
        nlp = tree_max_level(in_fld%tr)
        nadd = max(0, min(cfg%extra_levels, cfg%max_lev - nlp))
        do
            do_clamp = cfg%clamp_at_max_lev .and. nlp + nadd >= cfg%max_lev
            call system_clock(t0, hz)
            call adaptive_heat(in_fld%tr, in_fld%val, cfg%d, s_lag, cfg%eps_fgt, cfg%route, &
                out_fld%tr, out_fld%val, status, q=q, max_boxes=cfg%max_ext_boxes, &
                extra_levels=nadd, clamp_level=do_clamp)
            call system_clock(t1)
            call record_fgt_attempt(st, q, status, do_clamp, elapsed_ms(t0, t1, hz))
            if (status /= ADAPTIVE_CAPACITY .or. q%calls == 0 .or. nlp + nadd >= cfg%max_lev) exit
            st%fgt_retries = st%fgt_retries + 1_int64
            nadd = cfg%max_lev - nlp
        end do
        if (status /= ADAPTIVE_OK) return
        if (out_fld%tr%nbox > cfg%max_phys_boxes) status = ADAPTIVE_CAPACITY
    end subroutine apply_moi_fgt

    ! Batched 2-channel propagation (out_a, out_b) = (H(d*s_lag) in_a, H(d*s_lag) in_b)
    ! on a shared adaptive 2:1 quadtree in a single vectorized MOI-FGT kernel call.
    subroutine apply_moi_fgt_pair(in_a, in_b, s_lag, cfg, out_a, out_b, st, status)
        type(pfield), intent(in) :: in_a, in_b
        real(rk), intent(in) :: s_lag
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: out_a, out_b
        type(step_stats), intent(inout) :: st
        integer, intent(out) :: status

        type(pfield) :: a_al, b_al
        type(adaptive_stats) :: q
        real(rk), allocatable :: v_in(:,:,:), u_out(:,:,:)
        integer(int64) :: t0, t1, hz
        integer :: nb, nlp, nadd, io
        logical :: do_clamp

        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) return
        status = 1
        if (.not. ieee_is_finite(s_lag) .or. s_lag <= 0.0_rk) return

        status = input_status(in_a, cfg)
        if (status /= ADAPTIVE_OK) return
        status = input_status(in_b, cfg)
        if (status /= ADAPTIVE_OK) return
        call system_clock(t0, hz)
        call field_lincomb(2, [1.0_rk, 0.0_rk], [in_a, in_b], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., a_al, status, cfg%route == UNIT_PERIODIC)
        if (status == 0) call field_lincomb(2, [0.0_rk, 1.0_rk], [in_a, in_b], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., b_al, status, cfg%route == UNIT_PERIODIC)
        call system_clock(t1)
        st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
        if (status /= 0) return

        nb = a_al%tr%nbox
        status = ADAPTIVE_CAPACITY
        allocate(v_in(np, nb, 2), stat=io)
        if (io /= 0) return
        status = ADAPTIVE_BAD_TREE
        if (b_al%tr%nbox /= nb) return
        v_in(:, :, 1) = a_al%val(:, 1:nb)
        v_in(:, :, 2) = b_al%val(:, 1:nb)
        deallocate(a_al%val, b_al%val)

        nlp = tree_max_level(a_al%tr)
        nadd = max(0, min(cfg%extra_levels, cfg%max_lev - nlp))
        do
            do_clamp = cfg%clamp_at_max_lev .and. nlp + nadd >= cfg%max_lev
            call system_clock(t0, hz)
            call adaptive_heat_vec(a_al%tr, v_in, cfg%d, s_lag, cfg%eps_fgt, cfg%route, &
                out_a%tr, u_out, status, q=q, max_boxes=cfg%max_ext_boxes, &
                extra_levels=nadd, clamp_level=do_clamp, equilibrate=.true.)
            call system_clock(t1)
            call record_fgt_attempt(st, q, status, do_clamp, elapsed_ms(t0, t1, hz))
            if (status /= ADAPTIVE_CAPACITY .or. q%calls == 0 .or. nlp + nadd >= cfg%max_lev) exit
            st%fgt_retries = st%fgt_retries + 1_int64
            nadd = cfg%max_lev - nlp
        end do
        if (status /= ADAPTIVE_OK) return
        deallocate(v_in)
        status = ADAPTIVE_CAPACITY
        if (out_a%tr%nbox > cfg%max_phys_boxes) return
        out_b%tr = out_a%tr
        allocate(out_a%val(np, out_a%tr%nbox), out_b%val(np, out_b%tr%nbox), stat=io)
        if (io /= 0) return
        out_a%val(:,:) = u_out(:, 1:out_a%tr%nbox, 1)
        out_b%val(:,:) = u_out(:, 1:out_b%tr%nbox, 2)
        status = ADAPTIVE_OK
    end subroutine apply_moi_fgt_pair

    ! Distinguish a roundoff-sized mismatch from a history shifted by a
    ! significant fraction of the step, also when dt is much less than one.
    pure logical function step_matches(tn, dt, t_np1) result(ok)
        real(rk), intent(in) :: tn, dt, t_np1
        real(rk) :: lag, scale
        ok = .false.
        if (.not. all(ieee_is_finite([tn, dt, t_np1]))) return
        if (dt <= 0.0_rk .or. t_np1 <= tn) return
        lag = t_np1 - tn
        scale = max(abs(tn), abs(t_np1), dt)
        ok = abs(lag - dt) <= min(sqrt(epsilon(dt)) * dt, 8.0_rk * spacing(scale))
    end function step_matches

    pure subroutine integrate_lagrange_01(m, xi, w_out, ok)
        integer, intent(in) :: m
        real(rk), intent(in) :: xi(m)
        real(rk), intent(out) :: w_out(m)
        logical, intent(out) :: ok
        real(rk) :: poly(0:5), denom, diff, acc
        integer :: i, j, deg, r

        w_out = 0.0_rk
        ok = .false.
        if (m < 1 .or. m > 5) return
        if (.not. all(ieee_is_finite(xi))) return
        do i = 1, m
            poly = 0.0_rk
            poly(0) = 1.0_rk
            deg = 0
            denom = 1.0_rk
            do j = 1, m
                if (j == i) cycle
                diff = xi(i) - xi(j)
                if (abs(diff) <= 32.0_rk * epsilon(diff) * max(abs(xi(i)), abs(xi(j)))) return
                denom = denom * diff
                do r = deg + 1, 1, -1
                    poly(r) = poly(r - 1) - xi(j) * poly(r)
                end do
                poly(0) = -xi(j) * poly(0)
                deg = deg + 1
            end do
            acc = 0.0_rk
            do r = 0, deg
                acc = acc + poly(r) / real(r + 1, rk)
            end do
            if (.not. all(ieee_is_finite([denom, acc])) .or. abs(denom) <= 0.0_rk) return
            w_out(i) = acc / denom
            if (.not. ieee_is_finite(w_out(i))) return
        end do
        ok = .true.
    end subroutine integrate_lagrange_01

    ! Exact variable-step Exponential Adams-Moulton (EAM-s) and Adams-Bashforth (EAB-s)
    ! Duhamel weights on [t_n, t_{n+1}] (dt = t_{n+1} - t_n > 0) given strictly decreasing
    ! history timestamps t_old(1) = t_n > t_old(2) = t_{n-1} > ...
    pure subroutine adams_weights_var(order_s, t_np1, dt, n_hist, t_old, b_am, b_ab, has_ab, ok)
        integer, intent(in) :: order_s, n_hist
        real(rk), intent(in) :: t_np1, dt, t_old(:)
        real(rk), intent(out) :: b_am(0:), b_ab(:)
        logical, intent(out) :: has_ab, ok

        real(rk) :: xi_am(5), xi_ab(4), w_tmp(5)
        integer :: i

        b_am = 0.0_rk
        b_ab = 0.0_rk
        has_ab = .false.
        ok = .false.
        if (order_s < 1 .or. order_s > 4 .or. dt <= 0.0_rk) return
        if (size(b_am) < order_s .or. size(b_ab) < order_s) return
        if (n_hist < order_s - 1 .or. n_hist > size(t_old)) return
        if (.not. all(ieee_is_finite([t_np1, dt]))) return
        if (.not. all(ieee_is_finite(t_old(1:n_hist)))) return
        do i = 2, n_hist
            if (t_old(i) >= t_old(i-1)) return
        end do
        if (n_hist > 0) then
            if (.not. step_matches(t_old(1), dt, t_np1)) return
        end if

        xi_am(1) = 0.0_rk
        do i = 1, order_s - 1
            xi_am(i + 1) = 1.0_rk + (t_old(1) - t_old(i)) / dt
            if (xi_am(i + 1) <= xi_am(i)) return
        end do
        call integrate_lagrange_01(order_s, xi_am(1:order_s), w_tmp(1:order_s), ok)
        if (.not. ok) return
        b_am(0:order_s - 1) = w_tmp(1:order_s)

        if (n_hist >= order_s) then
            ok = .false.
            xi_ab(1) = 1.0_rk
            do i = 2, order_s
                xi_ab(i) = 1.0_rk + (t_old(1) - t_old(i)) / dt
                if (xi_ab(i) <= xi_ab(i - 1)) return
            end do
            call integrate_lagrange_01(order_s, xi_ab(1:order_s), b_ab(1:order_s), has_ab)
            ok = has_ab
        end if
    end subroutine adams_weights_var

    pure subroutine lagrange_extrap_weights(m, t_target, t_nodes, gamma_w, ok)
        integer, intent(in) :: m
        real(rk), intent(in) :: t_target, t_nodes(:)
        real(rk), intent(out) :: gamma_w(:)
        logical, intent(out) :: ok
        real(rk) :: lj, diff, scale, xi, xj
        integer :: i, j

        gamma_w = 0.0_rk
        ok = .false.
        if (m < 1 .or. m > size(t_nodes) .or. m > size(gamma_w)) return
        if (.not. ieee_is_finite(t_target) .or. .not. all(ieee_is_finite(t_nodes(1:m)))) return
        if (t_target < t_nodes(1)) return
        if (m == 1) then
            gamma_w(1) = 1.0_rk
            ok = .true.
            return
        end if
        if (any(t_nodes(2:m) >= t_nodes(1:m-1))) return
        scale = maxval(abs(t_target - t_nodes(1:m)))
        if (.not. ieee_is_finite(scale) .or. scale <= 0.0_rk) return
        do i = 1, m
            xi = (t_nodes(i) - t_target) / scale
            lj = 1.0_rk
            do j = 1, m
                if (j == i) cycle
                xj = (t_nodes(j) - t_target) / scale
                diff = xi - xj
                if (abs(diff) <= 32.0_rk * epsilon(diff) * max(abs(xi), abs(xj))) return
                lj = lj * (-xj / diff)
                if (.not. ieee_is_finite(lj)) return
            end do
            gamma_w(i) = lj
        end do
        ok = .true.
    end subroutine lagrange_extrap_weights

    subroutine max_diff_same_tree(fld_a, fld_b, periodic_z, dmax, status)
        real(rk), intent(out) :: dmax
        integer, intent(out) :: status
        type(pfield), intent(in) :: fld_a, fld_b
        logical, intent(in) :: periodic_z
        type(pfield) :: diff_fld
        real(rk) :: diff_l2
        integer :: b, bb, cap_u, st_tmp
        logical :: matched

        dmax = 0.0_rk
        status = DT_ESTIMATE_FAILED
        if (.not. field_valid(fld_a, periodic_z)) return
        if (.not. field_valid(fld_b, periodic_z)) return
        matched = (fld_a%tr%nbox == fld_b%tr%nbox)
        if (matched) then
            do b = 1, fld_a%tr%nbox
                if (fld_a%tr%child(1, b) /= 0) cycle
                bb = tree_find(fld_b%tr, fld_a%tr%level(b), fld_a%tr%icol(b), fld_a%tr%irow(b))
                if (bb <= 0) then
                    matched = .false.
                    exit
                end if
                if (fld_b%tr%child(1, bb) /= 0) then
                    matched = .false.
                    exit
                end if
                dmax = max(dmax, maxval(abs(fld_a%val(:, b) - fld_b%val(:, bb))))
            end do
            if (matched) then
                if (ieee_is_finite(dmax)) status = ADAPTIVE_OK
                return
            end if
        end if

        dmax = 0.0_rk
        cap_u = max(64, fld_a%tr%nbox + fld_b%tr%nbox + 256)
        call field_lincomb(2, [1.0_rk, -1.0_rk], [fld_a, fld_b], 0.0_rk, 0, cap_u, &
            .false., diff_fld, st_tmp, periodic_z)
        if (st_tmp /= 0) then
            status = st_tmp
            return
        end if
        call tree_norms(diff_fld%tr, diff_fld%val, diff_l2, dmax)
        if (ieee_is_finite(dmax)) status = ADAPTIVE_OK
    end subroutine max_diff_same_tree

    ! Advance one single-step quadrature step on [tn, tn + dt]:
    ! Supports METH_TRAP, METH_GL1, METH_SIMPSON, METH_GL2, METH_GL3.
    ! When method == METH_SIMPSON and err_est_out (or keep_embed) is requested, propagates
    ! (u_n, f_left) together via apply_moi_fgt_pair (2 FGT calls total, 0 extra FGT calls)
    ! and computes the embedded SIMPSON(4)/TRAP(2) error indicator.
    subroutine step_single_quad(u_n, f_st, tn, dt, method, cfg, u_next, st, status, &
        f_tn_cached, f_tn1_out, wall_hist, keep_embed, err_est_out)
        type(pfield), intent(in) :: u_n
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tn, dt
        integer, intent(in) :: method
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_next
        type(step_stats), intent(out) :: st
        integer, intent(out) :: status
        type(pfield), intent(in), optional :: f_tn_cached
        type(pfield), intent(out), optional :: f_tn1_out
        type(bl_hist), intent(inout), optional :: wall_hist
        logical, intent(in), optional :: keep_embed
        real(rk), intent(out), optional :: err_est_out

        integer(int64) :: t_step0, t_step1, t0, t1, t_bl0, t_bl1, hz
        type(pfield) :: f_left, f_right, u_comb, terms(6), f_mid, u_raw
        type(pfield) :: u_trap_raw, u_trap_corr
        real(rk) :: w_terms(6), c_int(3), w_int(3), tau_j, s_lag, w_left, w_right
        real(rk) :: s_bl(4), w_bl(4)
        real(rk), parameter :: s3 = 1.0_rk / sqrt(3.0_rk)
        real(rk), parameter :: s35 = sqrt(0.6_rk)
        integer :: n_int, n_terms, j, n_q_bl, m_bl, lev_x, n_sl, lev_hint, lev_x_lo
        logical :: has_left, has_right, want_embed
        type(bl_hist) :: wall_trial
        type(bl_slice) :: use_sl(BL_M_MAX + 1), trap_sl(2)
        real(rk), allocatable :: alpha_c(:,:,:,:), alpha_lo(:,:,:,:)

        st = step_stats()
        call system_clock(t_step0, hz)
        if (present(err_est_out)) err_est_out = 0.0_rk
        want_embed = present(err_est_out)
        if (present(keep_embed)) want_embed = (want_embed .or. keep_embed)
        want_embed = (want_embed .and. method == METH_SIMPSON)
        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) go to 900
        status = 1
        if (.not. all(ieee_is_finite([tn, dt]))) go to 900
        if (.not. step_matches(tn, dt, tn + dt)) go to 900
        status = input_status(u_n, cfg)
        if (status /= ADAPTIVE_OK) go to 900
        status = 1
        if (present(wall_hist) .and. cfg%wall_bl_corr) then
            if (.not. bl_hist_valid(wall_hist)) go to 900
            wall_trial = wall_hist
        else
            call bl_hist_reset(wall_trial)
        end if
        if (present(f_tn_cached)) then
            status = input_status(f_tn_cached, cfg)
            if (status /= ADAPTIVE_OK) go to 900
            status = 1
        end if
        if (present(err_est_out) .and. .not. want_embed) go to 900
        call ops_init()

        has_left = .false.
        has_right = .false.
        w_left = 0.0_rk
        w_right = 0.0_rk
        n_int = 0
        n_q_bl = 0
        s_bl = 0.0_rk
        w_bl = 0.0_rk

        select case (method)
        case (METH_TRAP)
            has_left = .true.;  w_left = 0.5_rk * dt
            has_right = .true.; w_right = 0.5_rk * dt
            n_q_bl = 2
            s_bl(1:2) = [dt, 0.0_rk]
            w_bl(1:2) = [0.5_rk * dt, 0.5_rk * dt]
        case (METH_GL1)
            n_int = 1
            c_int(1) = 0.5_rk
            w_int(1) = dt
            n_q_bl = 1
            s_bl(1) = 0.5_rk * dt
            w_bl(1) = dt
        case (METH_SIMPSON)
            has_left = .true.;  w_left = dt / 6.0_rk
            has_right = .true.; w_right = dt / 6.0_rk
            n_int = 1
            c_int(1) = 0.5_rk
            w_int(1) = 2.0_rk * dt / 3.0_rk
            n_q_bl = 3
            s_bl(1:3) = [dt, 0.5_rk * dt, 0.0_rk]
            w_bl(1:3) = [dt / 6.0_rk, 2.0_rk * dt / 3.0_rk, dt / 6.0_rk]
        case (METH_GL2)
            n_int = 2
            c_int(1) = 0.5_rk * (1.0_rk - s3)
            c_int(2) = 0.5_rk * (1.0_rk + s3)
            w_int(1:2) = 0.5_rk * dt
            n_q_bl = 2
            s_bl(1:2) = [(1.0_rk - c_int(1)) * dt, (1.0_rk - c_int(2)) * dt]
            w_bl(1:2) = [0.5_rk * dt, 0.5_rk * dt]
        case (METH_GL3)
            n_int = 3
            c_int(1) = 0.5_rk * (1.0_rk - s35)
            c_int(2) = 0.5_rk
            c_int(3) = 0.5_rk * (1.0_rk + s35)
            w_int(1) = (5.0_rk / 18.0_rk) * dt
            w_int(2) = (8.0_rk / 18.0_rk) * dt
            w_int(3) = (5.0_rk / 18.0_rk) * dt
            n_q_bl = 3
            s_bl(1:3) = [(1.0_rk - c_int(1)) * dt, 0.5_rk * dt, (1.0_rk - c_int(3)) * dt]
            w_bl(1:3) = w_int(1:3)
        case default
            status = 1
            go to 900
        end select

        tau_j = tn
        do j = 1, n_int
            if (tn + c_int(j) * dt <= tau_j .or. tn + c_int(j) * dt >= tn + dt) go to 900
            tau_j = tn + c_int(j) * dt
        end do
        n_terms = 0
        if (has_left) then
            if (present(f_tn_cached)) then
                f_left = f_tn_cached
            else
                call build_source_field(f_st, tn, cfg, f_left, st%tree_ops_ms, status, st%source_underresolved)
                if (status /= 0) go to 900
            end if
            if (want_embed) then
                n_terms = 2
                w_terms(1) = 1.0_rk
                w_terms(2) = w_left
                call apply_moi_fgt_pair(u_n, f_left, dt, cfg, terms(1), terms(2), st, status)
                if (status /= 0) go to 900
            else if (cfg%merge_un) then
                call system_clock(t0)
                call field_lincomb(2, [1.0_rk, w_left], [u_n, f_left], 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status, cfg%route == UNIT_PERIODIC)
                call system_clock(t1)
                st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
                if (status /= 0) go to 900

                n_terms = n_terms + 1
                w_terms(n_terms) = 1.0_rk
                call apply_moi_fgt(u_comb, dt, cfg, terms(n_terms), st, status)
                if (status /= 0) go to 900
            else
                n_terms = n_terms + 1
                w_terms(n_terms) = 1.0_rk
                call apply_moi_fgt(u_n, dt, cfg, terms(n_terms), st, status)
                if (status /= 0) go to 900

                n_terms = n_terms + 1
                w_terms(n_terms) = w_left
                call apply_moi_fgt(f_left, dt, cfg, terms(n_terms), st, status)
                if (status /= 0) go to 900
            end if
        else
            n_terms = n_terms + 1
            w_terms(n_terms) = 1.0_rk
            call apply_moi_fgt(u_n, dt, cfg, terms(n_terms), st, status)
            if (status /= 0) go to 900
        end if

        do j = 1, n_int
            tau_j = tn + c_int(j) * dt
            s_lag = (1.0_rk - c_int(j)) * dt
            call build_source_field(f_st, tau_j, cfg, f_mid, st%tree_ops_ms, status, st%source_underresolved)
            if (status /= 0) go to 900
            n_terms = n_terms + 1
            w_terms(n_terms) = w_int(j)
            call apply_moi_fgt(f_mid, s_lag, cfg, terms(n_terms), st, status)
            if (status /= 0) go to 900
        end do

        if (has_right) then
            call build_source_field(f_st, tn + dt, cfg, f_right, st%tree_ops_ms, status, st%source_underresolved)
            if (status /= 0) go to 900
            n_terms = n_terms + 1
            w_terms(n_terms) = w_right
            terms(n_terms) = f_right
            if (present(f_tn1_out)) f_tn1_out = f_right
        else if (present(f_tn1_out)) then
            call build_source_field(f_st, tn + dt, cfg, f_tn1_out, st%tree_ops_ms, status, st%source_underresolved)
            if (status /= 0) go to 900
        end if

        if (.not. cfg%wall_bl_corr) then
            call system_clock(t0)
            if (present(err_est_out) .and. want_embed) then
                call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
                call field_lincomb(4, [0.0_rk, 1.0_rk, 0.5_rk * dt, 0.5_rk * dt], &
                    [u_comb, terms(1), terms(2), f_right], 0.0_rk, cfg%min_lev, &
                    cfg%max_phys_boxes, .false., u_trap_corr, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
                call max_diff_same_tree(u_comb, u_trap_corr, cfg%route == UNIT_PERIODIC, &
                    err_est_out, status)
                if (status /= 0) go to 900
                if (cfg%coarsen_step .and. cfg%tol_tree > 0.0_rk) then
                    call field_coarsen(u_comb, cfg%tol_tree, cfg%min_lev, u_next, status, cfg%route == UNIT_PERIODIC)
                else
                    u_next = u_comb
                end if
            else
                call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), cfg%tol_tree, &
                    cfg%min_lev, cfg%max_phys_boxes, cfg%coarsen_step, u_next, status, cfg%route == UNIT_PERIODIC)
            end if
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) go to 900
        else
            call system_clock(t0)
            call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., u_raw, status, cfg%route == UNIT_PERIODIC)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) go to 900

            call system_clock(t_bl0)
            call bl_init()
            m_bl = method_bl_mmax(method)
            lev_hint = bl_near_wall_max_lev(u_raw%tr, cfg%d, dt, cfg%min_lev)
            if (legacy_timeslice) then
                call build_legacy_quad_slices(f_st, tn, dt, cfg, m_bl, lev_hint, has_right, &
                    n_int, c_int(1:max(1, n_int)), n_sl, use_sl(1:m_bl + 1), wall_hist=wall_trial, status=status)
                if (status /= 0) go to 890
            else
                n_sl = m_bl + 1
                call build_lobatto_step_slices(f_st, tn, dt, cfg, m_bl, lev_hint, &
                    use_sl(1:n_sl), wall_hist=wall_trial, status=status)
                if (status /= 0) go to 890
            end if

            call bl_compute_alpha(n_sl, use_sl(1:n_sl), tn + dt, cfg%d, dt, m_bl, &
                lev_x, alpha_c, status=status)
            if (status /= 0) go to 890
            call checked_wall(u_raw, lev_x, alpha_c, cfg, dt, n_q_bl, s_bl(1:n_q_bl), w_bl(1:n_q_bl), m_bl, &
                (cfg%uniform_lev == 0), .false., u_comb, st, status)
            if (status == 0 .and. present(err_est_out) .and. want_embed) then
                call field_lincomb(4, [0.0_rk, 1.0_rk, 0.5_rk * dt, 0.5_rk * dt], &
                    [u_comb, terms(1), terms(2), f_right], 0.0_rk, cfg%min_lev, &
                    cfg%max_phys_boxes, .false., u_trap_raw, status, cfg%route == UNIT_PERIODIC)
                if (status == 0) then
                    trap_sl(1) = use_sl(1)
                    trap_sl(2) = use_sl(n_sl)
                    call bl_compute_alpha(2, trap_sl, tn + dt, cfg%d, dt, 1, lev_x_lo, alpha_lo, status=status)
                    if (status /= 0) go to 890
                    call checked_wall(u_trap_raw, lev_x_lo, alpha_lo, cfg, dt, 2, [dt, 0.0_rk], [0.5_rk * dt, &
                        0.5_rk * dt], 1, .false., .false., u_trap_corr, st, status)
                    if (status == 0) call max_diff_same_tree(u_comb, u_trap_corr, cfg%route == UNIT_PERIODIC, &
                        err_est_out, status)
                end if
            end if
890         call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            if (status /= 0) go to 900

            if (cfg%coarsen_step .and. cfg%tol_tree > 0.0_rk) then
                call field_coarsen(u_comb, cfg%tol_tree, cfg%min_lev, u_next, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
            else
                u_next = u_comb
            end if
        end if

        if (present(wall_hist) .and. cfg%wall_bl_corr) wall_hist = wall_trial
900     call system_clock(t_step1)
        st%step_total_ms = elapsed_ms(t_step0, t_step1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
        if (status /= 0) return
        st%nleaf_out = tree_nleaves(u_next%tr)
        st%max_lev_out = tree_max_level(u_next%tr)
    end subroutine step_single_quad

    ! Advance one Exponential Adams-Moulton step (order s = 2, 3, or 4) on arbitrary
    ! variable or fixed step size dt = t_{n+1} - t_n using real historical timestamps hist%t_old.
    ! When err_est_out (or keep_embed) is requested for order_s >= 3, propagates (u_n, f_n)
    ! together via apply_moi_fgt_pair (order_s - 1 FGT calls total, 0 extra FGT calls) and
    ! evaluates the embedded EAM(s)/EAM(s-1) error indicator with consistent near-wall BL correction.
    subroutine step_multistep_eam(u_n, hist, f_st, tn, dt, order_s, cfg, u_next, st, status, &
        wall_hist, keep_embed, err_est_out, f_np1_out, commit_hist, trial_wall_out)
        type(pfield), intent(in) :: u_n
        type(fgt_history), intent(inout) :: hist
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tn, dt
        integer, intent(in) :: order_s
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_next
        type(step_stats), intent(out) :: st
        integer, intent(out) :: status
        type(bl_hist), intent(inout), optional :: wall_hist
        logical, intent(in), optional :: keep_embed
        real(rk), intent(out), optional :: err_est_out
        type(pfield), intent(out), optional :: f_np1_out
        logical, intent(in), optional :: commit_hist

        integer(int64) :: t_step0, t_step1, t0, t1, t_bl0, t_bl1, hz
        real(rk) :: b_am(0:3), b_ab_dum(1:4), b_am_lo(0:3), w_terms(6), w_lo(6)
        real(rk) :: s_bl(4), w_bl(4), w_bl_lo(4), t_np1, s_lag
        type(pfield) :: u_comb, f_np1, terms(6), terms_lo(6), u_raw, u_lo_raw, u_lo_corr
        integer :: i, n_terms, n_lo, m_bl, m_bl_lo, lev_x, lev_x_lo, n_sl, lev_hint
        logical :: has_ab_dum, ok_w, ok_lo, want_embed, do_commit
        type(bl_hist), optional, intent(out) :: trial_wall_out
        type(bl_hist) :: wall_trial
        type(bl_slice) :: use_sl(BL_M_MAX + 1), lo_sl(BL_M_MAX + 1)
        real(rk), allocatable :: alpha_c(:,:,:,:), alpha_lo(:,:,:,:)

        st = step_stats()
        call system_clock(t_step0, hz)
        if (present(err_est_out)) err_est_out = 0.0_rk
        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) go to 900
        status = 1
        if (.not. all(ieee_is_finite([tn, dt]))) go to 900
        if (.not. step_matches(tn, dt, tn + dt)) go to 900
        status = input_status(u_n, cfg)
        if (status /= ADAPTIVE_OK) go to 900
        status = 1
        if (present(wall_hist) .and. cfg%wall_bl_corr) then
            if (.not. bl_hist_valid(wall_hist)) go to 900
            wall_trial = wall_hist
        else
            call bl_hist_reset(wall_trial)
        end if
        if (order_s < 2 .or. order_s > 4) go to 900
        if (hist%count < order_s - 1 .or. hist%count > size(hist%f_old)) go to 900
        if (present(err_est_out) .and. order_s < 3) go to 900
        do i = 1, hist%count
            status = input_status(hist%f_old(i), cfg)
            if (status /= ADAPTIVE_OK) go to 900
            status = 1
        end do

        t_np1 = tn + dt
        call adams_weights_var(order_s, t_np1, dt, hist%count, hist%t_old, &
            b_am, b_ab_dum, has_ab_dum, ok_w)
        if (.not. ok_w) go to 900

        want_embed = present(err_est_out)
        if (present(keep_embed)) want_embed = (want_embed .or. keep_embed)
        want_embed = (want_embed .and. order_s >= 3)
        if (want_embed) then
            call adams_weights_var(order_s - 1, t_np1, dt, hist%count, hist%t_old, &
                b_am_lo, b_ab_dum, has_ab_dum, ok_lo)
            if (.not. ok_lo) go to 900
        end if

        do_commit = .true.
        if (present(commit_hist)) do_commit = commit_hist

        call ops_init()

        n_terms = 0
        if (want_embed) then
            n_terms = 2
            w_terms(1) = 1.0_rk
            w_terms(2) = dt * b_am(1)
            call apply_moi_fgt_pair(u_n, hist%f_old(1), dt, cfg, terms(1), terms(2), st, status)
            if (status /= 0) go to 900
        else if (cfg%merge_un) then
            call system_clock(t0)
            call field_lincomb(2, [1.0_rk, dt * b_am(1)], [u_n, hist%f_old(1)], 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status, cfg%route == UNIT_PERIODIC)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) go to 900

            n_terms = n_terms + 1
            w_terms(n_terms) = 1.0_rk
            call apply_moi_fgt(u_comb, dt, cfg, terms(n_terms), st, status)
            if (status /= 0) go to 900
        else
            n_terms = n_terms + 1
            w_terms(n_terms) = 1.0_rk
            call apply_moi_fgt(u_n, dt, cfg, terms(n_terms), st, status)
            if (status /= 0) go to 900

            n_terms = n_terms + 1
            w_terms(n_terms) = dt * b_am(1)
            call apply_moi_fgt(hist%f_old(1), dt, cfg, terms(n_terms), st, status)
            if (status /= 0) go to 900
        end if

        do i = 2, order_s - 1
            s_lag = t_np1 - hist%t_old(i)
            n_terms = n_terms + 1
            w_terms(n_terms) = dt * b_am(i)
            call apply_moi_fgt(hist%f_old(i), s_lag, cfg, terms(n_terms), st, status)
            if (status /= 0) go to 900
        end do

        call build_source_field(f_st, t_np1, cfg, f_np1, st%tree_ops_ms, status, st%source_underresolved)
        if (status /= 0) go to 900
        if (present(f_np1_out)) f_np1_out = f_np1
        n_terms = n_terms + 1
        w_terms(n_terms) = dt * b_am(0)
        terms(n_terms) = f_np1

        if (.not. cfg%wall_bl_corr) then
            call system_clock(t0)
            if (present(err_est_out) .and. want_embed) then
                call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
                n_lo = order_s + 1
                terms_lo(1) = u_comb
                w_lo(1) = 0.0_rk
                terms_lo(2) = terms(1)
                w_lo(2) = 1.0_rk
                do i = 1, order_s - 2
                    terms_lo(2 + i) = terms(1 + i)
                    w_lo(2 + i) = dt * b_am_lo(i)
                end do
                terms_lo(n_lo) = f_np1
                w_lo(n_lo) = dt * b_am_lo(0)
                call field_lincomb(n_lo, w_lo(1:n_lo), terms_lo(1:n_lo), 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., u_lo_corr, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
                call max_diff_same_tree(u_comb, u_lo_corr, cfg%route == UNIT_PERIODIC, &
                    err_est_out, status)
                if (status /= 0) go to 900
                if (cfg%coarsen_step .and. cfg%tol_tree > 0.0_rk) then
                    call field_coarsen(u_comb, cfg%tol_tree, cfg%min_lev, u_next, status, cfg%route == UNIT_PERIODIC)
                else
                    u_next = u_comb
                end if
            else
                call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), cfg%tol_tree, &
                    cfg%min_lev, cfg%max_phys_boxes, cfg%coarsen_step, u_next, status, cfg%route == UNIT_PERIODIC)
            end if
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) go to 900
        else
            call system_clock(t0)
            call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., u_raw, status, cfg%route == UNIT_PERIODIC)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) go to 900

            call system_clock(t_bl0)
            call bl_init()
            m_bl = order_s - 1
            s_bl(1) = 0.0_rk
            w_bl(1) = dt * b_am(0)
            do i = 1, order_s - 1
                s_bl(i + 1) = t_np1 - hist%t_old(i)
                w_bl(i + 1) = dt * b_am(i)
            end do

            lev_hint = bl_near_wall_max_lev(u_raw%tr, cfg%d, dt, cfg%min_lev)
            if (.not. legacy_timeslice) then
                n_sl = m_bl + 1
                call build_lobatto_step_slices(f_st, tn, dt, cfg, m_bl, lev_hint, &
                    use_sl(1:n_sl), wall_hist=wall_trial, status=status)
                if (status /= 0) go to 890
            else
                n_sl = order_s
                do i = order_s - 1, 1, -1
                    call source_slice(f_st, hist%t_old(i), dt, cfg, m_bl, lev_hint, use_sl(i+1), status, wall_trial)
                    if (status /= 0) go to 890
                end do
                call source_slice(f_st, t_np1, dt, cfg, m_bl, lev_hint, use_sl(1), status, wall_trial)
                if (status /= 0) go to 890
            end if

            call bl_compute_alpha(n_sl, use_sl(1:n_sl), t_np1, cfg%d, dt, m_bl, &
                lev_x, alpha_c, status=status)
            if (status /= 0) go to 890
            call checked_wall(u_raw, lev_x, alpha_c, cfg, dt, order_s, s_bl(1:order_s), w_bl(1:order_s), m_bl, &
                (cfg%uniform_lev == 0), .false., u_comb, st, status)

            if (status == 0 .and. present(err_est_out) .and. want_embed) then
                n_lo = order_s + 1
                terms_lo(1) = u_comb
                w_lo(1) = 0.0_rk
                terms_lo(2) = terms(1)
                w_lo(2) = 1.0_rk
                do i = 1, order_s - 2
                    terms_lo(2 + i) = terms(1 + i)
                    w_lo(2 + i) = dt * b_am_lo(i)
                end do
                terms_lo(n_lo) = f_np1
                w_lo(n_lo) = dt * b_am_lo(0)
                call field_lincomb(n_lo, w_lo(1:n_lo), terms_lo(1:n_lo), 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., u_lo_raw, status, cfg%route == UNIT_PERIODIC)
                if (status == 0) then
                    m_bl_lo = order_s - 2
                    w_bl_lo(1) = dt * b_am_lo(0)
                    do i = 1, order_s - 2
                        w_bl_lo(i + 1) = dt * b_am_lo(i)
                    end do
                    if (.not. legacy_timeslice .and. n_sl >= order_s) then
                        do i = 1, order_s - 2
                            lo_sl(i) = use_sl(i)
                        end do
                        lo_sl(order_s - 1) = use_sl(n_sl)
                        call bl_compute_alpha(order_s - 1, lo_sl(1:order_s - 1), &
                            t_np1, cfg%d, dt, m_bl_lo, lev_x_lo, alpha_lo, status=status)
                        if (status /= 0) go to 890
                    else
                        call bl_compute_alpha(min(n_sl, order_s - 1), &
                            use_sl(1:min(n_sl, order_s - 1)), &
                            t_np1, cfg%d, dt, m_bl_lo, lev_x_lo, alpha_lo, status=status)
                        if (status /= 0) go to 890
                    end if
                    call checked_wall(u_lo_raw, lev_x_lo, alpha_lo, cfg, dt, order_s - 1, s_bl(1:order_s - 1), &
                        w_bl_lo(1:order_s - 1), m_bl_lo, .false., .false., u_lo_corr, st, status)
                    if (status == 0) call max_diff_same_tree(u_comb, u_lo_corr, cfg%route == UNIT_PERIODIC, &
                        err_est_out, status)
                end if
            end if
890         call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            if (status /= 0) go to 900

            if (cfg%coarsen_step .and. cfg%tol_tree > 0.0_rk) then
                call field_coarsen(u_comb, cfg%tol_tree, cfg%min_lev, u_next, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
            else
                u_next = u_comb
            end if
        end if

        if (present(trial_wall_out)) trial_wall_out = wall_trial
        if (do_commit) then
            if (present(wall_hist) .and. cfg%wall_bl_corr) wall_hist = wall_trial
            do i = min(4, hist%count + 1), 2, -1
                hist%f_old(i) = hist%f_old(i - 1)
                hist%t_old(i) = hist%t_old(i - 1)
            end do
            hist%f_old(1) = f_np1
            hist%t_old(1) = t_np1
            hist%count = min(4, hist%count + 1)
        end if

900     call system_clock(t_step1)
        st%step_total_ms = elapsed_ms(t_step0, t_step1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
        if (status /= 0) return
        st%nleaf_out = tree_nleaves(u_next%tr)
        st%max_lev_out = tree_max_level(u_next%tr)
    end subroutine step_multistep_eam

    ! Full march on [0, t_final] in n_steps for linear forced heat u_t = d*Laplace(u) + f.
    subroutine solve_forced_linear(u0_fun, f_fun, t_final, n_steps, method, cfg, &
        u_end, total_st, steady_step_st, status)
        procedure(space_time_fun) :: u0_fun, f_fun
        real(rk), intent(in) :: t_final
        integer, intent(in) :: n_steps, method
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_end
        type(step_stats), intent(out) :: total_st, steady_step_st
        integer, intent(out) :: status

        type(pfield) :: u_cur, u_nxt, f_cur, f_nxt
        type(fgt_history) :: hist
        type(bl_hist) :: whist
        type(step_stats) :: st_k
        real(rk) :: dt, tn, init_ms
        integer :: step, order_s, n_start, i
        logical :: has_cached_f

        total_st = step_stats()
        steady_step_st = step_stats()
        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) return
        status = 1
        if (.not. ieee_is_finite(t_final)) return
        if (n_steps < 1 .or. t_final <= 0.0_rk) return
        if (method < METH_TRAP .or. method > METH_EAM4) return
        dt = t_final / real(n_steps, rk)
        init_ms = 0.0_rk
        call build_source_field(u0_fun, 0.0_rk, cfg, u_cur, init_ms, status, total_st%source_underresolved)
        if (status /= 0) return

        call bl_hist_reset(whist)

        if (method == METH_EAM3 .or. method == METH_EAM4) then
            order_s = merge(3, 4, method == METH_EAM3)
            n_start = min(n_steps, order_s - 2)
            call build_source_field(f_fun, 0.0_rk, cfg, hist%f_old(1), total_st%tree_ops_ms, status, &
                total_st%source_underresolved)
            if (status /= 0) return
            hist%t_old(1) = 0.0_rk
            hist%count = 1

            do step = 1, n_start
                tn = real(step - 1, rk) * dt
                call step_single_quad(u_cur, f_fun, tn, dt, METH_GL3, cfg, u_nxt, &
                    st_k, status, f_tn1_out=f_nxt, wall_hist=whist)
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                if (status /= 0) return
                do i = min(4, hist%count + 1), 2, -1
                    hist%f_old(i) = hist%f_old(i - 1)
                    hist%t_old(i) = hist%t_old(i - 1)
                end do
                hist%f_old(1) = f_nxt
                hist%t_old(1) = tn + dt
                hist%count = min(4, hist%count + 1)
                u_cur = u_nxt
            end do

            do step = n_start + 1, n_steps
                tn = real(step - 1, rk) * dt
                call step_multistep_eam(u_cur, hist, f_fun, tn, dt, order_s, cfg, &
                    u_nxt, st_k, status, wall_hist=whist)
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                if (status /= 0) return
                u_cur = u_nxt
            end do
        else
            has_cached_f = (method == METH_TRAP .or. method == METH_SIMPSON)
            if (has_cached_f) then
                call build_source_field(f_fun, 0.0_rk, cfg, f_cur, total_st%tree_ops_ms, status, &
                    total_st%source_underresolved)
                if (status /= 0) return
            end if
            do step = 1, n_steps
                tn = real(step - 1, rk) * dt
                if (has_cached_f) then
                    call step_single_quad(u_cur, f_fun, tn, dt, method, cfg, u_nxt, &
                        st_k, status, f_tn_cached=f_cur, f_tn1_out=f_nxt, wall_hist=whist)
                else
                    call step_single_quad(u_cur, f_fun, tn, dt, method, cfg, u_nxt, &
                        st_k, status, wall_hist=whist)
                end if
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                if (status /= 0) return
                if (has_cached_f) f_cur = f_nxt
                u_cur = u_nxt
            end do
        end if
        u_end = u_cur
    end subroutine solve_forced_linear

    subroutine ensure_pfield_cap(fld, needed, io)
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: needed
        integer, intent(out) :: io
        real(rk), allocatable :: tmp(:,:)
        integer :: old_cap, new_cap

        io = 0
        old_cap = size(fld%val, 2)
        if (needed <= old_cap) return
        new_cap = min(fld%tr%hard_cap, max(fld%tr%cap, needed + 64, 2 * old_cap))
        allocate(tmp(np, new_cap), stat=io)
        if (io /= 0) return
        tmp = 0.0_rk
        tmp(:, 1:old_cap) = fld%val
        call move_alloc(tmp, fld%val)
    end subroutine ensure_pfield_cap

    subroutine split_pfield_prolong(fld, b)
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: b
        real(rk) :: vp(nq, nq), vc(nq, nq, 4)
        integer :: c, id

        vp = reshape(fld%val(:, b), [nq, nq])
        call prolong_to_children(vp, vc)
        call tree_split(fld%tr, b)
        do c = 1, 4
            id = fld%tr%child(c, b)
            fld%val(:, id) = reshape(vc(:, :, c), [np])
        end do
    end subroutine split_pfield_prolong

    subroutine eval_reaction_field(u_fld, g_fld, gamma_nl, f_out, status)
        type(pfield), intent(in) :: u_fld, g_fld
        real(rk), intent(in) :: gamma_nl
        type(pfield), intent(out) :: f_out
        integer, intent(out) :: status
        integer :: b, io
        f_out%tr = u_fld%tr
        status = ADAPTIVE_CAPACITY
        allocate(f_out%val(np, f_out%tr%nbox), stat=io)
        if (io /= 0) return
        status = ADAPTIVE_OK
        f_out%val = 0.0_rk
        do b = 1, f_out%tr%nbox
            if (f_out%tr%child(1, b) /= 0) cycle
            f_out%val(:, b) = gamma_nl * u_fld%val(:, b) * (1.0_rk - u_fld%val(:, b)) &
                + g_fld%val(:, b)
        end do
    end subroutine eval_reaction_field

    ! Safeguarded physical-branch scalar solver for u - alpha*(gamma*u*(1 - u) + g) = r.
    ! Except at the exact zero equilibrium, select the branch with Jacobian Phi'(u) = (1 - A) + 2*A*u >= 0
    ! via cancellation-free Citardauq initialization + damped Newton polishing.
    pure subroutine solve_reaction_scalar(r, g, alpha, gamma_nl, u, ok)
        real(rk), intent(in) :: r, g, alpha, gamma_nl
        real(rk), intent(out) :: u
        logical, intent(out) :: ok

        integer, parameter :: max_it = 12
        real(rk) :: a_coef, c_rhs, om_a, disc, s_disc, denom_pos
        real(rk) :: res, jac, step_u, lam, u_try, res_try
        integer :: it, ls

        ok = .false.
        u = 0.0_rk
        if (.not. all(ieee_is_finite([r, g, alpha, gamma_nl]))) return

        ! Preserve the exact zero equilibrium also when A >= 1.
        if (max(abs(r), abs(g)) <= 0.0_rk) then
            ok = .true.
            return
        end if
        c_rhs = r + alpha * g
        a_coef = alpha * gamma_nl
        if (.not. all(ieee_is_finite([c_rhs, a_coef]))) return
        ! Test the dimensionless correction and residual at the linear root.
        ! A tiny A alone says nothing about the size of A*c_rhs**2.
        if (abs(a_coef) <= epsilon(c_rhs) / max(1.0_rk, abs(c_rhs))) then
            res = (a_coef * c_rhs) * (1.0_rk - c_rhs)
            if (abs(res) <= 2.0_rk * epsilon(c_rhs) * abs(c_rhs)) then
                u = c_rhs
                ok = .true.
                return
            end if
        end if

        om_a = 1.0_rk - a_coef
        disc = om_a * om_a + 4.0_rk * a_coef * c_rhs
        if (.not. ieee_is_finite(disc) .or. disc < 0.0_rk) return

        s_disc = sqrt(disc)
        if (s_disc <= 1.0e-13_rk * max(1.0_rk, abs(om_a))) return

        denom_pos = om_a + s_disc
        if (denom_pos > abs(om_a - s_disc) .and. denom_pos > 1.0e-15_rk) then
            u = c_rhs / (0.5_rk * denom_pos)
        else
            u = (-om_a + s_disc) / (2.0_rk * a_coef)
        end if
        if (.not. ieee_is_finite(u)) return

        do it = 1, max_it
            res = (u - c_rhs) - (a_coef * u) * (1.0_rk - u)
            if (.not. ieee_is_finite(res)) return
            if (abs(res) <= 1.0e-14_rk * max(1.0_rk, abs(r), abs(c_rhs), abs(u))) then
                ok = .true.
                return
            end if
            jac = om_a + 2.0_rk * a_coef * u
            if (.not. ieee_is_finite(jac) .or. jac <= 1.0e-14_rk) return
            step_u = res / jac
            lam = 1.0_rk
            do ls = 1, 6
                u_try = u - lam * step_u
                if (om_a + 2.0_rk * a_coef * u_try > 0.0_rk) then
                    res_try = (u_try - c_rhs) - (a_coef * u_try) * (1.0_rk - u_try)
                    if (ieee_is_finite(res_try) .and. abs(res_try) <= abs(res)) exit
                end if
                lam = 0.5_rk * lam
            end do
            u = u_try
        end do

        res = (u - c_rhs) - (a_coef * u) * (1.0_rk - u)
        ok = ieee_is_finite(u) .and. ieee_is_finite(res) &
            .and. (abs(res) <= 1.0e-13_rk * max(1.0_rk, abs(r), abs(c_rhs), abs(u)))
    end subroutine solve_reaction_scalar

    ! Both reaction paths compare every leaf with virtual children. A prescribed
    ! mesh and max-level leaves are checked but never split. Repeat after each
    ! refinement so that new leaves, including balance splits, are checked too.
    subroutine refine_reaction_pair(a, g, err, ref_l2, cfg, st, changed, status)
        type(pfield), intent(inout) :: a, g
        real(rk), intent(in) :: err(:), ref_l2
        type(solver_cfg), intent(in) :: cfg
        type(step_stats), intent(inout) :: st
        logical, intent(out) :: changed
        integer, intent(out) :: status
        integer :: b, io
        logical :: missed, ok_bal, periodic_z
        real(rk) :: check_tol

        status = 1
        changed = .false.
        if (.not. ieee_is_finite(ref_l2) .or. .not. all(ieee_is_finite(err))) return
        ! Zero tree tolerance is valid for fixed meshes without wall corrections.
        ! Keep coarsening disabled but still check the nonlinear product.
        check_tol = cfg%tol_tree
        if (check_tol <= 0.0_rk) check_tol = cfg%eps_fgt
        missed = .false.
        status = ADAPTIVE_CAPACITY
        do b = 1, size(err)
            if (err(b) <= check_tol * ref_l2) cycle
            if (cfg%uniform_lev > 0 .or. a%tr%level(b) >= cfg%max_lev) then
                missed = .true.
                cycle
            end if
            if (a%tr%nbox + 4 > cfg%max_phys_boxes) return
            ! Reserve both value arrays before committing either split.
            call ensure_pfield_cap(a, a%tr%nbox + 4, io)
            if (io /= 0) return
            call ensure_pfield_cap(g, g%tr%nbox + 4, io)
            if (io /= 0) return
            call split_pfield_prolong(a, b)
            call split_pfield_prolong(g, b)
            changed = .true.
        end do

        if (changed) then
            periodic_z = cfg%route == UNIT_PERIODIC
            call field_balance_prolong(a, cfg%max_phys_boxes, ok_bal, periodic_z)
            if (.not. ok_bal) return
            call field_balance_prolong(g, cfg%max_phys_boxes, ok_bal, periodic_z)
            if (.not. ok_bal) return
            status = 3
            if (.not. tree_valid(a%tr, periodic_z)) return
        else if (missed) then
            ! Count once per solve/evaluation on the final common scale.
            st%reaction_underresolved = st%reaction_underresolved + 1_int64
            if (.not. cfg%clamp_at_max_lev) return
        end if
        status = ADAPTIVE_OK
    end subroutine refine_reaction_pair

    ! Solve u - alpha * (gamma * u * (1 - u) + g_val) = r_val pointwise.
    subroutine solve_pointwise_reaction(r_fld, g_fld, alpha, gamma_nl, u_out, status, cfg, st, g_aligned_out)
        type(pfield), intent(in) :: r_fld, g_fld
        real(rk), intent(in) :: alpha, gamma_nl
        type(pfield), intent(out) :: u_out
        integer, intent(out) :: status
        type(solver_cfg), intent(in) :: cfg
        type(step_stats), intent(inout) :: st
        type(pfield), intent(out), optional :: g_aligned_out

        type(pfield) :: r_work, g_work
        real(rk), allocatable :: err(:)
        integer :: b, m, c, i, j, io
        real(rk) :: cx, cz, w_b, ref_l2, ref_linf
        real(rk) :: vc_u_prol(nq, nq, 4), vc_r(nq, nq, 4), vc_g(nq, nq, 4), vc_u_true(nq, nq, 4)
        logical :: ok_pt, changed

        status = 1
        if (.not. all(ieee_is_finite([alpha, gamma_nl]))) return
        if (r_fld%tr%nbox /= g_fld%tr%nbox) return
        do b = 1, r_fld%tr%nbox
            if (r_fld%tr%level(b) /= g_fld%tr%level(b) .or. &
                r_fld%tr%icol(b) /= g_fld%tr%icol(b) .or. &
                r_fld%tr%irow(b) /= g_fld%tr%irow(b) .or. &
                ((r_fld%tr%child(1, b) == 0) .neqv. (g_fld%tr%child(1, b) == 0))) return
        end do

        r_work = r_fld
        g_work = g_fld
        r_work%tr%hard_cap = max(cfg%max_phys_boxes, r_work%tr%nbox)
        g_work%tr%hard_cap = max(cfg%max_phys_boxes, g_work%tr%nbox)
        do
            status = 1
            u_out%tr = r_work%tr
            if (allocated(u_out%val)) deallocate(u_out%val)
            allocate(u_out%val(np, u_out%tr%nbox), source=0.0_rk, stat=io)
            if (io /= 0) then
                status = ADAPTIVE_CAPACITY
                return
            end if
            do b = 1, u_out%tr%nbox
                if (u_out%tr%child(1, b) /= 0) cycle
                do m = 1, np
                    call solve_reaction_scalar(r_work%val(m,b), g_work%val(m,b), alpha, &
                        gamma_nl, u_out%val(m,b), ok_pt)
                    if (.not. ok_pt) return
                end do
            end do
            if (abs(alpha * gamma_nl) <= 0.0_rk) exit

            call tree_norms(u_out%tr, u_out%val, ref_l2, ref_linf)
            ref_l2 = max(ref_l2, 1.0e-14_rk)
            allocate(err(u_out%tr%nbox), source=0.0_rk, stat=io)
            if (io /= 0) then
                status = ADAPTIVE_CAPACITY
                return
            end if
            do b = 1, u_out%tr%nbox
                if (u_out%tr%child(1, b) /= 0) cycle
                call box_geom(u_out%tr, b, cx, cz, w_b)
                call prolong_to_children(reshape(u_out%val(:,b), [nq,nq]), vc_u_prol)
                call prolong_to_children(reshape(r_work%val(:,b), [nq,nq]), vc_r)
                call prolong_to_children(reshape(g_work%val(:,b), [nq,nq]), vc_g)
                do c = 1, 4
                    do j = 1, nq
                        do i = 1, nq
                            call solve_reaction_scalar(vc_r(i,j,c), vc_g(i,j,c), alpha, gamma_nl, &
                                vc_u_true(i,j,c), ok_pt)
                            if (.not. ok_pt) return
                        end do
                    end do
                end do
                err(b) = max(box_l2_diff(vc_u_prol, vc_u_true, w_b), w_b * maxval(abs(vc_u_prol - vc_u_true)))
                if (.not. ieee_is_finite(err(b))) return
                err(b) = max(0.0_rk, err(b) - 64.0_rk * epsilon(w_b) * w_b * &
                    max(maxval(abs(vc_r)), abs(alpha) * maxval(abs(vc_g)), maxval(abs(vc_u_true))))
            end do
            call refine_reaction_pair(r_work, g_work, err, ref_l2, cfg, st, changed, status)
            deallocate(err)
            if (status /= ADAPTIVE_OK) return
            if (.not. changed) exit
        end do
        if (present(g_aligned_out)) g_aligned_out = g_work
        status = ADAPTIVE_OK
    end subroutine solve_pointwise_reaction

    ! Check the quadratic product on virtual children before storing its history.
    subroutine eval_aligned_reaction(u_fld, g_fld, gamma_nl, cfg, f_out, status, st)
        type(pfield), intent(in) :: u_fld, g_fld
        real(rk), intent(in) :: gamma_nl
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: f_out
        integer, intent(out) :: status
        type(step_stats), intent(inout) :: st

        type(pfield) :: u_work, g_work
        real(rk), allocatable :: err(:)
        real(rk) :: vc_u(nq,nq,4), vc_g(nq,nq,4), vc_f_prol(nq,nq,4), vc_f_true(nq,nq,4)
        real(rk) :: cx, cz, w_b, cw, ref_l2, ref_linf, child_l2_sq
        integer :: b, io
        logical :: changed

        call field_lincomb(2, [1.0_rk, 0.0_rk], [u_fld, g_fld], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., u_work, status, cfg%route == UNIT_PERIODIC)
        if (status /= 0) return
        call field_lincomb(2, [0.0_rk, 1.0_rk], [u_fld, g_fld], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., g_work, status, cfg%route == UNIT_PERIODIC)
        if (status /= 0) return

        do
            call eval_reaction_field(u_work, g_work, gamma_nl, f_out, status)
            if (status /= ADAPTIVE_OK) return
            if (abs(gamma_nl) <= 0.0_rk) exit
            status = 1
            if (.not. all(ieee_is_finite(f_out%val))) return
            call tree_norms(f_out%tr, f_out%val, ref_l2, ref_linf)
            allocate(err(u_work%tr%nbox), source=0.0_rk, stat=io)
            if (io /= 0) then
                status = ADAPTIVE_CAPACITY
                return
            end if
            child_l2_sq = 0.0_rk
            do b = 1, u_work%tr%nbox
                if (u_work%tr%child(1, b) /= 0) cycle
                call box_geom(u_work%tr, b, cx, cz, w_b)
                cw = 0.5_rk * w_b
                ! All components use the same constant-preserving prolongation.
                call prolong_to_children(reshape(u_work%val(:,b), [nq,nq]), vc_u)
                call prolong_to_children(reshape(g_work%val(:,b), [nq,nq]), vc_g)
                call prolong_to_children(reshape(f_out%val(:,b), [nq,nq]), vc_f_prol)
                vc_f_true = gamma_nl * vc_u * (1.0_rk - vc_u) + vc_g
                if (.not. all(ieee_is_finite(vc_f_true))) return
                child_l2_sq = child_l2_sq + sum(vc_f_true**2) * (cw * cw / real(np, rk))
                err(b) = max(box_l2_diff(vc_f_prol, vc_f_true, w_b), w_b * maxval(abs(vc_f_prol - vc_f_true)))
                ! When g cancels the reaction, roundoff scales with the inputs.
                if (.not. ieee_is_finite(err(b))) return
                err(b) = max(0.0_rk, err(b) - 64.0_rk * epsilon(w_b) * w_b * &
                    (maxval(abs(vc_g)) + maxval(abs(gamma_nl * vc_u) * (1.0_rk + abs(vc_u)))))
            end do
            ref_l2 = max(ref_l2, sqrt(child_l2_sq), 1.0e-14_rk)
            call refine_reaction_pair(u_work, g_work, err, ref_l2, cfg, st, changed, status)
            deallocate(err)
            if (status /= ADAPTIVE_OK) return
            if (.not. changed) exit
        end do
        status = ADAPTIVE_OK
    end subroutine eval_aligned_reaction

    ! Single-step 2nd-order trapezoidal (AM2) step on [tk, tk + h]
    ! using 1 FGT call and 0 FMM calls (O(h^3) local error; pointwise Newton or black-box Picard).
    subroutine step_semi_am2_one(u_k, f_k, g_fun, gamma_nl, tk, h, do_coarsen, cfg, &
        u_np1, f_np1, st, status, use_fp)
        type(pfield), intent(in) :: u_k, f_k
        procedure(space_time_fun) :: g_fun
        real(rk), intent(in) :: gamma_nl, tk, h
        logical, intent(in) :: do_coarsen
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_np1, f_np1
        type(step_stats), intent(out) :: st
        integer, intent(out) :: status
        logical, intent(in), optional :: use_fp

        integer(int64) :: t_s0, t_s1, t_bl0, t_bl1, hz
        type(pfield) :: u_comb, w1, g_np1, r_known, r_corr, r_aligned, g_aligned, g_ref
        type(pfield) :: u_raw, u_fp_raw, f_trial
        type(bl_slice) :: sl_k, sl_np1
        real(rk), allocatable :: alpha_c(:,:,:,:)
        integer :: it_bl, lev_x, m_bl
        logical :: fp_mode

        st = step_stats()
        fp_mode = .false.
        if (present(use_fp)) fp_mode = use_fp
        call system_clock(t_s0, hz)
        status = 1
        if (.not. step_matches(tk, h, tk + h)) go to 900
        call field_lincomb(2, [1.0_rk, 0.5_rk * h], [u_k, f_k], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status, cfg%route == UNIT_PERIODIC)
        if (status /= 0) go to 900

        call apply_moi_fgt(u_comb, h, cfg, w1, st, status)
        if (status /= 0) go to 900

        call build_source_field(g_fun, tk + h, cfg, g_np1, st%tree_ops_ms, status, st%source_underresolved)
        if (status /= 0) go to 900

        call field_lincomb(2, [1.0_rk, 0.0_rk], [w1, g_np1], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., r_known, status, cfg%route == UNIT_PERIODIC)
        if (status /= 0) go to 900

        if (.not. cfg%wall_bl_corr) then
            if (fp_mode) then
                f_trial = f_k
                do it_bl = 1, 3
                    call field_lincomb(2, [1.0_rk, 0.5_rk * h], [r_known, f_trial], &
                        merge(cfg%tol_tree, 0.0_rk, it_bl == 3), cfg%min_lev, &
                        cfg%max_phys_boxes, (it_bl == 3 .and. do_coarsen), u_raw, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    if (it_bl < 3) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status, st)
                        if (status /= 0) go to 900
                    end if
                end do
                u_np1 = u_raw
            else
                call field_lincomb(2, [0.0_rk, 1.0_rk], [r_known, g_np1], 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
                call solve_pointwise_reaction(r_known, g_aligned, 0.5_rk * h, gamma_nl, &
                    u_raw, status, cfg=cfg, st=st)
                if (status /= 0) go to 900
                call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                    cfg%max_phys_boxes, do_coarsen, u_np1, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
            end if
        else
            m_bl = 2
            call system_clock(t_bl0)
            call bl_extract_slice_pfield(f_k, tk, cfg%d, h, cfg%uniform_lev, cfg%max_lev, &
                m_bl, sl_k, g_wall_fun=g_fun)
            if (.not. bl_slice_valid(sl_k)) then
                status = 1
                go to 900
            end if
            sl_np1 = sl_k
            sl_np1%tau = tk + h
            call bl_extract_slice_pfield(g_np1, tk + h, cfg%d, h, cfg%uniform_lev, &
                cfg%max_lev, 0, sl_np1, g_wall_fun=g_fun, force_lev_x=sl_k%lev_x)
            if (.not. bl_slice_valid(sl_np1)) then
                status = 1
                go to 900
            end if
            sl_np1%k_max = m_bl
            sl_np1%c(:, 1:m_bl, :) = sl_k%c(:, 1:m_bl, :)
            call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

            if (fp_mode) f_trial = f_k
            do it_bl = 1, 3
                if (fp_mode) then
                    call field_lincomb(2, [1.0_rk, 0.5_rk * h], [r_known, f_trial], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., u_fp_raw, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    call system_clock(t_bl0)
                    call bl_compute_alpha(2, [sl_np1, sl_k], tk + h, cfg%d, h, m_bl, &
                        lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call refresh_alpha_k0_from_gfun(g_fun, tk, h, cfg, m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call checked_wall(u_fp_raw, lev_x, alpha_c, cfg, h, 2, [h, 0.0_rk], [0.5_rk * h, 0.5_rk * h], &
                        m_bl, (cfg%uniform_lev == 0), .false., u_raw, st, status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) go to 900
                else
                    call system_clock(t_bl0)
                    call bl_compute_alpha(2, [sl_np1, sl_k], tk + h, cfg%d, h, m_bl, &
                        lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call refresh_alpha_k0_from_gfun(g_fun, tk, h, cfg, m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call checked_wall(r_known, lev_x, alpha_c, cfg, h, 2, [h, 0.0_rk], [0.5_rk * h, 0.5_rk * h], &
                        m_bl, (cfg%uniform_lev == 0), .false., r_corr, st, status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) go to 900

                    call field_lincomb(2, [1.0_rk, 0.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., r_aligned, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    call field_lincomb(2, [0.0_rk, 1.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    call solve_pointwise_reaction(r_aligned, g_aligned, 0.5_rk * h, gamma_nl, &
                        u_raw, status, cfg=cfg, g_aligned_out=g_ref, st=st)
                    if (status /= 0) go to 900
                end if

                if (it_bl < 3) then
                    if (fp_mode) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status, st)
                    else
                        call eval_aligned_reaction(u_raw, g_ref, gamma_nl, cfg, f_trial, status, st)
                    end if
                    if (status /= 0) go to 900
                    call system_clock(t_bl0)
                    call bl_extract_slice_pfield(f_trial, tk + h, cfg%d, h, &
                        cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                    if (.not. bl_slice_valid(sl_np1)) then
                        status = 1
                        go to 900
                    end if
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                end if
            end do

            call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                cfg%max_phys_boxes, do_coarsen, u_np1, status, cfg%route == UNIT_PERIODIC)
            if (status /= 0) go to 900
        end if

        call eval_aligned_reaction(u_np1, g_np1, gamma_nl, cfg, f_np1, status, st)
        if (status /= 0) go to 900

900     call system_clock(t_s1)
        st%step_total_ms = elapsed_ms(t_s0, t_s1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
        if (status /= 0) then
            st%nleaf_out = 0
            st%max_lev_out = 0
            return
        end if
        st%nleaf_out = tree_nleaves(u_np1%tr)
        st%max_lev_out = tree_max_level(u_np1%tr)
    end subroutine step_semi_am2_one

    ! Single-step 4th-order Richardson-midpoint Simpson self-starter on [tk, tk + dt]
    ! (5 FGT calls, 0 FMM calls, O(dt^5) local truncation error; Newton or black-box Picard).
    subroutine step_semi_rich_simpson(u_k, f_k, g_fun, gamma_nl, tk, dt, cfg, &
        u_np1, f_np1, st, status, use_fp)
        type(pfield), intent(in) :: u_k, f_k
        procedure(space_time_fun) :: g_fun
        real(rk), intent(in) :: gamma_nl, tk, dt
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_np1, f_np1
        type(step_stats), intent(out) :: st
        integer, intent(out) :: status
        logical, intent(in), optional :: use_fp

        integer(int64) :: t_s0, t_s1, t_bl0, t_bl1, hz
        type(pfield) :: u_h1, f_h1, u_q1, f_q1, u_q2, f_q2, u_mid_rich, g_mid, f_mid
        type(pfield) :: u_comb, w_left, w_mid, g_np1, r_known, r_corr, r_aligned, g_aligned, g_ref
        type(pfield) :: u_raw, u_fp_raw, f_trial
        type(step_stats) :: st_sub
        type(bl_slice) :: sl_0, sl_q1, sl_mid, sl_1, sl_g1
        real(rk), allocatable :: alpha_c(:,:,:,:)
        real(rk) :: h_half, h_quar
        integer :: it_bl, lev_x, m_bl
        logical :: fp_mode

        st = step_stats()
        fp_mode = .false.
        if (present(use_fp)) fp_mode = use_fp
        call system_clock(t_s0, hz)
        h_half = 0.5_rk * dt
        h_quar = 0.25_rk * dt
        status = 1
        if (.not. step_matches(tk, dt, tk + dt)) go to 900
        if (tk + h_quar <= tk .or. tk + h_half <= tk + h_quar .or. tk + dt <= tk + h_half) go to 900

        ! 1) Coarse AM2 step of dt/2 and two fine AM2 steps of dt/4 -> O(dt^4) midpoint u.
        call step_semi_am2_one(u_k, f_k, g_fun, gamma_nl, tk, h_half, .false., cfg, &
            u_h1, f_h1, st_sub, status, use_fp=fp_mode)
        call accum_stats(st, st_sub)
        if (status /= 0) go to 900

        call step_semi_am2_one(u_k, f_k, g_fun, gamma_nl, tk, h_quar, .false., cfg, &
            u_q1, f_q1, st_sub, status, use_fp=fp_mode)
        call accum_stats(st, st_sub)
        if (status /= 0) go to 900

        call step_semi_am2_one(u_q1, f_q1, g_fun, gamma_nl, tk + h_quar, h_quar, .false., &
            cfg, u_q2, f_q2, st_sub, status, use_fp=fp_mode)
        call accum_stats(st, st_sub)
        if (status /= 0) go to 900

        call field_lincomb(2, [4.0_rk / 3.0_rk, -1.0_rk / 3.0_rk], [u_q2, u_h1], &
            cfg%tol_tree, cfg%min_lev, cfg%max_phys_boxes, cfg%coarsen_step, &
            u_mid_rich, status, cfg%route == UNIT_PERIODIC)
        if (status /= 0) go to 900

        call build_source_field(g_fun, tk + h_half, cfg, g_mid, st%tree_ops_ms, status, st%source_underresolved)
        if (status /= 0) go to 900
        call eval_aligned_reaction(u_mid_rich, g_mid, gamma_nl, cfg, f_mid, status, st)
        if (status /= 0) go to 900

        ! 2) Simpson Duhamel rule on [tk, tk + dt] with implicit right endpoint.
        call field_lincomb(2, [1.0_rk, dt / 6.0_rk], [u_k, f_k], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status, cfg%route == UNIT_PERIODIC)
        if (status /= 0) go to 900
        call apply_moi_fgt(u_comb, dt, cfg, w_left, st, status)
        if (status /= 0) go to 900

        call apply_moi_fgt(f_mid, h_half, cfg, w_mid, st, status)
        if (status /= 0) go to 900

        call build_source_field(g_fun, tk + dt, cfg, g_np1, st%tree_ops_ms, status, st%source_underresolved)
        if (status /= 0) go to 900

        call field_lincomb(3, [1.0_rk, 2.0_rk * dt / 3.0_rk, 0.0_rk], &
            [w_left, w_mid, g_np1], 0.0_rk, cfg%min_lev, cfg%max_phys_boxes, &
            .false., r_known, status, cfg%route == UNIT_PERIODIC)
        if (status /= 0) go to 900

        if (fp_mode) then
            call field_lincomb(2, [2.0_rk, -1.0_rk], [f_mid, f_k], 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., f_trial, status, cfg%route == UNIT_PERIODIC)
            if (status /= 0) go to 900
        end if

        if (.not. cfg%wall_bl_corr) then
            if (fp_mode) then
                do it_bl = 1, 3
                    call field_lincomb(2, [1.0_rk, dt / 6.0_rk], [r_known, f_trial], &
                        merge(cfg%tol_tree, 0.0_rk, it_bl == 3), cfg%min_lev, &
                        cfg%max_phys_boxes, (it_bl == 3 .and. cfg%coarsen_step), u_raw, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    if (it_bl < 3) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status, st)
                        if (status /= 0) go to 900
                    end if
                end do
                u_np1 = u_raw
            else
                call field_lincomb(2, [0.0_rk, 1.0_rk], [r_known, g_np1], 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
                call solve_pointwise_reaction(r_known, g_aligned, dt / 6.0_rk, gamma_nl, &
                    u_raw, status, cfg=cfg, st=st)
                if (status /= 0) go to 900
                call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                    cfg%max_phys_boxes, cfg%coarsen_step, u_np1, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900
            end if
        else
            m_bl = 3
            call system_clock(t_bl0)
            call bl_extract_slice_pfield(f_k, tk, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, m_bl, sl_0, g_wall_fun=g_fun)
            if (.not. bl_slice_valid(sl_0)) then
                status = 1
                go to 900
            end if
            call bl_extract_slice_pfield(f_q1, tk + h_quar, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, m_bl, sl_q1, g_wall_fun=g_fun, force_lev_x=sl_0%lev_x)
            if (.not. bl_slice_valid(sl_q1)) then
                status = 1
                go to 900
            end if
            call bl_extract_slice_pfield(f_mid, tk + h_half, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, m_bl, sl_mid, g_wall_fun=g_fun, force_lev_x=sl_0%lev_x)
            if (.not. bl_slice_valid(sl_mid)) then
                status = 1
                go to 900
            end if
            call bl_extrapolate_slice(2, [sl_mid, sl_0], tk + dt, sl_1, status=status)
            if (status /= 0) go to 900
            call bl_extract_slice_pfield(g_np1, tk + dt, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, 0, sl_g1, g_wall_fun=g_fun, force_lev_x=sl_0%lev_x)
            if (.not. bl_slice_valid(sl_g1)) then
                status = 1
                go to 900
            end if
            sl_1%c(:, 0, :) = sl_g1%c(:, 0, :)
            call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

            do it_bl = 1, 3
                if (fp_mode) then
                    call field_lincomb(2, [1.0_rk, dt / 6.0_rk], [r_known, f_trial], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., u_fp_raw, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    call system_clock(t_bl0)
                    call bl_compute_alpha(4, [sl_1, sl_mid, sl_q1, sl_0], tk + dt, cfg%d, dt, &
                        m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call refresh_alpha_k0_from_gfun(g_fun, tk, dt, cfg, m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call checked_wall(u_fp_raw, lev_x, alpha_c, cfg, dt, 3, [dt, h_half, 0.0_rk], [dt / 6.0_rk, &
                        2.0_rk * dt / 3.0_rk, dt / 6.0_rk], m_bl, (cfg%uniform_lev == 0), .false., u_raw, st, &
                        status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) go to 900
                else
                    call system_clock(t_bl0)
                    call bl_compute_alpha(4, [sl_1, sl_mid, sl_q1, sl_0], tk + dt, cfg%d, dt, &
                        m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call refresh_alpha_k0_from_gfun(g_fun, tk, dt, cfg, m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call checked_wall(r_known, lev_x, alpha_c, cfg, dt, 3, [dt, h_half, 0.0_rk], [dt / 6.0_rk, &
                        2.0_rk * dt / 3.0_rk, dt / 6.0_rk], m_bl, (cfg%uniform_lev == 0), .false., r_corr, st, &
                        status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) go to 900

                    call field_lincomb(2, [1.0_rk, 0.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., r_aligned, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    call field_lincomb(2, [0.0_rk, 1.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status, cfg%route == UNIT_PERIODIC)
                    if (status /= 0) go to 900
                    call solve_pointwise_reaction(r_aligned, g_aligned, dt / 6.0_rk, gamma_nl, &
                        u_raw, status, cfg=cfg, g_aligned_out=g_ref, st=st)
                    if (status /= 0) go to 900
                end if

                if (it_bl < 3) then
                    if (fp_mode) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status, st)
                    else
                        call eval_aligned_reaction(u_raw, g_ref, gamma_nl, cfg, f_trial, status, st)
                    end if
                    if (status /= 0) go to 900
                    call system_clock(t_bl0)
                    call bl_extract_slice_pfield(f_trial, tk + dt, cfg%d, dt, &
                        cfg%uniform_lev, cfg%max_lev, m_bl, sl_1, g_wall_fun=g_fun)
                    if (.not. bl_slice_valid(sl_1)) then
                        status = 1
                        go to 900
                    end if
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                end if
            end do

            call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                cfg%max_phys_boxes, cfg%coarsen_step, u_np1, status, cfg%route == UNIT_PERIODIC)
            if (status /= 0) go to 900
        end if

        call eval_aligned_reaction(u_np1, g_np1, gamma_nl, cfg, f_np1, status, st)
        if (status /= 0) go to 900

900     call system_clock(t_s1)
        st%step_total_ms = elapsed_ms(t_s0, t_s1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
        if (status /= 0) then
            st%nleaf_out = 0
            st%max_lev_out = 0
            return
        end if
        st%nleaf_out = tree_nleaves(u_np1%tr)
        st%max_lev_out = tree_max_level(u_np1%tr)
    end subroutine step_semi_rich_simpson

    ! Semilinear reaction-diffusion solver:
    !   u_t = d * Laplace(u) + gamma_nl * u * (1 - u) + g_fun(x, z, t)
    ! Evaluates u0_fun ONLY at t = 0 and genuinely self-starts multistep history using
    ! AM2 (for order 2) or Richardson-extrapolated Simpson (for order 4).
    ! Supports SEMI_IMPLICIT_PT (pointwise Newton, s-1 FGT/step), SEMI_PC_AB_AM
    ! (AB-AM predictor and two corrections, s batched FGT calls/step), and SEMI_PC_EAM (right-endpoint
    ! Lagrange-extrapolated PECE black-box predictor-corrector, s-1 FGT/step).
    subroutine solve_forced_semilinear(u0_fun, g_fun, gamma_nl, t_final, n_steps, &
        order_s, semi_mode, cfg, u_end, total_st, steady_step_st, status)
        procedure(space_time_fun) :: u0_fun, g_fun
        real(rk), intent(in) :: gamma_nl, t_final
        integer, intent(in) :: n_steps, order_s, semi_mode
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_end
        type(step_stats), intent(out) :: total_st, steady_step_st
        integer, intent(out) :: status

        total_st = step_stats()
        steady_step_st = step_stats()
        status = 1
        if (.not. ieee_is_finite(t_final) .or. t_final <= 0.0_rk .or. n_steps < 1) return
        call semilinear_steps(u0_fun, g_fun, gamma_nl, n_steps, [t_final / real(n_steps, rk)], &
            order_s, semi_mode, cfg, u_end, total_st, steady_step_st, status)
    end subroutine solve_forced_semilinear

    ! Variable-step linear forced heat march across user-prescribed step sequence dt_seq(1:n_steps).
    subroutine solve_forced_linear_varstep(u0_fun, f_fun, n_steps, dt_seq, method, cfg, &
        u_end, total_st, steady_step_st, status)
        procedure(space_time_fun) :: u0_fun, f_fun
        integer, intent(in) :: n_steps, method
        real(rk), intent(in) :: dt_seq(:)
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_end
        type(step_stats), intent(out) :: total_st, steady_step_st
        integer, intent(out) :: status

        type(pfield) :: u_cur, u_nxt, f_cur, f_nxt
        type(fgt_history) :: hist
        type(bl_hist) :: whist
        type(step_stats) :: st_k
        real(rk) :: tn, dt, init_ms
        integer :: step, order_s, n_start, i
        logical :: has_cached_f

        total_st = step_stats()
        steady_step_st = step_stats()
        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) return
        status = 1
        if (n_steps < 1 .or. size(dt_seq) < n_steps) return
        if (.not. all(ieee_is_finite(dt_seq(:n_steps))) .or. any(dt_seq(:n_steps) <= 0.0_rk)) return
        if (method < METH_TRAP .or. method > METH_EAM4) return

        init_ms = 0.0_rk
        call build_source_field(u0_fun, 0.0_rk, cfg, u_cur, init_ms, status, total_st%source_underresolved)
        if (status /= 0) return

        call bl_hist_reset(whist)

        tn = 0.0_rk
        if (method == METH_EAM3 .or. method == METH_EAM4) then
            order_s = merge(3, 4, method == METH_EAM3)
            n_start = min(n_steps, order_s - 2)
            call build_source_field(f_fun, 0.0_rk, cfg, hist%f_old(1), total_st%tree_ops_ms, status, &
                total_st%source_underresolved)
            if (status /= 0) return
            hist%t_old(1) = 0.0_rk
            hist%count = 1

            do step = 1, n_start
                dt = dt_seq(step)
                call step_single_quad(u_cur, f_fun, tn, dt, METH_GL3, cfg, u_nxt, &
                    st_k, status, f_tn1_out=f_nxt, wall_hist=whist)
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                if (status /= 0) return
                do i = min(4, hist%count + 1), 2, -1
                    hist%f_old(i) = hist%f_old(i - 1)
                    hist%t_old(i) = hist%t_old(i - 1)
                end do
                hist%f_old(1) = f_nxt
                hist%t_old(1) = tn + dt
                hist%count = min(4, hist%count + 1)
                u_cur = u_nxt
                tn = tn + dt
            end do

            do step = n_start + 1, n_steps
                dt = dt_seq(step)
                call step_multistep_eam(u_cur, hist, f_fun, tn, dt, order_s, cfg, &
                    u_nxt, st_k, status, wall_hist=whist)
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                if (status /= 0) return
                u_cur = u_nxt
                tn = tn + dt
            end do
        else
            has_cached_f = (method == METH_TRAP .or. method == METH_SIMPSON)
            if (has_cached_f) then
                call build_source_field(f_fun, 0.0_rk, cfg, f_cur, total_st%tree_ops_ms, status, &
                    total_st%source_underresolved)
                if (status /= 0) return
            end if
            do step = 1, n_steps
                dt = dt_seq(step)
                if (has_cached_f) then
                    call step_single_quad(u_cur, f_fun, tn, dt, method, cfg, u_nxt, &
                        st_k, status, f_tn_cached=f_cur, f_tn1_out=f_nxt, wall_hist=whist)
                else
                    call step_single_quad(u_cur, f_fun, tn, dt, method, cfg, u_nxt, &
                        st_k, status, wall_hist=whist)
                end if
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                if (status /= 0) return
                if (has_cached_f) f_cur = f_nxt
                u_cur = u_nxt
                tn = tn + dt
            end do
        end if
        u_end = u_cur
    end subroutine solve_forced_linear_varstep

    ! Variable-step semilinear reaction-diffusion march across user-prescribed dt_seq(1:n_steps).
    subroutine solve_forced_semilinear_varstep(u0_fun, g_fun, gamma_nl, n_steps, dt_seq, &
        order_s, semi_mode, cfg, u_end, total_st, steady_step_st, status)
        procedure(space_time_fun) :: u0_fun, g_fun
        real(rk), intent(in) :: gamma_nl
        integer, intent(in) :: n_steps, order_s, semi_mode
        real(rk), intent(in) :: dt_seq(:)
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_end
        type(step_stats), intent(out) :: total_st, steady_step_st
        integer, intent(out) :: status

        status = 1
        total_st = step_stats()
        steady_step_st = step_stats()
        if (n_steps < 1 .or. size(dt_seq) < n_steps) return
        call semilinear_steps(u0_fun, g_fun, gamma_nl, n_steps, dt_seq(:n_steps), &
            order_s, semi_mode, cfg, u_end, total_st, steady_step_st, status)
    end subroutine solve_forced_semilinear_varstep

    ! Both public entry points use the same startup, propagation and corrections.
    ! A one-element dt_seq repeats the fixed step without an O(n_steps) temporary.
    subroutine semilinear_steps(u0_fun, g_fun, gamma_nl, n_steps, dt_seq, &
        order_s, semi_mode, cfg, u_end, total_st, steady_step_st, status)
        procedure(space_time_fun) :: u0_fun, g_fun
        real(rk), intent(in) :: gamma_nl
        integer, intent(in) :: n_steps, order_s, semi_mode
        real(rk), intent(in) :: dt_seq(:)
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: u_end
        type(step_stats), intent(out) :: total_st, steady_step_st
        integer, intent(out) :: status

        real(rk) :: b_am(0:3), b_ab(1:4), gam_ext(3), w_vec(6), dt, tn, t_np1, init_ms
        real(rk) :: s_am(4), w_am(4), s_ab(4), w_ab(4)
        type(pfield) :: u_cur, u_nxt, u_pred, u_pred_raw, u_corr_raw, g_k, f_k, f_trial
        type(pfield) :: u_comb, r_known, r_corr, r_aligned, g_aligned, g_ref
        type(pfield) :: w0, wi(4), terms(6)
        type(fgt_history) :: hist
        type(bl_slice) :: sl_np1, sl_g, am_sl(4), hist_sl(4)
        real(rk), allocatable :: alpha_c(:,:,:,:)
        type(step_stats) :: st_k
        integer(int64) :: t_step0, t_step1, t_bl0, t_bl1, hz
        integer :: n_need, n_start, step, i, m_ext, n_terms, m_bl, lev_x, it_bl
        logical :: use_fp_start, has_ab, ok_w, ok_ext

        total_st = step_stats()
        steady_step_st = step_stats()
        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) return
        status = 1
        if (n_steps < 1 .or. (size(dt_seq) /= 1 .and. size(dt_seq) /= n_steps)) return
        if (.not. all(ieee_is_finite([gamma_nl])) .or. .not. all(ieee_is_finite(dt_seq))) return
        if (any(dt_seq <= 0.0_rk) .or. (order_s /= 2 .and. order_s /= 4)) return
        if (semi_mode /= SEMI_IMPLICIT_PT .and. semi_mode /= SEMI_PC_AB_AM &
            .and. semi_mode /= SEMI_PC_EAM) return

        m_bl = order_s - 1
        n_need = merge(order_s, order_s - 1, semi_mode == SEMI_PC_AB_AM)
        n_start = min(n_steps, n_need - 1)
        use_fp_start = (semi_mode == SEMI_PC_EAM)

        init_ms = 0.0_rk
        call build_source_field(u0_fun, 0.0_rk, cfg, u_cur, init_ms, status, total_st%source_underresolved)
        if (status /= 0) return
        call build_source_field(g_fun, 0.0_rk, cfg, g_k, total_st%tree_ops_ms, status, &
            total_st%source_underresolved)
        if (status /= 0) return
        call eval_aligned_reaction(u_cur, g_k, gamma_nl, cfg, f_k, status, total_st)
        if (status /= 0) return

        hist%count = 1
        hist%f_old(1) = f_k
        hist%t_old(1) = 0.0_rk
        if (cfg%wall_bl_corr) then
            call system_clock(t_bl0, hz)
            call bl_extract_slice_pfield(f_k, 0.0_rk, cfg%d, dt_seq(1), &
                cfg%uniform_lev, cfg%max_lev, m_bl, hist_sl(1), g_wall_fun=g_fun)
            if (.not. bl_slice_valid(hist_sl(1))) then
                status = 1
                return
            end if
            call system_clock(t_bl1)
            total_st%wall_bl_ms = total_st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
        end if

        tn = 0.0_rk
        do step = 1, n_start
            dt = dt_seq(min(step, size(dt_seq)))
            if (order_s == 2) then
                call step_semi_am2_one(u_cur, hist%f_old(1), g_fun, gamma_nl, tn, dt, &
                    cfg%coarsen_step, cfg, u_nxt, f_k, st_k, status, use_fp=use_fp_start)
            else
                call step_semi_rich_simpson(u_cur, hist%f_old(1), g_fun, gamma_nl, tn, dt, &
                    cfg, u_nxt, f_k, st_k, status, use_fp=use_fp_start)
            end if
            if (status /= 0) go to 910
            do i = min(4, hist%count + 1), 2, -1
                hist%f_old(i) = hist%f_old(i - 1)
                hist%t_old(i) = hist%t_old(i - 1)
                hist_sl(i) = hist_sl(i - 1)
            end do
            hist%f_old(1) = f_k
            hist%t_old(1) = tn + dt
            hist%count = min(4, hist%count + 1)
            if (cfg%wall_bl_corr) then
                call system_clock(t_bl0, hz)
                call bl_extract_slice_pfield(f_k, tn + dt, cfg%d, dt, &
                    cfg%uniform_lev, cfg%max_lev, m_bl, hist_sl(1), g_wall_fun=g_fun)
                if (.not. bl_slice_valid(hist_sl(1))) then
                    status = 1
                    go to 910
                end if
                call system_clock(t_bl1)
                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            end if
            u_cur = u_nxt
            tn = tn + dt
            call accum_stats(total_st, st_k)
            steady_step_st = st_k
        end do

        do step = n_start + 1, n_steps
            dt = dt_seq(min(step, size(dt_seq)))
            t_np1 = tn + dt
            st_k = step_stats()
            call system_clock(t_step0, hz)

            call adams_weights_var(order_s, t_np1, dt, hist%count, hist%t_old, &
                b_am, b_ab, has_ab, ok_w)
            if (.not. ok_w) then
                status = 1
                go to 900
            end if
            if (semi_mode == SEMI_PC_AB_AM .and. (.not. has_ab)) then
                status = 1
                go to 900
            end if

            s_am(1) = 0.0_rk
            w_am(1) = dt * b_am(0)
            do i = 1, order_s - 1
                s_am(i + 1) = t_np1 - hist%t_old(i)
                w_am(i + 1) = dt * b_am(i)
            end do
            if (has_ab) then
                do i = 1, order_s
                    s_ab(i) = t_np1 - hist%t_old(i)
                    w_ab(i) = dt * b_ab(i)
                end do
            end if

            ! Ensure consistent spatial vertical window h_pf(dt) across every historical slice!
            if (cfg%wall_bl_corr) then
                call system_clock(t_bl0)
                do i = 1, min(hist%count, n_need)
                    if (abs(dt - hist_sl(i)%dt) > 0.0_rk) then
                        call bl_extract_slice_pfield(hist%f_old(i), hist%t_old(i), cfg%d, dt, &
                            cfg%uniform_lev, cfg%max_lev, m_bl, hist_sl(i), g_wall_fun=g_fun)
                        if (.not. bl_slice_valid(hist_sl(i))) then
                            status = 1
                            go to 900
                        end if
                    end if
                end do
                call system_clock(t_bl1)
                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            end if

            if (semi_mode == SEMI_IMPLICIT_PT .or. semi_mode == SEMI_PC_EAM) then
                call field_lincomb(2, [1.0_rk, dt * b_am(1)], [u_cur, hist%f_old(1)], &
                    0.0_rk, cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900

                n_terms = 1
                w_vec(1) = 1.0_rk
                call apply_moi_fgt(u_comb, dt, cfg, terms(1), st_k, status)
                if (status /= 0) go to 900

                do i = 2, order_s - 1
                    n_terms = n_terms + 1
                    w_vec(n_terms) = dt * b_am(i)
                    call apply_moi_fgt(hist%f_old(i), t_np1 - hist%t_old(i), cfg, &
                        terms(n_terms), st_k, status)
                    if (status /= 0) go to 900
                end do

                call build_source_field(g_fun, t_np1, cfg, g_k, st_k%tree_ops_ms, status, st_k%source_underresolved)
                if (status /= 0) go to 900

                n_terms = n_terms + 1
                w_vec(n_terms) = 0.0_rk
                terms(n_terms) = g_k
                call field_lincomb(n_terms, w_vec(1:n_terms), terms(1:n_terms), 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., r_known, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900

                if (semi_mode == SEMI_PC_EAM) then
                    m_ext = min(hist%count, merge(2, 3, order_s == 2))
                    if (m_ext >= 2) then
                        call lagrange_extrap_weights(m_ext, t_np1, hist%t_old(1:m_ext), &
                            gam_ext(1:m_ext), ok_ext)
                        if (.not. ok_ext) then
                            status = 1
                            go to 900
                        end if
                        call field_lincomb(m_ext, gam_ext(1:m_ext), hist%f_old(1:m_ext), &
                            0.0_rk, cfg%min_lev, cfg%max_phys_boxes, .false., f_trial, status, cfg%route == UNIT_PERIODIC)
                    else
                        f_trial = hist%f_old(1)
                        status = 0
                    end if
                    if (status /= 0) go to 900

                    if (.not. cfg%wall_bl_corr) then
                        do it_bl = 1, 2
                            call field_lincomb(2, [1.0_rk, dt * b_am(0)], [r_known, f_trial], &
                                merge(cfg%tol_tree, 0.0_rk, it_bl == 2), cfg%min_lev, &
                                cfg%max_phys_boxes, (it_bl == 2 .and. cfg%coarsen_step), &
                                u_nxt, status, cfg%route == UNIT_PERIODIC)
                            if (status /= 0) go to 900
                            call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_trial, status, st_k)
                            if (status /= 0) go to 900
                        end do
                        f_k = f_trial
                    else
                        call system_clock(t_bl0)
                        call bl_extrapolate_slice(order_s - 1, hist_sl(1:order_s - 1), &
                            t_np1, sl_np1, status=status)
                        if (status /= 0) go to 900
                        call bl_extract_slice_pfield(g_k, t_np1, cfg%d, dt, &
                            cfg%uniform_lev, cfg%max_lev, 0, sl_g, g_wall_fun=g_fun, &
                            force_lev_x=sl_np1%lev_x)
                        if (.not. bl_slice_valid(sl_g)) then
                            status = 1
                            go to 900
                        end if
                        sl_np1%c(:, 0, :) = sl_g%c(:, 0, :)
                        call system_clock(t_bl1)
                        st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

                        do it_bl = 1, 2
                            call field_lincomb(2, [1.0_rk, dt * b_am(0)], [r_known, f_trial], &
                                0.0_rk, cfg%min_lev, cfg%max_phys_boxes, .false., &
                                u_corr_raw, status, cfg%route == UNIT_PERIODIC)
                            if (status /= 0) go to 900

                            call system_clock(t_bl0)
                            am_sl(1) = sl_np1
                            do i = 1, order_s - 1
                                am_sl(i + 1) = hist_sl(i)
                            end do
                            call bl_compute_alpha(order_s, am_sl(1:order_s), t_np1, cfg%d, &
                                dt, m_bl, lev_x, alpha_c, status=status)
                            if (status /= 0) go to 900
                            call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, &
                                lev_x, alpha_c, status=status)
                            if (status /= 0) go to 900
                            call checked_wall(u_corr_raw, lev_x, alpha_c, cfg, dt, order_s, s_am(1:order_s), &
                                w_am(1:order_s), m_bl, (cfg%uniform_lev == 0), (it_bl == 2 .and. cfg%coarsen_step), &
                                u_nxt, st_k, status)
                            call system_clock(t_bl1)
                            st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            if (status /= 0) go to 900

                            call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_trial, status, st_k)
                            if (status /= 0) go to 900
                            if (it_bl == 1) then
                                call system_clock(t_bl0)
                                call bl_extract_slice_pfield(f_trial, t_np1, cfg%d, dt, &
                                    cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                                if (.not. bl_slice_valid(sl_np1)) then
                                    status = 1
                                    go to 900
                                end if
                                call system_clock(t_bl1)
                                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            end if
                        end do
                        f_k = f_trial
                    end if
                else
                    if (.not. cfg%wall_bl_corr) then
                        call field_lincomb(2, [0.0_rk, 1.0_rk], [r_known, g_k], 0.0_rk, &
                            cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status, cfg%route == UNIT_PERIODIC)
                        if (status /= 0) go to 900
                        call solve_pointwise_reaction(r_known, g_aligned, dt * b_am(0), &
                            gamma_nl, u_pred, status, cfg=cfg, st=st_k)
                        if (status /= 0) go to 900
                        call field_lincomb(1, [1.0_rk], [u_pred], cfg%tol_tree, cfg%min_lev, &
                            cfg%max_phys_boxes, cfg%coarsen_step, u_nxt, status, cfg%route == UNIT_PERIODIC)
                        if (status /= 0) go to 900
                    else
                        call system_clock(t_bl0)
                        call bl_extrapolate_slice(order_s - 1, hist_sl(1:order_s - 1), &
                            t_np1, sl_np1, status=status)
                        if (status /= 0) go to 900
                        call bl_extract_slice_pfield(g_k, t_np1, cfg%d, dt, &
                            cfg%uniform_lev, cfg%max_lev, 0, sl_g, g_wall_fun=g_fun, &
                            force_lev_x=sl_np1%lev_x)
                        if (.not. bl_slice_valid(sl_g)) then
                            status = 1
                            go to 900
                        end if
                        sl_np1%c(:, 0, :) = sl_g%c(:, 0, :)
                        call system_clock(t_bl1)
                        st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

                        do it_bl = 1, 2
                            call system_clock(t_bl0)
                            am_sl(1) = sl_np1
                            do i = 1, order_s - 1
                                am_sl(i + 1) = hist_sl(i)
                            end do
                            call bl_compute_alpha(order_s, am_sl(1:order_s), t_np1, cfg%d, &
                                dt, m_bl, lev_x, alpha_c, status=status)
                            if (status /= 0) go to 900
                            call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, &
                                lev_x, alpha_c, status=status)
                            if (status /= 0) go to 900
                            call checked_wall(r_known, lev_x, alpha_c, cfg, dt, order_s, s_am(1:order_s), &
                                w_am(1:order_s), m_bl, (cfg%uniform_lev == 0), .false., r_corr, st_k, status)
                            call system_clock(t_bl1)
                            st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            if (status /= 0) go to 900

                            call field_lincomb(2, [1.0_rk, 0.0_rk], [r_corr, g_k], 0.0_rk, &
                                cfg%min_lev, cfg%max_phys_boxes, .false., r_aligned, status, cfg%route == UNIT_PERIODIC)
                            if (status /= 0) go to 900
                            call field_lincomb(2, [0.0_rk, 1.0_rk], [r_corr, g_k], 0.0_rk, &
                                cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status, cfg%route == UNIT_PERIODIC)
                            if (status /= 0) go to 900
                            call solve_pointwise_reaction(r_aligned, g_aligned, dt * b_am(0), &
                                gamma_nl, u_pred, status, cfg=cfg, g_aligned_out=g_ref, st=st_k)
                            if (status /= 0) go to 900

                            if (it_bl == 1) then
                                call eval_aligned_reaction(u_pred, g_ref, gamma_nl, cfg, &
                                    f_trial, status, st_k)
                                if (status /= 0) go to 900
                                call system_clock(t_bl0)
                                call bl_extract_slice_pfield(f_trial, t_np1, cfg%d, dt, &
                                    cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                                if (.not. bl_slice_valid(sl_np1)) then
                                    status = 1
                                    go to 900
                                end if
                                call system_clock(t_bl1)
                                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            end if
                        end do

                        call field_lincomb(1, [1.0_rk], [u_pred], cfg%tol_tree, cfg%min_lev, &
                            cfg%max_phys_boxes, cfg%coarsen_step, u_nxt, status, cfg%route == UNIT_PERIODIC)
                        if (status /= 0) go to 900
                    end if

                    call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_k, status, st_k)
                    if (status /= 0) go to 900
                end if
            else
                ! Variable-step EAB-s predictor + EAM-s corrector with batched (u_n, f_n) propagation.
                call apply_moi_fgt_pair(u_cur, hist%f_old(1), dt, cfg, w0, wi(1), st_k, status)
                if (status /= 0) go to 900
                do i = 2, order_s
                    call apply_moi_fgt(hist%f_old(i), t_np1 - hist%t_old(i), cfg, wi(i), &
                        st_k, status)
                    if (status /= 0) go to 900
                end do

                call build_source_field(g_fun, t_np1, cfg, g_k, st_k%tree_ops_ms, status, st_k%source_underresolved)
                if (status /= 0) go to 900

                terms(1) = w0
                w_vec(1) = 1.0_rk
                do i = 1, order_s
                    terms(1 + i) = wi(i)
                    w_vec(1 + i) = dt * b_ab(i)
                end do
                terms(2 + order_s) = g_k
                w_vec(2 + order_s) = 0.0_rk
                call field_lincomb(2 + order_s, w_vec(1:2 + order_s), &
                    terms(1:2 + order_s), 0.0_rk, cfg%min_lev, cfg%max_phys_boxes, &
                    .false., u_pred_raw, status, cfg%route == UNIT_PERIODIC)
                if (status /= 0) go to 900

                if (.not. cfg%wall_bl_corr) then
                    u_pred = u_pred_raw
                else
                    call system_clock(t_bl0)
                    call bl_compute_alpha(order_s, hist_sl(1:order_s), t_np1, cfg%d, &
                        dt, m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, lev_x, alpha_c, status=status)
                    if (status /= 0) go to 900
                    call checked_wall(u_pred_raw, lev_x, alpha_c, cfg, dt, order_s, s_ab(1:order_s), &
                        w_ab(1:order_s), m_bl, (cfg%uniform_lev == 0), .false., u_pred, st_k, status)
                    call system_clock(t_bl1)
                    st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) go to 900
                end if

                call eval_aligned_reaction(u_pred, g_k, gamma_nl, cfg, f_k, status, st_k)
                if (status /= 0) go to 900

                do it_bl = 1, 2
                    terms(1) = w0
                    w_vec(1) = 1.0_rk
                    do i = 1, order_s - 1
                        terms(1 + i) = wi(i)
                        w_vec(1 + i) = dt * b_am(i)
                    end do
                    terms(1 + order_s) = f_k
                    w_vec(1 + order_s) = dt * b_am(0)

                    if (.not. cfg%wall_bl_corr) then
                        call field_lincomb(1 + order_s, w_vec(1:1 + order_s), &
                            terms(1:1 + order_s), merge(cfg%tol_tree, 0.0_rk, it_bl == 2), &
                            cfg%min_lev, cfg%max_phys_boxes, &
                            (it_bl == 2 .and. cfg%coarsen_step), u_nxt, status, cfg%route == UNIT_PERIODIC)
                        if (status /= 0) go to 900
                    else
                        call field_lincomb(1 + order_s, w_vec(1:1 + order_s), &
                            terms(1:1 + order_s), 0.0_rk, cfg%min_lev, &
                            cfg%max_phys_boxes, .false., u_corr_raw, status, cfg%route == UNIT_PERIODIC)
                        if (status /= 0) go to 900

                        call system_clock(t_bl0)
                        call bl_extract_slice_pfield(f_k, t_np1, cfg%d, dt, &
                            cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                        if (.not. bl_slice_valid(sl_np1)) then
                            status = 1
                            go to 900
                        end if
                        am_sl(1) = sl_np1
                        do i = 1, order_s - 1
                            am_sl(i + 1) = hist_sl(i)
                        end do
                        call bl_compute_alpha(order_s, am_sl(1:order_s), t_np1, cfg%d, dt, &
                            m_bl, lev_x, alpha_c, status=status)
                        if (status /= 0) go to 900
                        call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, lev_x, alpha_c, status=status)
                        if (status /= 0) go to 900
                        call checked_wall(u_corr_raw, lev_x, alpha_c, cfg, dt, order_s, s_am(1:order_s), &
                            w_am(1:order_s), m_bl, (cfg%uniform_lev == 0), (it_bl == 2 .and. cfg%coarsen_step), &
                            u_nxt, st_k, status)
                        call system_clock(t_bl1)
                        st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                        if (status /= 0) go to 900
                    end if

                    call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_k, status, st_k)
                    if (status /= 0) go to 900
                end do
            end if

            do i = min(4, hist%count + 1), 2, -1
                hist%f_old(i) = hist%f_old(i - 1)
                hist%t_old(i) = hist%t_old(i - 1)
                hist_sl(i) = hist_sl(i - 1)
            end do
            hist%f_old(1) = f_k
            hist%t_old(1) = t_np1
            hist%count = min(4, hist%count + 1)
            if (cfg%wall_bl_corr) then
                call system_clock(t_bl0)
                call bl_extract_slice_pfield(f_k, t_np1, cfg%d, dt, &
                    cfg%uniform_lev, cfg%max_lev, m_bl, hist_sl(1), g_wall_fun=g_fun)
                if (.not. bl_slice_valid(hist_sl(1))) then
                    status = 1
                    go to 900
                end if
                call system_clock(t_bl1)
                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            end if
            u_cur = u_nxt
            tn = t_np1

            call system_clock(t_step1)
            st_k%step_total_ms = elapsed_ms(t_step0, t_step1, hz)
            st_k%tree_ops_ms = max(0.0_rk, st_k%step_total_ms - st_k%fgt_total_ms - st_k%wall_bl_ms)
            st_k%nleaf_out = tree_nleaves(u_cur%tr)
            st_k%max_lev_out = tree_max_level(u_cur%tr)
            call accum_stats(total_st, st_k)
            steady_step_st = st_k
        end do
        u_end = u_cur

        return
        ! Include any diagnostics from the failed attempt.
900     call system_clock(t_step1)
        st_k%step_total_ms = elapsed_ms(t_step0, t_step1, hz)
        st_k%tree_ops_ms = max(0.0_rk, st_k%step_total_ms - st_k%fgt_total_ms - st_k%wall_bl_ms)
910     st_k%nleaf_out = 0
        st_k%max_lev_out = 0
        call accum_stats(total_st, st_k)
        steady_step_st = st_k
    end subroutine semilinear_steps

    ! Leave a remainder representable by k steps in [dt_min,dt_max].
    ! Prefer the proposed step, shortening it if a near-final step would
    ! leave less than dt_min. If necessary, lengthen it within dt_max.
    subroutine bounded_trial(dt_cfg, t_cur, t_final, n_accept, dt, hit_end, ok)
        type(adapt_dt_cfg), intent(in) :: dt_cfg
        real(rk), intent(in) :: t_cur, t_final
        integer, intent(in) :: n_accept
        real(rk), intent(inout) :: dt
        logical, intent(out) :: hit_end, ok
        real(rk) :: rem, lo, hi, fuzz, k

        ok = .false.
        rem = t_final - t_cur
        lo = dt_cfg%dt_min
        hi = dt_cfg%dt_max
        ! Account for rounding in the accepted time additions. In particular,
        ! dt_min == dt_max must work for long non-dyadic fixed-step sequences.
        fuzz = min(0.25_rk * lo, real(max(8, n_accept), rk) * spacing(t_final))
        dt = min(dt, rem)
        if (dt < rem .and. rem < 2*dt .and. rem >= 2*lo) dt = 0.5_rk * rem
        ! k is integer-valued, stored as a real to avoid integer overflow.
        k = aint((rem - dt) / hi)
        if (rem - dt > k * hi + fuzz) k = k + 1
        if ((k + 1) * lo > rem + fuzz) k = k - 1
        if (k < 0 .or. rem > (k + 1) * hi + fuzz) return
        dt = max(lo, min(hi, max(rem - k * hi, min(dt, rem - k * lo))))
        hit_end = k == 0
        ok = t_cur + dt > t_cur
    end subroutine bounded_trial

    ! Zero-extra-FGT embedded adaptive variable-dt solver for u_t = d * Laplace(u) + f(x,z,t).
    ! Supports single-step METH_SIMPSON (2 FGT/attempt, embedded SIMPSON(4)/TRAP(2)) and
    ! variable-step multistep METH_EAM3 (2 FGT/attempt, embedded EAM3/EAM2) and METH_EAM4
    ! (3 FGT/attempt, embedded EAM4/EAM3) with batched nd=2 (u_n, f_n) propagation.
    subroutine solve_forced_adaptive_dt(u0_fun, f_fun, t_final, method, cfg, dt_cfg, &
        u_end, total_st, n_accept, n_reject, trace, status)
        procedure(space_time_fun) :: u0_fun, f_fun
        real(rk), intent(in) :: t_final
        integer, intent(in) :: method
        type(solver_cfg), intent(in) :: cfg
        type(adapt_dt_cfg), intent(in) :: dt_cfg
        type(pfield), intent(out) :: u_end
        type(step_stats), intent(out) :: total_st
        integer, intent(out) :: n_accept, n_reject, status
        type(dt_trace_entry), allocatable, intent(out) :: trace(:)

        type(pfield) :: u_cur, f_cur, u_try, f_try
        type(fgt_history) :: hist
        type(bl_hist) :: whist, whist_try
        type(step_stats) :: st_try
        type(dt_trace_entry), allocatable :: buf(:), tmp_buf(:)
        real(rk) :: t_cur, dt_cur, err_est
        real(rk) :: u0_l2, u0_inf, u1_l2, u1_inf, denom, r_n, fac, fac_max, exp_inv, tol_fac
        integer :: n_att, cap_tr, order_s, n_start_need, i, io
        logical :: is_ms, use_ms_step, prev_rejected, hit_end, ok

        total_st = step_stats()
        n_accept = 0
        n_reject = 0
        allocate(trace(0))
        status = config_status(cfg)
        if (status /= ADAPTIVE_OK) return
        status = 1
        if (.not. ieee_is_finite(t_final) .or. t_final <= 0.0_rk) return
        if (method /= METH_SIMPSON .and. method /= METH_EAM3 .and. method /= METH_EAM4) return
        if (dt_cfg%dt_min <= 0.0_rk .or. dt_cfg%dt_max < dt_cfg%dt_min .or. dt_cfg%max_steps < 1) return
        if (.not. all(ieee_is_finite([dt_cfg%dt_init, dt_cfg%dt_min, dt_cfg%dt_max, dt_cfg%atol, dt_cfg%rtol]))) return
        if (dt_cfg%dt_init <= 0.0_rk .or. min(dt_cfg%atol, dt_cfg%rtol) < 0.0_rk) return
        if (max(dt_cfg%atol, dt_cfg%rtol) <= 0.0_rk) return

        is_ms = (method == METH_EAM3 .or. method == METH_EAM4)
        order_s = merge(3, 4, method == METH_EAM3)
        n_start_need = merge(order_s - 2, 0, is_ms)

        call build_source_field(u0_fun, 0.0_rk, cfg, u_cur, total_st%tree_ops_ms, status, total_st%source_underresolved)
        if (status /= 0) return
        total_st%nleaf_out = tree_nleaves(u_cur%tr)
        total_st%max_lev_out = tree_max_level(u_cur%tr)
        call build_source_field(f_fun, 0.0_rk, cfg, f_cur, total_st%tree_ops_ms, status, &
            total_st%source_underresolved)
        if (status /= 0) then
            u_end = u_cur
            return
        end if

        if (is_ms) then
            hist%f_old(1) = f_cur
            hist%t_old(1) = 0.0_rk
            hist%count = 1
        end if

        call bl_hist_reset(whist)
        dt_cur = min(dt_cfg%dt_max, max(dt_cfg%dt_min, dt_cfg%dt_init))

        cap_tr = min(256, dt_cfg%max_steps)
        allocate(buf(cap_tr), stat=io)
        if (io /= 0) then
            status = ADAPTIVE_CAPACITY
            u_end = u_cur
            return
        end if
        n_att = 0
        t_cur = 0.0_rk
        prev_rejected = .false.

        do while (t_cur < t_final)
            if (n_accept + n_reject >= dt_cfg%max_steps) then
                status = 5
                exit
            end if

            call bounded_trial(dt_cfg, t_cur, t_final, n_accept, dt_cur, hit_end, ok)
            if (prev_rejected) ok = ok .and. dt_cur < buf(n_att)%dt
            if (.not. ok) then
                status = DT_UNATTAINABLE
                if (prev_rejected) buf(n_att)%status = status
                exit
            end if

            ! Reserve the trace entry before starting the trial.
            if (n_att == size(buf)) then
                cap_tr = n_att + min(n_att, dt_cfg%max_steps - n_att)
                allocate(tmp_buf(cap_tr), stat=io)
                if (io /= 0) then
                    status = ADAPTIVE_CAPACITY
                    exit
                end if
                tmp_buf(1:n_att) = buf
                call move_alloc(tmp_buf, buf)
            end if
            use_ms_step = (is_ms .and. n_accept >= n_start_need)

            if (use_ms_step) then
                call step_multistep_eam(u_cur, hist, f_fun, t_cur, dt_cur, order_s, cfg, &
                    u_try, st_try, status, wall_hist=whist, keep_embed=.true., &
                    err_est_out=err_est, f_np1_out=f_try, commit_hist=.false., trial_wall_out=whist_try)
                exp_inv = -1.0_rk / real(order_s, rk)
                tol_fac = 1.0_rk
            else
                whist_try = whist
                call step_single_quad(u_cur, f_fun, t_cur, dt_cur, METH_SIMPSON, cfg, &
                    u_try, st_try, status, f_tn_cached=f_cur, f_tn1_out=f_try, &
                    wall_hist=whist_try, keep_embed=.true., err_est_out=err_est)
                exp_inv = -1.0_rk / 3.0_rk
                tol_fac = merge(0.5_rk, 1.0_rk, is_ms .and. order_s == 4)
            end if
            n_att = n_att + 1
            buf(n_att) = dt_trace_entry(attempt=n_att, step_id=n_accept + 1, t_n=t_cur, dt=dt_cur, &
                nleaf=st_try%nleaf_out, fgt_calls=st_try%fgt_calls, step_ms=st_try%step_total_ms, &
                fgt_attempts=st_try%fgt_attempts)

            if (status == ADAPTIVE_OK) then
                call tree_norms(u_cur%tr, u_cur%val, u0_l2, u0_inf)
                call tree_norms(u_try%tr, u_try%val, u1_l2, u1_inf)
                denom = tol_fac * (dt_cfg%atol + dt_cfg%rtol * max(1.0_rk, u0_inf, u1_inf))
                if (.not. all(ieee_is_finite([u0_inf, u1_inf, err_est, denom])) .or. &
                    err_est < 0.0_rk .or. denom <= 0.0_rk) then
                    status = DT_ESTIMATE_FAILED
                else
                    r_n = err_est / denom
                    if (.not. ieee_is_finite(r_n)) status = DT_ESTIMATE_FAILED
                end if
            end if
            ! Only a valid temporal error estimate can request a smaller step.
            if (status /= ADAPTIVE_OK) then
                n_reject = n_reject + 1
                buf(n_att)%status = status
                call accum_stats(total_st, st_try, commit_output=.false.)
                exit
            end if

            buf(n_att)%estimate_valid = .true.
            buf(n_att)%err_est = err_est
            buf(n_att)%r_n = r_n
            buf(n_att)%accepted = r_n <= 1.0_rk
            call accum_stats(total_st, st_try, commit_output=buf(n_att)%accepted)

            if (prev_rejected) then
                fac_max = 1.0_rk
            else if (is_ms) then
                fac_max = 1.6_rk
            else
                fac_max = 2.5_rk
            end if
            fac = min(fac_max, max(0.2_rk, 0.85_rk * (max(r_n, 1.0e-12_rk))**exp_inv))

            if (buf(n_att)%accepted) then
                n_accept = n_accept + 1
                u_cur = u_try
                f_cur = f_try
                t_cur = merge(t_final, t_cur + dt_cur, hit_end)
                whist = whist_try
                if (is_ms) then
                    do i = min(4, hist%count + 1), 2, -1
                        hist%f_old(i) = hist%f_old(i - 1)
                        hist%t_old(i) = hist%t_old(i - 1)
                    end do
                    hist%f_old(1) = f_try
                    hist%t_old(1) = t_cur
                    hist%count = min(4, hist%count + 1)
                end if
                dt_cur = min(dt_cfg%dt_max, max(dt_cfg%dt_min, dt_cur * fac))
                prev_rejected = .false.
            else
                n_reject = n_reject + 1
                buf(n_att)%status = DT_ERROR_REJECTED
                if (dt_cur <= dt_cfg%dt_min) then
                    status = DT_UNATTAINABLE
                    buf(n_att)%status = status
                    exit
                end if
                dt_cur = max(dt_cfg%dt_min, dt_cur * min(0.85_rk, fac))
                prev_rejected = .true.
            end if
        end do

        if (n_att == size(buf)) then
            call move_alloc(buf, trace)
        else if (n_att > 0) then
            trace = buf(1:n_att)
        end if
        ! Even on failure expose the last accepted state and every attempted step.
        u_end = u_cur
    end subroutine solve_forced_adaptive_dt

end module forced_heat_solver
