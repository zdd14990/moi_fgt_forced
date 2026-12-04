! Forced heat equation solver on D = [0,1)^2 (periodic in x, zero Dirichlet at z=0,1):
!   u_t = d * Laplace(u) + f
! Discretizes Duhamel's volume heat potential by direct time quadrature using
! target-clipped adaptive MOI-FGT (moi_adaptive:adaptive_heat, MOI_CLIP), with zero FMM calls
! and near-wall short-time asymptotic quadrature deficit correction (wall_bl_corr).
module forced_heat_solver
    use moi_cheb, only: rk, nq, np, pi
    use moi_tree, only: box_geom, tree_split, tree_norms, tree_valid, &
        tree_nleaves, tree_max_level
    use moi_adaptive, only: adaptive_heat, adaptive_stats, MOI_CLIP, ADAPTIVE_OK, ADAPTIVE_CAPACITY
    use forced_tree_ops, only: pfield, space_time_fun, ops_init, field_uniform, &
        field_build_adaptive, field_lincomb, field_coarsen, prolong_to_children, box_l2_diff
    use forced_wall_bl, only: BL_M_MAX, bl_slice, bl_hist, bl_init, bl_hist_reset, &
        bl_hist_insert, bl_hist_push_fun, bl_hist_push_pfield, bl_hist_find_slice, &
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
        logical :: clamp_at_max_lev = .true.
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
    end type step_stats

    type, public :: fgt_history
        type(pfield) :: f_old(4)   ! f_old(1) = f(t_n), f_old(2) = f(t_{n-1}), ...
        real(rk) :: t_old(4) = 0.0_rk
        integer :: count = 0
    end type fgt_history

    public :: build_source_field, apply_moi_fgt, step_single_quad, step_multistep_eam
    public :: solve_forced_linear, solve_forced_semilinear, accum_stats, set_legacy_timeslice

    logical, save :: legacy_timeslice = .false.

contains

    real(rk) function elapsed_ms(t0, t1, hz)
        integer(int64), intent(in) :: t0, t1, hz
        elapsed_ms = 1000.0_rk * real(t1 - t0, rk) / real(hz, rk)
    end function elapsed_ms

    subroutine accum_stats(total, part)
        type(step_stats), intent(inout) :: total
        type(step_stats), intent(in) :: part
        total%fgt_calls = total%fgt_calls + part%fgt_calls
        total%work_sum = total%work_sum + part%work_sum
        total%fgt_kernel_ms = total%fgt_kernel_ms + part%fgt_kernel_ms
        total%fgt_total_ms = total%fgt_total_ms + part%fgt_total_ms
        total%tree_ops_ms = total%tree_ops_ms + part%tree_ops_ms
        total%wall_bl_ms = total%wall_bl_ms + part%wall_bl_ms
        total%step_total_ms = total%step_total_ms + part%step_total_ms
        total%nleaf_out = part%nleaf_out
        total%max_lev_out = part%max_lev_out
    end subroutine accum_stats

    logical function valid_cfg(cfg) result(ok)
        type(solver_cfg), intent(in) :: cfg
        ok = .false.
        if (.not. all(ieee_is_finite([cfg%d, cfg%eps_fgt, cfg%tol_tree]))) return
        if (cfg%d <= 0.0_rk .or. cfg%eps_fgt < 1.0e-15_rk .or. cfg%eps_fgt >= 1.0_rk) return
        if (cfg%tol_tree < 0.0_rk) return
        if (cfg%min_lev < 0 .or. cfg%max_lev < cfg%min_lev .or. cfg%max_lev > 18) return
        if (cfg%extra_levels < 0 .or. cfg%max_phys_boxes < 5 .or. cfg%max_ext_boxes < 5) return
        ok = .true.
    end function valid_cfg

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

    subroutine collect_valid_slices(whist, t_np1, max_need, n_got, out_sl)
        type(bl_hist), intent(in) :: whist
        real(rk), intent(in) :: t_np1
        integer, intent(in) :: max_need
        integer, intent(out) :: n_got
        type(bl_slice), intent(out) :: out_sl(max_need)
        integer :: i
        real(rk) :: tol_t

        n_got = 0
        tol_t = 1.0e-12_rk * max(1.0_rk, abs(t_np1))
        do i = 1, whist%count
            if (whist%sl(i)%tau <= t_np1 + tol_t) then
                n_got = n_got + 1
                out_sl(n_got) = whist%sl(i)
                if (n_got >= max_need) exit
            end if
        end do
    end subroutine collect_valid_slices

    subroutine build_source_field(f_st, t, cfg, fld, tree_ms, status)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: t
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: fld
        real(rk), intent(inout) :: tree_ms
        integer, intent(out) :: status
        integer(int64) :: t0, t1, hz
        integer :: b

        status = 1
        if (.not. valid_cfg(cfg) .or. .not. ieee_is_finite(t)) return
        call system_clock(t0, hz)
        if (cfg%uniform_lev > 0) then
            if (cfg%uniform_lev > 18) return
            call field_uniform(f_st, t, cfg%uniform_lev, fld)
            status = 0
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
                cfg%max_phys_boxes, fld, status)
        end if
        call system_clock(t1)
        tree_ms = tree_ms + elapsed_ms(t0, t1, hz)
    end subroutine build_source_field

    subroutine set_legacy_timeslice(flag)
        logical, intent(in) :: flag
        legacy_timeslice = flag
    end subroutine set_legacy_timeslice

    subroutine build_legacy_quad_slices(f_st, tn, dt, cfg, m_bl, lev_hint, has_right, &
        n_int, c_int, n_sl, use_sl, wall_hist)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tn, dt, c_int(:)
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: m_bl, lev_hint, n_int
        logical, intent(in) :: has_right
        integer, intent(out) :: n_sl
        type(bl_slice), intent(out) :: use_sl(m_bl + 1)
        type(bl_hist), intent(inout), optional :: wall_hist

        type(bl_hist) :: h_loc
        type(bl_slice) :: sl_tmp
        real(rk) :: taus(6), tau_q
        integer :: nt, j
        logical :: found

        nt = 1
        taus(1) = tn
        do j = 1, n_int
            nt = nt + 1
            taus(nt) = tn + c_int(j) * dt
        end do
        if (has_right) then
            nt = nt + 1
            taus(nt) = tn + dt
        end if

        if (present(wall_hist)) then
            do j = 1, nt
                tau_q = taus(j)
                call bl_hist_find_slice(wall_hist, tau_q, m_bl, lev_hint, found, sl_tmp)
                if (.not. found) then
                    call bl_extract_slice_fun(f_st, tau_q, cfg%d, dt, cfg%uniform_lev, &
                        cfg%max_lev, m_bl, sl_tmp, min_lev_hint=lev_hint)
                    call bl_hist_insert(wall_hist, sl_tmp)
                end if
            end do
            call collect_valid_slices(wall_hist, tn + dt, m_bl + 1, n_sl, use_sl)
        else
            call bl_hist_reset(h_loc)
            do j = 1, nt
                tau_q = taus(j)
                call bl_extract_slice_fun(f_st, tau_q, cfg%d, dt, cfg%uniform_lev, &
                    cfg%max_lev, m_bl, sl_tmp, min_lev_hint=lev_hint)
                call bl_hist_insert(h_loc, sl_tmp)
            end do
            call collect_valid_slices(h_loc, tn + dt, m_bl + 1, n_sl, use_sl)
        end if
    end subroutine build_legacy_quad_slices

    subroutine build_lobatto_step_slices(f_st, tn, dt, cfg, m_bl, lev_hint, use_sl, wall_hist)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tn, dt
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: m_bl, lev_hint
        type(bl_slice), intent(out) :: use_sl(m_bl + 1)
        type(bl_hist), intent(inout), optional :: wall_hist

        integer :: r
        real(rk) :: theta_r, tau_r
        logical :: found

        do r = 0, m_bl
            if (r == 0) then
                tau_r = tn + dt
            else if (r == m_bl) then
                tau_r = tn
            else
                theta_r = 0.5_rk * (1.0_rk + cos(pi * real(r, rk) / real(m_bl, rk)))
                tau_r = tn + theta_r * dt
            end if

            found = .false.
            if (present(wall_hist) .and. (r == 0 .or. r == m_bl)) then
                call bl_hist_find_slice(wall_hist, tau_r, m_bl, lev_hint, found, use_sl(r + 1))
            end if
            if (.not. found) then
                call bl_extract_slice_fun(f_st, tau_r, cfg%d, dt, cfg%uniform_lev, &
                    cfg%max_lev, m_bl, use_sl(r + 1), min_lev_hint=lev_hint)
                if (present(wall_hist) .and. (r == 0 .or. r == m_bl)) then
                    call bl_hist_insert(wall_hist, use_sl(r + 1))
                end if
            end if
        end do
    end subroutine build_lobatto_step_slices

    ! Refresh alpha_{0,q}^{(w)}(x) (0 <= q <= m_bl) using exact wall trace c_0(x,tau) = g_fun(x,z_w,tau)
    ! sampled on m_bl + 1 Chebyshev-Lobatto time nodes in [tn, tn + dt] (0 FGT calls).
    subroutine refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, lev_x_target, alpha_c)
        procedure(space_time_fun) :: g_fun
        real(rk), intent(in) :: tn, dt
        type(solver_cfg), intent(in) :: cfg
        integer, intent(in) :: m_bl, lev_x_target
        real(rk), intent(inout) :: alpha_c(:, 0:, 0:, 0:)

        type(bl_slice) :: g_sl(BL_M_MAX + 1)
        real(rk), allocatable :: alpha_g(:,:,:,:)
        real(rk) :: theta_r, tau_r
        integer :: r, lx_g

        do r = 0, m_bl
            if (r == 0) then
                tau_r = tn + dt
            else if (r == m_bl) then
                tau_r = tn
            else
                theta_r = 0.5_rk * (1.0_rk + cos(pi * real(r, rk) / real(m_bl, rk)))
                tau_r = tn + theta_r * dt
            end if
            call bl_extract_slice_fun(g_fun, tau_r, cfg%d, dt, merge(lev_x_target, 0, .true.), &
                lev_x_target, 0, g_sl(r + 1), min_lev_hint=lev_x_target)
        end do
        call bl_compute_alpha(m_bl + 1, g_sl(1:m_bl + 1), tn + dt, cfg%d, dt, m_bl, lx_g, alpha_g)
        alpha_c(:, 0, 0:m_bl, :) = alpha_g(:, 0, 0:m_bl, :)
    end subroutine refresh_alpha_k0_from_gfun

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
        real(rk) :: dt_fail_ms

        status = 1
        if (.not. valid_cfg(cfg) .or. .not. ieee_is_finite(s_lag) .or. s_lag <= 0.0_rk) return
        nlp = tree_max_level(in_fld%tr)
        nadd = max(0, min(cfg%extra_levels, cfg%max_lev - nlp))
        do_clamp = (nlp + nadd >= cfg%max_lev)

        call system_clock(t0, hz)
        call adaptive_heat(in_fld%tr, in_fld%val, cfg%d, s_lag, cfg%eps_fgt, cfg%route, &
            out_fld%tr, out_fld%val, status, q=q, max_boxes=cfg%max_ext_boxes, &
            extra_levels=nadd, clamp_level=do_clamp)
        call system_clock(t1)

        if (status == ADAPTIVE_CAPACITY .and. .not. do_clamp .and. nlp < cfg%max_lev) then
            dt_fail_ms = elapsed_ms(t0, t1, hz)
            st%fgt_calls = st%fgt_calls + 1_int64
            st%fgt_kernel_ms = st%fgt_kernel_ms + dt_fail_ms
            st%fgt_total_ms = st%fgt_total_ms + dt_fail_ms
            nadd = cfg%max_lev - nlp
            call system_clock(t0, hz)
            call adaptive_heat(in_fld%tr, in_fld%val, cfg%d, s_lag, cfg%eps_fgt, cfg%route, &
                out_fld%tr, out_fld%val, status, q=q, max_boxes=cfg%max_ext_boxes, &
                extra_levels=nadd, clamp_level=cfg%clamp_at_max_lev)
            call system_clock(t1)
        end if

        if (status /= ADAPTIVE_OK) return
        st%fgt_calls = st%fgt_calls + q%calls
        st%work_sum = st%work_sum + q%work
        st%fgt_kernel_ms = st%fgt_kernel_ms + q%kernel_ms
        st%fgt_total_ms = st%fgt_total_ms + elapsed_ms(t0, t1, hz)
    end subroutine apply_moi_fgt

    ! Advance one single-step quadrature step on [tn, tn + dt]:
    ! Supports METH_TRAP, METH_GL1, METH_SIMPSON, METH_GL2, METH_GL3.
    subroutine step_single_quad(u_n, f_st, tn, dt, method, cfg, u_next, st, status, &
        f_tn_cached, f_tn1_out, wall_hist)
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

        integer(int64) :: t_step0, t_step1, t0, t1, t_bl0, t_bl1, hz
        type(pfield) :: f_left, f_right, u_comb, terms(6), f_mid, u_raw
        real(rk) :: w_terms(6), c_int(3), w_int(3), tau_j, s_lag, w_left, w_right
        real(rk) :: s_bl(4), w_bl(4)
        real(rk), parameter :: s3 = 1.0_rk / sqrt(3.0_rk)
        real(rk), parameter :: s35 = sqrt(0.6_rk)
        integer :: n_int, n_terms, j, n_q_bl, m_bl, lev_x, n_sl, lev_hint
        logical :: has_left, has_right
        type(bl_slice) :: use_sl(BL_M_MAX + 1)
        real(rk), allocatable :: alpha_c(:,:,:,:)

        st = step_stats()
        status = 1
        if (.not. valid_cfg(cfg) .or. .not. all(ieee_is_finite([tn, dt])) .or. dt <= 0.0_rk) return
        call ops_init()
        call system_clock(t_step0, hz)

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
            return
        end select

        n_terms = 0
        if (has_left) then
            if (present(f_tn_cached)) then
                f_left = f_tn_cached
            else
                call build_source_field(f_st, tn, cfg, f_left, st%tree_ops_ms, status)
                if (status /= 0) return
            end if
            if (cfg%merge_un) then
                call system_clock(t0)
                call field_lincomb(2, [1.0_rk, w_left], [u_n, f_left], 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status)
                call system_clock(t1)
                st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
                if (status /= 0) return

                n_terms = n_terms + 1
                w_terms(n_terms) = 1.0_rk
                call apply_moi_fgt(u_comb, dt, cfg, terms(n_terms), st, status)
                if (status /= 0) return
            else
                n_terms = n_terms + 1
                w_terms(n_terms) = 1.0_rk
                call apply_moi_fgt(u_n, dt, cfg, terms(n_terms), st, status)
                if (status /= 0) return

                n_terms = n_terms + 1
                w_terms(n_terms) = w_left
                call apply_moi_fgt(f_left, dt, cfg, terms(n_terms), st, status)
                if (status /= 0) return
            end if
        else
            n_terms = n_terms + 1
            w_terms(n_terms) = 1.0_rk
            call apply_moi_fgt(u_n, dt, cfg, terms(n_terms), st, status)
            if (status /= 0) return
        end if

        do j = 1, n_int
            tau_j = tn + c_int(j) * dt
            s_lag = (1.0_rk - c_int(j)) * dt
            call build_source_field(f_st, tau_j, cfg, f_mid, st%tree_ops_ms, status)
            if (status /= 0) return
            n_terms = n_terms + 1
            w_terms(n_terms) = w_int(j)
            call apply_moi_fgt(f_mid, s_lag, cfg, terms(n_terms), st, status)
            if (status /= 0) return
        end do

        if (has_right) then
            call build_source_field(f_st, tn + dt, cfg, f_right, st%tree_ops_ms, status)
            if (status /= 0) return
            n_terms = n_terms + 1
            w_terms(n_terms) = w_right
            terms(n_terms) = f_right
            if (present(f_tn1_out)) f_tn1_out = f_right
        else if (present(f_tn1_out)) then
            call build_source_field(f_st, tn + dt, cfg, f_tn1_out, st%tree_ops_ms, status)
            if (status /= 0) return
        end if

        if (.not. cfg%wall_bl_corr) then
            call system_clock(t0)
            call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), cfg%tol_tree, &
                cfg%min_lev, cfg%max_phys_boxes, cfg%coarsen_step, u_next, status)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) return
        else
            call system_clock(t0)
            call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., u_raw, status)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) return

            call system_clock(t_bl0)
            call bl_init()
            m_bl = method_bl_mmax(method)
            lev_hint = bl_near_wall_max_lev(u_raw%tr, cfg%d, dt, cfg%min_lev)
            if (legacy_timeslice) then
                call build_legacy_quad_slices(f_st, tn, dt, cfg, m_bl, lev_hint, has_right, &
                    n_int, c_int(1:max(1, n_int)), n_sl, use_sl(1:m_bl + 1), wall_hist=wall_hist)
            else
                n_sl = m_bl + 1
                call build_lobatto_step_slices(f_st, tn, dt, cfg, m_bl, lev_hint, &
                    use_sl(1:n_sl), wall_hist=wall_hist)
            end if

            call bl_compute_alpha(n_sl, use_sl(1:n_sl), tn + dt, cfg%d, dt, m_bl, &
                lev_x, alpha_c)
            call bl_apply_to_field(u_raw, lev_x, alpha_c, cfg%d, dt, n_q_bl, &
                s_bl(1:n_q_bl), w_bl(1:n_q_bl), m_bl, cfg%tol_tree, cfg%min_lev, &
                cfg%max_lev, cfg%max_phys_boxes, (cfg%uniform_lev == 0), &
                .false., u_comb, status)
            call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            if (status /= 0) return

            if (cfg%coarsen_step .and. cfg%tol_tree > 0.0_rk) then
                call field_coarsen(u_comb, cfg%tol_tree, cfg%min_lev, u_next, status)
                if (status /= 0) return
            else
                u_next = u_comb
            end if
        end if

        call system_clock(t_step1)
        st%step_total_ms = elapsed_ms(t_step0, t_step1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
        st%nleaf_out = tree_nleaves(u_next%tr)
        st%max_lev_out = tree_max_level(u_next%tr)
    end subroutine step_single_quad

    ! Advance one Exponential Adams-Moulton step (order s = 2, 3, or 4) using history.
    subroutine step_multistep_eam(u_n, hist, f_st, tn, dt, order_s, cfg, u_next, st, status, &
        wall_hist)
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

        integer(int64) :: t_step0, t_step1, t0, t1, t_bl0, t_bl1, hz
        real(rk) :: b_am(0:3), w_terms(6), s_bl(4), w_bl(4)
        type(pfield) :: u_comb, f_np1, terms(6), u_raw
        integer :: i, n_terms, m_bl, lev_x, n_sl, lev_hint
        type(bl_hist) :: whist_loc
        type(bl_slice) :: use_sl(BL_M_MAX + 1)
        real(rk), allocatable :: alpha_c(:,:,:,:)

        st = step_stats()
        status = 1
        if (.not. valid_cfg(cfg) .or. .not. all(ieee_is_finite([tn, dt])) .or. dt <= 0.0_rk) return
        call ops_init()
        call system_clock(t_step0, hz)

        b_am = 0.0_rk
        select case (order_s)
        case (2)
            b_am(0:1) = [0.5_rk, 0.5_rk]
        case (3)
            b_am(0:2) = [5.0_rk / 12.0_rk, 8.0_rk / 12.0_rk, -1.0_rk / 12.0_rk]
        case (4)
            b_am(0:3) = [9.0_rk / 24.0_rk, 19.0_rk / 24.0_rk, &
                -5.0_rk / 24.0_rk, 1.0_rk / 24.0_rk]
        case default
            status = 1
            return
        end select

        if (hist%count < order_s - 1) then
            status = 1
            return
        end if

        n_terms = 0
        if (cfg%merge_un) then
            call system_clock(t0)
            call field_lincomb(2, [1.0_rk, dt * b_am(1)], [u_n, hist%f_old(1)], 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) return

            n_terms = n_terms + 1
            w_terms(n_terms) = 1.0_rk
            call apply_moi_fgt(u_comb, dt, cfg, terms(n_terms), st, status)
            if (status /= 0) return
        else
            n_terms = n_terms + 1
            w_terms(n_terms) = 1.0_rk
            call apply_moi_fgt(u_n, dt, cfg, terms(n_terms), st, status)
            if (status /= 0) return

            n_terms = n_terms + 1
            w_terms(n_terms) = dt * b_am(1)
            call apply_moi_fgt(hist%f_old(1), dt, cfg, terms(n_terms), st, status)
            if (status /= 0) return
        end if

        do i = 2, order_s - 1
            n_terms = n_terms + 1
            w_terms(n_terms) = dt * b_am(i)
            call apply_moi_fgt(hist%f_old(i), real(i, rk) * dt, cfg, terms(n_terms), &
                st, status)
            if (status /= 0) return
        end do

        call build_source_field(f_st, tn + dt, cfg, f_np1, st%tree_ops_ms, status)
        if (status /= 0) return
        n_terms = n_terms + 1
        w_terms(n_terms) = dt * b_am(0)
        terms(n_terms) = f_np1

        if (.not. cfg%wall_bl_corr) then
            call system_clock(t0)
            call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), cfg%tol_tree, &
                cfg%min_lev, cfg%max_phys_boxes, cfg%coarsen_step, u_next, status)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) return
        else
            call system_clock(t0)
            call field_lincomb(n_terms, w_terms(1:n_terms), terms(1:n_terms), 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., u_raw, status)
            call system_clock(t1)
            st%tree_ops_ms = st%tree_ops_ms + elapsed_ms(t0, t1, hz)
            if (status /= 0) return

            call system_clock(t_bl0)
            call bl_init()
            m_bl = order_s - 1
            do i = 0, order_s - 1
                s_bl(i + 1) = real(i, rk) * dt
                w_bl(i + 1) = dt * b_am(i)
            end do

            lev_hint = bl_near_wall_max_lev(u_raw%tr, cfg%d, dt, cfg%min_lev)
            if (present(wall_hist)) then
                do i = order_s - 1, 1, -1
                    call bl_hist_push_fun(wall_hist, f_st, hist%t_old(i), cfg%d, dt, &
                        cfg%uniform_lev, cfg%max_lev, m_bl, min_lev_hint=lev_hint)
                end do
                call bl_hist_push_fun(wall_hist, f_st, tn + dt, cfg%d, dt, &
                    cfg%uniform_lev, cfg%max_lev, m_bl, min_lev_hint=lev_hint)
                call collect_valid_slices(wall_hist, tn + dt, m_bl + 1, n_sl, use_sl)
            else
                call bl_hist_reset(whist_loc)
                do i = order_s - 1, 1, -1
                    call bl_hist_push_fun(whist_loc, f_st, hist%t_old(i), cfg%d, dt, &
                        cfg%uniform_lev, cfg%max_lev, m_bl, min_lev_hint=lev_hint)
                end do
                call bl_hist_push_fun(whist_loc, f_st, tn + dt, cfg%d, dt, &
                    cfg%uniform_lev, cfg%max_lev, m_bl, min_lev_hint=lev_hint)
                call collect_valid_slices(whist_loc, tn + dt, m_bl + 1, n_sl, use_sl)
            end if

            call bl_compute_alpha(n_sl, use_sl(1:n_sl), tn + dt, cfg%d, dt, m_bl, &
                lev_x, alpha_c)
            call bl_apply_to_field(u_raw, lev_x, alpha_c, cfg%d, dt, order_s, &
                s_bl(1:order_s), w_bl(1:order_s), m_bl, cfg%tol_tree, cfg%min_lev, &
                cfg%max_lev, cfg%max_phys_boxes, (cfg%uniform_lev == 0), &
                .false., u_comb, status)
            call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            if (status /= 0) return

            if (cfg%coarsen_step .and. cfg%tol_tree > 0.0_rk) then
                call field_coarsen(u_comb, cfg%tol_tree, cfg%min_lev, u_next, status)
                if (status /= 0) return
            else
                u_next = u_comb
            end if
        end if

        ! Shift forcing history ring: f_old(1) becomes f(t_{n+1}).
        do i = min(4, hist%count + 1), 2, -1
            hist%f_old(i) = hist%f_old(i - 1)
            hist%t_old(i) = hist%t_old(i - 1)
        end do
        hist%f_old(1) = f_np1
        hist%t_old(1) = tn + dt
        hist%count = min(4, hist%count + 1)

        call system_clock(t_step1)
        st%step_total_ms = elapsed_ms(t_step0, t_step1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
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
        integer(int64) :: t_bl0, t_bl1, hz
        real(rk) :: dt, tn, init_ms
        integer :: step, order_s, n_start, i, m_init
        logical :: has_cached_f

        total_st = step_stats()
        steady_step_st = step_stats()
        status = 1
        if (.not. valid_cfg(cfg) .or. .not. ieee_is_finite(t_final)) return
        if (n_steps < 1 .or. t_final <= 0.0_rk) return
        if (method < METH_TRAP .or. method > METH_EAM4) return
        dt = t_final / real(n_steps, rk)
        init_ms = 0.0_rk
        call build_source_field(u0_fun, 0.0_rk, cfg, u_cur, init_ms, status)
        if (status /= 0) return

        call bl_hist_reset(whist)
        if (cfg%wall_bl_corr .and. (.not. legacy_timeslice .or. &
            method == METH_EAM3 .or. method == METH_EAM4)) then
            call system_clock(t_bl0, hz)
            m_init = method_bl_mmax(method)
            if (method == METH_EAM3 .or. method == METH_EAM4) m_init = 5
            call bl_hist_push_fun(whist, f_fun, 0.0_rk, cfg%d, dt, &
                cfg%uniform_lev, cfg%max_lev, m_init)
            call system_clock(t_bl1)
            total_st%wall_bl_ms = total_st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
        end if

        if (method == METH_EAM3 .or. method == METH_EAM4) then
            order_s = merge(3, 4, method == METH_EAM3)
            n_start = min(n_steps, order_s - 2)
            call build_source_field(f_fun, 0.0_rk, cfg, hist%f_old(1), &
                total_st%tree_ops_ms, status)
            if (status /= 0) return
            hist%t_old(1) = 0.0_rk
            hist%count = 1

            do step = 1, n_start
                tn = real(step - 1, rk) * dt
                call step_single_quad(u_cur, f_fun, tn, dt, METH_GL3, cfg, u_nxt, &
                    st_k, status, f_tn1_out=f_nxt, wall_hist=whist)
                if (status /= 0) return
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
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
                if (status /= 0) return
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                u_cur = u_nxt
            end do
        else
            has_cached_f = (method == METH_TRAP .or. method == METH_SIMPSON)
            if (has_cached_f) then
                call build_source_field(f_fun, 0.0_rk, cfg, f_cur, &
                    total_st%tree_ops_ms, status)
                if (status /= 0) return
            end if
            do step = 1, n_steps
                tn = real(step - 1, rk) * dt
                if (has_cached_f) then
                    call step_single_quad(u_cur, f_fun, tn, dt, method, cfg, u_nxt, &
                        st_k, status, f_tn_cached=f_cur, f_tn1_out=f_nxt, wall_hist=whist)
                    if (status /= 0) return
                    f_cur = f_nxt
                else
                    call step_single_quad(u_cur, f_fun, tn, dt, method, cfg, u_nxt, &
                        st_k, status, wall_hist=whist)
                    if (status /= 0) return
                end if
                call accum_stats(total_st, st_k)
                steady_step_st = st_k
                u_cur = u_nxt
            end do
        end if
        u_end = u_cur
    end subroutine solve_forced_linear

    subroutine ensure_pfield_cap(fld, needed)
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: needed
        real(rk), allocatable :: tmp(:,:)
        integer :: old_cap, new_cap

        old_cap = size(fld%val, 2)
        if (needed <= old_cap) return
        new_cap = max(fld%tr%cap, needed + 64, 2 * old_cap)
        allocate(tmp(np, new_cap))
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
        call ensure_pfield_cap(fld, fld%tr%nbox)
        do c = 1, 4
            id = fld%tr%child(c, b)
            fld%val(:, id) = reshape(vc(:, :, c), [np])
        end do
    end subroutine split_pfield_prolong

    subroutine eval_reaction_field(u_fld, g_fld, gamma_nl, f_out)
        type(pfield), intent(in) :: u_fld, g_fld
        real(rk), intent(in) :: gamma_nl
        type(pfield), intent(out) :: f_out
        integer :: b
        f_out%tr = u_fld%tr
        allocate(f_out%val(np, f_out%tr%nbox))
        f_out%val = 0.0_rk
        do b = 1, f_out%tr%nbox
            if (f_out%tr%child(1, b) /= 0) cycle
            f_out%val(:, b) = gamma_nl * u_fld%val(:, b) * (1.0_rk - u_fld%val(:, b)) &
                + g_fld%val(:, b)
        end do
    end subroutine eval_reaction_field

    ! Safeguarded physical-branch scalar solver for u - alpha*(gamma*u*(1 - u) + g) = r.
    ! Selects the unique continuous branch with Jacobian Phi'(u) = (1 - A) + 2*A*u >= 0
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

        c_rhs = r + alpha * g
        a_coef = alpha * gamma_nl
        if (abs(a_coef) <= 1.0e-30_rk) then
            u = c_rhs
            ok = ieee_is_finite(u)
            return
        end if

        om_a = 1.0_rk - a_coef
        disc = om_a * om_a + 4.0_rk * a_coef * c_rhs
        if (.not. ieee_is_finite(disc) .or. disc < 0.0_rk) return

        s_disc = sqrt(disc)
        if (s_disc <= 1.0e-13_rk * max(1.0_rk, abs(om_a))) return

        denom_pos = om_a + s_disc
        if (denom_pos > abs(om_a - s_disc) .and. denom_pos > 1.0e-15_rk) then
            u = (2.0_rk * c_rhs) / denom_pos
        else
            u = (-om_a + s_disc) / (2.0_rk * a_coef)
        end if
        if (.not. ieee_is_finite(u)) return

        do it = 1, max_it
            res = u - alpha * (gamma_nl * u * (1.0_rk - u) + g) - r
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
                    res_try = u_try - alpha * (gamma_nl * u_try * (1.0_rk - u_try) + g) - r
                    if (ieee_is_finite(res_try) .and. abs(res_try) <= abs(res)) exit
                end if
                lam = 0.5_rk * lam
            end do
            u = u_try
        end do

        res = u - alpha * (gamma_nl * u * (1.0_rk - u) + g) - r
        ok = ieee_is_finite(u) .and. ieee_is_finite(res) &
            .and. (abs(res) <= 1.0e-13_rk * max(1.0_rk, abs(r), abs(c_rhs), abs(u)))
    end subroutine solve_reaction_scalar

    ! Solve u - alpha * (gamma * u * (1 - u) + g_val) = r_val pointwise (with optional
    ! 2x child-box oversampling refinement when steep reaction fronts form).
    subroutine solve_pointwise_reaction(r_fld, g_fld, alpha, gamma_nl, u_out, status, cfg, g_aligned_out)
        type(pfield), intent(in) :: r_fld, g_fld
        real(rk), intent(in) :: alpha, gamma_nl
        type(pfield), intent(out) :: u_out
        integer, intent(out) :: status
        type(solver_cfg), intent(in), optional :: cfg
        type(pfield), intent(out), optional :: g_aligned_out

        type(pfield) :: r_work, g_work
        integer, allocatable :: cand_b(:)
        integer :: b, m, pass, nb_snap, n_split, k, c, i, j
        real(rk) :: u_val, cx, cz, w_b, ref_l2, ref_linf, err_b, err_inf
        real(rk) :: vp_u(nq, nq), vp_r(nq, nq), vp_g(nq, nq)
        real(rk) :: vc_u_prol(nq, nq, 4), vc_r(nq, nq, 4), vc_g(nq, nq, 4), vc_u_true(nq, nq, 4)
        logical :: ok_pt, any_split, ok_bal

        status = 1
        if (.not. all(ieee_is_finite([alpha, gamma_nl]))) return
        if (r_fld%tr%nbox /= g_fld%tr%nbox) return
        do b = 1, r_fld%tr%nbox
            if (r_fld%tr%level(b) /= g_fld%tr%level(b) .or. &
                r_fld%tr%icol(b) /= g_fld%tr%icol(b) .or. &
                r_fld%tr%irow(b) /= g_fld%tr%irow(b) .or. &
                (r_fld%tr%child(1, b) == 0) .neqv. (g_fld%tr%child(1, b) == 0)) return
        end do

        r_work = r_fld
        g_work = g_fld
        if (present(cfg)) then
            r_work%tr%hard_cap = max(cfg%max_phys_boxes, r_work%tr%nbox)
            g_work%tr%hard_cap = max(cfg%max_phys_boxes, g_work%tr%nbox)
        end if

        u_out%tr = r_work%tr
        allocate(u_out%val(np, u_out%tr%nbox))
        u_out%val = 0.0_rk
        do b = 1, u_out%tr%nbox
            if (u_out%tr%child(1, b) /= 0) cycle
            do m = 1, np
                call solve_reaction_scalar(r_work%val(m, b), g_work%val(m, b), alpha, &
                    gamma_nl, u_val, ok_pt)
                if (.not. ok_pt) return
                u_out%val(m, b) = u_val
            end do
        end do

        if (present(cfg)) then
            if (cfg%uniform_lev == 0 .and. cfg%tol_tree > 0.0_rk .and. abs(alpha * gamma_nl) > 0.0_rk) then
                any_split = .false.
                do pass = 1, max(1, cfg%max_lev - cfg%min_lev + 1)
                    call tree_norms(u_out%tr, u_out%val(:, 1:u_out%tr%nbox), ref_l2, ref_linf)
                    ref_l2 = max(ref_l2, 1.0e-14_rk)
                    nb_snap = u_out%tr%nbox
                    allocate(cand_b(nb_snap))
                    n_split = 0
                    do b = 1, nb_snap
                        if (u_out%tr%child(1, b) /= 0) cycle
                        if (u_out%tr%level(b) >= cfg%max_lev) cycle
                        call box_geom(u_out%tr, b, cx, cz, w_b)
                        vp_u = reshape(u_out%val(:, b), [nq, nq])
                        vp_r = reshape(r_work%val(:, b), [nq, nq])
                        vp_g = reshape(g_work%val(:, b), [nq, nq])
                        call prolong_to_children(vp_u, vc_u_prol)
                        call prolong_to_children(vp_r, vc_r)
                        call prolong_to_children(vp_g, vc_g)
                        do c = 1, 4
                            do j = 1, nq
                                do i = 1, nq
                                    call solve_reaction_scalar(vc_r(i, j, c), vc_g(i, j, c), &
                                        alpha, gamma_nl, vc_u_true(i, j, c), ok_pt)
                                    if (.not. ok_pt) then
                                        deallocate(cand_b)
                                        return
                                    end if
                                end do
                            end do
                        end do
                        err_b = box_l2_diff(vc_u_prol, vc_u_true, w_b)
                        err_inf = w_b * maxval(abs(vc_u_prol - vc_u_true))
                        if (max(err_b, err_inf) > cfg%tol_tree * ref_l2) then
                            n_split = n_split + 1
                            cand_b(n_split) = b
                        end if
                    end do

                    if (n_split == 0) then
                        deallocate(cand_b)
                        exit
                    end if

                    do k = 1, n_split
                        b = cand_b(k)
                        if (r_work%tr%nbox + 4 > cfg%max_phys_boxes) then
                            deallocate(cand_b)
                            status = 2
                            return
                        end if
                        call split_pfield_prolong(r_work, b)
                        call split_pfield_prolong(g_work, b)
                        any_split = .true.
                    end do
                    deallocate(cand_b)

                    call field_balance_prolong(r_work, cfg%max_phys_boxes, ok_bal)
                    if (.not. ok_bal) then
                        status = 2
                        return
                    end if
                    call field_balance_prolong(g_work, cfg%max_phys_boxes, ok_bal)
                    if (.not. ok_bal) then
                        status = 2
                        return
                    end if

                    u_out%tr = r_work%tr
                    if (allocated(u_out%val)) deallocate(u_out%val)
                    allocate(u_out%val(np, u_out%tr%nbox))
                    u_out%val = 0.0_rk
                    do b = 1, u_out%tr%nbox
                        if (u_out%tr%child(1, b) /= 0) cycle
                        do m = 1, np
                            call solve_reaction_scalar(r_work%val(m, b), g_work%val(m, b), &
                                alpha, gamma_nl, u_val, ok_pt)
                            if (.not. ok_pt) return
                            u_out%val(m, b) = u_val
                        end do
                    end do
                end do

                if (any_split .and. .not. tree_valid(u_out%tr)) then
                    status = 3
                    return
                end if
            end if
        end if

        if (present(g_aligned_out)) g_aligned_out = g_work
        status = 0
    end subroutine solve_pointwise_reaction

    ! Alias-free adaptive quadratic reaction evaluation via 2x dyadic child-box oversampling.
    ! Eliminates Chebyshev root aliasing (e.g. T_4^2 = 1/2 + 1/2*T_8 == 1/2 on all 8 roots of T_8).
    subroutine eval_aligned_reaction(u_fld, g_fld, gamma_nl, cfg, f_out, status)
        type(pfield), intent(in) :: u_fld, g_fld
        real(rk), intent(in) :: gamma_nl
        type(solver_cfg), intent(in) :: cfg
        type(pfield), intent(out) :: f_out
        integer, intent(out) :: status

        type(pfield) :: u_work, g_work
        integer, allocatable :: cand_b(:)
        real(rk), allocatable :: cand_err(:)
        real(rk) :: vp_u(nq, nq), vp_g(nq, nq), vp_f(nq, nq)
        real(rk) :: vc_u(nq, nq, 4), vc_g(nq, nq, 4), vc_f_prol(nq, nq, 4), vc_f_true(nq, nq, 4)
        real(rk) :: cx, cz, w_b, cw, ref_l2, ref_linf, child_l2_sq, err_b, err_inf
        integer :: pass, nb_snap, n_cand, b, k
        logical :: any_split, ok_bal

        call field_lincomb(2, [1.0_rk, 0.0_rk], [u_fld, g_fld], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., u_work, status)
        if (status /= 0) return
        call field_lincomb(2, [0.0_rk, 1.0_rk], [u_fld, g_fld], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., g_work, status)
        if (status /= 0) return

        u_work%tr%hard_cap = max(cfg%max_phys_boxes, u_work%tr%nbox)
        g_work%tr%hard_cap = max(cfg%max_phys_boxes, g_work%tr%nbox)

        if (cfg%uniform_lev == 0 .and. cfg%tol_tree > 0.0_rk .and. abs(gamma_nl) > 0.0_rk) then
            do pass = 1, max(1, cfg%max_lev - cfg%min_lev + 1)
                call eval_reaction_field(u_work, g_work, gamma_nl, f_out)
                call tree_norms(f_out%tr, f_out%val(:, 1:f_out%tr%nbox), ref_l2, ref_linf)
                nb_snap = u_work%tr%nbox
                allocate(cand_b(nb_snap), cand_err(nb_snap))
                n_cand = 0
                child_l2_sq = 0.0_rk

                do b = 1, nb_snap
                    if (u_work%tr%child(1, b) /= 0) cycle
                    if (u_work%tr%level(b) >= cfg%max_lev) cycle
                    n_cand = n_cand + 1
                    cand_b(n_cand) = b
                    call box_geom(u_work%tr, b, cx, cz, w_b)
                    cw = 0.5_rk * w_b

                    vp_u = reshape(u_work%val(:, b), [nq, nq])
                    vp_g = reshape(g_work%val(:, b), [nq, nq])
                    vp_f = reshape(f_out%val(:, b), [nq, nq])

                    call prolong_to_children(vp_u, vc_u)
                    call prolong_to_children(vp_g, vc_g)
                    call prolong_to_children(vp_f, vc_f_prol)

                    vc_f_true = gamma_nl * vc_u * (1.0_rk - vc_u) + vc_g
                    child_l2_sq = child_l2_sq + sum(vc_f_true**2) * (cw * cw / real(np, rk))
                    err_b = box_l2_diff(vc_f_prol, vc_f_true, w_b)
                    err_inf = w_b * maxval(abs(vc_f_prol - vc_f_true))
                    cand_err(n_cand) = max(err_b, err_inf)
                end do

                ref_l2 = max(ref_l2, sqrt(child_l2_sq), 1.0e-14_rk)
                any_split = .false.
                do k = 1, n_cand
                    if (cand_err(k) > cfg%tol_tree * ref_l2) then
                        b = cand_b(k)
                        if (u_work%tr%nbox + 4 > cfg%max_phys_boxes) then
                            deallocate(cand_b, cand_err)
                            status = 2
                            return
                        end if
                        call split_pfield_prolong(u_work, b)
                        call split_pfield_prolong(g_work, b)
                        any_split = .true.
                    end if
                end do
                deallocate(cand_b, cand_err)

                if (.not. any_split) exit

                call field_balance_prolong(u_work, cfg%max_phys_boxes, ok_bal)
                if (.not. ok_bal) then
                    status = 2
                    return
                end if
                call field_balance_prolong(g_work, cfg%max_phys_boxes, ok_bal)
                if (.not. ok_bal) then
                    status = 2
                    return
                end if
            end do

            if (.not. tree_valid(u_work%tr)) then
                status = 3
                return
            end if
        end if

        call eval_reaction_field(u_work, g_work, gamma_nl, f_out)
        status = 0
    end subroutine eval_aligned_reaction

    subroutine extrapolate_wall_slice(n_avail, sl_hist, t_target, sl_out)
        integer, intent(in) :: n_avail
        type(bl_slice), intent(in) :: sl_hist(n_avail)
        real(rk), intent(in) :: t_target
        type(bl_slice), intent(out) :: sl_out

        call bl_extrapolate_slice(n_avail, sl_hist, t_target, sl_out)
    end subroutine extrapolate_wall_slice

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
        call field_lincomb(2, [1.0_rk, 0.5_rk * h], [u_k, f_k], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status)
        if (status /= 0) return

        call apply_moi_fgt(u_comb, h, cfg, w1, st, status)
        if (status /= 0) return

        call build_source_field(g_fun, tk + h, cfg, g_np1, st%tree_ops_ms, status)
        if (status /= 0) return

        call field_lincomb(2, [1.0_rk, 0.0_rk], [w1, g_np1], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., r_known, status)
        if (status /= 0) return

        if (.not. cfg%wall_bl_corr) then
            if (fp_mode) then
                f_trial = f_k
                do it_bl = 1, 3
                    call field_lincomb(2, [1.0_rk, 0.5_rk * h], [r_known, f_trial], &
                        merge(cfg%tol_tree, 0.0_rk, it_bl == 3), cfg%min_lev, &
                        cfg%max_phys_boxes, (it_bl == 3 .and. do_coarsen), u_raw, status)
                    if (status /= 0) return
                    if (it_bl < 3) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status)
                        if (status /= 0) return
                    end if
                end do
                u_np1 = u_raw
            else
                call field_lincomb(2, [0.0_rk, 1.0_rk], [r_known, g_np1], 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status)
                if (status /= 0) return
                call solve_pointwise_reaction(r_known, g_aligned, 0.5_rk * h, gamma_nl, &
                    u_raw, status, cfg=cfg)
                if (status /= 0) return
                call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                    cfg%max_phys_boxes, do_coarsen, u_np1, status)
                if (status /= 0) return
            end if
        else
            m_bl = 2
            call system_clock(t_bl0)
            call bl_extract_slice_pfield(f_k, tk, cfg%d, h, cfg%uniform_lev, cfg%max_lev, &
                m_bl, sl_k, g_wall_fun=g_fun)
            sl_np1 = sl_k
            sl_np1%tau = tk + h
            call bl_extract_slice_pfield(g_np1, tk + h, cfg%d, h, cfg%uniform_lev, &
                cfg%max_lev, 0, sl_np1, g_wall_fun=g_fun, force_lev_x=sl_k%lev_x)
            sl_np1%k_max = m_bl
            sl_np1%c(:, 1:m_bl, :) = sl_k%c(:, 1:m_bl, :)
            call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

            if (fp_mode) f_trial = f_k
            do it_bl = 1, 3
                if (fp_mode) then
                    call field_lincomb(2, [1.0_rk, 0.5_rk * h], [r_known, f_trial], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., u_fp_raw, status)
                    if (status /= 0) return
                    call system_clock(t_bl0)
                    call bl_compute_alpha(2, [sl_np1, sl_k], tk + h, cfg%d, h, m_bl, &
                        lev_x, alpha_c)
                    call refresh_alpha_k0_from_gfun(g_fun, tk, h, cfg, m_bl, lev_x, alpha_c)
                    call bl_apply_to_field(u_fp_raw, lev_x, alpha_c, cfg%d, h, 2, &
                        [h, 0.0_rk], [0.5_rk * h, 0.5_rk * h], m_bl, cfg%tol_tree, &
                        cfg%min_lev, cfg%max_lev, cfg%max_phys_boxes, &
                        (cfg%uniform_lev == 0), .false., u_raw, status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) return
                else
                    call system_clock(t_bl0)
                    call bl_compute_alpha(2, [sl_np1, sl_k], tk + h, cfg%d, h, m_bl, &
                        lev_x, alpha_c)
                    call refresh_alpha_k0_from_gfun(g_fun, tk, h, cfg, m_bl, lev_x, alpha_c)
                    call bl_apply_to_field(r_known, lev_x, alpha_c, cfg%d, h, 2, &
                        [h, 0.0_rk], [0.5_rk * h, 0.5_rk * h], m_bl, cfg%tol_tree, &
                        cfg%min_lev, cfg%max_lev, cfg%max_phys_boxes, &
                        (cfg%uniform_lev == 0), .false., r_corr, status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) return

                    call field_lincomb(2, [1.0_rk, 0.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., r_aligned, status)
                    if (status /= 0) return
                    call field_lincomb(2, [0.0_rk, 1.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status)
                    if (status /= 0) return
                    call solve_pointwise_reaction(r_aligned, g_aligned, 0.5_rk * h, gamma_nl, &
                        u_raw, status, cfg=cfg, g_aligned_out=g_ref)
                    if (status /= 0) return
                    if (0.5_rk * h * gamma_nl >= 0.95_rk) exit
                end if

                if (it_bl < 3) then
                    if (fp_mode) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status)
                    else
                        call eval_aligned_reaction(u_raw, g_ref, gamma_nl, cfg, f_trial, status)
                    end if
                    if (status /= 0) return
                    call system_clock(t_bl0)
                    call bl_extract_slice_pfield(f_trial, tk + h, cfg%d, h, &
                        cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                end if
            end do

            call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                cfg%max_phys_boxes, do_coarsen, u_np1, status)
            if (status /= 0) return
        end if

        call eval_aligned_reaction(u_np1, g_np1, gamma_nl, cfg, f_np1, status)
        if (status /= 0) return

        call system_clock(t_s1)
        st%step_total_ms = elapsed_ms(t_s0, t_s1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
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

        ! 1) Coarse AM2 step of dt/2 and two fine AM2 steps of dt/4 -> O(dt^4) midpoint u.
        call step_semi_am2_one(u_k, f_k, g_fun, gamma_nl, tk, h_half, .false., cfg, &
            u_h1, f_h1, st_sub, status, use_fp=fp_mode)
        if (status /= 0) return
        call accum_stats(st, st_sub)

        call step_semi_am2_one(u_k, f_k, g_fun, gamma_nl, tk, h_quar, .false., cfg, &
            u_q1, f_q1, st_sub, status, use_fp=fp_mode)
        if (status /= 0) return
        call accum_stats(st, st_sub)

        call step_semi_am2_one(u_q1, f_q1, g_fun, gamma_nl, tk + h_quar, h_quar, .false., &
            cfg, u_q2, f_q2, st_sub, status, use_fp=fp_mode)
        if (status /= 0) return
        call accum_stats(st, st_sub)

        call field_lincomb(2, [4.0_rk / 3.0_rk, -1.0_rk / 3.0_rk], [u_q2, u_h1], &
            cfg%tol_tree, cfg%min_lev, cfg%max_phys_boxes, cfg%coarsen_step, &
            u_mid_rich, status)
        if (status /= 0) return

        call build_source_field(g_fun, tk + h_half, cfg, g_mid, st%tree_ops_ms, status)
        if (status /= 0) return
        call eval_aligned_reaction(u_mid_rich, g_mid, gamma_nl, cfg, f_mid, status)
        if (status /= 0) return

        ! 2) Simpson Duhamel rule on [tk, tk + dt] with implicit right endpoint.
        call field_lincomb(2, [1.0_rk, dt / 6.0_rk], [u_k, f_k], 0.0_rk, &
            cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status)
        if (status /= 0) return
        call apply_moi_fgt(u_comb, dt, cfg, w_left, st, status)
        if (status /= 0) return

        call apply_moi_fgt(f_mid, h_half, cfg, w_mid, st, status)
        if (status /= 0) return

        call build_source_field(g_fun, tk + dt, cfg, g_np1, st%tree_ops_ms, status)
        if (status /= 0) return

        call field_lincomb(3, [1.0_rk, 2.0_rk * dt / 3.0_rk, 0.0_rk], &
            [w_left, w_mid, g_np1], 0.0_rk, cfg%min_lev, cfg%max_phys_boxes, &
            .false., r_known, status)
        if (status /= 0) return

        if (fp_mode) then
            call field_lincomb(2, [2.0_rk, -1.0_rk], [f_mid, f_k], 0.0_rk, &
                cfg%min_lev, cfg%max_phys_boxes, .false., f_trial, status)
            if (status /= 0) return
        end if

        if (.not. cfg%wall_bl_corr) then
            if (fp_mode) then
                do it_bl = 1, 3
                    call field_lincomb(2, [1.0_rk, dt / 6.0_rk], [r_known, f_trial], &
                        merge(cfg%tol_tree, 0.0_rk, it_bl == 3), cfg%min_lev, &
                        cfg%max_phys_boxes, (it_bl == 3 .and. cfg%coarsen_step), u_raw, status)
                    if (status /= 0) return
                    if (it_bl < 3) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status)
                        if (status /= 0) return
                    end if
                end do
                u_np1 = u_raw
            else
                call field_lincomb(2, [0.0_rk, 1.0_rk], [r_known, g_np1], 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status)
                if (status /= 0) return
                call solve_pointwise_reaction(r_known, g_aligned, dt / 6.0_rk, gamma_nl, &
                    u_raw, status, cfg=cfg)
                if (status /= 0) return
                call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                    cfg%max_phys_boxes, cfg%coarsen_step, u_np1, status)
                if (status /= 0) return
            end if
        else
            m_bl = 3
            call system_clock(t_bl0)
            call bl_extract_slice_pfield(f_k, tk, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, m_bl, sl_0, g_wall_fun=g_fun)
            call bl_extract_slice_pfield(f_q1, tk + h_quar, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, m_bl, sl_q1, g_wall_fun=g_fun, force_lev_x=sl_0%lev_x)
            call bl_extract_slice_pfield(f_mid, tk + h_half, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, m_bl, sl_mid, g_wall_fun=g_fun, force_lev_x=sl_0%lev_x)
            call extrapolate_wall_slice(2, [sl_mid, sl_0], tk + dt, sl_1)
            call bl_extract_slice_pfield(g_np1, tk + dt, cfg%d, dt, cfg%uniform_lev, &
                cfg%max_lev, 0, sl_g1, g_wall_fun=g_fun, force_lev_x=sl_0%lev_x)
            sl_1%c(:, 0, :) = sl_g1%c(:, 0, :)
            call system_clock(t_bl1)
            st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

            do it_bl = 1, 3
                if (fp_mode) then
                    call field_lincomb(2, [1.0_rk, dt / 6.0_rk], [r_known, f_trial], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., u_fp_raw, status)
                    if (status /= 0) return
                    call system_clock(t_bl0)
                    call bl_compute_alpha(4, [sl_1, sl_mid, sl_q1, sl_0], tk + dt, cfg%d, dt, &
                        m_bl, lev_x, alpha_c)
                    call refresh_alpha_k0_from_gfun(g_fun, tk, dt, cfg, m_bl, lev_x, alpha_c)
                    call bl_apply_to_field(u_fp_raw, lev_x, alpha_c, cfg%d, dt, 3, &
                        [dt, h_half, 0.0_rk], [dt / 6.0_rk, 2.0_rk * dt / 3.0_rk, dt / 6.0_rk], &
                        m_bl, cfg%tol_tree, cfg%min_lev, cfg%max_lev, cfg%max_phys_boxes, &
                        (cfg%uniform_lev == 0), .false., u_raw, status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) return
                else
                    call system_clock(t_bl0)
                    call bl_compute_alpha(4, [sl_1, sl_mid, sl_q1, sl_0], tk + dt, cfg%d, dt, &
                        m_bl, lev_x, alpha_c)
                    call refresh_alpha_k0_from_gfun(g_fun, tk, dt, cfg, m_bl, lev_x, alpha_c)
                    call bl_apply_to_field(r_known, lev_x, alpha_c, cfg%d, dt, 3, &
                        [dt, h_half, 0.0_rk], [dt / 6.0_rk, 2.0_rk * dt / 3.0_rk, dt / 6.0_rk], &
                        m_bl, cfg%tol_tree, cfg%min_lev, cfg%max_lev, cfg%max_phys_boxes, &
                        (cfg%uniform_lev == 0), .false., r_corr, status)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) return

                    call field_lincomb(2, [1.0_rk, 0.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., r_aligned, status)
                    if (status /= 0) return
                    call field_lincomb(2, [0.0_rk, 1.0_rk], [r_corr, g_np1], 0.0_rk, &
                        cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status)
                    if (status /= 0) return
                    call solve_pointwise_reaction(r_aligned, g_aligned, dt / 6.0_rk, gamma_nl, &
                        u_raw, status, cfg=cfg, g_aligned_out=g_ref)
                    if (status /= 0) return
                    if ((dt / 6.0_rk) * gamma_nl >= 0.95_rk) exit
                end if

                if (it_bl < 3) then
                    if (fp_mode) then
                        call eval_aligned_reaction(u_raw, g_np1, gamma_nl, cfg, f_trial, status)
                    else
                        call eval_aligned_reaction(u_raw, g_ref, gamma_nl, cfg, f_trial, status)
                    end if
                    if (status /= 0) return
                    call system_clock(t_bl0)
                    call bl_extract_slice_pfield(f_trial, tk + dt, cfg%d, dt, &
                        cfg%uniform_lev, cfg%max_lev, m_bl, sl_1, g_wall_fun=g_fun)
                    call system_clock(t_bl1)
                    st%wall_bl_ms = st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                end if
            end do

            call field_lincomb(1, [1.0_rk], [u_raw], cfg%tol_tree, cfg%min_lev, &
                cfg%max_phys_boxes, cfg%coarsen_step, u_np1, status)
            if (status /= 0) return
        end if

        call eval_aligned_reaction(u_np1, g_np1, gamma_nl, cfg, f_np1, status)
        if (status /= 0) return

        call system_clock(t_s1)
        st%step_total_ms = elapsed_ms(t_s0, t_s1, hz)
        st%tree_ops_ms = max(0.0_rk, st%step_total_ms - st%fgt_total_ms - st%wall_bl_ms)
        st%nleaf_out = tree_nleaves(u_np1%tr)
        st%max_lev_out = tree_max_level(u_np1%tr)
    end subroutine step_semi_rich_simpson

    ! Semilinear reaction-diffusion solver:
    !   u_t = d * Laplace(u) + gamma_nl * u * (1 - u) + g_fun(x, z, t)
    ! Evaluates u0_fun ONLY at t = 0 and genuinely self-starts multistep history using
    ! AM2 (for order 2) or Richardson-extrapolated Simpson (for order 4).
    ! Supports SEMI_IMPLICIT_PT (pointwise Newton, s-1 FGT/step), SEMI_PC_AB_AM
    ! (AB-AM predictor-corrector, s+1 FGT/step), and SEMI_PC_EAM (right-endpoint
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

        real(rk) :: b_am(0:3), b_ab(1:4), w_vec(6), dt, tn, init_ms
        real(rk) :: s_am(4), w_am(4), s_ab(4), w_ab(4)
        type(pfield) :: u_cur, u_nxt, u_pred, u_pred_raw, u_corr_raw, g_k, f_k, f_trial
        type(pfield) :: u_comb, r_known, r_corr, r_aligned, g_aligned, g_ref
        type(pfield) :: w0, wi(4), terms(6)
        type(fgt_history) :: hist
        type(bl_hist) :: whist
        type(bl_slice) :: sl_np1, sl_g, am_sl(4)
        real(rk), allocatable :: alpha_c(:,:,:,:)
        type(step_stats) :: st_k
        integer(int64) :: t_step0, t_step1, t_bl0, t_bl1, hz
        integer :: n_need, n_start, step, i, n_terms, m_bl, lev_x, it_bl
        logical :: use_fp_start

        total_st = step_stats()
        steady_step_st = step_stats()
        status = 1
        if (.not. valid_cfg(cfg)) return
        if (.not. all(ieee_is_finite([gamma_nl, t_final])) .or. t_final <= 0.0_rk) return
        if ((order_s /= 2 .and. order_s /= 4) .or. n_steps < 1) return
        if (semi_mode /= SEMI_IMPLICIT_PT .and. semi_mode /= SEMI_PC_AB_AM &
            .and. semi_mode /= SEMI_PC_EAM) return

        b_am = 0.0_rk
        b_ab = 0.0_rk
        if (order_s == 2) then
            b_am(0:1) = [0.5_rk, 0.5_rk]
            b_ab(1:2) = [1.5_rk, -0.5_rk]
        else
            b_am(0:3) = [9.0_rk / 24.0_rk, 19.0_rk / 24.0_rk, &
                -5.0_rk / 24.0_rk, 1.0_rk / 24.0_rk]
            b_ab(1:4) = [55.0_rk / 24.0_rk, -59.0_rk / 24.0_rk, &
                37.0_rk / 24.0_rk, -9.0_rk / 24.0_rk]
        end if

        dt = t_final / real(n_steps, rk)
        m_bl = order_s - 1
        do i = 0, order_s - 1
            s_am(i + 1) = real(i, rk) * dt
            w_am(i + 1) = dt * b_am(i)
            s_ab(i + 1) = real(i + 1, rk) * dt
            w_ab(i + 1) = dt * b_ab(i + 1)
        end do

        n_need = merge(order_s, order_s - 1, semi_mode == SEMI_PC_AB_AM)
        n_start = min(n_steps, n_need - 1)
        use_fp_start = (semi_mode == SEMI_PC_EAM)

        ! Sample initial condition ONLY at t = 0.0.
        init_ms = 0.0_rk
        call build_source_field(u0_fun, 0.0_rk, cfg, u_cur, init_ms, status)
        if (status /= 0) return
        call build_source_field(g_fun, 0.0_rk, cfg, g_k, total_st%tree_ops_ms, status)
        if (status /= 0) return
        call eval_aligned_reaction(u_cur, g_k, gamma_nl, cfg, f_k, status)
        if (status /= 0) return

        hist%count = 1
        hist%f_old(1) = f_k
        hist%t_old(1) = 0.0_rk
        call bl_hist_reset(whist)
        if (cfg%wall_bl_corr) then
            call system_clock(t_bl0, hz)
            call bl_hist_push_pfield(whist, f_k, 0.0_rk, cfg%d, dt, &
                cfg%uniform_lev, cfg%max_lev, m_bl, g_wall_fun=g_fun)
            call system_clock(t_bl1)
            total_st%wall_bl_ms = total_st%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
        end if

        ! Genuine self-starting steps 1 .. n_start (0 FMM calls, 0 exact values at t > 0).
        do step = 1, n_start
            tn = real(step - 1, rk) * dt
            if (order_s == 2) then
                call step_semi_am2_one(u_cur, hist%f_old(1), g_fun, gamma_nl, tn, dt, &
                    cfg%coarsen_step, cfg, u_nxt, f_k, st_k, status, use_fp=use_fp_start)
            else
                call step_semi_rich_simpson(u_cur, hist%f_old(1), g_fun, gamma_nl, tn, dt, &
                    cfg, u_nxt, f_k, st_k, status, use_fp=use_fp_start)
            end if
            if (status /= 0) return
            do i = min(4, hist%count + 1), 2, -1
                hist%f_old(i) = hist%f_old(i - 1)
                hist%t_old(i) = hist%t_old(i - 1)
            end do
            hist%f_old(1) = f_k
            hist%t_old(1) = tn + dt
            hist%count = min(4, hist%count + 1)
            if (cfg%wall_bl_corr) then
                call system_clock(t_bl0, hz)
                call bl_hist_push_pfield(whist, f_k, tn + dt, cfg%d, dt, &
                    cfg%uniform_lev, cfg%max_lev, m_bl, g_wall_fun=g_fun)
                call system_clock(t_bl1)
                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            end if
            u_cur = u_nxt
            call accum_stats(total_st, st_k)
            steady_step_st = st_k
        end do

        do step = n_start + 1, n_steps
            tn = real(step - 1, rk) * dt
            st_k = step_stats()
            call system_clock(t_step0, hz)

            if (semi_mode == SEMI_IMPLICIT_PT .or. semi_mode == SEMI_PC_EAM) then
                call field_lincomb(2, [1.0_rk, dt * b_am(1)], [u_cur, hist%f_old(1)], &
                    0.0_rk, cfg%min_lev, cfg%max_phys_boxes, .false., u_comb, status)
                if (status /= 0) return

                n_terms = 1
                w_vec(1) = 1.0_rk
                call apply_moi_fgt(u_comb, dt, cfg, terms(1), st_k, status)
                if (status /= 0) return

                do i = 2, order_s - 1
                    n_terms = n_terms + 1
                    w_vec(n_terms) = dt * b_am(i)
                    call apply_moi_fgt(hist%f_old(i), real(i, rk) * dt, cfg, &
                        terms(n_terms), st_k, status)
                    if (status /= 0) return
                end do

                call build_source_field(g_fun, tn + dt, cfg, g_k, st_k%tree_ops_ms, status)
                if (status /= 0) return

                n_terms = n_terms + 1
                w_vec(n_terms) = 0.0_rk
                terms(n_terms) = g_k
                call field_lincomb(n_terms, w_vec(1:n_terms), terms(1:n_terms), 0.0_rk, &
                    cfg%min_lev, cfg%max_phys_boxes, .false., r_known, status)
                if (status /= 0) return

                if (semi_mode == SEMI_PC_EAM) then
                    ! 4th-order Explicit Adams-Moulton Predictor-Corrector PECE:
                    ! s - 1 FGT calls/step (3 for EAM4, 1 for EAM2), 0 Newton / 0 algebraic structure assumptions.
                    if (order_s == 2) then
                        if (hist%count >= 2) then
                            call field_lincomb(2, [2.0_rk, -1.0_rk], &
                                [hist%f_old(1), hist%f_old(2)], 0.0_rk, cfg%min_lev, &
                                cfg%max_phys_boxes, .false., f_trial, status)
                        else
                            f_trial = hist%f_old(1)
                            status = 0
                        end if
                    else
                        call field_lincomb(3, [3.0_rk, -3.0_rk, 1.0_rk], &
                            [hist%f_old(1), hist%f_old(2), hist%f_old(3)], 0.0_rk, &
                            cfg%min_lev, cfg%max_phys_boxes, .false., f_trial, status)
                    end if
                    if (status /= 0) return

                    if (.not. cfg%wall_bl_corr) then
                        do it_bl = 1, 2
                            call field_lincomb(2, [1.0_rk, dt * b_am(0)], [r_known, f_trial], &
                                merge(cfg%tol_tree, 0.0_rk, it_bl == 2), cfg%min_lev, &
                                cfg%max_phys_boxes, (it_bl == 2 .and. cfg%coarsen_step), &
                                u_nxt, status)
                            if (status /= 0) return
                            call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_trial, status)
                            if (status /= 0) return
                        end do
                        f_k = f_trial
                    else
                        call system_clock(t_bl0)
                        call extrapolate_wall_slice(min(whist%count, order_s - 1), &
                            whist%sl(1:min(whist%count, order_s - 1)), tn + dt, sl_np1)
                        call bl_extract_slice_pfield(g_k, tn + dt, cfg%d, dt, &
                            cfg%uniform_lev, cfg%max_lev, 0, sl_g, g_wall_fun=g_fun, &
                            force_lev_x=sl_np1%lev_x)
                        sl_np1%c(:, 0, :) = sl_g%c(:, 0, :)
                        call system_clock(t_bl1)
                        st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

                        do it_bl = 1, 2
                            call field_lincomb(2, [1.0_rk, dt * b_am(0)], [r_known, f_trial], &
                                0.0_rk, cfg%min_lev, cfg%max_phys_boxes, .false., &
                                u_corr_raw, status)
                            if (status /= 0) return

                            call system_clock(t_bl0)
                            am_sl(1) = sl_np1
                            do i = 1, order_s - 1
                                am_sl(i + 1) = whist%sl(i)
                            end do
                            call bl_compute_alpha(order_s, am_sl(1:order_s), tn + dt, cfg%d, &
                                dt, m_bl, lev_x, alpha_c)
                            call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, &
                                lev_x, alpha_c)
                            call bl_apply_to_field(u_corr_raw, lev_x, alpha_c, cfg%d, dt, &
                                order_s, s_am(1:order_s), w_am(1:order_s), m_bl, &
                                cfg%tol_tree, cfg%min_lev, cfg%max_lev, cfg%max_phys_boxes, &
                                (cfg%uniform_lev == 0), (it_bl == 2 .and. cfg%coarsen_step), &
                                u_nxt, status)
                            call system_clock(t_bl1)
                            st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            if (status /= 0) return

                            call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_trial, status)
                            if (status /= 0) return
                            if (it_bl == 1) then
                                call system_clock(t_bl0)
                                call bl_extract_slice_pfield(f_trial, tn + dt, cfg%d, dt, &
                                    cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                                call system_clock(t_bl1)
                                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            end if
                        end do
                        f_k = f_trial
                    end if
                else
                    if (.not. cfg%wall_bl_corr) then
                        call field_lincomb(2, [0.0_rk, 1.0_rk], [r_known, g_k], 0.0_rk, &
                            cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status)
                        if (status /= 0) return
                        call solve_pointwise_reaction(r_known, g_aligned, dt * b_am(0), &
                            gamma_nl, u_pred, status, cfg=cfg)
                        if (status /= 0) return
                        call field_lincomb(1, [1.0_rk], [u_pred], cfg%tol_tree, cfg%min_lev, &
                            cfg%max_phys_boxes, cfg%coarsen_step, u_nxt, status)
                        if (status /= 0) return
                    else
                        call system_clock(t_bl0)
                        call extrapolate_wall_slice(order_s - 1, whist%sl(1:order_s - 1), &
                            tn + dt, sl_np1)
                        call bl_extract_slice_pfield(g_k, tn + dt, cfg%d, dt, &
                            cfg%uniform_lev, cfg%max_lev, 0, sl_g, g_wall_fun=g_fun, &
                            force_lev_x=sl_np1%lev_x)
                        sl_np1%c(:, 0, :) = sl_g%c(:, 0, :)
                        call system_clock(t_bl1)
                        st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)

                        do it_bl = 1, 2
                            call system_clock(t_bl0)
                            am_sl(1) = sl_np1
                            do i = 1, order_s - 1
                                am_sl(i + 1) = whist%sl(i)
                            end do
                            call bl_compute_alpha(order_s, am_sl(1:order_s), tn + dt, cfg%d, &
                                dt, m_bl, lev_x, alpha_c)
                            call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, &
                                lev_x, alpha_c)
                            call bl_apply_to_field(r_known, lev_x, alpha_c, cfg%d, dt, order_s, &
                                s_am(1:order_s), w_am(1:order_s), m_bl, cfg%tol_tree, &
                                cfg%min_lev, cfg%max_lev, cfg%max_phys_boxes, &
                                (cfg%uniform_lev == 0), .false., r_corr, status)
                            call system_clock(t_bl1)
                            st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            if (status /= 0) return

                            call field_lincomb(2, [1.0_rk, 0.0_rk], [r_corr, g_k], 0.0_rk, &
                                cfg%min_lev, cfg%max_phys_boxes, .false., r_aligned, status)
                            if (status /= 0) return
                            call field_lincomb(2, [0.0_rk, 1.0_rk], [r_corr, g_k], 0.0_rk, &
                                cfg%min_lev, cfg%max_phys_boxes, .false., g_aligned, status)
                            if (status /= 0) return
                            call solve_pointwise_reaction(r_aligned, g_aligned, dt * b_am(0), &
                                gamma_nl, u_pred, status, cfg=cfg, g_aligned_out=g_ref)
                            if (status /= 0) return
                            if (dt * b_am(0) * gamma_nl >= 0.95_rk) exit

                            if (it_bl == 1) then
                                call eval_aligned_reaction(u_pred, g_ref, gamma_nl, cfg, &
                                    f_trial, status)
                                if (status /= 0) return
                                call system_clock(t_bl0)
                                call bl_extract_slice_pfield(f_trial, tn + dt, cfg%d, dt, &
                                    cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                                call system_clock(t_bl1)
                                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                            end if
                        end do

                        call field_lincomb(1, [1.0_rk], [u_pred], cfg%tol_tree, cfg%min_lev, &
                            cfg%max_phys_boxes, cfg%coarsen_step, u_nxt, status)
                        if (status /= 0) return
                    end if

                    call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_k, status)
                    if (status /= 0) return
                end if
            else
                ! AB-s predictor + AM-s corrector reusing propagated W_0 and W_1..W_s.
                call apply_moi_fgt(u_cur, dt, cfg, w0, st_k, status)
                if (status /= 0) return
                do i = 1, order_s
                    call apply_moi_fgt(hist%f_old(i), real(i, rk) * dt, cfg, wi(i), &
                        st_k, status)
                    if (status /= 0) return
                end do

                call build_source_field(g_fun, tn + dt, cfg, g_k, st_k%tree_ops_ms, status)
                if (status /= 0) return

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
                    .false., u_pred_raw, status)
                if (status /= 0) return

                if (.not. cfg%wall_bl_corr) then
                    u_pred = u_pred_raw
                else
                    call system_clock(t_bl0)
                    call bl_compute_alpha(order_s, whist%sl(1:order_s), tn + dt, cfg%d, &
                        dt, m_bl, lev_x, alpha_c)
                    call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, lev_x, alpha_c)
                    call bl_apply_to_field(u_pred_raw, lev_x, alpha_c, cfg%d, dt, order_s, &
                        s_ab(1:order_s), w_ab(1:order_s), m_bl, cfg%tol_tree, cfg%min_lev, &
                        cfg%max_lev, cfg%max_phys_boxes, (cfg%uniform_lev == 0), .false., &
                        u_pred, status)
                    call system_clock(t_bl1)
                    st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) return
                end if

                call eval_aligned_reaction(u_pred, g_k, gamma_nl, cfg, f_k, status)
                if (status /= 0) return

                ! AM-s corrector (0 additional FGT calls!).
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
                        terms(1:1 + order_s), cfg%tol_tree, cfg%min_lev, &
                        cfg%max_phys_boxes, cfg%coarsen_step, u_nxt, status)
                    if (status /= 0) return
                else
                    call field_lincomb(1 + order_s, w_vec(1:1 + order_s), &
                        terms(1:1 + order_s), 0.0_rk, cfg%min_lev, &
                        cfg%max_phys_boxes, .false., u_corr_raw, status)
                    if (status /= 0) return

                    call system_clock(t_bl0)
                    call bl_extract_slice_pfield(f_k, tn + dt, cfg%d, dt, &
                        cfg%uniform_lev, cfg%max_lev, m_bl, sl_np1, g_wall_fun=g_fun)
                    am_sl(1) = sl_np1
                    do i = 1, order_s - 1
                        am_sl(i + 1) = whist%sl(i)
                    end do
                    call bl_compute_alpha(order_s, am_sl(1:order_s), tn + dt, cfg%d, dt, &
                        m_bl, lev_x, alpha_c)
                    call refresh_alpha_k0_from_gfun(g_fun, tn, dt, cfg, m_bl, lev_x, alpha_c)
                    call bl_apply_to_field(u_corr_raw, lev_x, alpha_c, cfg%d, dt, order_s, &
                        s_am(1:order_s), w_am(1:order_s), m_bl, cfg%tol_tree, cfg%min_lev, &
                        cfg%max_lev, cfg%max_phys_boxes, (cfg%uniform_lev == 0), &
                        cfg%coarsen_step, u_nxt, status)
                    call system_clock(t_bl1)
                    st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
                    if (status /= 0) return
                end if

                call eval_aligned_reaction(u_nxt, g_k, gamma_nl, cfg, f_k, status)
                if (status /= 0) return
            end if

            do i = min(4, hist%count + 1), 2, -1
                hist%f_old(i) = hist%f_old(i - 1)
                hist%t_old(i) = hist%t_old(i - 1)
            end do
            hist%f_old(1) = f_k
            hist%t_old(1) = tn + dt
            hist%count = min(4, hist%count + 1)
            if (cfg%wall_bl_corr) then
                call system_clock(t_bl0)
                call bl_hist_push_pfield(whist, f_k, tn + dt, cfg%d, dt, &
                    cfg%uniform_lev, cfg%max_lev, m_bl, g_wall_fun=g_fun)
                call system_clock(t_bl1)
                st_k%wall_bl_ms = st_k%wall_bl_ms + elapsed_ms(t_bl0, t_bl1, hz)
            end if
            u_cur = u_nxt

            call system_clock(t_step1)
            st_k%step_total_ms = elapsed_ms(t_step0, t_step1, hz)
            st_k%tree_ops_ms = max(0.0_rk, st_k%step_total_ms - st_k%fgt_total_ms - st_k%wall_bl_ms)
            st_k%nleaf_out = tree_nleaves(u_cur%tr)
            st_k%max_lev_out = tree_max_level(u_cur%tr)
            call accum_stats(total_st, st_k)
            steady_step_st = st_k
        end do
        u_end = u_cur
    end subroutine solve_forced_semilinear

end module forced_heat_solver
