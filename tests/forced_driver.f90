! Test, convergence, and timing driver for forced heat solver via clipped MOI-FGT.
program forced_driver
    use moi_cheb, only: rk, pi, nq, snode
    use moi_tree, only: tree_nleaves, tree_valid
    use moi_adaptive, only: adaptive_heat, adaptive_stats, MOI_FULL, MOI_CLIP, &
        UNIT_PERIODIC, ADAPTIVE_OK, ADAPTIVE_CAPACITY
    use forced_tree_ops, only: pfield, ops_init, field_uniform, field_build_adaptive, &
        field_lincomb, field_coarsen, field_error_grid, field_eval_pt
    use forced_wall_bl, only: bl_init, ierfc_vec, bl_moment_mu, bl_extract_wall_derivs_pt, &
        bl_slice, bl_extract_slice_fun, bl_compute_alpha, bl_set_legacy_window, eval_1d_per
    use forced_heat_solver, only: solver_cfg, step_stats, adapt_dt_cfg, dt_trace_entry, &
        METH_TRAP, METH_GL1, METH_SIMPSON, METH_GL2, METH_GL3, METH_EAM3, METH_EAM4, &
        SEMI_IMPLICIT_PT, SEMI_PC_AB_AM, SEMI_PC_EAM, apply_moi_fgt, apply_moi_fgt_pair, &
        step_single_quad, step_multistep_eam, fgt_history, build_source_field, &
        solve_forced_linear, solve_forced_semilinear, solve_forced_linear_varstep, &
        solve_forced_semilinear_varstep, solve_forced_adaptive_dt, set_legacy_timeslice, &
        DT_UNATTAINABLE, accum_stats, adams_weights_var, lagrange_extrap_weights
    use moi_tree, only: tree_new, tree_split, tree_leaf_at, box_nodes
    use iso_fortran_env, only: int64, real_kinds
    implicit none

    integer, parameter :: qp_req = selected_real_kind(33, 4931)
    integer, parameter :: qp = merge(qp_req, real_kinds(size(real_kinds)), qp_req > 0)
    real(rk), save :: g_d = 0.2_rk
    integer, save :: g_poly_deg = 1
    integer, save :: g_compat_case = 1
    real(rk), parameter :: g_gamma = 1.5_rk
    real(rk), parameter :: g_fisher_gamma = 2.0_rk
    real(rk), parameter :: spot_sigma = 0.065_rk

    character(len=64) :: cmd
    if (command_argument_count() < 1) then
        write(*, '(a)') 'Usage: forced_driver <selftest|check_limits|conv_modal|conv_spot|conv_pure_spot|' &
            // 'conv_compat|conv_semi|bench_step|conv_asym2d|conv_fisher|bench_wall_corr|' &
            // 'audit_probes|bench_varstep_adapt>'
        stop 1
    end if
    call get_command_argument(1, cmd)

    select case (trim(cmd))
    case ('selftest')
        call check_limits()
        call run_selftest()
    case ('check_limits')
        call check_limits()
    case ('conv_modal')
        call run_conv_modal()
    case ('conv_spot')
        call run_conv_spot()
    case ('conv_pure_spot')
        call run_conv_pure_spot()
    case ('conv_compat')
        call run_conv_compat()
    case ('conv_semi')
        call run_conv_semi()
    case ('bench_step')
        call run_bench_step()
    case ('conv_asym2d')
        call run_conv_asym2d()
    case ('conv_fisher')
        call run_conv_fisher()
    case ('bench_wall_corr')
        call run_bench_wall_corr()
    case ('audit_probes')
        call run_audit_probes()
    case ('bench_varstep_adapt')
        call run_bench_varstep_adapt()
    case default
        write(*, '(a)') 'Unknown subcommand: ' // trim(cmd)
        stop 1
    end select

contains

    ! =========================================================================
    ! Manufactured & Exact Test Problems
    ! =========================================================================

    ! 0. Exact polynomial-in-tau Duhamel integrand test:
    !    phi = sin(2*pi*x)*sin(pi*z), lambda = 5*pi^2,
    !    u(x,z,t) = exp(-d*lambda*t) * (1 + t^(m+1)) * phi,
    !    f(x,z,t) = exp(-d*lambda*t) * (m+1) * t^m * phi.
    !    Then U(tau) = H(t_{n+1}-tau) f(tau) = exp(-d*lambda*t_{n+1}) * (m+1)*tau^m * phi,
    !    which is an exact degree-m polynomial in tau!
    real(rk) function poly_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: lam
        lam = 5.0_rk * pi * pi
        val = exp(-g_d * lam * t) * (1.0_rk + t**(g_poly_deg + 1)) &
            * sin(2.0_rk * pi * x) * sin(pi * z)
    end function poly_u_ex

    real(rk) function poly_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: lam
        lam = 5.0_rk * pi * pi
        val = exp(-g_d * lam * t) * real(g_poly_deg + 1, rk) * (t**g_poly_deg) &
            * sin(2.0_rk * pi * x) * sin(pi * z)
    end function poly_f_src

    ! 1. Smooth multi-modal oscillatory solution (x-periodic, z=0,1 zero Dirichlet):
    !    Odd vertical modes sin(pi*z), sin(3*pi*z) have non-periodic derivatives at walls.
    real(rk) function modal_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: w1 = 15.0_rk, w2 = 25.0_rk
        val = cos(w1 * t + 0.3_rk) * (sin(2.0_rk * pi * x) + 0.5_rk * cos(4.0_rk * pi * x)) &
            * sin(pi * z) + 0.4_rk * sin(w2 * t) * cos(2.0_rk * pi * x) * sin(3.0_rk * pi * z)
    end function modal_u_ex

    real(rk) function modal_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: w1 = 15.0_rk, w2 = 25.0_rk
        real(rk) :: c1, s1, c2, s2, l11, l21, l13
        c1 = cos(w1 * t + 0.3_rk)
        s1 = sin(w1 * t + 0.3_rk)
        c2 = cos(w2 * t)
        s2 = sin(w2 * t)
        l11 = 5.0_rk * pi * pi
        l21 = 17.0_rk * pi * pi
        l13 = 13.0_rk * pi * pi
        val = (-w1 * s1 + g_d * l11 * c1) * sin(2.0_rk * pi * x) * sin(pi * z) &
            + 0.5_rk * (-w1 * s1 + g_d * l21 * c1) * cos(4.0_rk * pi * x) * sin(pi * z) &
            + 0.4_rk * (w2 * c2 + g_d * l13 * s2) * cos(2.0_rk * pi * x) * sin(3.0_rk * pi * z)
    end function modal_f_src

    ! Semilinear reaction source g = u_t - d*Laplace(u) - gamma*u*(1-u).
    real(rk) function semi_g_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: u
        u = modal_u_ex(x, z, t)
        val = modal_f_src(x, z, t) - g_gamma * u * (1.0_rk - u)
    end function semi_g_src

    ! Strict initial-condition-only callback (aborts if ever queried at t /= 0).
    real(rk) function semi_u0_only(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        if (abs(t) > 0.0_rk) error stop 'semi_u0_only called at t /= 0'
        val = modal_u_ex(x, z, 0.0_rk)
    end function semi_u0_only

    ! 2. Localized moving Gaussian spot crossing periodic seam x=0/1:
    !    u(x,z,t) = A(t) * W(z) * sum_{m=-2}^2 exp(-((x - xc(t) - m)^2 + (z - zc(t))^2)/sig^2)
    !    where W(z) = 256 * z^4 * (1 - z)^4 vanishes to 4th order at z=0,1.
    subroutine spot_traj(t, xc, vx, zc, vz, amp, damp)
        real(rk), intent(in) :: t
        real(rk), intent(out) :: xc, vx, zc, vz, amp, damp
        xc = 0.80_rk + 1.0_rk * t
        vx = 1.0_rk
        zc = 0.50_rk + 0.14_rk * sin(4.0_rk * pi * t)
        vz = 0.14_rk * 4.0_rk * pi * cos(4.0_rk * pi * t)
        amp = 1.0_rk + 0.30_rk * cos(12.0_rk * t)
        damp = -0.30_rk * 12.0_rk * sin(12.0_rk * t)
    end subroutine spot_traj

    subroutine wall_env_derivs(z, wz, wz1, wz2)
        real(rk), intent(in) :: z
        real(rk), intent(out) :: wz, wz1, wz2
        real(rk) :: u, u1, u2
        ! u = z*(1-z) => W = 256 * u^4
        u = z * (1.0_rk - z)
        u1 = 1.0_rk - 2.0_rk * z
        u2 = -2.0_rk
        wz = 256.0_rk * (u**4)
        wz1 = 1024.0_rk * (u**3) * u1
        wz2 = 3072.0_rk * (u**2) * (u1**2) + 1024.0_rk * (u**3) * u2
    end subroutine wall_env_derivs

    real(rk) function spot_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: xc, vx, zc, vz, amp, damp, wz, wz1, wz2, s2, dx, dz, r2, gsum, xw, xcw
        integer :: m
        call spot_traj(t, xc, vx, zc, vz, amp, damp)
        call wall_env_derivs(z, wz, wz1, wz2)
        s2 = spot_sigma * spot_sigma
        dz = z - zc
        if (dz * dz > 42.0_rk * s2) then
            val = 0.0_rk
            return
        end if
        xw = modulo(x, 1.0_rk)
        xcw = modulo(xc, 1.0_rk)
        gsum = 0.0_rk
        do m = -1, 1
            dx = xw - xcw - real(m, rk)
            r2 = dx * dx + dz * dz
            if (r2 < 42.0_rk * s2) gsum = gsum + exp(-r2 / s2)
        end do
        val = amp * wz * gsum
    end function spot_u_ex

    real(rk) function spot_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: xc, vx, zc, vz, amp, damp, wz, wz1, wz2, s2, xw, xcw, r2
        real(rk) :: dx, dz, e, g, gx, gxx, gz, gzz, gt, u_t, lap_u
        integer :: m
        call spot_traj(t, xc, vx, zc, vz, amp, damp)
        call wall_env_derivs(z, wz, wz1, wz2)
        s2 = spot_sigma * spot_sigma
        dz = z - zc
        if (dz * dz > 42.0_rk * s2) then
            val = 0.0_rk
            return
        end if
        xw = modulo(x, 1.0_rk)
        xcw = modulo(xc, 1.0_rk)
        g = 0.0_rk; gx = 0.0_rk; gxx = 0.0_rk
        gz = 0.0_rk; gzz = 0.0_rk; gt = 0.0_rk
        do m = -1, 1
            dx = xw - xcw - real(m, rk)
            r2 = dx * dx + dz * dz
            if (r2 >= 42.0_rk * s2) cycle
            e = exp(-r2 / s2)
            g = g + e
            gx = gx + (-2.0_rk * dx / s2) * e
            gxx = gxx + (4.0_rk * dx * dx / (s2 * s2) - 2.0_rk / s2) * e
            gz = gz + (-2.0_rk * dz / s2) * e
            gzz = gzz + (4.0_rk * dz * dz / (s2 * s2) - 2.0_rk / s2) * e
            gt = gt + (2.0_rk * (dx * vx + dz * vz) / s2) * e
        end do
        u_t = damp * wz * g + amp * wz * gt
        lap_u = amp * (wz * gxx + wz2 * g + 2.0_rk * wz1 * gz + wz * gzz)
        val = u_t - g_d * lap_u
    end function spot_f_src

    ! 2b. Pure forward prescribed moving Gaussian heat source (u_0 = 0):
    !     f_pure(x,z,t) = 10*(1 + 0.3*cos(10*t))*sin^2(pi*z) * sum_{m=-1}^1 exp(-r_m^2 / sig^2)
    real(rk) function pure_spot_u0(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = 0.0_rk * (x + z + t)
    end function pure_spot_u0

    real(rk) function pure_spot_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: xc, vx, zc, vz, amp, damp, s2, dz, xw, xcw, dx, r2, gsum, sz
        integer :: m
        call spot_traj(t, xc, vx, zc, vz, amp, damp)
        s2 = spot_sigma * spot_sigma
        dz = z - zc
        if (dz * dz > 42.0_rk * s2) then
            val = 0.0_rk
            return
        end if
        xw = modulo(x, 1.0_rk)
        xcw = modulo(xc, 1.0_rk)
        gsum = 0.0_rk
        do m = -1, 1
            dx = xw - xcw - real(m, rk)
            r2 = dx * dx + dz * dz
            if (r2 < 42.0_rk * s2) gsum = gsum + exp(-r2 / s2)
        end do
        sz = sin(pi * z)
        val = 10.0_rk * (1.0_rk + 0.30_rk * cos(10.0_rk * t)) * (sz * sz) * gsum
    end function pure_spot_f_src

    ! 3. Boundary compatibility family (u0 = 0, d = g_d, omega = 20):
    !    case 1: C^inf odd-reflection compatible f = cos(w*t+0.4)*cos(2*pi*x)*sin(2*pi*z)
    !    case 2: C^1 compatible (f|_wall = 0, f_zz|_wall = -2 != 0): f = cos(w*t+0.4)*z*(1-z)
    !    case 3: Incompatible (f|_wall != 0): f = cos(w*t+0.4)
    real(rk) function mode_duhamel_cos(lam_d, w, phi0, t) result(im)
        real(rk), intent(in) :: lam_d, w, phi0, t
        real(rk) :: denom, ex
        denom = lam_d * lam_d + w * w
        if (lam_d * t > 80.0_rk) then
            ex = 0.0_rk
        else
            ex = exp(-lam_d * t)
        end if
        im = (lam_d * cos(w * t + phi0) + w * sin(w * t + phi0) &
            - ex * (lam_d * cos(phi0) + w * sin(phi0))) / denom
    end function mode_duhamel_cos

    real(rk) function compat_u0(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = 0.0_rk * (x + z + t)
    end function compat_u0

    real(rk) function compat_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: w = 20.0_rk, phi0 = 0.4_rk
        real(rk) :: ct
        ct = cos(w * t + phi0)
        select case (g_compat_case)
        case (1)
            val = ct * cos(2.0_rk * pi * x) * sin(2.0_rk * pi * z)
        case (2)
            val = ct * z * (1.0_rk - z)
        case default
            val = ct
        end select
    end function compat_f_src

    real(rk) function compat_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: w = 20.0_rk, phi0 = 0.4_rk
        real(rk), save :: z_prev = -1.0_rk, t_prev = -1.0_rk, val_prev = 0.0_rk
        integer, save :: case_prev = -1
        real(rk) :: lam_d, ct, im, rem
        integer :: k, m
        if (t <= 0.0_rk) then
            val = 0.0_rk
            return
        end if
        if (g_compat_case /= 1) then
            if (g_compat_case == case_prev .and. abs(z - z_prev) <= 0.0_rk &
                .and. abs(t - t_prev) <= 0.0_rk) then
                val = val_prev
                return
            end if
        end if
        ct = cos(w * t + phi0)
        select case (g_compat_case)
        case (1)
            lam_d = g_d * 8.0_rk * pi * pi
            val = mode_duhamel_cos(lam_d, w, phi0, t) * cos(2.0_rk * pi * x) &
                * sin(2.0_rk * pi * z)
        case (2)
            ! z(1-z) = sum_{odd m} (8 / (m^3 * pi^3)) sin(m*pi*z); subtract static part -> O(m^-7)!
            val = (z * (1.0_rk - z) * (1.0_rk + z - z * z) / (12.0_rk * g_d)) * ct
            do k = 0, 999
                m = 2 * k + 1
                lam_d = g_d * real(m * m, rk) * pi * pi
                im = mode_duhamel_cos(lam_d, w, phi0, t)
                rem = im - ct / lam_d
                val = val + (8.0_rk / (real(m, rk)**3 * pi**3)) * rem * sin(real(m, rk) * pi * z)
            end do
        case default
            ! 1 = sum_{odd m} (4 / (m * pi)) sin(m*pi*z); subtract static z(1-z)/(2d)*ct -> O(m^-5)!
            val = (0.5_rk * z * (1.0_rk - z) / g_d) * ct
            do k = 0, 2499
                m = 2 * k + 1
                lam_d = g_d * real(m * m, rk) * pi * pi
                im = mode_duhamel_cos(lam_d, w, phi0, t)
                rem = im - ct / lam_d
                val = val + (4.0_rk / (real(m, rk) * pi)) * rem * sin(real(m, rk) * pi * z)
            end do
        end select
        if (g_compat_case /= 1) then
            case_prev = g_compat_case
            z_prev = z
            t_prev = t
            val_prev = val
        end if
    end function compat_u_ex

    ! 4. 2D space-varying horizontal-wave + asymmetric wall-curvature source (Experiment II):
    !    f(x,z,t) = cos(15*t + 0.3) * [1 + 0.6*cos(2*pi*(x - t))] * z*(1 - z)*exp(0.8*z)
    real(rk) function asym2d_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = cos(15.0_rk * t + 0.3_rk) * (1.0_rk + 0.6_rk * cos(2.0_rk * pi * (x - t))) &
            * z * (1.0_rk - z) * exp(0.8_rk * z)
    end function asym2d_f_src

    ! 5. Free-evolution source-free 2D Fisher-KPP initial condition & zero source (Experiment III):
    real(rk) function fisher_u0_only(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        if (abs(t) > 0.0_rk) error stop 'fisher_u0_only called at t /= 0'
        val = sin(pi * z) * (0.8_rk + 0.4_rk * cos(2.0_rk * pi * x))
    end function fisher_u0_only

    real(rk) function zero_g_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = 0.0_rk * (x + z + t)
    end function zero_g_src

    ! Common periodic+Dirichlet forced benchmark field:
    !   u_bench(x,z,t) = (1 + 0.25*sin(18*t)) * cos^4(pi*(x-0.375))
    !                    * (sin(2*pi*z) + 0.25*sin(4*pi*z))
    ! Both u_bench and f_bench are resolved to <1e-13 on L5 (1024 leaves) AND satisfy
    ! both periodic and zero-Dirichlet BCs, giving an exact 1x1 unit-cell FGT baseline.
    real(rk) function bench_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: env_x
        env_x = cos(pi * (x - 0.375_rk))**4
        val = (1.0_rk + 0.25_rk * sin(18.0_rk * t)) * env_x &
            * (sin(2.0_rk * pi * z) + 0.25_rk * sin(4.0_rk * pi * z))
    end function bench_u_ex

    real(rk) function bench_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: th, c, s, env_x, env_xx, gt, dg, sz, szz
        th = pi * (x - 0.375_rk)
        c = cos(th)
        s = sin(th)
        env_x = c**4
        env_xx = pi * pi * (12.0_rk * (c**2) * (s**2) - 4.0_rk * (c**4))
        gt = 1.0_rk + 0.25_rk * sin(18.0_rk * t)
        dg = 4.5_rk * cos(18.0_rk * t)
        sz = sin(2.0_rk * pi * z) + 0.25_rk * sin(4.0_rk * pi * z)
        szz = -4.0_rk * pi * pi * sin(2.0_rk * pi * z) &
            - 4.0_rk * pi * pi * sin(4.0_rk * pi * z)
        val = dg * env_x * sz - g_d * gt * (env_xx * sz + env_x * szz)
    end function bench_f_src

    real(rk) function poly77_fun(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = (x**7 - 0.5_rk * x**4 + 0.3_rk * x + 0.1_rk) &
            * (z**7 - 0.8_rk * z**5 + 0.2_rk * z**2 - 0.05_rk) + 0.0_rk * t
    end function poly77_fun

    real(rk) function asym_fun(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = exp(3.0_rk * x) * sin(5.0_rk * z) + 0.0_rk * t
    end function asym_fun

    real(rk) function twin_a_fun(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = 0.02_rk * exp(-((x - 0.12_rk)**2 + (z - 0.18_rk)**2) / 0.03_rk**2) &
            + 1.0_rk * exp(-((x - 0.83_rk)**2 + (z - 0.79_rk)**2) / 0.03_rk**2) + 0.0_rk * t
    end function twin_a_fun

    real(rk) function twin_b_fun(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = twin_a_fun(1.0_rk - x, 1.0_rk - z, t)
    end function twin_b_fun

    real(rk) function gap_spike_fun(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = exp(-((x - 0.0625_rk)**2 + (z - 0.0625_rk)**2) / 0.008_rk**2) + 0.0_rk * t
    end function gap_spike_fun

    real(rk) function neg_four_fun(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = -4.0_rk + 0.0_rk * (x + z + t)
    end function neg_four_fun

    real(rk) function compatible_mode(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = sin(2*pi*x) * sin(pi*z)
    end function compatible_mode

    subroutine check_limits()
        type(pfield) :: f, mode, a, b
        type(solver_cfg) :: cfg
        type(step_stats) :: st, total
        type(adapt_dt_cfg) :: dt
        type(dt_trace_entry), allocatable :: trace(:)
        integer :: status, nac, nrej
        integer(int64) :: misses

        call field_uniform(neg_four_fun, 0._rk, 2, f)
        call field_uniform(compatible_mode, 0._rk, 4, mode)
        cfg = solver_cfg(d=.7_rk, max_lev=3, extra_levels=1)
        if (cfg%clamp_at_max_lev) error stop 'expected strict solver defaults'
        call apply_moi_fgt(f, 1.e-5_rk, cfg, a, st, status)
        if (status /= ADAPTIVE_CAPACITY .or. st%fgt_attempts /= 1 .or. st%fgt_retries /= 0) &
            error stop 'single strict cap'
        call apply_moi_fgt_pair(f, f, 1.e-5_rk, cfg, a, b, st, status)
        if (status /= ADAPTIVE_CAPACITY .or. st%fgt_attempts /= 2 .or. st%fgt_clamped /= 0) &
            error stop 'pair strict cap'
        cfg%clamp_at_max_lev = .true.
        cfg%extra_levels = 0
        call apply_moi_fgt(f, 1.e-5_rk, cfg, a, st, status)
        if (status /= 0 .or. st%fgt_retries /= 1 .or. st%fgt_clamped /= 1) error stop 'retry and clamp'
        call accum_stats(total, st)

        ! The FGT tail alone can miss a layer thinner than the wall-node gap.
        st = step_stats()
        cfg = solver_cfg(d=1._rk, max_lev=7, extra_levels=1)
        call apply_moi_fgt(f, 1.e-8_rk, cfg, a, st, status)
        if (status /= ADAPTIVE_CAPACITY .or. st%fgt_underresolved < 1 .or. st%fgt_retries /= 1) &
            error stop 'missed thin wall layer'
        misses = st%fgt_underresolved
        call apply_moi_fgt_pair(mode, f, 1.e-8_rk, cfg, a, b, st, status)
        if (status /= ADAPTIVE_CAPACITY .or. st%fgt_underresolved <= misses .or. st%fgt_retries /= 2) &
            error stop 'second channel thin wall layer'
        call apply_moi_fgt(mode, 1.e-8_rk, cfg, a, st, status)
        if (status /= 0) error stop 'false positive compatible mode'
        misses = total%fgt_underresolved + st%fgt_underresolved
        call accum_stats(total, st)
        if (total%fgt_clamped /= 1 .or. total%fgt_retries /= 1 + st%fgt_retries .or. &
            total%fgt_underresolved /= misses) error stop 'FGT counter accumulation'

        ! The kernel can now refine a wall miss all the way to the requested cap.
        cfg%clamp_at_max_lev = .true.
        st = step_stats()
        call apply_moi_fgt(f, 1.e-8_rk, cfg, a, st, status)
        if (status /= 0 .or. st%fgt_clamped /= 1 .or. st%fgt_underresolved < 1 .or. st%fgt_retries /= 1) &
            error stop 'single thin wall clamp'
        misses = st%fgt_underresolved
        call apply_moi_fgt_pair(mode, f, 1.e-8_rk, cfg, a, b, st, status)
        if (status /= 0 .or. st%fgt_clamped /= 2 .or. st%fgt_underresolved <= misses .or. st%fgt_retries /= 2) &
            error stop 'pair thin wall clamp'

        cfg%clamp_at_max_lev = .false.
        cfg%d = .7_rk
        dt = adapt_dt_cfg(atol=1.e-9_rk, rtol=1.e-9_rk, dt_init=.01_rk, dt_min=.01_rk, dt_max=.01_rk)
        call solve_forced_adaptive_dt(zero_g_src, compatible_mode, .01_rk, METH_SIMPSON, cfg, dt, &
                                      a, st, nac, nrej, trace, status)
        if (status /= DT_UNATTAINABLE .or. nac /= 0 .or. nrej /= 1) error stop 'dt_min over tolerance'
        if (trace(1)%accepted .or. trace(1)%r_n <= 1 .or. maxval(abs(a%val)) > 0) error stop 'rejected step committed'
        if (.not. trace(1)%estimate_valid .or. trace(1)%status /= status .or. st%nleaf_out /= tree_nleaves(a%tr)) &
            error stop 'lost rejected trial diagnostics'
        call solve_forced_adaptive_dt(zero_g_src, compatible_mode, .011_rk, METH_SIMPSON, cfg, dt, &
                                      a, st, nac, nrej, trace, status)
        if (status /= DT_UNATTAINABLE .or. size(trace) /= 0) error stop 'impossible final time'
        dt%atol = 1._rk
        dt%dt_min = .004_rk
        call solve_forced_adaptive_dt(zero_g_src, compatible_mode, .011_rk, METH_SIMPSON, cfg, dt, &
                                      a, st, nac, nrej, trace, status)
        if (status /= 0 .or. nac /= 2 .or. nrej /= 0) error stop 'feasible final time'
        if (minval(trace%dt) < dt%dt_min .or. maxval(trace%dt) > dt%dt_max .or. &
            abs(sum(trace%dt) - .011_rk) > 1.e-15_rk) error stop 'tail step bounds'
        call check_solver_guards()
        call check_history_and_failures()
        call check_capped_reactions_and_seams()
        write(*,'(a)') 'CHECK_FORCED_LIMITS_OK'
    end subroutine check_limits

    real(rk) function half_state(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = 0.5_rk + 0._rk*(x + z + t)
    end function half_state

    real(rk) function balancing_source(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = -0.25_rk + 0._rk*(x + z + t)
    end function balancing_source

    real(rk) function large_ramp(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = 3.2e32_rk*t + 0._rk*(x + z)
    end function large_ramp

    real(rk) function vertex_peak(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = exp(-((x - 0.5_rk)**2 + (z - 0.5_rk)**2) / 1.e-10_rk) + 0._rk*t
    end function vertex_peak

    real(rk) function off_grid_peak(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = exp(-((x - 0.319_rk)**2 + (z - 0.523_rk)**2) / 1.e-12_rk) + 0._rk*t
    end function off_grid_peak

    subroutine check_history_and_failures()
        use forced_wall_bl, only: bl_hist
        type(solver_cfg) :: cfg
        type(pfield) :: empty, zero, u, v
        type(fgt_history) :: hist
        type(bl_hist) :: wall, trial
        type(step_stats) :: st, last
        type(dt_trace_entry), allocatable :: trace(:)
        type(adapt_dt_cfg) :: ctl
        real(rk) :: am(0:3), ab(4), w(2), ms, val
        integer :: status, n_acc, n_rej, i
        logical :: ok, has_ab

        call adams_weights_var(2, 2.e-12_rk, 1.e-12_rk, 1, [0._rk], am, ab, has_ab, ok)
        if (ok) error stop 'inconsistent short Adams step'
        call adams_weights_var(2, 2.e-18_rk, 1.e-18_rk, 2, [1.e-18_rk,0._rk], am, ab, has_ab, ok)
        if (.not. ok .or. .not. has_ab .or. maxval(abs(am(:1)-.5_rk)) > 1.e-14_rk) error stop 'small Adams step'
        call lagrange_extrap_weights(2, 2.e-18_rk, [1.e-18_rk,0._rk], w, ok)
        if (.not. ok .or. maxval(abs(w-[2._rk,-1._rk])) > 1.e-14_rk) error stop 'small Lagrange step'
        call lagrange_extrap_weights(2, 1._rk, [0._rk,0._rk], w, ok)
        if (ok) error stop 'duplicate extrapolation nodes'
        ms = 0._rk
        cfg = solver_cfg(max_lev=2)
        call build_source_field(vertex_peak, 0._rk, cfg, u, ms, status)
        if (status /= ADAPTIVE_CAPACITY) error stop 'unseen common vertex'
        cfg%probes = reshape([.319_rk,.523_rk],[2,1])
        call build_source_field(off_grid_peak, 0._rk, cfg, u, ms, status)
        if (status /= ADAPTIVE_CAPACITY) error stop 'unseen supplied feature'

        cfg = solver_cfg(uniform_lev=2, max_lev=2)
        call field_uniform(zero_g_src, 0._rk, 2, zero)
        call apply_moi_fgt(empty, .01_rk, cfg, u, st, status)
        if (status == 0 .or. st%fgt_attempts /= 0) error stop 'empty FGT field'
        call apply_moi_fgt_pair(zero, empty, .01_rk, cfg, u, v, st, status)
        if (status == 0 .or. st%fgt_attempts /= 0) error stop 'empty FGT second channel'
        call step_single_quad(zero, zero_g_src, 1._rk, spacing(1._rk), METH_SIMPSON, cfg, u, st, status)
        if (status == 0 .or. st%fgt_attempts /= 0) error stop 'collapsed quadrature nodes'
        hist%count = 1
        call step_multistep_eam(zero, hist, zero_g_src, 0._rk, .125_rk, 2, cfg, u, st, status)
        if (status == 0 .or. st%fgt_attempts /= 0) error stop 'unallocated history'
        hist%f_old(1) = zero
        do i = 1, 2
            call set_legacy_timeslice(i == 2)
            call step_multistep_eam(zero, hist, zero_g_src, 0._rk, .125_rk, 2, cfg, u, st, status, &
                wall_hist=wall, commit_hist=.false., trial_wall_out=trial)
            if (status /= 0 .or. wall%count /= 0 .or. hist%count /= 1 .or. trial%count /= 2) &
                error stop 'uncommitted wall history'
        end do
        call set_legacy_timeslice(.false.)

        ! An insufficient extension capacity cannot be fixed by reducing dt.
        cfg%max_ext_boxes = 5
        ctl = adapt_dt_cfg(dt_init=.01_rk, dt_max=.01_rk, dt_min=.001_rk)
        call solve_forced_adaptive_dt(zero_g_src, zero_g_src, .02_rk, METH_SIMPSON, cfg, ctl, &
            u, st, n_acc, n_rej, trace, status)
        if (status /= ADAPTIVE_CAPACITY .or. n_acc /= 0 .or. n_rej /= 1) error stop 'spatial failure remapped'
        if (size(trace) /= 1 .or. st%fgt_calls /= 0 .or. st%fgt_attempts /= 1) error stop 'preflight accounting'
        if (trace(1)%estimate_valid .or. trace(1)%status /= status .or. st%nleaf_out /= tree_nleaves(u%tr)) &
            error stop 'lost spatial failure diagnostics'

        cfg = solver_cfg(route=UNIT_PERIODIC, wall_bl_corr=.false., eps_fgt=1.e-12_rk)
        call solve_forced_semilinear(half_state, balancing_source, 1._rk, .25_rk, 1, 2, &
            SEMI_IMPLICIT_PT, cfg, u, st, last, status)
        if (status /= 0 .or. st%reaction_underresolved /= 0) error stop 'reaction cancellation'
        if (abs(field_eval_pt(u,.5_rk,.5_rk)-.5_rk) > 1.e-9_rk) error stop 'nonzero equilibrium'
        call solve_forced_semilinear(zero_g_src, large_ramp, 8.e-31_rk, .25_rk, 1, 2, &
            SEMI_IMPLICIT_PT, cfg, u, st, last, status)
        if (status /= 0) error stop 'small coefficient solve'
        val = field_eval_pt(u,.5_rk,.5_rk) / 1.e31_rk
        if (abs(val * (1._rk + val) - 1._rk) > 1.e-11_rk) error stop 'large RHS dropped nonlinear term'
    end subroutine check_history_and_failures

    real(rk) function repeated_t4(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: xi
        xi = 2._rk*modulo(4._rk*z,1._rk)-1._rk
        val = 4._rk*xi**2*(1._rk-xi**2)
    end function repeated_t4

    real(rk) function ramp_t4(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = t*repeated_t4(x,z,t)
    end function ramp_t4

    real(rk) function odd_wall_ramp(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: xi
        xi = 2._rk*modulo(4._rk*x,1._rk)-1._rk
        val = t*xi*(1._rk-xi**2)**3
    end function odd_wall_ramp

    real(rk) function bottom_strip(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: a
        a = min(1._rk,8._rk*z)
        val = (a*(1._rk-a))**2
    end function bottom_strip

    subroutine check_capped_reactions_and_seams()
        type(pfield) :: a, b
        type(solver_cfg) :: cfg
        type(step_stats) :: total, last
        real(rk) :: ms, am(0:3), ab(4), times(3)
        integer :: status, lev
        logical :: has_ab, ok

        times = [3._rk,2._rk,1._rk]
        call adams_weights_var(4, 4._rk, 1._rk, 3, times(:2), am, ab, has_ab, ok)
        if (ok .or. has_ab) error stop 'short AM history accepted'
        call adams_weights_var(4, 4._rk, 1._rk, 3, times, am, ab, has_ab, ok)
        if (.not. ok .or. has_ab) error stop 'valid AM-only history rejected'

        ! The degree-four state is resolved, but its logistic product aliases to
        ! a constant at all eight roots. Reject before committing the history.
        do lev = 0, 2, 2
            cfg = solver_cfg(max_lev=2, uniform_lev=lev, tol_tree=1.e-8_rk, wall_bl_corr=.false.)
            if (lev > 0) cfg%tol_tree = 0._rk  ! fixed mesh uses eps_fgt for alias checks
            call solve_forced_semilinear(repeated_t4, zero_g_src, 1._rk, .2_rk, 1, 2, &
                SEMI_IMPLICIT_PT, cfg, a, total, last, status)
            if (status /= ADAPTIVE_CAPACITY .or. total%reaction_underresolved /= 1 .or. &
                total%fgt_calls /= 0) error stop 'capped explicit reaction'

            ! Here the first nonzero field is the right endpoint of the implicit solve.
            call solve_forced_semilinear(zero_g_src, ramp_t4, 1._rk, .2_rk, 1, 2, &
                SEMI_IMPLICIT_PT, cfg, a, total, last, status)
            if (status /= ADAPTIVE_CAPACITY .or. total%reaction_underresolved /= 1 .or. &
                last%reaction_underresolved /= 1) error stop 'capped implicit reaction'
            cfg%clamp_at_max_lev = .true.
            call solve_forced_semilinear(zero_g_src, ramp_t4, 1._rk, .2_rk, 1, 2, &
                SEMI_IMPLICIT_PT, cfg, a, total, last, status)
            if (status /= 0 .or. total%reaction_underresolved < 2) error stop 'unreported reaction clamp'
        end do

        cfg = solver_cfg(max_lev=2, d=1.e-8_rk, tol_tree=1.e-8_rk, eps_fgt=1.e-8_rk)
        call solve_forced_linear(zero_g_src, odd_wall_ramp, .01_rk, 1, METH_TRAP, cfg, a, total, last, status)
        if (status /= ADAPTIVE_CAPACITY .or. total%wall_underresolved /= 1) error stop 'odd thin wall layer'

        ! Resolving only the lower strip requires balancing the top row across z=0.
        ms = 0._rk
        cfg = solver_cfg(min_lev=1, max_lev=3, route=UNIT_PERIODIC, wall_bl_corr=.false., tol_tree=1.e-8_rk)
        call build_source_field(bottom_strip, 0._rk, cfg, a, ms, status)
        if (status /= 0) error stop 'periodic strip build'
        if (.not. tree_valid(a%tr, periodic_z=.true.)) error stop 'periodic source balance'
        call field_coarsen(a, cfg%tol_tree, cfg%min_lev, b, status, periodic_z=.true.)
        if (status /= 0) error stop 'periodic strip coarsening'
        if (.not. tree_valid(b%tr, periodic_z=.true.)) error stop 'periodic coarsening balance'
    end subroutine check_capped_reactions_and_seams

    real(rk) function ramp_source(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = t + 0.0_rk * (x + z)
    end function ramp_source

    subroutine check_solver_guards()
        type(pfield) :: a, b
        type(solver_cfg) :: cfg
        type(step_stats) :: total, last, total_v, last_v
        integer :: status, k, order, n
        real(rk) :: ms, dt(5)

        ms = 0.0_rk
        cfg = solver_cfg(route=UNIT_PERIODIC)
        call solve_forced_linear(compat_u0, ramp_source, 0.125_rk, 1, METH_TRAP, cfg, a, total, last, status)
        if (status == 0 .or. total%fgt_calls /= 0) error stop 'mixed periodic and Dirichlet boundaries'
        cfg%wall_bl_corr = .false.
        call build_source_field(compat_u0, 0._rk, cfg, a, ms, status)
        if (status /= 0) error stop 'periodic setup without wall correction'

        cfg = solver_cfg(max_lev=18, uniform_lev=14)
        call build_source_field(compat_u0, 0._rk, cfg, a, ms, status)
        if (status == 0 .or. allocated(a%val)) error stop 'unsupported uniform level'
        call field_uniform(compat_u0, 0._rk, 15, a, status)
        if (status == 0 .or. allocated(a%val)) error stop 'overflowing uniform level'
        cfg = solver_cfg(uniform_lev=2, max_phys_boxes=20)
        call build_source_field(compat_u0, 0._rk, cfg, a, ms, status)
        if (status /= ADAPTIVE_CAPACITY .or. allocated(a%val)) error stop 'uniform capacity'
        cfg%max_phys_boxes = 21
        call build_source_field(compat_u0, 0._rk, cfg, a, ms, status)
        if (status /= 0 .or. a%tr%nbox /= 21) error stop 'exact uniform capacity'
        cfg%tol_tree = 0.0_rk
        call solve_forced_linear(compat_u0, ramp_source, 1.e-4_rk, 1, METH_TRAP, cfg, a, total, last, status)
        if (status == 0 .or. total%fgt_calls /= 0) error stop 'wall resolution check disabled'

        cfg = solver_cfg(max_lev=2, tol_tree=1.e-12_rk)
        call solve_forced_linear(compatible_mode, zero_g_src, 0.125_rk, 1, METH_TRAP, cfg, a, total, last, status)
        if (status /= ADAPTIVE_CAPACITY .or. total%source_underresolved /= 1) error stop 'strict source cap'
        cfg%clamp_at_max_lev = .true.
        call build_source_field(compatible_mode, 0._rk, cfg, a, ms, status, total%source_underresolved)
        if (status /= 0 .or. total%source_underresolved /= 2) error stop 'reported source clamp'

        ! The propagated left endpoint is exactly zero. Only the wall correction
        ! for the time-dependent right endpoint can produce a thin layer.
        cfg = solver_cfg(max_lev=2, uniform_lev=2, tol_tree=1.e-8_rk, eps_fgt=1.e-8_rk)
        call solve_forced_linear(compat_u0, ramp_source, 1.e-4_rk, 1, METH_TRAP, cfg, a, total, last, status)
        if (status /= ADAPTIVE_CAPACITY .or. total%wall_underresolved /= 1) error stop 'strict wall cap'
        cfg%clamp_at_max_lev = .true.
        call solve_forced_linear(compat_u0, ramp_source, 1.e-4_rk, 1, METH_TRAP, cfg, a, total, last, status)
        if (status /= 0 .or. total%wall_underresolved /= 1) error stop 'reported wall clamp'

        ! A = gamma * dt / 2 is exactly 1 or 2, with and without wall corrections.
        cfg = solver_cfg()
        do k = 1, 4
            cfg%wall_bl_corr = k <= 2
            call solve_forced_semilinear(compat_u0, zero_g_src, 16._rk * (1 + mod(k-1,2)), 0.125_rk, 1, &
                2, SEMI_IMPLICIT_PT, cfg, a, total, last, status)
            if (status /= 0) error stop 'zero AM2 solve'
            if (maxval(abs(a%val)) > 0._rk) error stop 'zero AM2 equilibrium'
        end do

        cfg = solver_cfg(eps_fgt=1.e-7_rk, tol_tree=1.e-7_rk, extra_levels=5, wall_bl_corr=.false.)
        dt = 0.03125_rk
        do order = 2, 4, 2
            n = order + 1
            call solve_forced_semilinear(compat_u0, audit_branch_g, 1._rk, n*dt(1), n, &
                order, SEMI_PC_AB_AM, cfg, a, total, last, status)
            if (status /= 0 .or. last%fgt_calls /= order) error stop 'fixed AB-AM call count'
            call solve_forced_semilinear_varstep(compat_u0, audit_branch_g, 1._rk, n, dt(:n), &
                order, SEMI_PC_AB_AM, cfg, b, total_v, last_v, status)
            if (status /= 0 .or. last_v%fgt_calls /= order) error stop 'variable AB-AM call count'
            if (total%fgt_calls /= total_v%fgt_calls .or. a%tr%nbox /= b%tr%nbox) error stop 'AB-AM work'
            if (maxval(abs(a%val - b%val)) > 1.e-13_rk) error stop 'AB-AM state mismatch'
        end do
    end subroutine check_solver_guards

    ! =========================================================================
    ! Binary dump helper for quadtree mesh + field visualization
    ! =========================================================================
    subroutine dump_pfield(path, fld)
        character(len=*), intent(in) :: path
        type(pfield), intent(in) :: fld
        integer :: u_io, b
        open(newunit=u_io, file=trim(path), access='stream', form='unformatted', &
            status='replace')
        do b = 1, fld%tr%nbox
            if (fld%tr%child(1, b) /= 0) cycle
            write(u_io) fld%tr%level(b), fld%tr%icol(b), fld%tr%irow(b), fld%val(:, b)
        end do
        close(u_io)
    end subroutine dump_pfield

    ! =========================================================================
    ! Quad-precision (real128) unit tests for i^n erfc, moments mu_{k,q}, and L=18 derivatives
    ! =========================================================================
    subroutine gl16_nodes_qp(xg, wg)
        real(qp), intent(out) :: xg(16), wg(16)
        ! 16-point Gauss-Legendre on [-1, 1] via Newton in real128 (~34 digits).
        real(qp), parameter :: pi_q = 4.0_qp * atan(1.0_qp)
        real(qp) :: x, p0, p1, p2, dp
        integer :: i, it, k
        do i = 1, 8
            x = -cos(pi_q * (real(i, qp) - 0.25_qp) / 16.5_qp)
            do it = 1, 8
                p0 = 1.0_qp
                p1 = x
                do k = 2, 16
                    p2 = (real(2 * k - 1, qp) * x * p1 - real(k - 1, qp) * p0) / real(k, qp)
                    p0 = p1
                    p1 = p2
                end do
                dp = 16.0_qp * (x * p1 - p0) / (x * x - 1.0_qp)
                x = x - p1 / dp
            end do
            xg(i) = x
            xg(17 - i) = -x
            wg(i) = 2.0_qp / ((1.0_qp - x * x) * dp * dp)
            wg(17 - i) = wg(i)
        end do
    end subroutine gl16_nodes_qp

    real(qp) function ierfc_quad_qp(n, xi_q, xg, wg) result(res)
        integer, intent(in) :: n
        real(qp), intent(in) :: xi_q
        real(qp), intent(in) :: xg(16), wg(16)
        real(qp), parameter :: pi_q = 4.0_qp * atan(1.0_qp)
        real(qp) :: a, b, mid, hw, u, nf_q, acc
        integer :: isub, j, k

        if (xi_q > 12.0_qp) then
            res = 0.0_qp
            return
        end if
        nf_q = 1.0_qp
        do k = 2, n
            nf_q = nf_q * real(k, qp)
        end do
        ! Composite 32-subinterval 16-pt Gauss-Legendre on u in [0, 12] in real128!
        acc = 0.0_qp
        do isub = 1, 32
            a = 12.0_qp * real(isub - 1, qp) / 32.0_qp
            b = 12.0_qp * real(isub, qp) / 32.0_qp
            mid = 0.5_qp * (a + b)
            hw = 0.5_qp * (b - a)
            do j = 1, 16
                u = mid + hw * xg(j)
                acc = acc + hw * wg(j) * ((u**n) / nf_q) * exp(-((xi_q + u)**2))
            end do
        end do
        res = (2.0_qp / sqrt(pi_q)) * acc
    end function ierfc_quad_qp

    subroutine selftest_wall_bl_math()
        real(rk), parameter :: tol_qp = merge(1.0e-14_rk, 5.0e-13_rk, &
            precision(1.0_qp) > precision(1.0_rk))
        real(qp) :: xg(16), wg(16), ref_q, mu_q, mid, hw, u_q, s_q, xi_s, u_brk(0:24), xi_h_q
        real(rk) :: vals(0:14), xi, ae, re, max_ae, max_re, max_mu_err
        real(rk) :: zetas(6), d_t, h_t, mu_num, c_wall(0:3, 0:1)
        real(rk) :: ex_c0(0:3), ex_c1(0:3), x8(8), z8(8)
        type(pfield) :: f_deep
        integer :: i, n, iz, k, q, isub, j, lev, b_cur, b

        call bl_init()
        call gl16_nodes_qp(xg, wg)

        ! 1. Verify ierfc_vec(0..14, xi) on xi in [0, 6] vs real128 numerical integration.
        max_ae = 0.0_rk
        max_re = 0.0_rk
        do i = 0, 120
            xi = 6.0_rk * real(i, rk) / 120.0_rk
            call ierfc_vec(14, xi, vals)
            do n = 0, 14
                ref_q = ierfc_quad_qp(n, real(xi, qp), xg, wg)
                ae = abs(vals(n) - real(ref_q, rk))
                max_ae = max(max_ae, ae)
                if (ref_q > 1.0e-25_qp) then
                    re = real(abs(real(vals(n), qp) - ref_q) / ref_q, rk)
                    max_re = max(max_re, re)
                end if
            end do
        end do
        write(*, '(a,es10.3,a,es10.3)') 'IERFC_QUAD128_OK max_abs=', max_ae, &
            ' max_rel=', max_re
        if (max_ae >= tol_qp .or. max_re >= tol_qp) stop 31

        ! 2. Verify closed-form moment bl_moment_mu(k, q, zeta, d, h) vs real128 quadrature.
        zetas = [0.0_rk, 1.0e-4_rk, 0.01_rk, 0.05_rk, 0.15_rk, 0.30_rk]
        d_t = 0.2_rk
        h_t = 0.025_rk
        max_mu_err = 0.0_rk
        do iz = 1, 6
            xi_h_q = real(zetas(iz), qp) / sqrt(4.0_qp * real(d_t, qp) * real(h_t, qp))
            u_brk(0) = max(0.0_qp, xi_h_q / 12.0_qp)
            do isub = 1, 24
                u_brk(isub) = u_brk(0) + (1.0_qp - u_brk(0)) * ((real(isub, qp) / 24.0_qp)**4)
            end do
            do k = 0, 5
                do q = 0, 5 - k
                    mu_num = bl_moment_mu(k, q, zetas(iz), d_t, h_t)
                    ! Graded real128 Gauss-Legendre resolving u ~ xi_h transition to <1e-30.
                    mu_q = 0.0_qp
                    do isub = 1, 24
                        mid = 0.5_qp * (u_brk(isub - 1) + u_brk(isub))
                        hw = 0.5_qp * (u_brk(isub) - u_brk(isub - 1))
                        if (hw <= 0.0_qp) cycle
                        do j = 1, 16
                            u_q = mid + hw * xg(j)
                            s_q = real(h_t, qp) * u_q * u_q
                            xi_s = real(zetas(iz), qp) / sqrt(4.0_qp * real(d_t, qp) * s_q)
                            ref_q = ierfc_quad_qp(2 * k, xi_s, xg, wg)
                            mu_q = mu_q + hw * wg(j) * (2.0_qp * real(h_t, qp) * u_q) &
                                * (s_q**q) * ((4.0_qp * s_q)**k) * ref_q
                        end do
                    end do
                    max_mu_err = max(max_mu_err, abs(mu_num - real(mu_q, rk)))
                end do
            end do
        end do
        write(*, '(a,es10.3)') 'MOMENT_MU_QUAD128_OK max_err=', max_mu_err
        if (max_mu_err >= tol_qp) stop 32

        ! 3. Deep L=18 quadtree wall derivative conditioning test (w_wall = 2^-18 = 3.81e-6).
        call field_uniform(asym2d_f_src, 0.0_rk, 4, f_deep)
        f_deep%tr%hard_cap = f_deep%tr%nbox + 128
        b_cur = tree_leaf_at(f_deep%tr, 1.0e-8_rk, 1.0e-8_rk)
        do lev = 4, 17
            call tree_split(f_deep%tr, b_cur)
            b_cur = f_deep%tr%child(1, b_cur)
        end do
        deallocate(f_deep%val)
        allocate(f_deep%val(64, f_deep%tr%nbox))
        f_deep%val = 0.0_rk
        do b = 1, f_deep%tr%nbox
            if (f_deep%tr%child(1, b) /= 0) cycle
            call box_nodes(f_deep%tr, b, x8, z8)
            do j = 1, 8
                do i = 1, 8
                    f_deep%val(i + 8 * (j - 1), b) = z8(j) * (1.0_rk - z8(j)) * exp(0.8_rk * z8(j))
                end do
            end do
        end do
        call bl_extract_wall_derivs_pt(f_deep, 0.5_rk * (0.5_rk**18), 0.2_rk, 0.01_rk, 3, c_wall)
        ! Exact derivatives of g(z) = (z - z^2)*exp(a*z), a = 0.8:
        ! At z=0: g^(n)(0) = n * a^(n-1) - n*(n-1) * a^(n-2)
        ex_c0 = [0.0_rk, 2.0_rk * 0.8_rk - 2.0_rk, &
            4.0_rk * (0.8_rk**3) - 12.0_rk * (0.8_rk**2), &
            6.0_rk * (0.8_rk**5) - 30.0_rk * (0.8_rk**4)]
        ! At z=1: let z = 1 + u => (1+u)*(-u)*exp(a)*exp(a*u) = (-u - u^2)*exp(a)*exp(a*u)
        ! => g^(n)(1) = exp(a) * (-n * a^(n-1) - n*(n-1) * a^(n-2))
        ex_c1 = exp(0.8_rk) * [0.0_rk, -2.0_rk * 0.8_rk - 2.0_rk, &
            -4.0_rk * (0.8_rk**3) - 12.0_rk * (0.8_rk**2), &
            -6.0_rk * (0.8_rk**5) - 30.0_rk * (0.8_rk**4)]
        max_ae = max(abs(c_wall(0, 0) - ex_c0(0)), abs(c_wall(1, 0) - ex_c0(1)), &
            abs(c_wall(2, 0) - ex_c0(2)) / abs(ex_c0(2)), &
            abs(c_wall(1, 1) - ex_c1(1)) / abs(ex_c1(1)), &
            abs(c_wall(2, 1) - ex_c1(2)) / abs(ex_c1(2)))
        write(*, '(a,es10.3)') 'DEEP_L18_DERIV_OK rel_err=', max_ae
        if (max_ae > 1.0e-7_rk) stop 33
    end subroutine selftest_wall_bl_math

    real(rk) function audit_hiwave_f(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = cos(15.0_rk * t + 0.3_rk) * cos(8.0_rk * pi * x) * cos(6.0_rk * pi * z)
    end function audit_hiwave_f

    real(rk) function audit_spot_f(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: sig = 0.008_rk, x0 = 0.37_rk
        real(rk) :: dx
        dx = x - x0 - nint(x - x0)
        val = cos(12.0_rk * t + 0.2_rk) * exp(-(dx * dx) / (sig * sig)) * (1.0_rk + 4.0_rk * z * z)
    end function audit_spot_f

    real(rk) function audit_bub_u0(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: xi, ze
        val = 0.0_rk * t
        if (x > 0.25_rk .and. x < 0.5_rk .and. z > 0.25_rk .and. z < 0.5_rk) then
            xi = 8.0_rk * (x - 0.375_rk)
            ze = 8.0_rk * (z - 0.375_rk)
            val = ((1.0_rk - xi * xi)**3) * ((1.0_rk - ze * ze)**3)
        end if
    end function audit_bub_u0

    real(rk) function audit_branch_g(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = 0.05_rk * sin(pi * z) + 0.0_rk * (x + t)
    end function audit_branch_g

    subroutine selftest_adversarial_audit()
        type(solver_cfg) :: cfg
        type(pfield) :: u0_f, u1_c, u1_f, u_ref, u_co
        type(step_stats) :: st, tot_st, step_st
        type(bl_slice) :: sl
        real(rk) :: e_c, e_f, w_res, s_res, e_l2, dummy_ms, ord_gl3, ord_gl2
        real(rk) :: c2_ex, c2_err, c4_ex, c4_err, x_pt, val_mid
        integer :: status, b, i, nbx, ix
        real(rk) :: d_save
        integer :: case_save

        d_save = g_d
        case_save = g_compat_case

        ! (A) Standalone step_single_quad local order under Case 3 non-zero wall trace & weak damping
        g_d = 0.01_rk
        g_compat_case = 3
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%uniform_lev = 0
        cfg%min_lev = 4
        cfg%max_lev = 10
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144
        cfg%wall_bl_corr = .true.
        dummy_ms = 0.0_rk
        call build_source_field(compat_u0, 0.0_rk, cfg, u0_f, dummy_ms, status)
        if (status /= 0) stop 51

        call step_single_quad(u0_f, compat_f_src, 0.0_rk, 0.04_rk, METH_GL3, cfg, u1_c, st, status)
        if (status /= 0) stop 52
        call field_error_grid(u1_c, compat_u_ex, 0.04_rk, 33, 513, e_c, e_l2, w_res, s_res)
        call step_single_quad(u0_f, compat_f_src, 0.0_rk, 0.02_rk, METH_GL3, cfg, u1_f, st, status)
        if (status /= 0) stop 53
        call field_error_grid(u1_f, compat_u_ex, 0.02_rk, 33, 513, e_f, e_l2, w_res, s_res)
        ord_gl3 = log(e_c / e_f) / log(2.0_rk)

        call step_single_quad(u0_f, compat_f_src, 0.0_rk, 0.04_rk, METH_GL2, cfg, u1_c, st, status)
        if (status /= 0) stop 54
        call field_error_grid(u1_c, compat_u_ex, 0.04_rk, 33, 513, e_c, e_l2, w_res, s_res)
        call step_single_quad(u0_f, compat_f_src, 0.0_rk, 0.02_rk, METH_GL2, cfg, u1_f, st, status)
        if (status /= 0) stop 55
        call field_error_grid(u1_f, compat_u_ex, 0.02_rk, 33, 513, e_f, e_l2, w_res, s_res)
        ord_gl2 = log(e_c / e_f) / log(2.0_rk)
        write(*, '(a,f6.3,a,f6.3)') 'AUDIT_TIMESLICE_OK ord_gl2=', ord_gl2, ' ord_gl3=', ord_gl3
        if (ord_gl2 < 4.55_rk .or. ord_gl3 < 6.20_rk) stop 56

        ! (B) High-wavenumber & narrow near-wall spot (sigma=0.008) 1D trace & normal derivatives
        call bl_extract_slice_fun(audit_hiwave_f, 0.1_rk, 0.15_rk, 0.04_rk, 0, 7, 2, sl)
        c4_ex = ((6.0_rk * pi)**4) * cos(1.8_rk)
        c4_err = 0.0_rk
        nbx = 2**sl%lev_x
        do b = 1, nbx
            do i = 1, nq
                ix = (b - 1) * nq + i
                x_pt = (real(b, rk) - 0.5_rk + 0.5_rk * snode(i)) / real(nbx, rk)
                c4_err = max(c4_err, abs(sl%c(ix, 2, 0) - c4_ex * cos(8.0_rk * pi * x_pt)) / abs(c4_ex))
            end do
        end do
        call bl_extract_slice_fun(audit_spot_f, 0.1_rk, 0.05_rk, 0.02_rk, 0, 9, 1, sl)
        c2_ex = 8.0_rk * cos(1.4_rk)
        c2_err = 0.0_rk
        nbx = 2**sl%lev_x
        do b = 1, nbx
            do i = 1, nq
                ix = (b - 1) * nq + i
                x_pt = (real(b, rk) - 0.5_rk + 0.5_rk * snode(i)) / real(nbx, rk)
                if (abs(x_pt - 0.37_rk) < 0.5_rk / real(nbx, rk)) then
                    c2_err = max(c2_err, abs(sl%c(ix, 1, 0) - &
                        c2_ex * exp(-((x_pt - 0.37_rk)**2) / (0.008_rk**2))) / abs(c2_ex))
                end if
            end do
        end do
        write(*, '(a,es10.3,a,i0,a,es10.3)') 'AUDIT_SPATIAL_OK hiwave_c4_rel=', c4_err, &
            ' spot_lev_x=', sl%lev_x, ' spot_c2_rel=', c2_err
        if (c4_err > 1.0e-8_rk .or. sl%lev_x < 9 .or. c2_err > 1.0e-8_rk) stop 57

        block
            use forced_wall_bl, only: bl_hist, bl_hist_insert, bl_hist_find_slice
            type(bl_hist) :: hist
            type(bl_slice) :: saved
            real(rk), allocatable :: alpha(:,:,:,:)
            logical :: found
            integer :: level
            ! Exact wall derivatives of z^4(1-z)^4 through order four.
            sl%c=0; sl%c(:,2,:)=24; sl%k_max=2; sl%tau=0
            call bl_hist_insert(hist,sl)
            sl%tau=1.e-14_rk
            call bl_hist_insert(hist,sl)
            call bl_hist_find_slice(hist,0._rk,2,0,found,saved)
            if (.not.found.or.saved%tau/=0.or.hist%count/=2) error stop 'distinct wall times'
            call bl_compute_alpha(2,hist%sl(1:2),sl%tau,1._rk,sl%tau,2,level,alpha)
            if (.not.all(abs(alpha(:,2,0,:)-24)<1.e-10_rk)) error stop 'first nonzero fourth derivative'
            print '(a)', 'WALL_CACHE_AND_LEADING_C4_OK'
        end block
        ! (C) Semilinear Chebyshev-root aliasing & physical-branch Newton guard
        cfg%d = 0.02_rk
        cfg%eps_fgt = 1.0e-11_rk
        cfg%tol_tree = 1.0e-11_rk
        cfg%uniform_lev = 0
        cfg%min_lev = 2
        cfg%max_lev = 7
        cfg%extra_levels = 2
        call solve_forced_semilinear(audit_bub_u0, zero_g_src, 10.0_rk, 0.02_rk, 1, &
            2, SEMI_PC_AB_AM, cfg, u_co, tot_st, step_st, status)
        if (status /= 0 .or. step_st%nleaf_out <= 16) stop 58
        cfg%min_lev = 5
        call solve_forced_semilinear(audit_bub_u0, zero_g_src, 10.0_rk, 0.02_rk, 1, &
            2, SEMI_PC_AB_AM, cfg, u_ref, tot_st, step_st, status)
        if (status /= 0) stop 59
        e_f = 0.0_rk
        do i = 0, 64
            do b = 0, 64
                e_f = max(e_f, abs(field_eval_pt(u_co, real(i, rk) / 65.0_rk, real(b, rk) / 64.0_rk) &
                    - field_eval_pt(u_ref, real(i, rk) / 65.0_rk, real(b, rk) / 64.0_rk)))
            end do
        end do

        cfg%d = 0.02_rk
        cfg%min_lev = 3
        cfg%max_lev = 5
        ! Isolate the nonzero positive-Jacobian root from the iterated wall correction.
        cfg%wall_bl_corr = .false.
        call solve_forced_semilinear(compat_u0, audit_branch_g, 24.0_rk, 0.10_rk, 1, &
            2, SEMI_IMPLICIT_PT, cfg, u_co, tot_st, step_st, status)
        if (status /= 0) stop 60
        val_mid = field_eval_pt(u_co, 0.5_rk, 0.5_rk)
        write(*, '(a,es10.3,a,f9.6)') 'AUDIT_SEMILINEAR_OK bub_alias_err=', e_f, &
            ' pos_branch_u=', val_mid
        if (e_f > 1.0e-7_rk .or. val_mid < 0.18_rk) stop 61

        g_d = d_save
        g_compat_case = case_save
    end subroutine selftest_adversarial_audit

    ! =========================================================================
    ! Subcommand 1: selftest (Tree algebra + Exact degree-m Duhamel integrand)
    ! =========================================================================
    subroutine run_selftest()
        type(pfield) :: f_coarse, f_fine, f_sum, f_coarsened, u_end
        type(pfield) :: f_asym, f_ta, f_tb, f_spike, f_cap
        type(solver_cfg) :: cfg, cfg_cap
        type(step_stats) :: tot_st, step_st
        real(rk) :: e_inf, e_l2, w_res, s_res
        integer :: status, k
        integer, parameter :: degs(6) = [1, 1, 2, 3, 3, 5]
        integer, parameter :: meths(6) = [METH_TRAP, METH_GL1, METH_EAM3, &
            METH_SIMPSON, METH_EAM4, METH_GL3]
        character(len=12), parameter :: mnames(6) = ['TRAP(deg1)  ', 'GL1(deg1)   ', &
            'EAM3(deg2)  ', 'SIMP(deg3)  ', 'EAM4(deg3)  ', 'GL3(deg5)   ']

        call ops_init()
        call selftest_wall_bl_math()
        call selftest_adversarial_audit()
        call field_uniform(poly77_fun, 0.0_rk, 1, f_coarse)
        call field_uniform(poly77_fun, 0.0_rk, 4, f_fine)
        call field_lincomb(2, [0.6_rk, 0.4_rk], [f_coarse, f_fine], 0.0_rk, 1, &
            8192, .false., f_sum, status)
        if (status /= 0 .or. .not. tree_valid(f_sum%tr)) stop 2
        call field_error_grid(f_sum, poly77_fun, 0.0_rk, 65, 65, e_inf, e_l2, w_res, s_res)
        if (e_inf > 1.0e-13_rk) stop 3

        call field_coarsen(f_sum, 1.0e-12_rk, 1, f_coarsened, status)
        if (status /= 0 .or. .not. tree_valid(f_coarsened%tr)) stop 4
        if (tree_nleaves(f_coarsened%tr) /= 4) stop 5
        call field_error_grid(f_coarsened, poly77_fun, 0.0_rk, 65, 65, &
            e_inf, e_l2, w_res, s_res)
        if (e_inf > 1.0e-13_rk) stop 6
        write(*, '(a,es10.3,a,i0)') 'TREE_ALGEBRA_OK err=', e_inf, &
            ' coarsened_leaves=', tree_nleaves(f_coarsened%tr)

        ! Non-symmetric exp(3x)*sin(5z), mirror-twin order invariance, spike & safe budget checks.
        call field_build_adaptive(asym_fun, 0.0_rk, 1.0e-12_rk, 1, 6, 16384, f_asym, status)
        if (status /= 0 .or. .not. tree_valid(f_asym%tr)) stop 20
        call field_error_grid(f_asym, asym_fun, 0.0_rk, 81, 81, e_inf, e_l2, w_res, s_res)
        if (e_inf > 5.0e-10_rk) then
            write(*, *) 'asym_fun e_inf=', e_inf, ' leaves=', tree_nleaves(f_asym%tr)
            stop 21
        end if

        call field_build_adaptive(twin_a_fun, 0.0_rk, 1.0e-6_rk, 2, 7, 16384, f_ta, status)
        if (status /= 0) stop 22
        call field_build_adaptive(twin_b_fun, 0.0_rk, 1.0e-6_rk, 2, 7, 16384, f_tb, status)
        if (status /= 0 .or. tree_nleaves(f_ta%tr) /= tree_nleaves(f_tb%tr)) stop 23

        call field_build_adaptive(gap_spike_fun, 0.0_rk, 1.0e-6_rk, 2, 7, 16384, f_spike, status)
        if (status /= 0 .or. tree_nleaves(f_spike%tr) <= 16) stop 24
        call field_error_grid(f_spike, gap_spike_fun, 0.0_rk, 129, 129, &
            e_inf, e_l2, w_res, s_res)
        if (e_inf > 1.0e-5_rk) stop 25

        call field_build_adaptive(gap_spike_fun, 0.0_rk, 1.0e-6_rk, 2, 7, 40, f_cap, status)
        if (status /= 2) stop 26

        ! Guard check: max_lev clamping (nadd=0) and non-convergent Newton rejection.
        cfg_cap%d = 0.2_rk
        cfg_cap%eps_fgt = 1.0e-12_rk
        cfg_cap%min_lev = 2
        cfg_cap%max_lev = 3
        cfg_cap%clamp_at_max_lev = .true.
        cfg_cap%extra_levels = 1
        call field_uniform(modal_u_ex, 0.0_rk, 3, f_cap)
        tot_st = step_stats()
        call apply_moi_fgt(f_cap, 1.0e-4_rk, cfg_cap, u_end, tot_st, status)
        if (status /= 0) stop 27

        call solve_forced_semilinear(compat_u0, neg_four_fun, 2.0_rk, 1.0_rk, 1, &
            2, SEMI_IMPLICIT_PT, cfg_cap, u_end, tot_st, step_st, status)
        if (status == 0) stop 28

        call solve_forced_linear(modal_u_ex, modal_f_src, 0.02_rk, 1, METH_EAM4, cfg_cap, &
            u_end, tot_st, step_st, status)
        if (status /= 0) stop 29
        call solve_forced_semilinear(semi_u0_only, semi_g_src, g_gamma, 0.02_rk, 2, &
            4, SEMI_PC_AB_AM, cfg_cap, u_end, tot_st, step_st, status)
        if (status /= 0) stop 30
        call solve_forced_semilinear(semi_u0_only, semi_g_src, g_gamma, 0.04_rk, 4, &
            4, SEMI_PC_EAM, cfg_cap, u_end, tot_st, step_st, status)
        if (status /= 0 .or. step_st%fgt_calls /= 3) stop 31
        write(*, '(a,i0,a,es10.3)') 'ROBUST_GUARDS_OK twin_leaves=', &
            tree_nleaves(f_ta%tr), ' spike_err=', e_inf

        ! Verify exact polynomial-in-tau Duhamel integration with N=4 coarse steps!
        g_d = 0.2_rk
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%min_lev = 4
        cfg%max_lev = 6
        do k = 1, 6
            g_poly_deg = degs(k)
            call solve_forced_linear(poly_u_ex, poly_f_src, 0.2_rk, 4, meths(k), cfg, &
                u_end, tot_st, step_st, status)
            if (status /= 0) stop 7
            call field_error_grid(u_end, poly_u_ex, 0.2_rk, 97, 97, &
                e_inf, e_l2, w_res, s_res)
            write(*, '(a,a,a,i0,a,es10.3,a,es10.3)') 'POLY_EXACT ', trim(mnames(k)), &
                ' steady_calls=', step_st%fgt_calls, ' err_inf=', e_inf, ' wall=', w_res
            if (e_inf > 5.0e-11_rk .or. w_res > 5.0e-12_rk) stop 8
        end do
        call selftest_varstep_and_adapt()
        write(*, '(a)') 'SELFTEST_PASS'
    end subroutine run_selftest

    subroutine make_osc_dt_seq(n_steps, t_final, amp, dt_seq)
        integer, intent(in) :: n_steps
        real(rk), intent(in) :: t_final, amp
        real(rk), intent(out) :: dt_seq(n_steps)
        integer :: k
        real(rk) :: s_tot, xi
        do k = 1, n_steps
            xi = (real(k, rk) - 0.5_rk) / real(n_steps, rk)
            dt_seq(k) = 1.0_rk + amp * sin(2.0_rk * pi * xi) &
                + 0.4_rk * amp * cos(4.0_rk * pi * xi)
        end do
        s_tot = sum(dt_seq)
        dt_seq = dt_seq * (t_final / s_tot)
    end subroutine make_osc_dt_seq

    subroutine selftest_varstep_and_adapt()
        type(solver_cfg) :: cfg
        type(adapt_dt_cfg) :: dt_cfg
        type(dt_trace_entry), allocatable :: trace(:)
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st
        real(rk) :: dt_poly(5), dt_12(12), dt_24(24), dt_16(16), dt_32(32)
        real(rk) :: e_inf, e_l2, w_res, s_res, e_c, e_f, ord3, ord4, ord_semi, dt_min_u, dt_max_u
        real(rk) :: d_save
        integer :: case_save, status, n_acc, n_rej, k

        d_save = g_d
        case_save = g_compat_case

        ! 1) Variable-step polynomial-in-tau Duhamel exactness (step ratios up to 3.67x).
        g_d = 0.2_rk
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%min_lev = 4
        cfg%max_lev = 6
        dt_poly = [0.015_rk, 0.055_rk, 0.025_rk, 0.065_rk, 0.040_rk]

        g_poly_deg = 2
        call solve_forced_linear_varstep(poly_u_ex, poly_f_src, 5, dt_poly, METH_EAM3, &
            cfg, u_end, tot_st, step_st, status)
        if (status /= 0) stop 81
        call field_error_grid(u_end, poly_u_ex, 0.20_rk, 81, 81, e_inf, e_l2, w_res, s_res)
        if (e_inf > 5.0e-11_rk .or. w_res > 5.0e-12_rk) stop 82

        g_poly_deg = 3
        call solve_forced_linear_varstep(poly_u_ex, poly_f_src, 5, dt_poly, METH_EAM4, &
            cfg, u_end, tot_st, step_st, status)
        if (status /= 0) stop 83
        call field_error_grid(u_end, poly_u_ex, 0.20_rk, 81, 81, e_inf, e_l2, w_res, s_res)
        if (e_inf > 5.0e-11_rk .or. w_res > 5.0e-12_rk) stop 84
        write(*, '(a,es10.3,a,es10.3)') 'VARSTEP_POLY_EXACT_OK err_inf=', e_inf, ' wall=', w_res

        ! 2) Variable-step oscillatory grid convergence under incompatible wall k_0 = 0 (case 3).
        g_d = 0.05_rk
        g_compat_case = 3
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%min_lev = 4
        cfg%max_lev = 10
        cfg%extra_levels = 6
        call make_osc_dt_seq(12, 0.16_rk, 0.45_rk, dt_12)
        call make_osc_dt_seq(24, 0.16_rk, 0.45_rk, dt_24)

        call solve_forced_linear_varstep(compat_u0, compat_f_src, 12, dt_12, METH_EAM3, &
            cfg, u_end, tot_st, step_st, status)
        if (status /= 0 .or. step_st%fgt_calls /= 2) stop 85
        call field_error_grid(u_end, compat_u_ex, 0.16_rk, 33, 257, e_c, e_l2, w_res, s_res)
        call solve_forced_linear_varstep(compat_u0, compat_f_src, 24, dt_24, METH_EAM3, &
            cfg, u_end, tot_st, step_st, status)
        if (status /= 0 .or. step_st%fgt_calls /= 2) stop 86
        call field_error_grid(u_end, compat_u_ex, 0.16_rk, 33, 257, e_f, e_l2, w_res, s_res)
        ord3 = log(e_c / e_f) / log(2.0_rk)

        call solve_forced_linear_varstep(compat_u0, compat_f_src, 12, dt_12, METH_EAM4, &
            cfg, u_end, tot_st, step_st, status)
        if (status /= 0 .or. step_st%fgt_calls /= 3) stop 87
        call field_error_grid(u_end, compat_u_ex, 0.16_rk, 33, 257, e_c, e_l2, w_res, s_res)
        call solve_forced_linear_varstep(compat_u0, compat_f_src, 24, dt_24, METH_EAM4, &
            cfg, u_end, tot_st, step_st, status)
        if (status /= 0 .or. step_st%fgt_calls /= 3) stop 88
        call field_error_grid(u_end, compat_u_ex, 0.16_rk, 33, 257, e_f, e_l2, w_res, s_res)
        ord4 = log(e_c / e_f) / log(2.0_rk)
        if (ord3 < 2.80_rk .or. ord4 < 3.75_rk .or. w_res > 5.0e-12_rk) stop 89

        ! 3) Variable-step semilinear EAB4-EAM4 (batched nd=2 -> 4 FGT/steady step) under g|_w /= 0.
        cfg%min_lev = 4
        cfg%max_lev = 10
        cfg%extra_levels = 6
        call make_osc_dt_seq(16, 0.16_rk, 0.45_rk, dt_16)
        call make_osc_dt_seq(32, 0.16_rk, 0.45_rk, dt_32)
        call solve_forced_semilinear_varstep(audit_p1d_u0_only, audit_p1d_g_src, g_gamma, &
            16, dt_16, 4, SEMI_PC_AB_AM, cfg, u_end, tot_st, step_st, status)
        if (status /= 0 .or. step_st%fgt_calls /= 4) stop 90
        call field_error_grid(u_end, audit_p1d_u_ex, 0.16_rk, 65, 129, e_c, e_l2, w_res, s_res)
        call solve_forced_semilinear_varstep(audit_p1d_u0_only, audit_p1d_g_src, g_gamma, &
            32, dt_32, 4, SEMI_PC_AB_AM, cfg, u_end, tot_st, step_st, status)
        if (status /= 0) stop 91
        call field_error_grid(u_end, audit_p1d_u_ex, 0.16_rk, 65, 129, e_f, e_l2, w_res, s_res)
        ord_semi = log(e_c / e_f) / log(2.0_rk)
        write(*, '(a,f6.3,a,f6.3,a,f6.3)') 'VARSTEP_COMPAT_OK ord_eam3=', ord3, &
            ' ord_eam4=', ord4, ' ord_semi_pc4=', ord_semi
        if (ord_semi < 3.75_rk .or. w_res > 5.0e-12_rk) stop 92

        ! 4) Embedded adaptive-dt controller with variable-step EAM4 (3 FGT/attempt) under k_0 = 0.
        cfg%min_lev = 4
        cfg%max_lev = 10
        cfg%extra_levels = 6
        dt_cfg = adapt_dt_cfg(atol=1.0e-4_rk, rtol=1.0e-4_rk, dt_init=0.025_rk, &
            dt_min=1.0e-4_rk, dt_max=0.05_rk, max_steps=512)
        call solve_forced_adaptive_dt(compat_u0, compat_f_src, 0.16_rk, METH_EAM4, &
            cfg, dt_cfg, u_end, tot_st, n_acc, n_rej, trace, status)
        if (status /= 0 .or. n_acc < 3) stop 93
        call field_error_grid(u_end, compat_u_ex, 0.16_rk, 33, 257, e_c, e_l2, w_res, s_res)

        dt_cfg%atol = 1.0e-6_rk
        dt_cfg%rtol = 1.0e-6_rk
        dt_cfg%dt_init = 0.015_rk
        call solve_forced_adaptive_dt(compat_u0, compat_f_src, 0.16_rk, METH_EAM4, &
            cfg, dt_cfg, u_end, tot_st, n_acc, n_rej, trace, status)
        if (status /= 0 .or. n_acc < 5) stop 94
        call field_error_grid(u_end, compat_u_ex, 0.16_rk, 33, 257, e_f, e_l2, w_res, s_res)
        dt_min_u = huge(1.0_rk)
        dt_max_u = 0.0_rk
        do k = 1, size(trace)
            if (trace(k)%accepted) then
                dt_min_u = min(dt_min_u, trace(k)%dt)
                dt_max_u = max(dt_max_u, trace(k)%dt)
            end if
        end do
        write(*, '(a,i0,a,i0,a,es10.3,a,es10.3,a,es10.3,a,es10.3)') 'ADAPT_DT_EAM4_OK acc=', &
            n_acc, ' rej=', n_rej, ' err_1e-4=', e_c, ' err_1e-6=', e_f, &
            ' dt_min=', dt_min_u, ' dt_max=', dt_max_u
        if (e_f >= 0.10_rk * e_c .or. e_f > 5.0e-6_rk .or. w_res > 5.0e-12_rk) stop 95

        g_d = d_save
        g_compat_case = case_save
    end subroutine selftest_varstep_and_adapt

    ! =========================================================================
    ! Subcommand 2: conv_modal <method_id> <n_steps> <eps_fgt> <merge_int>
    ! =========================================================================
    subroutine run_conv_modal()
        character(len=64) :: a2, a3, a4, a5
        integer :: method, n_steps, merge_i, status
        real(rk) :: eps_fgt, t_final, dt, e_inf, e_l2, w_res, s_res
        type(solver_cfg) :: cfg
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st

        call get_command_argument(2, a2); read(a2, *) method
        call get_command_argument(3, a3); read(a3, *) n_steps
        call get_command_argument(4, a4); read(a4, *) eps_fgt
        call get_command_argument(5, a5); read(a5, *) merge_i

        g_d = 0.2_rk
        t_final = 0.2_rk
        dt = t_final / real(n_steps, rk)
        cfg%d = g_d
        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%min_lev = 3
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%merge_un = (merge_i /= 0)

        call solve_forced_linear(modal_u_ex, modal_f_src, t_final, n_steps, method, cfg, &
            u_end, tot_st, step_st, status)
        if (status /= 0) stop 10
        call field_error_grid(u_end, modal_u_ex, t_final, 129, 129, &
            e_inf, e_l2, w_res, s_res)
        write(*, '(*(g0,:,","))') method, n_steps, dt, eps_fgt, merge_i, &
            tot_st%fgt_calls, step_st%fgt_calls, e_inf, e_l2, w_res, s_res, &
            step_st%nleaf_out, step_st%max_lev_out, tot_st%step_total_ms, &
            step_st%step_total_ms, step_st%fgt_total_ms, step_st%tree_ops_ms
    end subroutine run_conv_modal

    ! =========================================================================
    ! Subcommand 3: conv_spot <method_id> <n_steps> <eps_fgt> [dump_prefix]
    ! =========================================================================
    subroutine run_conv_spot()
        character(len=64) :: a2, a3, a4
        character(len=256) :: dump_pref
        integer :: method, n_steps, status
        real(rk) :: eps_fgt, t_final, dt, e_inf, e_l2, w_res, s_res
        type(solver_cfg) :: cfg
        type(pfield) :: u_end, u_half, u_init
        type(step_stats) :: tot_st, step_st, st1, st2
        real(rk) :: dummy_ms

        call get_command_argument(2, a2); read(a2, *) method
        call get_command_argument(3, a3); read(a3, *) n_steps
        call get_command_argument(4, a4); read(a4, *) eps_fgt
        dump_pref = ''
        if (command_argument_count() >= 5) call get_command_argument(5, dump_pref)

        g_d = 0.02_rk
        t_final = 0.4_rk
        dt = t_final / real(n_steps, rk)
        cfg%d = g_d
        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%min_lev = 2
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144
        ! Long EAM4 lags on the coarsest grid broaden the wall corrections.
        if (method == METH_EAM4 .and. n_steps == 8) then
            cfg%min_lev = 4
            cfg%max_lev = 12
            cfg%max_phys_boxes = 131072
            cfg%max_ext_boxes = 524288
        end if

        if (len_trim(dump_pref) > 0 .and. mod(n_steps, 2) == 0) then
            dummy_ms = 0.0_rk
            call build_source_field(spot_u_ex, 0.0_rk, cfg, u_init, dummy_ms, status)
            if (status /= 0) stop 11
            call dump_pfield(trim(dump_pref) // '_t0.bin', u_init)
            call solve_forced_linear(spot_u_ex, spot_f_src, 0.5_rk * t_final, &
                n_steps / 2, method, cfg, u_half, st1, st2, status)
            if (status /= 0) stop 11
            call dump_pfield(trim(dump_pref) // '_tmid.bin', u_half)
        end if

        call solve_forced_linear(spot_u_ex, spot_f_src, t_final, n_steps, method, cfg, &
            u_end, tot_st, step_st, status)
        if (status /= 0) then
            write(*,'(*(g0,:,","))') 'SPOT_FAIL', method, n_steps, status, tot_st%fgt_calls, &
                tot_st%fgt_underresolved, tot_st%wall_underresolved
            stop 12
        end if
        if (len_trim(dump_pref) > 0) then
            call dump_pfield(trim(dump_pref) // '_tend.bin', u_end)
        end if

        call field_error_grid(u_end, spot_u_ex, t_final, 161, 161, &
            e_inf, e_l2, w_res, s_res)
        write(*, '(*(g0,:,","))') method, n_steps, dt, eps_fgt, &
            tot_st%fgt_calls, step_st%fgt_calls, e_inf, e_l2, w_res, s_res, &
            step_st%nleaf_out, step_st%max_lev_out, tot_st%step_total_ms, &
            step_st%step_total_ms, step_st%fgt_total_ms, step_st%tree_ops_ms
    end subroutine run_conv_spot

    ! =========================================================================
    ! Subcommand 3b: conv_pure_spot <method_id> <n_steps> <eps_fgt> <out_bin>
    ! =========================================================================
    subroutine run_conv_pure_spot()
        character(len=64) :: a2, a3, a4
        character(len=256) :: out_bin
        integer :: method, n_steps, status
        real(rk) :: eps_fgt, t_final, dt, e_inf, e_l2, w_res, s_res
        type(solver_cfg) :: cfg
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st

        call get_command_argument(2, a2); read(a2, *) method
        call get_command_argument(3, a3); read(a3, *) n_steps
        call get_command_argument(4, a4); read(a4, *) eps_fgt
        call get_command_argument(5, out_bin)

        g_d = 0.02_rk
        t_final = 0.4_rk
        dt = t_final / real(n_steps, rk)
        cfg%d = g_d
        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%min_lev = 2
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144

        call solve_forced_linear(pure_spot_u0, pure_spot_f_src, t_final, n_steps, &
            method, cfg, u_end, tot_st, step_st, status)
        if (status /= 0) stop 15
        call dump_pfield(trim(out_bin), u_end)
        ! Evaluate wall_res and seam_res using zero dummy reference (errors computed in Python vs spectral).
        call field_error_grid(u_end, pure_spot_u0, t_final, 65, 65, &
            e_inf, e_l2, w_res, s_res)
        write(*, '(*(g0,:,","))') method, n_steps, dt, eps_fgt, &
            tot_st%fgt_calls, step_st%fgt_calls, w_res, s_res, &
            step_st%nleaf_out, step_st%max_lev_out, tot_st%step_total_ms, &
            step_st%step_total_ms, step_st%fgt_total_ms, step_st%tree_ops_ms
    end subroutine run_conv_pure_spot

    ! =========================================================================
    ! Subcommand 4: conv_compat <compat_case> <method_id> <n_steps> <eps_fgt>
    !                           [wall_corr_int] [profile_csv]
    ! =========================================================================
    subroutine run_conv_compat()
        character(len=64) :: a2, a3, a4, a5, a6
        character(len=256) :: prof_csv
        integer :: method, n_steps, wall_corr_i, status, u_io, iz
        real(rk) :: eps_fgt, t_final, dt, e_inf, e_l2, w_res, s_res, z_p, un_p, ue_p
        type(solver_cfg) :: cfg
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st

        call get_command_argument(2, a2); read(a2, *) g_compat_case
        call get_command_argument(3, a3); read(a3, *) method
        call get_command_argument(4, a4); read(a4, *) n_steps
        call get_command_argument(5, a5); read(a5, *) eps_fgt
        wall_corr_i = 1
        if (command_argument_count() >= 6) then
            call get_command_argument(6, a6); read(a6, *) wall_corr_i
        end if
        prof_csv = ''
        if (command_argument_count() >= 7) then
            call get_command_argument(7, prof_csv)
        end if

        g_d = 0.2_rk
        t_final = 0.1_rk
        dt = t_final / real(n_steps, rk)
        cfg%d = g_d
        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%min_lev = merge(2, 4, g_compat_case == 1)
        if (g_compat_case == 3 .and. n_steps >= 64) cfg%min_lev = 5
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_ext_boxes = 262144
        cfg%wall_bl_corr = (wall_corr_i /= 0)

        call solve_forced_linear(compat_u0, compat_f_src, t_final, n_steps, method, cfg, &
            u_end, tot_st, step_st, status)
        if (status /= 0) stop 13
        call field_error_grid(u_end, compat_u_ex, t_final, 97, 513, &
            e_inf, e_l2, w_res, s_res)

        if (len_trim(prof_csv) > 0) then
            open(newunit=u_io, file=trim(prof_csv), status='replace', action='write')
            write(u_io, '(a)') 'z,u_num,u_ex,abs_err'
            do iz = 0, 400
                z_p = 0.20_rk * real(iz, rk) / 400.0_rk
                un_p = field_eval_pt(u_end, 0.25_rk, z_p)
                ue_p = compat_u_ex(0.25_rk, z_p, t_final)
                write(u_io, '(*(g0,:,","))') z_p, un_p, ue_p, abs(un_p - ue_p)
            end do
            close(u_io)
        end if

        if (command_argument_count() >= 6) then
            write(*, '(*(g0,:,","))') g_compat_case, method, n_steps, dt, eps_fgt, &
                wall_corr_i, tot_st%fgt_calls, step_st%fgt_calls, e_inf, e_l2, &
                w_res, s_res, step_st%nleaf_out, step_st%max_lev_out, &
                tot_st%step_total_ms, tot_st%fgt_total_ms, tot_st%wall_bl_ms
        else
            write(*, '(*(g0,:,","))') g_compat_case, method, n_steps, dt, eps_fgt, &
                step_st%fgt_calls, e_inf, e_l2, w_res, s_res, step_st%nleaf_out
        end if
    end subroutine run_conv_compat

    ! =========================================================================
    ! Subcommand 5: conv_semi <order_s> <semi_mode> <n_steps> <eps_fgt>
    ! =========================================================================
    subroutine run_conv_semi()
        character(len=64) :: a2, a3, a4, a5
        integer :: order_s, semi_mode, n_steps, status
        real(rk) :: eps_fgt, t_final, dt, e_inf, e_l2, w_res, s_res
        type(solver_cfg) :: cfg
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st

        call get_command_argument(2, a2); read(a2, *) order_s
        call get_command_argument(3, a3); read(a3, *) semi_mode
        call get_command_argument(4, a4); read(a4, *) n_steps
        call get_command_argument(5, a5); read(a5, *) eps_fgt

        g_d = 0.2_rk
        t_final = 0.2_rk
        dt = t_final / real(n_steps, rk)
        cfg%d = g_d
        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%min_lev = 3
        cfg%max_lev = 12
        cfg%extra_levels = 6

        call solve_forced_semilinear(semi_u0_only, semi_g_src, g_gamma, t_final, n_steps, &
            order_s, semi_mode, cfg, u_end, tot_st, step_st, status)
        if (status /= 0) stop 14
        call field_error_grid(u_end, modal_u_ex, t_final, 129, 129, &
            e_inf, e_l2, w_res, s_res)
        write(*, '(*(g0,:,","))') order_s, semi_mode, n_steps, dt, eps_fgt, &
            tot_st%fgt_calls, step_st%fgt_calls, e_inf, e_l2, w_res, s_res, &
            step_st%nleaf_out, step_st%step_total_ms, step_st%fgt_total_ms, &
            step_st%tree_ops_ms
    end subroutine run_conv_semi

    ! =========================================================================
    ! Subcommand 6: bench_step <case_tag> <eps_fgt> <n_rep>
    !   case_tag = 1: Uniform L5 (1024 leaves, dt=2.5e-4, d=0.2 -> h=5e-5, PW mix)
    !   case_tag = 2: Uniform L4 (256 leaves, dt=2.5e-5, d=0.2 -> h=5e-6, Direct+Refine)
    !   case_tag = 3: Adaptive 2D moving spot (t=0.18, dt=2.5e-3, d=0.02 -> h=5e-5)
    ! =========================================================================
    subroutine run_bench_step()
        character(len=64) :: a2, a3, a4
        integer :: case_tag, n_rep, rep, status, k, ulev
        real(rk) :: eps_fgt, tn, dt, dummy_ms
        type(solver_cfg) :: cfg, cfg_unmerged, cfg_full
        type(pfield) :: u_in, f_tn, nat_out
        type(fgt_history) :: hist_in
        type(adaptive_stats) :: q_nat
        integer(int64) :: t0, t1, hz
        real(rk) :: unit_dp_ms, hom_clip_ms

        call get_command_argument(2, a2); read(a2, *) case_tag
        call get_command_argument(3, a3); read(a3, *) eps_fgt
        call get_command_argument(4, a4); read(a4, *) n_rep

        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%route = MOI_CLIP
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144

        if (case_tag == 1 .or. case_tag == 2) then
            ulev = merge(5, 4, case_tag == 1)
            g_d = 0.2_rk
            dt = merge(2.5e-4_rk, 2.5e-5_rk, case_tag == 1)
            tn = 0.05_rk
            cfg%d = g_d
            cfg%uniform_lev = ulev
            cfg%min_lev = ulev
            cfg%max_lev = 12
            cfg%extra_levels = 6
            cfg%coarsen_step = .false.
            dummy_ms = 0.0_rk
            call build_source_field(bench_u_ex, tn, cfg, u_in, dummy_ms, status)
            if (status /= 0) error stop 'forced benchmark setup or step failed'
            call build_source_field(bench_f_src, tn, cfg, f_tn, dummy_ms, status)
            if (status /= 0) error stop 'forced benchmark setup or step failed'
            do k = 1, 3
                call build_source_field(bench_f_src, tn - real(k - 1, rk) * dt, cfg, &
                    hist_in%f_old(k), dummy_ms, status)
                    if (status /= 0) error stop 'forced benchmark setup or step failed'
                hist_in%t_old(k) = tn - real(k - 1, rk) * dt
            end do
            hist_in%count = 3
        else
            g_d = 0.02_rk
            dt = 2.5e-3_rk
            tn = 0.18_rk
            cfg%d = g_d
            cfg%uniform_lev = 0
            cfg%min_lev = 2
            cfg%max_lev = 12
            cfg%extra_levels = 6
            cfg%coarsen_step = .true.
            dummy_ms = 0.0_rk
            call build_source_field(spot_u_ex, tn, cfg, u_in, dummy_ms, status)
            if (status /= 0) error stop 'forced benchmark setup or step failed'
            call build_source_field(spot_f_src, tn, cfg, f_tn, dummy_ms, status)
            if (status /= 0) error stop 'forced benchmark setup or step failed'
            do k = 1, 3
                call build_source_field(spot_f_src, tn - real(k - 1, rk) * dt, cfg, &
                    hist_in%f_old(k), dummy_ms, status)
                    if (status /= 0) error stop 'forced benchmark setup or step failed'
                hist_in%t_old(k) = tn - real(k - 1, rk) * dt
            end do
            hist_in%count = 3
        end if

        cfg_unmerged = cfg
        cfg_unmerged%merge_un = .false.
        cfg_full = cfg
        cfg_full%route = MOI_FULL

        ! Warmup + n_rep interleaved timing rounds.
        do rep = 0, n_rep
            ! 1) 1x1 Unit-cell periodic FGT baseline (valid on uniform periodic trees)
            unit_dp_ms = -1.0_rk
            if (case_tag == 1 .or. case_tag == 2) then
                call system_clock(t0, hz)
                call adaptive_heat(u_in%tr, u_in%val, cfg%d, dt, cfg%eps_fgt, &
                    UNIT_PERIODIC, nat_out%tr, nat_out%val, status, q=q_nat, &
                    max_boxes=cfg%max_ext_boxes, extra_levels=cfg%extra_levels)
                call system_clock(t1)
                if (status /= ADAPTIVE_OK) stop 20
                unit_dp_ms = 1000.0_rk * real(t1 - t0, rk) / real(hz, rk)
            end if

            ! 2) Homogeneous single-step MOI-Clip FGT
            call system_clock(t0, hz)
            call adaptive_heat(u_in%tr, u_in%val, cfg%d, dt, cfg%eps_fgt, MOI_CLIP, &
                nat_out%tr, nat_out%val, status, q=q_nat, max_boxes=cfg%max_ext_boxes, &
                extra_levels=cfg%extra_levels)
            call system_clock(t1)
            if (status /= ADAPTIVE_OK) stop 21
            hom_clip_ms = 1000.0_rk * real(t1 - t0, rk) / real(hz, rk)

            if (rep > 0) then
                write(*, '(*(g0,:,","))') 'BASE', rep, unit_dp_ms, hom_clip_ms, &
                    tree_nleaves(u_in%tr), tree_nleaves(nat_out%tr)
            end if

            ! 3) Forced step variants
            call run_one_bench_variant(case_tag, rep, 'TRAP_CLIP_1CALL', u_in, f_tn, &
                hist_in, tn, dt, METH_TRAP, 0, cfg)
            call run_one_bench_variant(case_tag, rep, 'TRAP_CLIP_2CALL', u_in, f_tn, &
                hist_in, tn, dt, METH_TRAP, 0, cfg_unmerged)
            call run_one_bench_variant(case_tag, rep, 'TRAP_FULL_1CALL', u_in, f_tn, &
                hist_in, tn, dt, METH_TRAP, 0, cfg_full)
            call run_one_bench_variant(case_tag, rep, 'GL1_CLIP_2CALL', u_in, f_tn, &
                hist_in, tn, dt, METH_GL1, 0, cfg)
            call run_one_bench_variant(case_tag, rep, 'EAM3_CLIP_2CALL', u_in, f_tn, &
                hist_in, tn, dt, 0, 3, cfg)
            call run_one_bench_variant(case_tag, rep, 'SIMP_CLIP_2CALL', u_in, f_tn, &
                hist_in, tn, dt, METH_SIMPSON, 0, cfg)
            call run_one_bench_variant(case_tag, rep, 'SIMP_FULL_2CALL', u_in, f_tn, &
                hist_in, tn, dt, METH_SIMPSON, 0, cfg_full)
            call run_one_bench_variant(case_tag, rep, 'GL2_CLIP_3CALL', u_in, f_tn, &
                hist_in, tn, dt, METH_GL2, 0, cfg)
            call run_one_bench_variant(case_tag, rep, 'EAM4_CLIP_3CALL', u_in, f_tn, &
                hist_in, tn, dt, 0, 4, cfg)
        end do
    end subroutine run_bench_step

    subroutine run_one_bench_variant(case_tag, rep, label, u_in, f_tn, hist_in, tn, dt, &
        single_meth, eam_ord, cfg)
        integer, intent(in) :: case_tag, rep, single_meth, eam_ord
        character(len=*), intent(in) :: label
        type(pfield), intent(in) :: u_in, f_tn
        type(fgt_history), intent(in) :: hist_in
        real(rk), intent(in) :: tn, dt
        type(solver_cfg), intent(in) :: cfg

        type(fgt_history) :: h_loc
        type(pfield) :: u_out
        type(step_stats) :: st
        integer :: status

        if (eam_ord > 0) then
            h_loc = hist_in
            if (case_tag <= 2) then
                call step_multistep_eam(u_in, h_loc, bench_f_src, tn, dt, eam_ord, &
                    cfg, u_out, st, status)
            else
                call step_multistep_eam(u_in, h_loc, spot_f_src, tn, dt, eam_ord, &
                    cfg, u_out, st, status)
            end if
        else
            if (case_tag <= 2) then
                call step_single_quad(u_in, bench_f_src, tn, dt, single_meth, cfg, &
                    u_out, st, status, f_tn_cached=f_tn)
            else
                call step_single_quad(u_in, spot_f_src, tn, dt, single_meth, cfg, &
                    u_out, st, status, f_tn_cached=f_tn)
            end if
        end if
        if (status /= 0) stop 22
        if (rep > 0) then
            write(*, '(*(g0,:,","))') trim(label), rep, st%fgt_calls, &
                st%step_total_ms, st%fgt_total_ms, st%fgt_kernel_ms, &
                st%tree_ops_ms, st%nleaf_out, st%work_sum
        end if
    end subroutine run_one_bench_variant

    ! =========================================================================
    ! Subcommand 7: conv_asym2d <method_id> <n_steps> <eps_fgt> <wall_corr> <out_bin>
    !   Dynamic adaptive quadtree (uniform_lev = 0) 2D horizontal-advecting wave
    !   + asymmetric wall-curvature source f = cos(15t+0.3)[1+0.6*cos(2pi(x-t))]*z(1-z)*e^(0.8z)
    ! =========================================================================
    subroutine run_conv_asym2d()
        character(len=64) :: a2, a3, a4, a5
        character(len=256) :: out_bin
        integer :: method, n_steps, wall_corr_i, status
        real(rk) :: eps_fgt, t_final, dt, e_inf, e_l2, w_res, s_res
        type(solver_cfg) :: cfg
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st

        call get_command_argument(2, a2); read(a2, *) method
        call get_command_argument(3, a3); read(a3, *) n_steps
        call get_command_argument(4, a4); read(a4, *) eps_fgt
        call get_command_argument(5, a5); read(a5, *) wall_corr_i
        call get_command_argument(6, out_bin)

        g_d = 0.15_rk
        t_final = 0.24_rk
        dt = t_final / real(n_steps, rk)
        cfg%d = g_d
        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%uniform_lev = 0
        cfg%min_lev = 2
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144
        cfg%wall_bl_corr = (wall_corr_i /= 0)

        call solve_forced_linear(compat_u0, asym2d_f_src, t_final, n_steps, method, cfg, &
            u_end, tot_st, step_st, status)
        if (status /= 0) stop 16
        call dump_pfield(trim(out_bin), u_end)
        call field_error_grid(u_end, compat_u0, t_final, 65, 65, &
            e_inf, e_l2, w_res, s_res)
        write(*, '(*(g0,:,","))') method, n_steps, dt, eps_fgt, wall_corr_i, &
            tot_st%fgt_calls, step_st%fgt_calls, w_res, s_res, &
            step_st%nleaf_out, step_st%max_lev_out, tot_st%step_total_ms, &
            tot_st%fgt_total_ms, tot_st%wall_bl_ms, step_st%step_total_ms, &
            step_st%fgt_total_ms, step_st%wall_bl_ms
    end subroutine run_conv_asym2d

    ! =========================================================================
    ! Subcommand 8: conv_fisher <order_s> <semi_mode> <n_steps> <eps_fgt> <wall_corr> <out_bin>
    !   Source-free (g == 0) 2D Fisher-KPP reaction-diffusion u_t = d*Laplace(u) + gamma*u*(1-u)
    ! =========================================================================
    subroutine run_conv_fisher()
        character(len=64) :: a2, a3, a4, a5, a6
        character(len=256) :: out_bin
        integer :: order_s, semi_mode, n_steps, wall_corr_i, status
        real(rk) :: eps_fgt, t_final, dt, e_inf, e_l2, w_res, s_res
        type(solver_cfg) :: cfg
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st

        call get_command_argument(2, a2); read(a2, *) order_s
        call get_command_argument(3, a3); read(a3, *) semi_mode
        call get_command_argument(4, a4); read(a4, *) n_steps
        call get_command_argument(5, a5); read(a5, *) eps_fgt
        call get_command_argument(6, a6); read(a6, *) wall_corr_i
        call get_command_argument(7, out_bin)

        g_d = 0.10_rk
        t_final = 0.20_rk
        dt = t_final / real(n_steps, rk)
        cfg%d = g_d
        cfg%eps_fgt = eps_fgt
        cfg%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg%uniform_lev = 0
        cfg%min_lev = 3
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144
        cfg%wall_bl_corr = (wall_corr_i /= 0)

        call solve_forced_semilinear(fisher_u0_only, zero_g_src, g_fisher_gamma, &
            t_final, n_steps, order_s, semi_mode, cfg, u_end, tot_st, step_st, status)
        if (status /= 0) stop 17
        call dump_pfield(trim(out_bin), u_end)
        call field_error_grid(u_end, zero_g_src, t_final, 65, 65, &
            e_inf, e_l2, w_res, s_res)
        write(*, '(*(g0,:,","))') order_s, semi_mode, n_steps, dt, eps_fgt, wall_corr_i, &
            tot_st%fgt_calls, step_st%fgt_calls, w_res, s_res, &
            step_st%nleaf_out, step_st%max_lev_out, tot_st%step_total_ms, &
            tot_st%fgt_total_ms, tot_st%wall_bl_ms, step_st%step_total_ms, &
            step_st%fgt_total_ms, step_st%wall_bl_ms
    end subroutine run_conv_fisher

    ! =========================================================================
    ! Subcommand 9: bench_wall_corr <case_tag> <eps_fgt> <n_rep>
    !   Paired single-step audit of FGT call counts & wall_bl_ms overhead (OFF vs ON)
    !   case_tag = 1: Uniform L5 (1024 leaves, dt=2.5e-3, d=0.15) on asym2d_f_src
    !   case_tag = 2: Adaptive 2D quadtree (uniform_lev=0, dt=2.5e-3, d=0.15) on asym2d_f_src
    ! =========================================================================
    subroutine run_bench_wall_corr()
        character(len=64) :: a2, a3, a4
        integer :: case_tag, n_rep, rep, status, k, m_idx
        real(rk) :: eps_fgt, tn, dt, dummy_ms
        type(solver_cfg) :: cfg_off, cfg_on
        type(pfield) :: u_in, f_tn, u_out
        type(fgt_history) :: hist_in, h_loc
        type(step_stats) :: st
        integer, parameter :: s_meths(5) = [METH_TRAP, METH_GL1, METH_SIMPSON, METH_GL2, METH_GL3]
        character(len=10), parameter :: s_names(5) = ['TRAP      ', 'GL1       ', &
            'SIMPSON   ', 'GL2       ', 'GL3       ']

        call get_command_argument(2, a2); read(a2, *) case_tag
        call get_command_argument(3, a3); read(a3, *) eps_fgt
        call get_command_argument(4, a4); read(a4, *) n_rep

        g_d = 0.15_rk
        dt = 2.5e-3_rk
        tn = 0.06_rk
        cfg_on%d = g_d
        cfg_on%eps_fgt = eps_fgt
        cfg_on%tol_tree = max(1.0e-13_rk, 0.1_rk * eps_fgt)
        cfg_on%max_phys_boxes = 65536
        cfg_on%max_ext_boxes = 262144
        if (case_tag == 1) then
            cfg_on%uniform_lev = 5
            cfg_on%min_lev = 5
            cfg_on%max_lev = 12
            cfg_on%extra_levels = 6
            cfg_on%coarsen_step = .false.
        else
            cfg_on%uniform_lev = 0
            cfg_on%min_lev = 3
            cfg_on%max_lev = 12
            cfg_on%extra_levels = 6
            cfg_on%coarsen_step = .true.
        end if
        cfg_on%wall_bl_corr = .true.
        cfg_off = cfg_on
        cfg_off%wall_bl_corr = .false.

        dummy_ms = 0.0_rk
        call build_source_field(asym2d_f_src, tn, cfg_on, u_in, dummy_ms, status)
        if (status /= 0) error stop 'forced benchmark setup or step failed'
        call build_source_field(asym2d_f_src, tn, cfg_on, f_tn, dummy_ms, status)
        if (status /= 0) error stop 'forced benchmark setup or step failed'
        do k = 1, 3
            call build_source_field(asym2d_f_src, tn - real(k - 1, rk) * dt, cfg_on, &
                hist_in%f_old(k), dummy_ms, status)
                if (status /= 0) error stop 'forced benchmark setup or step failed'
            hist_in%t_old(k) = tn - real(k - 1, rk) * dt
        end do
        hist_in%count = 3

        do rep = 0, n_rep
            do m_idx = 1, 5
                call step_single_quad(u_in, asym2d_f_src, tn, dt, s_meths(m_idx), &
                    cfg_off, u_out, st, status, f_tn_cached=f_tn)
                if (status /= 0) stop 40
                if (rep > 0) write(*, '(*(g0,:,","))') trim(s_names(m_idx)), 0, rep, &
                    st%fgt_calls, st%step_total_ms, st%fgt_total_ms, st%tree_ops_ms, &
                    st%wall_bl_ms, st%nleaf_out

                call step_single_quad(u_in, asym2d_f_src, tn, dt, s_meths(m_idx), &
                    cfg_on, u_out, st, status, f_tn_cached=f_tn)
                if (status /= 0) stop 41
                if (rep > 0) write(*, '(*(g0,:,","))') trim(s_names(m_idx)), 1, rep, &
                    st%fgt_calls, st%step_total_ms, st%fgt_total_ms, st%tree_ops_ms, &
                    st%wall_bl_ms, st%nleaf_out
            end do

            do k = 3, 4
                h_loc = hist_in
                call step_multistep_eam(u_in, h_loc, asym2d_f_src, tn, dt, k, &
                    cfg_off, u_out, st, status)
                if (status /= 0) stop 42
                if (rep > 0) write(*, '(*(g0,:,","))') merge('EAM3', 'EAM4', k == 3), 0, rep, &
                    st%fgt_calls, st%step_total_ms, st%fgt_total_ms, st%tree_ops_ms, &
                    st%wall_bl_ms, st%nleaf_out

                h_loc = hist_in
                call step_multistep_eam(u_in, h_loc, asym2d_f_src, tn, dt, k, &
                    cfg_on, u_out, st, status)
                if (status /= 0) stop 43
                if (rep > 0) write(*, '(*(g0,:,","))') merge('EAM3', 'EAM4', k == 3), 1, rep, &
                    st%fgt_calls, st%step_total_ms, st%fgt_total_ms, st%tree_ops_ms, &
                    st%wall_bl_ms, st%nleaf_out
            end do
        end do
    end subroutine run_bench_wall_corr

    ! =========================================================================
    ! Subcommand 10: audit_probes <out_dir>
    !   Reproduces all Section 6.3 adversarial audit verification experiments.
    ! =========================================================================
    real(rk) function audit_hiwave_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: w = 15.0_rk, phi0 = 0.3_rk
        real(rk), save :: z_prev = -1.0_rk, t_prev = -1.0_rk, vz_prev = 0.0_rk
        real(rk) :: ct, v_stat, lam_m, im, rem, bm, vz
        integer :: k, m
        if (t <= 0.0_rk .or. z <= 0.0_rk .or. z >= 1.0_rk) then
            val = 0.0_rk
            return
        end if
        if (abs(z - z_prev) <= 0.0_rk .and. abs(t - t_prev) <= 0.0_rk) then
            val = vz_prev * cos(8.0_rk * pi * x)
            return
        end if
        ct = cos(w * t + phi0)
        v_stat = (cos(6.0_rk * pi * z) - cosh(8.0_rk * pi * (z - 0.5_rk)) / cosh(4.0_rk * pi)) &
            / (100.0_rk * pi * pi * g_d)
        vz = v_stat * ct
        do k = 0, 799
            m = 2 * k + 1
            lam_m = g_d * pi * pi * real(64 + m * m, rk)
            im = mode_duhamel_cos(lam_m, w, phi0, t)
            rem = im - ct / lam_m
            bm = 4.0_rk * real(m, rk) / (pi * real(m * m - 36, rk))
            vz = vz + bm * rem * sin(real(m, rk) * pi * z)
        end do
        z_prev = z
        t_prev = t
        vz_prev = vz
        val = vz * cos(8.0_rk * pi * x)
    end function audit_hiwave_u_ex

    real(rk) function audit_spot2d_f(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: sig = 0.008_rk, x0 = 0.37_rk
        real(rk) :: dx
        dx = x - x0 - nint(x - x0)
        val = cos(12.0_rk * t + 0.2_rk) * exp(-(dx * dx + z * z) / (sig * sig))
    end function audit_spot2d_f

    real(rk) function audit_p1d_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        val = cos(15.0_rk * t + 0.3_rk) * (0.6_rk + 0.4_rk * cos(2.0_rk * pi * x)) &
            * 4.0_rk * z * (1.0_rk - z)
    end function audit_p1d_u_ex

    real(rk) function audit_p1d_u0_only(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        if (abs(t) > 0.0_rk) error stop 'audit_p1d_u0_only called at t /= 0'
        val = audit_p1d_u_ex(x, z, 0.0_rk)
    end function audit_p1d_u0_only

    real(rk) function audit_p1d_g_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk) :: ct, st_t, gx, gxx, hz, hzz, u, ut, lap_u
        ct = cos(15.0_rk * t + 0.3_rk)
        st_t = -15.0_rk * sin(15.0_rk * t + 0.3_rk)
        gx = 0.6_rk + 0.4_rk * cos(2.0_rk * pi * x)
        gxx = -1.6_rk * pi * pi * cos(2.0_rk * pi * x)
        hz = 4.0_rk * z * (1.0_rk - z)
        hzz = -8.0_rk
        u = ct * gx * hz
        ut = st_t * gx * hz
        lap_u = ct * (gxx * hz + gx * hzz)
        val = ut - g_d * lap_u - g_gamma * u * (1.0_rk - u)
    end function audit_p1d_g_src

    real(rk) function audit_wallspot_f(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: sig = 0.009_rk, x0 = 0.37_rk
        real(rk) :: dx
        dx = x - x0 - nint(x - x0)
        val = cos(12.0_rk * t + 0.2_rk) * exp(-(dx * dx + z * z) / (sig * sig))
    end function audit_wallspot_f

    subroutine run_audit_probes()
        character(len=256) :: out_dir, bfile
        type(solver_cfg) :: cfg
        type(pfield) :: u0_f, u_cur, u_nxt, u_end, u_ref, u_co
        type(step_stats) :: st, tot_st, step_st
        type(bl_slice) :: sl_arr(4), sl_sp
        real(rk), allocatable :: alpha_c(:,:,:,:)
        real(rk) :: dts_a(4), dt, t_cur, e_inf, e_l2, w_res, s_res, dummy_ms
        real(rk) :: c0_ex, c2_ex, c4_ex, a01_ex, a11_ex, x_pt, val_mid, val_min, u_pos_ex
        real(rk) :: ec0, ec2, ec4, ea01, ea11, sp_c0, sp_c2, e_004, e_002
        integer :: m_ids_a(4), m_ids_b(3), ns_b(4), ns_c(4), ns_d(4), ns_w(4)
        character(len=10) :: m_nms_a(4), m_nms_b(3)
        character(len=32) :: only_tag, selector
        integer :: part_mode, part_method, part_steps
        integer :: status, im, idt, istep, n_steps, mode_leg, r, b, i, ix, nbx, lx_out, nl_002

        call get_command_argument(2, out_dir)
        only_tag = ''
        if (command_argument_count() >= 3) call get_command_argument(3, only_tag)
        call ops_init()
        ns_b = [4, 8, 16, 32]
        ! Allow an interrupted audit to resume one independent solve at a time.
        part_mode = -1
        part_method = 0
        part_steps = 0
        select case (trim(only_tag))
        case ('p1b', 'p1c')
            if (only_tag == 'p1c' .and. command_argument_count() == 3) then
                part_method = 0
            else
                if (command_argument_count() /= 6) error stop 'p1b/p1c requires mode, method and steps'
                call get_command_argument(4, selector); read(selector, *) part_mode
                call get_command_argument(5, selector); read(selector, *) part_method
                call get_command_argument(6, selector); read(selector, *) part_steps
                if (part_mode < 0 .or. part_mode > 1 .or. part_method < 1 .or. part_method > 3) &
                    error stop 'invalid mode or method'
                if (only_tag == 'p1b' .and. .not. any(ns_b == part_steps)) error stop 'invalid p1b steps'
                if (only_tag == 'p1c' .and. .not. any(ns_b == 2*part_steps)) error stop 'invalid p1c steps'
            end if
        case ('p1d')
            goto 100
        case ('p2a')
            goto 150
        case ('hiwave')
            if (command_argument_count() /= 3) then
                if (command_argument_count() /= 5) error stop 'hiwave requires method and steps'
                call get_command_argument(4, selector); read(selector, *) part_method
                call get_command_argument(5, selector); read(selector, *) part_steps
                if (part_method < 1 .or. part_method > 2 .or. .not. any(ns_b == part_steps)) &
                    error stop 'invalid hiwave selector'
            end if
            goto 200
        case ('p2c')
            goto 250
        case ('p3')
            goto 275
        case ('p4')
            goto 350
        case ('', 'p1a', 'p1_pre', 'p1_p3')
            continue
        case default
            error stop 'unknown audit selector'
        end select

        ! --- Probe 1A: Standalone step_single_quad local error (Case 3, d=0.01) ---
        g_d = 0.01_rk
        g_compat_case = 3
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%uniform_lev = 0
        cfg%min_lev = 5
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144
        cfg%wall_bl_corr = .true.
        dummy_ms = 0.0_rk
        call build_source_field(compat_u0, 0.0_rk, cfg, u0_f, dummy_ms, status)
        if (status /= 0) stop 70

        m_ids_a = [METH_TRAP, METH_SIMPSON, METH_GL2, METH_GL3]
        m_nms_a = ['TRAP      ', 'SIMPSON   ', 'GL2       ', 'GL3       ']
        dts_a = [0.08_rk, 0.04_rk, 0.02_rk, 0.01_rk]
        m_ids_b = [METH_SIMPSON, METH_GL2, METH_GL3]
        m_nms_b = ['SIMPSON   ', 'GL2       ', 'GL3       ']
        ns_b = [4, 8, 16, 32]
        ns_c = [2, 4, 8, 16]

        do mode_leg = 1, merge(1, 0, trim(only_tag) == 'p1_pre'), -1
            if (part_mode >= 0 .and. mode_leg /= part_mode) cycle
            call set_legacy_timeslice(mode_leg == 1)
            do im = 1, 4
                if (only_tag == 'p1b' .or. only_tag == 'p1c') cycle
                do idt = 1, 4
                    dt = dts_a(idt)
                    call step_single_quad(u0_f, compat_f_src, 0.0_rk, dt, m_ids_a(im), cfg, &
                        u_end, st, status)
                    if (status /= 0) stop 71
                    call field_error_grid(u_end, compat_u_ex, dt, 33, 513, e_inf, e_l2, w_res, s_res)
                    write(*, '(*(g0,:,","))') merge('P1A_PRE', 'P1A    ', mode_leg == 1), &
                        trim(m_nms_a(im)), dt, st%fgt_calls, e_inf, e_l2, w_res, st%wall_bl_ms
                end do
            end do

            ! --- Probe 1B: Chained standalone step_single_quad without wall_hist (T=0.16, d=0.01) ---
            do im = 1, 3
                do idt = 1, 4
                    if (only_tag == 'p1a' .or. only_tag == 'p1c') cycle
                    n_steps = ns_b(idt)
                    if (part_method > 0 .and. (im /= part_method .or. n_steps /= part_steps)) cycle
                    cfg%max_phys_boxes = 65536
                    cfg%max_ext_boxes = 262144
                    cfg%max_lev = 12
                    if ((im >= 2 .and. n_steps == 32) .or. (im == 3 .and. n_steps == 16)) then
                        cfg%max_phys_boxes = 131072
                        cfg%max_ext_boxes = 524288
                        cfg%max_lev = 14
                    end if
                    dt = 0.16_rk / real(n_steps, rk)
                    u_cur = u0_f
                    tot_st = step_stats()
                    do istep = 1, n_steps
                        t_cur = real(istep - 1, rk) * dt
                        call step_single_quad(u_cur, compat_f_src, t_cur, dt, m_ids_b(im), cfg, &
                            u_nxt, st, status)
                        if (status /= 0) then
                            write(*,'(*(g0,:,","))') 'P1B_FAIL', mode_leg, im, n_steps, istep, status, &
                                st%fgt_calls, st%fgt_underresolved, st%wall_underresolved
                            stop 72
                        end if
                        tot_st%fgt_calls = tot_st%fgt_calls + st%fgt_calls
                        u_cur = u_nxt
                    end do
                    call field_error_grid(u_cur, compat_u_ex, 0.16_rk, 33, 513, e_inf, e_l2, w_res, s_res)
                    write(*, '(*(g0,:,","))') merge('P1B_PRE', 'P1B    ', mode_leg == 1), &
                        trim(m_nms_b(im)), n_steps, dt, tot_st%fgt_calls, e_inf, e_l2, w_res
                end do
            end do

            ! --- Probe 1C: solve_forced_linear with wall_hist (T=0.16, d=0.01) ---
            do im = 1, 3
                do idt = 1, 4
                    if (only_tag == 'p1a' .or. only_tag == 'p1b') cycle
                    cfg%max_phys_boxes = 65536
                    cfg%max_ext_boxes = 262144
                    cfg%max_lev = 12
                    n_steps = ns_c(idt)
                    if (part_method > 0 .and. (im /= part_method .or. n_steps /= part_steps)) cycle
                    if (im == 3 .and. n_steps == 16) then
                        cfg%max_phys_boxes = 131072
                        cfg%max_ext_boxes = 524288
                        cfg%max_lev = 14
                    end if
                    dt = 0.16_rk / real(n_steps, rk)
                    call solve_forced_linear(compat_u0, compat_f_src, 0.16_rk, n_steps, &
                        m_ids_b(im), cfg, u_end, tot_st, step_st, status)
                    if (status /= 0) then
                        write(*,'(*(g0,:,","))') 'P1C_FAIL', mode_leg, im, n_steps, status, tot_st%fgt_calls, &
                            tot_st%fgt_underresolved, tot_st%wall_underresolved
                        stop 73
                    end if
                    call field_error_grid(u_end, compat_u_ex, 0.16_rk, 33, 513, e_inf, e_l2, w_res, s_res)
                    write(*, '(*(g0,:,","))') merge('P1C_PRE', 'P1C    ', mode_leg == 1), &
                        trim(m_nms_b(im)), n_steps, dt, tot_st%fgt_calls, e_inf, e_l2, w_res
                end do
            end do
        end do
        call set_legacy_timeslice(.false.)
        if (only_tag == 'p1a' .or. only_tag == 'p1b' .or. only_tag == 'p1c' .or. only_tag == 'p1_pre') return
        if (trim(only_tag) == 'p1_p3') goto 300

100     continue
        ! --- Probe 1D: Incompatible semilinear g|_w != 0 (T=0.16, d=0.05) ---
        g_d = 0.05_rk
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%uniform_lev = 0
        cfg%min_lev = 3
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144
        cfg%wall_bl_corr = .true.
        ns_d = [8, 16, 32, 64]
        do im = 1, 2
            do idt = 1, 4
                n_steps = ns_d(idt)
                dt = 0.16_rk / real(n_steps, rk)
                call solve_forced_semilinear(audit_p1d_u0_only, audit_p1d_g_src, g_gamma, &
                    0.16_rk, n_steps, 4, merge(SEMI_IMPLICIT_PT, SEMI_PC_AB_AM, im == 1), &
                    cfg, u_end, tot_st, step_st, status)
                if (status /= 0) stop 74
                call field_error_grid(u_end, audit_p1d_u_ex, 0.16_rk, 97, 129, e_inf, e_l2, w_res, s_res)
                write(*, '(*(g0,:,","))') 'P1D', merge('SEMI_AM4', 'SEMI_PC4', im == 1), &
                    n_steps, dt, tot_st%fgt_calls, e_inf, e_l2, w_res
            end do
        end do

        if (only_tag == 'p1d') return
150     continue
        ! --- Probe 2A: Wall trace & normal derivative accuracy (pre vs post) ---
        do mode_leg = 1, 0, -1
            call bl_set_legacy_window(mode_leg == 1)
            do r = 0, 3
                t_cur = 0.10_rk + 0.5_rk * (1.0_rk + cos(pi * real(r, rk) / 3.0_rk)) * 0.04_rk
                call bl_extract_slice_fun(audit_hiwave_f, t_cur, 0.15_rk, 0.04_rk, 0, 9, 3, sl_arr(r + 1))
            end do
            call bl_compute_alpha(4, sl_arr, 0.14_rk, 0.15_rk, 0.04_rk, 3, lx_out, alpha_c)
            c0_ex = cos(15.0_rk * 0.14_rk + 0.3_rk)
            c2_ex = -((6.0_rk * pi)**2) * c0_ex
            c4_ex = ((6.0_rk * pi)**4) * c0_ex
            a01_ex = -0.15_rk * ((8.0_rk * pi)**2) * c0_ex + 15.0_rk * sin(15.0_rk * 0.14_rk + 0.3_rk)
            a11_ex = -((6.0_rk * pi)**2) * a01_ex
            ec0 = 0.0_rk; ec2 = 0.0_rk; ec4 = 0.0_rk; ea01 = 0.0_rk; ea11 = 0.0_rk
            nbx = 2**lx_out
            do b = 1, nbx
                do i = 1, nq
                    ix = (b - 1) * nq + i
                    x_pt = (real(b, rk) - 0.5_rk + 0.5_rk * snode(i)) / real(nbx, rk)
                    ec0 = max(ec0, abs(alpha_c(ix, 0, 0, 0) - c0_ex * cos(8.0_rk * pi * x_pt)) / abs(c0_ex))
                    ec2 = max(ec2, abs(alpha_c(ix, 1, 0, 0) - c2_ex * cos(8.0_rk * pi * x_pt)) / abs(c2_ex))
                    ec4 = max(ec4, abs(alpha_c(ix, 2, 0, 0) - c4_ex * cos(8.0_rk * pi * x_pt)) / abs(c4_ex))
                    ea01 = max(ea01, abs(alpha_c(ix, 0, 1, 0) - a01_ex * cos(8.0_rk * pi * x_pt)) / abs(a01_ex))
                    ea11 = max(ea11, abs(alpha_c(ix, 1, 1, 0) - a11_ex * cos(8.0_rk * pi * x_pt)) / abs(a11_ex))
                end do
            end do
            deallocate(alpha_c)

            call bl_extract_slice_fun(audit_spot2d_f, 0.10_rk, 0.05_rk, 0.02_rk, 0, 9, 1, sl_sp)
            c0_ex = cos(1.4_rk)
            c2_ex = -(2.0_rk / (0.008_rk**2)) * cos(1.4_rk)
            sp_c0 = 0.0_rk; sp_c2 = 0.0_rk
            do i = 1, 4096
                x_pt = (real(i, rk) - 0.5_rk) / 4096.0_rk
                sp_c0 = max(sp_c0, abs(eval_1d_per(sl_sp%lev_x, sl_sp%c(:, 0, 0), x_pt) - &
                    c0_ex * exp(-((x_pt - 0.37_rk)**2) / (0.008_rk**2))) / abs(c0_ex))
                sp_c2 = max(sp_c2, abs(eval_1d_per(sl_sp%lev_x, sl_sp%c(:, 1, 0), x_pt) - &
                    c2_ex * exp(-((x_pt - 0.37_rk)**2) / (0.008_rk**2))) / abs(c2_ex))
            end do
            write(*, '(*(g0,:,","))') 'P2_DERIV', merge('pre ', 'post', mode_leg == 1), &
                lx_out, ec0, ec2, ec4, ea01, ea11, sl_sp%lev_x, sp_c0, sp_c2
        end do
        call bl_set_legacy_window(.false.)

        if (only_tag == 'p2a') return
        ! --- Probe 2B: High-wavenumber incompatible source PDE (d=0.15, T=0.16) ---
200     continue
        g_d = 0.15_rk
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%uniform_lev = 0
        cfg%min_lev = 4
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 131072
        cfg%max_ext_boxes = 524288
        cfg%wall_bl_corr = .true.
        do im = 1, 2
            do idt = 1, 4
                n_steps = ns_b(idt)
                if (part_method > 0 .and. (im /= part_method .or. n_steps /= part_steps)) cycle
                if (im == 2 .and. n_steps == 32) then
                    cfg%min_lev = 7
                    cfg%max_phys_boxes = 196608
                    cfg%max_ext_boxes = 786432
                    cfg%max_lev = 12
                end if
                dt = 0.16_rk / real(n_steps, rk)
                call solve_forced_linear(compat_u0, audit_hiwave_f, 0.16_rk, n_steps, &
                    merge(METH_SIMPSON, METH_GL3, im == 1), cfg, u_end, tot_st, step_st, status)
                if (status /= 0) then
                    write(*,'(*(g0,:,","))') 'HIWAVE_FAIL', im, n_steps, status, tot_st%fgt_calls, &
                        tot_st%fgt_underresolved, tot_st%wall_underresolved
                    stop 75
                end if
                call field_error_grid(u_end, audit_hiwave_u_ex, 0.16_rk, 129, 257, &
                    e_inf, e_l2, w_res, s_res)
                write(*, '(*(g0,:,","))') 'P2_HIWAVE', merge('SIMPSON', 'GL3    ', im == 1), &
                    n_steps, dt, tot_st%fgt_calls, e_inf, e_l2, w_res, step_st%nleaf_out
            end do
        end do
        if (trim(only_tag) == 'hiwave') return

250     continue
        ! --- Probe 2C: Narrow near-wall Gaussian spot (sigma=0.009, d=0.05, T=0.08, pre & post) ---
        g_d = 0.05_rk
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-11_rk
        cfg%tol_tree = 1.0e-12_rk
        cfg%uniform_lev = 0
        cfg%min_lev = 4
        cfg%max_lev = 12
        cfg%extra_levels = 6
        cfg%max_phys_boxes = 65536
        cfg%max_ext_boxes = 262144
        cfg%wall_bl_corr = .true.
        ns_w = [4, 8, 16, 32]
        do mode_leg = 1, 0, -1
            call bl_set_legacy_window(mode_leg == 1)
            do idt = 1, 4
                n_steps = ns_w(idt)
                dt = 0.08_rk / real(n_steps, rk)
                write(bfile, '(a,a,a,i0,a)') trim(out_dir), '/', &
                    trim(merge('wspot_pre_ ', 'wspot_post_', mode_leg == 1)), n_steps, '.bin'
                call solve_forced_linear(compat_u0, audit_wallspot_f, 0.08_rk, n_steps, &
                    METH_SIMPSON, cfg, u_end, tot_st, step_st, status)
                if (status /= 0) stop 76
                call dump_pfield(trim(bfile), u_end)
                call field_error_grid(u_end, compat_u0, 0.08_rk, 257, 65, e_inf, e_l2, w_res, s_res)
                write(*, '(*(g0,:,","))') 'P2_WALLSPOT', trim(merge('pre ', 'post', mode_leg == 1)), &
                    n_steps, dt, tot_st%fgt_calls, w_res, s_res, step_st%nleaf_out, &
                    step_st%max_lev_out, tot_st%wall_bl_ms, trim(bfile)
            end do
        end do
        call bl_set_legacy_window(.false.)

        if (only_tag == 'p2c') return
275     continue
        ! --- Probe 3: Semilinear 256-pt dealiasing & Citardauq physical branch ---
        cfg = solver_cfg()
        cfg%d = 0.02_rk
        cfg%eps_fgt = 1.0e-11_rk
        cfg%tol_tree = 1.0e-11_rk
        cfg%uniform_lev = 0
        cfg%min_lev = 2
        cfg%max_lev = 7
        cfg%extra_levels = 2
        call solve_forced_semilinear(audit_bub_u0, zero_g_src, 10.0_rk, 0.02_rk, 1, &
            2, SEMI_PC_AB_AM, cfg, u_co, tot_st, step_st, status)
        if (status /= 0) stop 77
        nl_002 = step_st%nleaf_out
        im = step_st%max_lev_out
        cfg%min_lev = 5
        call solve_forced_semilinear(audit_bub_u0, zero_g_src, 10.0_rk, 0.02_rk, 1, &
            2, SEMI_PC_AB_AM, cfg, u_ref, tot_st, step_st, status)
        if (status /= 0) stop 78
        e_inf = 0.0_rk
        do i = 0, 64
            do b = 0, 64
                e_inf = max(e_inf, abs(field_eval_pt(u_co, real(i, rk) / 65.0_rk, real(b, rk) / 64.0_rk) &
                    - field_eval_pt(u_ref, real(i, rk) / 65.0_rk, real(b, rk) / 64.0_rk)))
            end do
        end do
        write(*, '(*(g0,:,","))') 'P3_ALIAS', nl_002, im, e_inf

300     continue
        cfg = solver_cfg()
        cfg%eps_fgt = 1.0e-11_rk
        cfg%tol_tree = 1.0e-11_rk
        cfg%uniform_lev = 0
        cfg%d = 0.02_rk
        cfg%min_lev = 3
        cfg%max_lev = 5
        cfg%extra_levels = 2
        ! Match the isolated positive-Jacobian root selftest. Iterative wall
        ! feedback changes the algebraic equation that defines the analytic root.
        cfg%wall_bl_corr = .false.
        call solve_forced_semilinear(compat_u0, audit_branch_g, 24.0_rk, 0.10_rk, 1, &
            2, SEMI_IMPLICIT_PT, cfg, u_co, tot_st, step_st, status)
        if (status /= 0) stop 79
        val_mid = field_eval_pt(u_co, 0.5_rk, 0.5_rk)
        val_min = huge(1.0_rk)
        do i = 0, 64
            do b = 1, 63
                val_min = min(val_min, field_eval_pt(u_co, real(i, rk) / 64.0_rk, real(b, rk) / 64.0_rk))
            end do
        end do
        ! At the midpoint the AM2 source includes both g(t+h) and H(h)g(t).
        u_pos_ex = (0.2_rk + sqrt(0.04_rk + 4.8_rk * 0.0025_rk * &
            (1.0_rk + exp(-cfg%d * pi**2 * 0.10_rk)))) / 2.4_rk
        if (abs(val_mid - u_pos_ex) > 1.e-9_rk .or. val_min <= 0.0_rk) error stop 'physical branch mismatch'
        write(*, '(*(g0,:,","))') 'P3_BRANCH', status, val_mid, u_pos_ex, val_min
        if (only_tag == 'p1_p3' .or. only_tag == 'p3') return
350     continue

        ! --- Probe 4: Same-leaf spectral cancellation guard (max_lev = 10 vs 11) ---
        g_d = 0.01_rk
        g_compat_case = 3
        do im = 10, 11
            cfg = solver_cfg()
            cfg%d = g_d
            cfg%eps_fgt = 1.0e-12_rk
            cfg%tol_tree = 1.0e-13_rk
            cfg%uniform_lev = 0
            cfg%min_lev = 4
            cfg%max_lev = im
            cfg%extra_levels = 6
            cfg%max_phys_boxes = 65536
            cfg%max_ext_boxes = 262144
            cfg%wall_bl_corr = .true.
            dummy_ms = 0.0_rk
            call build_source_field(compat_u0, 0.0_rk, cfg, u0_f, dummy_ms, status)
            if (status /= 0) error stop 'forced benchmark setup or step failed'
            call step_single_quad(u0_f, compat_f_src, 0.0_rk, 0.04_rk, METH_GL3, cfg, &
                u_end, st, status)
                if (status /= 0) error stop 'forced benchmark setup or step failed'
            call field_error_grid(u_end, compat_u_ex, 0.04_rk, 33, 513, e_004, e_l2, w_res, s_res)
            call step_single_quad(u0_f, compat_f_src, 0.0_rk, 0.02_rk, METH_GL3, cfg, &
                u_end, st, status)
                if (status /= 0) error stop 'forced benchmark setup or step failed'
            call field_error_grid(u_end, compat_u_ex, 0.02_rk, 33, 513, e_002, e_l2, w_res, s_res)
            write(*, '(*(g0,:,","))') 'PPG', im, e_004, e_002, st%nleaf_out
        end do
    end subroutine run_audit_probes

    ! =========================================================================
    ! Subcommand 11: bench_varstep_adapt
    !   Benchmarks variable-step oscillatory-grid EAM3/4 & semilinear EAB-EAM,
    !   plus embedded variable-dt controller (METH_SIMPSON vs METH_EAM3 vs METH_EAM4)
    !   on a multi-timescale pulsed incompatible-wall problem.
    ! =========================================================================
    real(rk) function pulse_u_ex(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: t_p = 0.075_rk, w_p = 0.018_rk
        real(rk) :: env
        env = 1.0_rk + 4.0_rk * exp(-((t - t_p) / w_p)**2)
        val = env * (0.6_rk + 0.4_rk * cos(2.0_rk * pi * x)) * 4.0_rk * z * (1.0_rk - z)
    end function pulse_u_ex

    real(rk) function pulse_f_src(x, z, t) result(val)
        real(rk), intent(in) :: x, z, t
        real(rk), parameter :: t_p = 0.075_rk, w_p = 0.018_rk
        real(rk) :: env, denv, gx, gxx, hz, hzz
        env = 1.0_rk + 4.0_rk * exp(-((t - t_p) / w_p)**2)
        denv = 4.0_rk * (-2.0_rk * (t - t_p) / (w_p * w_p)) * exp(-((t - t_p) / w_p)**2)
        gx = 0.6_rk + 0.4_rk * cos(2.0_rk * pi * x)
        gxx = -1.6_rk * pi * pi * cos(2.0_rk * pi * x)
        hz = 4.0_rk * z * (1.0_rk - z)
        hzz = -8.0_rk
        val = denv * gx * hz - g_d * env * (gxx * hz + gx * hzz)
    end function pulse_f_src

    subroutine run_bench_varstep_adapt()
        type(solver_cfg) :: cfg
        type(adapt_dt_cfg) :: dt_cfg
        type(dt_trace_entry), allocatable :: trace(:)
        type(pfield) :: u_end
        type(step_stats) :: tot_st, step_st
        integer, parameter :: ns_list(4) = [8, 16, 32, 64]
        real(rk), parameter :: tols(4) = [1.0e-3_rk, 2.0e-4_rk, 4.0e-5_rk, 8.0e-6_rk]
        integer, parameter :: ad_meths(3) = [METH_SIMPSON, METH_EAM3, METH_EAM4]
        character(len=10), parameter :: ad_names(3) = ['SIMPSON   ', 'EAM3      ', 'EAM4      ']
        real(rk), allocatable :: dt_seq(:)
        real(rk) :: e_inf, e_l2, w_res, s_res, dt_min_u, dt_max_u
        integer :: idt, n_steps, status, im, itol, n_acc, n_rej, k

        ! Part A: Variable-step oscillatory-grid convergence (k_0 = 0 incompatible wall, T = 0.16)
        g_d = 0.05_rk
        g_compat_case = 3
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%min_lev = 5
        cfg%max_lev = 12
        cfg%extra_levels = 6

        do im = 1, 2
            do idt = 1, 4
                n_steps = ns_list(idt)
                allocate(dt_seq(n_steps))
                call make_osc_dt_seq(n_steps, 0.16_rk, 0.45_rk, dt_seq)
                call solve_forced_linear_varstep(compat_u0, compat_f_src, n_steps, dt_seq, &
                    merge(METH_EAM3, METH_EAM4, im == 1), cfg, u_end, tot_st, step_st, status)
                if (status /= 0) stop 96
                call field_error_grid(u_end, compat_u_ex, 0.16_rk, 65, 257, e_inf, e_l2, w_res, s_res)
                write(*, '(*(g0,:,","))') 'VARSTEP_LIN', merge('EAM3', 'EAM4', im == 1), &
                    n_steps, minval(dt_seq), maxval(dt_seq), tot_st%fgt_calls, step_st%fgt_calls, &
                    e_inf, e_l2, w_res, tot_st%step_total_ms
                deallocate(dt_seq)
            end do
        end do

        ! Part B: Variable-step semilinear oscillatory-grid convergence (g|_w /= 0, T = 0.16)
        cfg%min_lev = 5
        cfg%max_lev = 12
        cfg%extra_levels = 6
        do im = 1, 3
            do idt = 1, 4
                n_steps = ns_list(idt)
                allocate(dt_seq(n_steps))
                call make_osc_dt_seq(n_steps, 0.16_rk, 0.45_rk, dt_seq)
                call solve_forced_semilinear_varstep(audit_p1d_u0_only, audit_p1d_g_src, &
                    g_gamma, n_steps, dt_seq, 4, im, cfg, u_end, tot_st, step_st, status)
                if (status /= 0) stop 97
                call field_error_grid(u_end, audit_p1d_u_ex, 0.16_rk, 65, 129, &
                    e_inf, e_l2, w_res, s_res)
                write(*, '(*(g0,:,","))') 'VARSTEP_SEMI', im, n_steps, minval(dt_seq), &
                    maxval(dt_seq), tot_st%fgt_calls, step_st%fgt_calls, e_inf, e_l2, w_res, &
                    tot_st%step_total_ms
                deallocate(dt_seq)
            end do
        end do

        ! Part C: Multi-timescale pulsed incompatible-wall problem (f|_w /= 0, T = 0.20)
        ! comparing single-step SIMPSON vs variable-step multistep EAM3 and EAM4.
        g_d = 0.05_rk
        cfg = solver_cfg()
        cfg%d = g_d
        cfg%eps_fgt = 1.0e-12_rk
        cfg%tol_tree = 1.0e-13_rk
        cfg%min_lev = 5
        cfg%max_lev = 12
        cfg%extra_levels = 6

        do im = 1, 3
            do itol = 1, 4
                dt_cfg = adapt_dt_cfg(atol=tols(itol), rtol=tols(itol), dt_init=0.020_rk, &
                    dt_min=5.0e-5_rk, dt_max=0.050_rk, max_steps=1024)
                call solve_forced_adaptive_dt(pulse_u_ex, pulse_f_src, 0.20_rk, &
                    ad_meths(im), cfg, dt_cfg, u_end, tot_st, n_acc, n_rej, trace, status)
                if (status /= 0) stop 98
                call field_error_grid(u_end, pulse_u_ex, 0.20_rk, 65, 129, e_inf, e_l2, w_res, s_res)
                dt_min_u = huge(1.0_rk)
                dt_max_u = 0.0_rk
                do k = 1, size(trace)
                    if (trace(k)%accepted) then
                        dt_min_u = min(dt_min_u, trace(k)%dt)
                        dt_max_u = max(dt_max_u, trace(k)%dt)
                    end if
                end do
                write(*, '(*(g0,:,","))') 'ADAPT_DT', trim(ad_names(im)), tols(itol), &
                    n_acc, n_rej, tot_st%fgt_calls, dt_min_u, dt_max_u, e_inf, e_l2, &
                    w_res, tot_st%step_total_ms
            end do
        end do
    end subroutine run_bench_varstep_adapt

end program forced_driver
