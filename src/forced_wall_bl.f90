! Near-wall short-time asymptotic quadrature deficit correction for clipped MOI-FGT.
! Eliminates boundary-layer temporal order reduction when even wall-normal derivatives
! d_z^(2k) f|_{z=0,1} /= 0 (including f|_{z=0,1} /= 0), with 0 FMM calls and 0 extra FGT calls.
module forced_wall_bl
    use moi_cheb, only: rk, nq, np, pi, snode, v2c, cheb_init, interp_matrix
    use moi_tree, only: qtree, tree_split, tree_leaf_at, box_geom, tree_norms, tree_valid, &
        tree_eval_pt, tree_capacity_limit
    use forced_tree_ops, only: pfield, space_time_fun, ops_init, field_valid, &
        prolong_to_children, box_l2_diff, field_coarsen, tree_balance_safe
    use iso_fortran_env, only: real32, real_kinds
    use ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private

    integer, parameter :: qp_req = selected_real_kind(33, 4931)
    integer, parameter :: qp = merge(qp_req, real_kinds(size(real_kinds)), qp_req > 0)
    integer, parameter, public :: BL_M_MAX = 5
    integer, parameter :: NCZ = 11
    integer, parameter :: NCX = 11
    integer, parameter :: MAX_H_STEPS = 11
    integer, parameter :: MAX_HIST_SLICES = 8, MAX_QUAD_NODES = 8
    integer, parameter :: MAX_WALL_LEV = 14
    integer, parameter :: ROW_CACHE_SZ = 64

    type, public :: bl_slice
        real(rk) :: tau = 0.0_rk
        integer :: lev_x = 0
        integer :: nx = 0
        integer :: k_max = 0
        logical :: from_pfield = .false.
        real(rk), allocatable :: c(:,:,:)   ! (nx, 0:BL_M_MAX, 0:1)
        ! The derivative window depends on both inputs (including the floor
        ! used by the extractor). A hand-built or extrapolated slice has no key.
        real(rk) :: d = 0._rk, dt = 0._rk
        logical :: legacy = .false.
        integer :: uniform_lev = 0, max_lev = 0
        procedure(space_time_fun), pointer, nopass :: source => null()
    end type bl_slice

    type, public :: bl_hist
        integer :: count = 0
        type(bl_slice) :: sl(MAX_HIST_SLICES)
    end type bl_hist

    public :: bl_init, ierfc_vec, bl_moment_mu, bl_deficit_scalar
    public :: bl_hist_valid, bl_slice_valid
    public :: bl_hist_reset, bl_hist_insert, bl_hist_push_fun, bl_hist_push_pfield, bl_hist_find_slice
    public :: bl_extract_slice_fun, bl_extract_slice_pfield, bl_extract_wall_derivs_pt
    public :: bl_near_wall_max_lev, field_balance_prolong, bl_extrapolate_slice
    public :: bl_compute_alpha, bl_apply_to_field, bl_set_legacy_window, eval_1d_per

    logical, save :: bl_ready = .false.
    logical, save :: bl_legacy_win = .false.
    real(rk), save :: xi_cz(NCZ), row_d2k(0:BL_M_MAX, NCZ), row_d2k_l1(0:BL_M_MAX)
    real(rk), save :: markov_cz(0:BL_M_MAX), v2c_cz_tail(2, NCZ)
    real(rk), save :: eta_cx(NCX), row_d2x_mid(NCX), row_d2x_l1, v2c_cx_tail(2, NCX)
    real(rk), save :: m_probe3(3, nq)
    real(rk), save :: fact_tbl(0:2 * (BL_M_MAX + 2))
    real(rk), save :: u_gl64(64), w_gl64(64)
    real(rk), save :: m_wall_x(3, nq)

contains

    subroutine build_lobatto_d1_qp(n, x_q, d1_q)
        integer, intent(in) :: n
        real(qp), intent(out) :: x_q(n), d1_q(n, n)
        real(qp), parameter :: pi_q = 4.0_qp * atan(1.0_qp)
        real(qp) :: wt(n), s_row
        integer :: i, j

        do i = 1, n
            x_q(i) = cos(pi_q * real(i - 1, qp) / real(n - 1, qp))
            wt(i) = 1.0_qp
            if (i == 1 .or. i == n) wt(i) = 2.0_qp
            if (mod(i - 1, 2) == 1) wt(i) = -wt(i)
        end do

        d1_q = 0.0_qp
        do i = 1, n
            s_row = 0.0_qp
            do j = 1, n
                if (i /= j) then
                    d1_q(i, j) = (wt(i) / wt(j)) / (x_q(i) - x_q(j))
                    s_row = s_row + d1_q(i, j)
                end if
            end do
            d1_q(i, i) = -s_row
        end do
    end subroutine build_lobatto_d1_qp

    subroutine bl_init()
        real(qp) :: x_cz(NCZ), d1_cz(NCZ, NCZ), d2_cz(NCZ, NCZ), dk_cz(NCZ, NCZ)
        real(qp) :: x_cx(NCX), d1_cx(NCX, NCX), d2_cx(NCX, NCX)
        real(qp), parameter :: pi_q = 4.0_qp * atan(1.0_qp)
        real(qp), parameter :: edges_q(5) = [0.0_qp, 1.4_qp, 3.2_qp, 5.6_qp, 9.2_qp]
        real(qp) :: xg16(16), wg16(16), xq, p0, p1, p2, dp, a_q, b_q, g_i, g_m, mk_q
        integer :: i, k, m, r, it, isub

        if (bl_ready) return
        call ops_init()
        call cheb_init()
        call interp_matrix([-1.0_rk, 0.0_rk, 1.0_rk], m_wall_x)
        call interp_matrix([-0.5_rk, 0.0_rk, 0.5_rk], m_probe3)

        fact_tbl(0) = 1.0_rk
        do i = 1, ubound(fact_tbl, 1)
            fact_tbl(i) = fact_tbl(i - 1) * real(i, rk)
        end do

        ! Precompute 4-panel x 16-pt = 64-pt positive Gauss-Legendre rule on u in [0, 9.2].
        do i = 1, 8
            xq = -cos(pi_q * (real(i, qp) - 0.25_qp) / 16.5_qp)
            do it = 1, 8
                p0 = 1.0_qp
                p1 = xq
                do k = 2, 16
                    p2 = (real(2 * k - 1, qp) * xq * p1 - real(k - 1, qp) * p0) / real(k, qp)
                    p0 = p1
                    p1 = p2
                end do
                dp = 16.0_qp * (xq * p1 - p0) / (xq * xq - 1.0_qp)
                xq = xq - p1 / dp
            end do
            xg16(i) = xq
            xg16(17 - i) = -xq
            wg16(i) = 2.0_qp / ((1.0_qp - xq * xq) * dp * dp)
            wg16(17 - i) = wg16(i)
        end do
        do isub = 1, 4
            a_q = edges_q(isub)
            b_q = edges_q(isub + 1)
            do i = 1, 16
                k = (isub - 1) * 16 + i
                u_gl64(k) = real(0.5_qp * (a_q + b_q) + 0.5_qp * (b_q - a_q) * xg16(i), rk)
                w_gl64(k) = real((2.0_qp / sqrt(pi_q)) * 0.5_qp * (b_q - a_q) * wg16(i), rk)
            end do
        end do

        call build_lobatto_d1_qp(NCZ, x_cz, d1_cz)
        xi_cz = real(x_cz, rk)
        d2_cz = matmul(d1_cz, d1_cz)
        dk_cz = 0.0_qp
        do i = 1, NCZ
            dk_cz(i, i) = 1.0_qp
        end do
        do k = 0, BL_M_MAX
            row_d2k(k, :) = real(dk_cz(1, :), rk)
            row_d2k_l1(k) = real(sum(abs(dk_cz(1, :))), rk)
            mk_q = 1.0_qp
            do r = 0, 2 * k - 1
                mk_q = mk_q * real((NCZ - 1)**2 - r * r, qp) / real(2 * r + 1, qp)
            end do
            markov_cz(k) = real(mk_q, rk)
            if (k < BL_M_MAX) dk_cz = matmul(d2_cz, dk_cz)
        end do
        do m = NCZ - 2, NCZ - 1
            g_m = merge(2.0_qp, 1.0_qp, m == 0 .or. m == NCZ - 1)
            do i = 1, NCZ
                g_i = merge(2.0_qp, 1.0_qp, i == 1 .or. i == NCZ)
                v2c_cz_tail(m - (NCZ - 3), i) = real((2.0_qp / (real(NCZ - 1, qp) * g_m * g_i)) &
                    * cos(pi_q * real(m * (i - 1), qp) / real(NCZ - 1, qp)), rk)
            end do
        end do

        call build_lobatto_d1_qp(NCX, x_cx, d1_cx)
        eta_cx = real(x_cx, rk)
        d2_cx = matmul(d1_cx, d1_cx)
        row_d2x_mid = real(d2_cx((NCX + 1) / 2, :), rk)
        row_d2x_l1 = real(sum(abs(d2_cx((NCX + 1) / 2, :))), rk)
        do m = NCX - 2, NCX - 1
            g_m = merge(2.0_qp, 1.0_qp, m == 0 .or. m == NCX - 1)
            do i = 1, NCX
                g_i = merge(2.0_qp, 1.0_qp, i == 1 .or. i == NCX)
                v2c_cx_tail(m - (NCX - 3), i) = real((2.0_qp / (real(NCX - 1, qp) * g_m * g_i)) &
                    * cos(pi_q * real(m * (i - 1), qp) / real(NCX - 1, qp)), rk)
            end do
        end do

        bl_ready = .true.
    end subroutine bl_init

    ! Evaluate [i^0 erfc(xi), ..., i^n_max erfc(xi)] stably across xi >= 0 with <1e-14 rel/abs error.
    subroutine ierfc_vec(n_max, xi, val)
        integer, intent(in) :: n_max
        real(rk), intent(in) :: xi
        real(rk), intent(out) :: val(0:)

        real(rk), parameter :: two_over_sqrt_pi = 1.12837916709551257389615890312154517_rk
        real(rk) :: xi_c, xi_hi, xi_lo, i_m1, cur, up_hi, up_lo
        real(rk) :: g_next2, g_next1, g_cur, norm, wt_exp(64), u_pow(64)
        integer :: n, m, n_top

        call bl_init()
        if (n_max < 0 .or. n_max >= size(val) .or. n_max > huge(n_max)-256 .or. .not. ieee_is_finite(xi)) then
            val = ieee_value(0._rk,ieee_quiet_nan)
            return
        end if
        val = 0.0_rk
        xi_c = max(0.0_rk, xi)
        if (xi_c > 6.8_rk) return

        xi_hi = real(real(xi_c, real32), rk)
        xi_lo = xi_c - xi_hi
        i_m1 = two_over_sqrt_pi * exp(-(xi_hi * xi_hi)) * exp(-xi_lo * (2.0_rk * xi_hi + xi_lo))

        if (xi_c <= 1.25_rk) then
            val(0) = erfc(xi_c)
            if (n_max == 0) return
            ! Positive-weight 64-pt composite Gauss-Legendre integral: zero cancellation!
            do m = 1, 64
                cur = xi_c + u_gl64(m)
                up_hi = real(real(cur, real32), rk)
                up_lo = cur - up_hi
                wt_exp(m) = w_gl64(m) * exp(-(up_hi * up_hi)) &
                    * exp(-up_lo * (2.0_rk * up_hi + up_lo))
                u_pow(m) = 1.0_rk
            end do
            do n = 1, n_max
                u_pow = u_pow * (u_gl64 / real(n, rk))
                val(n) = sum(wt_exp * u_pow)
            end do
        else
            n_top = n_max + max(135, ceiling(320.0_rk / (xi_c * xi_c)))
            g_next2 = 0.0_rk
            g_next1 = 2.0_rk**(-256)
            do m = n_top, 1, -1
                g_cur = 2.0_rk * xi_c * g_next1 + 2.0_rk * real(m, rk) * g_next2
                if (g_cur > 2.0_rk**256) then
                    g_cur = g_cur * (2.0_rk**(-256))
                    g_next1 = g_next1 * (2.0_rk**(-256))
                    val = val * (2.0_rk**(-256))
                end if
                if (m - 1 <= n_max) val(m - 1) = g_next1
                g_next2 = g_next1
                g_next1 = g_cur
            end do
            norm = i_m1 / g_next1
            val = val * norm
        end if
    end subroutine ierfc_vec

    logical function valid_window(d,dt) result(ok)
        real(rk), intent(in) :: d,dt
        ok = .false.
        if (.not. all(ieee_is_finite([d,dt]))) return
        if (min(d,dt) <= 0._rk) return
        ok = ieee_is_finite(4._rk*d*dt) .and. 4._rk*d*dt > 0._rk
    end function valid_window

    logical function valid_quadrature(d,n_q,s_nodes,w_nodes) result(ok)
        real(rk), intent(in) :: d, s_nodes(:), w_nodes(:)
        integer, intent(in) :: n_q
        integer :: i
        ok = .false.
        if (n_q < 1 .or. n_q > min(size(s_nodes),size(w_nodes))) return
        if (.not. all(ieee_is_finite(w_nodes(:n_q)))) return
        do i = 1,n_q
            if (.not. ieee_is_finite(s_nodes(i))) return
            if (s_nodes(i) < 0._rk) return
            if (s_nodes(i) == 0._rk) cycle
            if (.not. valid_window(d,s_nodes(i))) return
        end do
        ok = .true.
    end function valid_quadrature

    ! Exact closed-form moment mu_{k,q}(zeta, h) = int_0^h s^q * J_k(zeta, s) ds.
    real(rk) function bl_moment_mu(k, q, zeta, d, h) result(mu)
        integer, intent(in) :: k, q
        real(rk), intent(in) :: zeta, d, h
        real(rk) :: ie(0:2 * (BL_M_MAX + 2)), xi, sgn, j_val, qf
        integer :: n_need, r

        call bl_init()
        mu = ieee_value(0._rk,ieee_quiet_nan)
        if (k < 0 .or. k > BL_M_MAX+1 .or. q < 0) return
        if (q > BL_M_MAX+1-k) return
        if (.not. ieee_is_finite(zeta) .or. .not. valid_window(d,h)) return
        mu = 0.0_rk
        n_need = 2 * (k + 1 + q)
        xi = max(0.0_rk, zeta) / sqrt(4.0_rk * d * h)
        if (xi > 6.8_rk) return
        call ierfc_vec(n_need, xi, ie(0:n_need))

        qf = fact_tbl(q)
        do r = 0, q
            sgn = merge(-1.0_rk, 1.0_rk, mod(r, 2) == 1)
            j_val = ((4.0_rk * h)**(k + 1 + r)) * ie(2 * (k + 1 + r))
            mu = mu + sgn * (qf / fact_tbl(q - r)) * (h**(q - r)) * j_val
        end do
    end function bl_moment_mu

    ! Quadrature deficit D_Q[s^q J_k(zeta, s)] for a single half-space branch zeta >= 0.
    real(rk) function bl_deficit_scalar(k, q, zeta, d, h, n_q, s_nodes, w_nodes) result(def_val)
        integer, intent(in) :: k, q, n_q
        real(rk), intent(in) :: zeta, d, h, s_nodes(:), w_nodes(:)
        real(rk) :: mu, qsum, sm, xi_m, ie_m(0:2 * BL_M_MAX)
        integer :: m

        call bl_init()
        def_val = ieee_value(0._rk,ieee_quiet_nan)
        if (k < 0 .or. k > BL_M_MAX) return
        if (.not. valid_quadrature(d,n_q,s_nodes,w_nodes)) return
        mu = bl_moment_mu(k, q, zeta, d, h)
        if (.not. ieee_is_finite(mu)) return
        qsum = 0.0_rk
        do m = 1, n_q
            sm = s_nodes(m)
            if (sm > 0.0_rk) then
                xi_m = max(0.0_rk, zeta) / sqrt(4.0_rk * d * sm)
                if (xi_m <= 6.8_rk) then
                    call ierfc_vec(2 * k, xi_m, ie_m(0:2 * k))
                    qsum = qsum + w_nodes(m) * (sm**q) * ((4.0_rk * sm)**k) * ie_m(2 * k)
                end if
            end if
        end do
        def_val = mu - qsum
    end function bl_deficit_scalar

    ! Compute D_Q[s^q tilde_J_k^(w)(z, s)] for all w in {0,1}, 0 <= k+q <= m_max at 8 vertical nodes z8.
    subroutine eval_deficit_z8(z8, d, h, n_q, s_nodes, w_nodes, m_max, z_bl, d_tab)
        integer, intent(in) :: n_q, m_max
        real(rk), intent(in) :: z8(nq), d, h, s_nodes(n_q), w_nodes(n_q), z_bl
        real(rk), intent(out) :: d_tab(0:m_max, 0:m_max, 0:1, nq)

        real(rk) :: zeta_0, zeta_1, ie_h(0:2 * (BL_M_MAX + 2)), ie_m(0:2 * BL_M_MAX, MAX_QUAD_NODES)
        real(rk) :: xi_h, xi_m, sm, mu, qsum, sgn, qf, j_val
        integer :: iz, w, pass_img, k, q, r, m, n_need
        logical :: has_m(MAX_QUAD_NODES)

        d_tab = 0.0_rk
        n_need = 2 * (m_max + 1)

        do iz = 1, nq
            do w = 0, 1
                zeta_0 = merge(z8(iz), 1.0_rk - z8(iz), w == 0)
                if (zeta_0 > z_bl) cycle
                zeta_1 = merge(2.0_rk - z8(iz), 1.0_rk + z8(iz), w == 0)

                do pass_img = 0, 1
                    if (pass_img == 1 .and. zeta_1 > z_bl) cycle
                    xi_h = max(0.0_rk, merge(zeta_0, zeta_1, pass_img == 0)) / sqrt(4.0_rk * d * h)
                    call ierfc_vec(n_need, xi_h, ie_h(0:n_need))

                    has_m = .false.
                    do m = 1, n_q
                        sm = s_nodes(m)
                        if (sm > 0.0_rk) then
                            xi_m = max(0.0_rk, merge(zeta_0, zeta_1, pass_img == 0)) &
                                / sqrt(4.0_rk * d * sm)
                            if (xi_m <= 6.8_rk) then
                                call ierfc_vec(2 * m_max, xi_m, ie_m(0:2 * m_max, m))
                                has_m(m) = .true.
                            end if
                        end if
                    end do

                    do k = 0, m_max
                        do q = 0, m_max - k
                            qf = fact_tbl(q)
                            mu = 0.0_rk
                            do r = 0, q
                                sgn = merge(-1.0_rk, 1.0_rk, mod(r, 2) == 1)
                                j_val = ((4.0_rk * h)**(k + 1 + r)) * ie_h(2 * (k + 1 + r))
                                mu = mu + sgn * (qf / fact_tbl(q - r)) * (h**(q - r)) * j_val
                            end do
                            qsum = 0.0_rk
                            do m = 1, n_q
                                if (has_m(m)) then
                                    sm = s_nodes(m)
                                    qsum = qsum + w_nodes(m) * (sm**q) * ((4.0_rk * sm)**k) &
                                        * ie_m(2 * k, m)
                                end if
                            end do
                            if (pass_img == 0) then
                                d_tab(k, q, w, iz) = d_tab(k, q, w, iz) + (mu - qsum)
                            else
                                d_tab(k, q, w, iz) = d_tab(k, q, w, iz) - (mu - qsum)
                            end if
                        end do
                    end do
                end do
            end do
        end do
    end subroutine eval_deficit_z8

    subroutine bl_set_legacy_window(flag)
        logical, intent(in) :: flag
        bl_legacy_win = flag
    end subroutine bl_set_legacy_window

    pure real(rk) function wrap_x_unit(x) result(xw)
        real(rk), intent(in) :: x
        xw = modulo(x, 1.0_rk)
        if (xw < 0.0_rk .or. xw >= 1.0_rk) xw = 0.0_rk
    end function wrap_x_unit

    integer function bl_near_wall_max_lev(tr, d, dt, min_lev) result(lx)
        type(qtree), intent(in) :: tr
        real(rk), intent(in) :: d, dt
        integer, intent(in) :: min_lev
        integer :: b
        real(rk) :: cx, cz, w_b, z_strip

        lx = -1
        if (.not. valid_window(d,dt) .or. min_lev < 0 .or. min_lev > 20) return
        if (.not. tree_valid(tr)) return
        lx = max(4, min_lev)
        z_strip = max(0.05_rk, 6.8_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk)))
        do b = 1, tr%nbox
            if (tr%child(1, b) /= 0) cycle
            call box_geom(tr, b, cx, cz, w_b)
            if (cz - 0.5_rk * w_b <= z_strip .or. 1.0_rk - (cz + 0.5_rk * w_b) <= z_strip) then
                lx = max(lx, tr%level(b))
            end if
        end do
        lx = min(14, lx)
    end function bl_near_wall_max_lev

    ! Adaptive uncapped 1D horizontal dyadic resolution detector along near-wall traces.
    integer function detect_lev_x_fun(f_st, tau, d, dt, uniform_lev, max_lev, min_lev_hint) result(lx)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev
        integer, intent(in), optional :: min_lev_hint

        integer :: max_use, lx_start, nbx, ib, j, il, ip
        real(rk) :: zp, z_lines(4), wx, cx, x8(nq), f_cell(nq, 4), c8(nq)
        real(rk) :: g_scale, max_tail, p_interp(3), x_pr, f_pr
        real(rk), parameter :: eta_pr(3) = [-0.5_rk, 0.0_rk, 0.5_rk]

        if (uniform_lev > 0) then
            lx = min(14, max(4, uniform_lev))
            return
        end if

        max_use = min(14, max(4, max_lev))
        if (bl_legacy_win) max_use = min(6, max_use)
        lx_start = 4
        if (present(min_lev_hint)) lx_start = max(4, min(max_use, min_lev_hint))
        zp = min(0.025_rk, 0.4_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk)))
        z_lines = [0.0_rk, zp, 1.0_rk - zp, 1.0_rk]

        lx = lx_start
        do while (lx < max_use)
            nbx = 2**lx
            wx = 1.0_rk / real(nbx, rk)
            g_scale = 1.0e-14_rk
            max_tail = 0.0_rk

            do ib = 1, nbx
                cx = (real(ib, rk) - 0.5_rk) * wx
                x8 = cx + 0.5_rk * wx * snode
                do il = 1, 4
                    do j = 1, nq
                        f_cell(j, il) = f_st(x8(j), z_lines(il), tau)
                    end do
                    if (.not. all(ieee_is_finite(f_cell(:,il)))) then
                        lx = -1
                        return
                    end if
                    g_scale = max(g_scale, maxval(abs(f_cell(:, il))))
                    c8 = matmul(v2c, f_cell(:, il))
                    max_tail = max(max_tail, abs(c8(nq - 1)) + abs(c8(nq)))
                    if (.not. bl_legacy_win) then
                        p_interp = matmul(m_probe3, f_cell(:, il))
                        do ip = 1, 3
                            x_pr = cx + 0.5_rk * wx * eta_pr(ip)
                            f_pr = f_st(x_pr, z_lines(il), tau)
                            if (.not. ieee_is_finite(f_pr)) then
                                lx = -1
                                return
                            end if
                            g_scale = max(g_scale, abs(f_pr))
                            max_tail = max(max_tail, abs(f_pr - p_interp(ip)))
                        end do
                    end if
                end do
            end do

            if (max_tail <= 1.0e-11_rk * g_scale) exit
            lx = lx + 1
        end do
    end function detect_lev_x_fun

    ! Adaptive per-order Markov-roundoff balanced normal derivative extraction from space_time_fun.
    subroutine extract_wall_col_fun(f_st, xj, tau, d, dt, km, w_side, c_col)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: xj, tau, d, dt
        integer, intent(in) :: km, w_side
        real(rk), intent(out) :: c_col(0:km)

        real(rk), parameter :: eps_m = epsilon(1.0_rk)
        real(rk) :: h_cur, h_bl, z_w, zm, fv_hist(NCZ, MAX_H_STEPS), h_hist(MAX_H_STEPS)
        real(rk) :: tail_hist(MAX_H_STEPS), fsc_hist(MAX_H_STEPS), fsc_max
        real(rk) :: best_est, est, sc2
        integer :: ip, n_hist, m, k, best_ip

        c_col = 0.0_rk
        z_w = merge(0.0_rk, 1.0_rk, w_side == 0)
        c_col(0) = f_st(xj, z_w, tau)
        if (km <= 0) return

        if (bl_legacy_win) then
            h_cur = min(0.25_rk, max(0.06_rk, 2.5_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk))))
            fv_hist(1, 1) = c_col(0)
            do m = 2, NCZ
                if (w_side == 0) then
                    zm = 0.5_rk * h_cur * (1.0_rk - xi_cz(m))
                else
                    zm = 1.0_rk - 0.5_rk * h_cur * (1.0_rk - xi_cz(m))
                end if
                fv_hist(m, 1) = f_st(xj, zm, tau)
            end do
            do k = 1, km
                sc2 = (2.0_rk / h_cur)**(2 * k)
                c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_hist(:, 1)-c_col(0))
            end do
            return
        end if

        h_bl = max(1.6_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk)), 2.0e-3_rk)
        h_cur = 0.25_rk
        n_hist = 0
        do ip = 1, MAX_H_STEPS
            n_hist = ip
            h_hist(ip) = h_cur
            fv_hist(1, ip) = c_col(0)
            do m = 2, NCZ
                if (w_side == 0) then
                    zm = 0.5_rk * h_cur * (1.0_rk - xi_cz(m))
                else
                    zm = 1.0_rk - 0.5_rk * h_cur * (1.0_rk - xi_cz(m))
                end if
                fv_hist(m, ip) = f_st(xj, zm, tau)
            end do
            if (.not. all(ieee_is_finite(fv_hist(:,ip)))) then
                c_col = ieee_value(0._rk,ieee_quiet_nan)
                return
            end if
            fsc_hist(ip) = max(maxval(abs(fv_hist(:, ip))), 1.0e-30_rk)
            tail_hist(ip) = abs(dot_product(v2c_cz_tail(1, :), fv_hist(:, ip))) &
                + abs(dot_product(v2c_cz_tail(2, :), fv_hist(:, ip)))
            if (h_cur <= 3.0e-4_rk) exit
            if (h_cur <= h_bl .and. tail_hist(ip) <= 1.0e-13_rk * fsc_hist(ip)) exit
            h_cur = 0.5_rk * h_cur
        end do

        fsc_max = maxval(fsc_hist(1:n_hist))
        do k = 1, km
            best_ip = n_hist
            best_est = huge(1.0_rk)
            do ip = 1, n_hist
                if (fsc_hist(ip) < 0.05_rk * fsc_max) cycle
                if (tail_hist(ip) > 1.0e-3_rk * fsc_hist(ip)) cycle
                sc2 = (2.0_rk / h_hist(ip))**(2 * k)
                est = sc2 * (0.05_rk * markov_cz(k) * max(0.0_rk, tail_hist(ip) - 16.0_rk * eps_m * fsc_hist(ip)) &
                    + row_d2k_l1(k) * eps_m * fsc_hist(ip))
                if (est < best_est) then
                    best_est = est
                    best_ip = ip
                end if
            end do
            sc2 = (2.0_rk / h_hist(best_ip))**(2 * k)
            c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_hist(:, best_ip)-c_col(0))
        end do
    end subroutine extract_wall_col_fun

    ! Adaptive or smooth-window normal derivative extraction from discrete pfield.
    subroutine extract_wall_col_pfield(fld, xj, tau, d, dt, km, w_side, c_col, g_wall_fun, uniform_window)
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: xj, tau, d, dt
        integer, intent(in) :: km, w_side
        real(rk), intent(out) :: c_col(0:km)
        procedure(space_time_fun), optional :: g_wall_fun
        logical, intent(in), optional :: uniform_window

        real(rk), parameter :: eps_m = epsilon(1.0_rk)
        real(rk) :: h_cur, h_bl, h_pf, z_w, zm, fv_one(NCZ)
        real(rk) :: fv_hist(NCZ, MAX_H_STEPS), h_hist(MAX_H_STEPS)
        real(rk) :: tail_hist(MAX_H_STEPS), fsc_hist(MAX_H_STEPS), fsc_max
        real(rk) :: best_est, est, sc2
        integer :: ip, n_hist, m, k, best_ip
        logical :: use_unif

        c_col = 0.0_rk
        z_w = merge(0.0_rk, 1.0_rk, w_side == 0)
        if (present(g_wall_fun)) then
            c_col(0) = g_wall_fun(xj, z_w, tau)
        else
            c_col(0) = tree_eval_pt(fld%tr,fld%val, xj, z_w)
        end if
        if (km <= 0) return

        use_unif = .false.
        if (present(uniform_window)) use_unif = uniform_window
        if (use_unif) then
            ! Single smooth x-independent window prevents cross-box seam switching jumps in x
            ! and keeps semilinear fixed-point gain (sqrt(4*d*dt)/h_pf)^(2k) <= 2.4^(-2k) < 1.
            h_pf = min(0.25_rk, max(0.055_rk, 2.4_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk))))
            fv_one(1) = c_col(0)
            do m = 2, NCZ
                if (w_side == 0) then
                    zm = 0.5_rk * h_pf * (1.0_rk - xi_cz(m))
                else
                    zm = 1.0_rk - 0.5_rk * h_pf * (1.0_rk - xi_cz(m))
                end if
                fv_one(m) = tree_eval_pt(fld%tr,fld%val, xj, zm)
            end do
            do k = 1, km
                sc2 = (2.0_rk / h_pf)**(2 * k)
                c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_one-c_col(0))
            end do
            return
        end if

        h_bl = min(0.20_rk, max(2.2_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk)), 0.04_rk))
        h_cur = 0.25_rk
        n_hist = 0
        do ip = 1, MAX_H_STEPS
            n_hist = ip
            h_hist(ip) = h_cur
            fv_hist(1, ip) = c_col(0)
            do m = 2, NCZ
                if (w_side == 0) then
                    zm = 0.5_rk * h_cur * (1.0_rk - xi_cz(m))
                else
                    zm = 1.0_rk - 0.5_rk * h_cur * (1.0_rk - xi_cz(m))
                end if
                fv_hist(m, ip) = tree_eval_pt(fld%tr,fld%val, xj, zm)
            end do
            if (.not. all(ieee_is_finite(fv_hist(:,ip)))) then
                c_col = ieee_value(0._rk,ieee_quiet_nan)
                return
            end if
            fsc_hist(ip) = max(maxval(abs(fv_hist(:, ip))), 1.0e-30_rk)
            tail_hist(ip) = abs(dot_product(v2c_cz_tail(1, :), fv_hist(:, ip))) &
                + abs(dot_product(v2c_cz_tail(2, :), fv_hist(:, ip)))
            if (h_cur <= h_bl) exit
            if (tail_hist(ip) <= 1.0e-13_rk * fsc_hist(ip)) exit
            h_cur = 0.5_rk * h_cur
        end do

        fsc_max = maxval(fsc_hist(1:n_hist))
        do k = 1, km
            best_ip = n_hist
            best_est = huge(1.0_rk)
            do ip = 1, n_hist
                if (fsc_hist(ip) < 0.05_rk * fsc_max) cycle
                if (tail_hist(ip) > 1.0e-3_rk * fsc_hist(ip)) cycle
                sc2 = (2.0_rk / h_hist(ip))**(2 * k)
                est = sc2 * (0.05_rk * markov_cz(k) * max(0.0_rk, tail_hist(ip) - 32.0_rk * eps_m * fsc_hist(ip)) &
                    + row_d2k_l1(k) * eps_m * fsc_hist(ip))
                if (est < best_est) then
                    best_est = est
                    best_ip = ip
                end if
            end do
            sc2 = (2.0_rk / h_hist(best_ip))**(2 * k)
            c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_hist(:, best_ip)-c_col(0))
        end do
    end subroutine extract_wall_col_pfield

    ! Pointwise condition-protected extraction of d_z^(2k) fld|_{z=0,1} at a given x (for testing & L=0..18 audit).
    subroutine bl_extract_wall_derivs_pt(fld, x, d, dt, k_max, c_wall)
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: x, d, dt
        integer, intent(in) :: k_max
        real(rk), intent(out) :: c_wall(0:,0:)

        real(rk) :: xw
        integer :: km

        call bl_init()
        c_wall = ieee_value(0._rk,ieee_quiet_nan)
        if (k_max < 0 .or. k_max > BL_M_MAX) return
        if (size(c_wall,1) <= k_max .or. size(c_wall,2) < 2) return
        if (.not. valid_window(d,dt) .or. .not. ieee_is_finite(x)) return
        ! This pointwise diagnostic also supports intentionally unbalanced trees.
        if (.not. field_valid(fld,require_balance=.false.)) return
        c_wall = 0.0_rk
        km = k_max
        xw = wrap_x_unit(x)
        call extract_wall_col_pfield(fld, xw, 0.0_rk, d, dt, km, 0, c_wall(0:km, 0))
        call extract_wall_col_pfield(fld, xw, 0.0_rk, d, dt, km, 1, c_wall(0:km, 1))
    end subroutine bl_extract_wall_derivs_pt

    subroutine bl_extract_slice_fun(f_st, tau, d, dt, uniform_lev, max_lev, k_max, sl, min_lev_hint)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev, k_max
        type(bl_slice), intent(out) :: sl
        integer, intent(in), optional :: min_lev_hint

        integer :: lx, nbx, nx, ib, j, ix, km, io
        real(rk) :: wx, cx, xj, c_col0(0:BL_M_MAX), c_col1(0:BL_M_MAX)

        call bl_init()
        if (k_max < 0 .or. k_max > BL_M_MAX) return
        if (min(uniform_lev,max_lev) < 0 .or. max(uniform_lev,max_lev) > 20) return
        if (.not. valid_window(d,dt) .or. .not. ieee_is_finite(tau)) return
        km = k_max
        lx = detect_lev_x_fun(f_st, tau, d, dt, uniform_lev, max_lev, min_lev_hint=min_lev_hint)
        if (lx < 0 .or. lx > MAX_WALL_LEV) return
        nbx = 2**lx
        nx = nq * nbx
        sl%tau = tau
        sl%d = d
        sl%dt = dt
        sl%legacy = bl_legacy_win
        sl%uniform_lev = uniform_lev
        sl%max_lev = max_lev
        sl%lev_x = lx
        sl%nx = nx
        sl%k_max = km
        sl%from_pfield = .false.
        sl%source => f_st
        allocate(sl%c(nx, 0:BL_M_MAX, 0:1), stat=io)
        if (io /= 0) return
        sl%c = 0.0_rk

        wx = 1.0_rk / real(nbx, rk)
        do ib = 1, nbx
            cx = (real(ib, rk) - 0.5_rk) * wx
            do j = 1, nq
                ix = (ib - 1) * nq + j
                xj = cx + 0.5_rk * wx * snode(j)
                call extract_wall_col_fun(f_st, xj, tau, d, dt, km, 0, c_col0(0:km))
                call extract_wall_col_fun(f_st, xj, tau, d, dt, km, 1, c_col1(0:km))
                sl%c(ix, 0:km, 0) = c_col0(0:km)
                sl%c(ix, 0:km, 1) = c_col1(0:km)
            end do
        end do
        if (.not. bl_slice_valid(sl)) sl = bl_slice()
    end subroutine bl_extract_slice_fun

    subroutine bl_extract_slice_pfield(fld, tau, d, dt, uniform_lev, max_lev, k_max, sl, &
        g_wall_fun, force_lev_x)
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev, k_max
        type(bl_slice), intent(out) :: sl
        procedure(space_time_fun), optional :: g_wall_fun
        integer, intent(in), optional :: force_lev_x

        integer :: lx, lx_g, nbx, nx, ib, j, i0, km, w_side, m, m_top, k, b, lev_b
        integer :: mz_lev(NCZ), mz_ir(NCZ), io
        real(rk) :: wx, cx, h_pf, z_w, zm, cx_b, cz_b, w_b, sc2
        real(rk) :: x8(nq), z_pts(NCZ), fv_cell(nq, NCZ)
        real(rk) :: mz_cache(1, nq, NCZ), mz1(1, nq), mx8(nq, nq), v88(nq, nq)

        call bl_init()
        if (k_max < 0 .or. k_max > BL_M_MAX) return
        if (min(uniform_lev,max_lev) < 0 .or. max(uniform_lev,max_lev) > 20) return
        if (.not. valid_window(d,dt) .or. .not. ieee_is_finite(tau)) return
        km = k_max
        if (.not. field_valid(fld)) return
        ! On discrete piecewise-Chebyshev quadtree fields (8x8 leaf, degree <= 7), cap normal
        ! derivative extraction at 4th order (k <= 2): at H_pf = 0.055, k = 3 (6th normal
        ! derivative) amplifies leaf-seam jumps by (2/H_pf)^6 * kappa_{10,6} ~ 1.21e17
        ! ((2/H_pf)^2 * (kappa_{10,6}/kappa_{10,4}) ~ 8.4e4x worse than k = 2), whereas by
        ! Remark 3.1 (spatial scale separation at critical order k_0' = p - 1 = 3), capping
        ! discrete pfield extraction at k <= 2 preserves full O(dt^4) global accuracy in both
        ! L_inf(D) and L_2(D) for all p <= 4 schemes.
        km = min(km, 2)
        if (present(force_lev_x)) then
            lx = min(14, max(4, force_lev_x))
        else if (uniform_lev > 0) then
            lx = min(14, max(4, uniform_lev))
        else
            lx = min(10, max(4, bl_near_wall_max_lev(fld%tr, d, dt, 4)))
            if (present(g_wall_fun)) then
                lx_g = detect_lev_x_fun(g_wall_fun, tau, d, dt, 0, max_lev, min_lev_hint=lx)
                if (lx_g < 0) return
                lx = max(lx, lx_g)
            end if
        end if

        if (lx < 0 .or. lx > MAX_WALL_LEV) return
        nbx = 2**lx
        nx = nq * nbx
        sl%tau = tau
        sl%d = d
        sl%dt = dt
        sl%legacy = bl_legacy_win
        sl%uniform_lev = uniform_lev
        sl%max_lev = max_lev
        sl%lev_x = lx
        sl%nx = nx
        sl%k_max = km
        sl%from_pfield = .true.
        if (present(g_wall_fun)) sl%source => g_wall_fun
        allocate(sl%c(nx, 0:BL_M_MAX, 0:1), stat=io)
        if (io /= 0) return
        sl%c = 0.0_rk

        wx = 1.0_rk / real(nbx, rk)
        h_pf = min(0.25_rk, max(0.055_rk, 2.4_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk))))
        m_top = merge(NCZ, 1, km >= 1)

        do w_side = 0, 1
            z_w = merge(0.0_rk, 1.0_rk, w_side == 0)
            z_pts(1) = z_w
            do m = 2, m_top
                if (w_side == 0) then
                    z_pts(m) = 0.5_rk * h_pf * (1.0_rk - xi_cz(m))
                else
                    z_pts(m) = 1.0_rk - 0.5_rk * h_pf * (1.0_rk - xi_cz(m))
                end if
            end do
            mz_lev = -1
            mz_ir = -1

            do ib = 1, nbx
                cx = (real(ib, rk) - 0.5_rk) * wx
                x8 = cx + 0.5_rk * wx * snode
                i0 = (ib - 1) * nq

                do m = 1, m_top
                    if (m == 1 .and. present(g_wall_fun)) then
                        do j = 1, nq
                            fv_cell(j, 1) = g_wall_fun(x8(j), z_w, tau)
                        end do
                        cycle
                    end if

                    zm = z_pts(m)
                    b = tree_leaf_at(fld%tr, cx, zm)
                    lev_b = fld%tr%level(b)
                    if (lev_b == lx) then
                        if (mz_lev(m) /= lev_b .or. mz_ir(m) /= fld%tr%irow(b)) then
                            call box_geom(fld%tr, b, cx_b, cz_b, w_b)
                            call interp_matrix([2.0_rk * (zm - cz_b) / w_b], mz_cache(:, :, m))
                            mz_lev(m) = lev_b
                            mz_ir(m) = fld%tr%irow(b)
                        end if
                        v88 = reshape(fld%val(:, b), [nq, nq])
                        fv_cell(:, m) = v88(1,1) + matmul(v88-v88(1,1), mz_cache(1, :, m))
                    else if (lev_b < lx) then
                        call box_geom(fld%tr, b, cx_b, cz_b, w_b)
                        call interp_matrix(2.0_rk * (x8 - cx_b) / w_b, mx8)
                        call interp_matrix([2.0_rk * (zm - cz_b) / w_b], mz1)
                        v88 = reshape(fld%val(:, b), [nq, nq])
                        fv_cell(:, m) = v88(1,1) + matmul(mx8, matmul(v88-v88(1,1), mz1(1, :)))
                    else
                        do j = 1, nq
                            fv_cell(j, m) = tree_eval_pt(fld%tr,fld%val, x8(j), zm)
                        end do
                    end if
                end do

                sl%c(i0 + 1 : i0 + nq, 0, w_side) = fv_cell(:, 1)
                do k = 1, km
                    sc2 = (2.0_rk / h_pf)**(2 * k)
                    sl%c(i0 + 1 : i0 + nq, k, w_side) = sc2 * matmul( &
                        fv_cell - spread(fv_cell(:,1),2,NCZ), row_d2k(k, :))
                end do
            end do
        end do
        if (.not. bl_slice_valid(sl)) sl = bl_slice()
    end subroutine bl_extract_slice_pfield

    logical function bl_slice_valid(sl) result(ok)
        type(bl_slice), intent(in) :: sl
        ok = .false.
        if (.not. all(ieee_is_finite([sl%tau,sl%d,sl%dt]))) return
        if (sl%d /= 0._rk .or. sl%dt /= 0._rk) then
            if (.not. valid_window(sl%d,sl%dt)) return
        end if
        if (min(sl%uniform_lev,sl%max_lev) < 0 .or. max(sl%uniform_lev,sl%max_lev) > 20) return
        if (sl%lev_x < 0 .or. sl%lev_x > MAX_WALL_LEV) return
        if (sl%nx /= nq*2**sl%lev_x) return
        if (sl%k_max < 0 .or. sl%k_max > BL_M_MAX) return
        if (.not. allocated(sl%c)) return
        if (any(lbound(sl%c) /= [1,0,0])) return
        if (size(sl%c,1) /= sl%nx .or. size(sl%c,2) <= sl%k_max .or. size(sl%c,3) /= 2) return
        ok = all(ieee_is_finite(sl%c(:,0:sl%k_max,:)))
    end function bl_slice_valid

    logical function bl_hist_valid(hist) result(ok)
        type(bl_hist), intent(in) :: hist
        integer :: i
        ok = .false.
        if (hist%count < 0 .or. hist%count > size(hist%sl)) return
        do i = 1,hist%count
            if (.not. bl_slice_valid(hist%sl(i))) return
        end do
        do i = 2,hist%count
            if (hist%sl(i)%tau >= hist%sl(i-1)%tau) return
        end do
        ok = .true.
    end function bl_hist_valid

    subroutine bl_hist_reset(hist)
        type(bl_hist), intent(inout) :: hist
        hist = bl_hist()
    end subroutine bl_hist_reset

    subroutine bl_hist_insert(hist, sl_new, status)
        type(bl_hist), intent(inout) :: hist
        type(bl_slice), intent(in) :: sl_new
        integer, optional, intent(out) :: status
        integer :: i, pos

        if (present(status)) status = 1
        if (.not. bl_hist_valid(hist)) return
        if (.not. bl_slice_valid(sl_new)) return
        if (present(status)) status = 0
        do i = 1, hist%count
            if (hist%sl(i)%tau == sl_new%tau) then
                hist%sl(i) = sl_new
                return
            end if
        end do

        pos = hist%count + 1
        do i = 1, hist%count
            if (sl_new%tau > hist%sl(i)%tau) then
                pos = i
                exit
            end if
        end do
        if (pos > MAX_HIST_SLICES) return

        do i = min(MAX_HIST_SLICES, hist%count + 1), pos + 1, -1
            hist%sl(i) = hist%sl(i - 1)
        end do
        hist%sl(pos) = sl_new
        hist%count = min(MAX_HIST_SLICES, hist%count + 1)
    end subroutine bl_hist_insert

    ! A query with no window/source is a raw history read for diagnostics.
    ! Reuse in a solver requires the complete key. Reset history if a callback
    ! changes captured state or before its host procedure returns.
    subroutine bl_hist_find_slice(hist, tau, k_need, min_lx, found, sl_out, d, dt, from_pfield, f_st, &
                                  uniform_lev, max_lev)
        type(bl_hist), intent(in) :: hist
        real(rk), intent(in) :: tau
        integer, intent(in) :: k_need, min_lx
        logical, intent(out) :: found
        type(bl_slice), intent(out) :: sl_out
        real(rk), optional, intent(in) :: d, dt
        logical, optional, intent(in) :: from_pfield
        procedure(space_time_fun), optional :: f_st
        integer, optional, intent(in) :: uniform_lev, max_lev
        logical :: keyed
        integer :: i

        found = .false.
        if (.not. ieee_is_finite(tau) .or. k_need < 0 .or. k_need > BL_M_MAX) return
        if (min_lx < 0 .or. min_lx > MAX_WALL_LEV) return
        if (.not. bl_hist_valid(hist)) return
        keyed = present(d) .or. present(dt) .or. present(from_pfield) .or. present(f_st) &
            .or. present(uniform_lev) .or. present(max_lev)
        if (keyed) then
            if (.not. (present(d) .and. present(dt) .and. present(from_pfield))) return
            if (.not. valid_window(d,dt)) return
            ! A mutable pfield has no generation identifier. Its derivatives
            ! must be resampled even when its wall callback is unchanged.
            if (from_pfield .or. .not. present(f_st)) return
        end if
        do i = 1, hist%count
            associate(sl => hist%sl(i))
                if (sl%tau /= tau .or. sl%k_max < k_need .or. sl%lev_x < min_lx) cycle
                if (keyed) then
                    if (sl%d /= d .or. sl%dt /= dt) cycle
                    if (sl%legacy .neqv. bl_legacy_win) cycle
                    if (sl%from_pfield .neqv. from_pfield) cycle
                    if (.not. associated(sl%source,f_st)) cycle
                    if (present(uniform_lev)) then
                        if (sl%uniform_lev /= uniform_lev) cycle
                    end if
                    if (present(max_lev)) then
                        if (sl%max_lev /= max_lev) cycle
                    end if
                end if
                sl_out = sl
                found = .true.
                return
            end associate
        end do
    end subroutine bl_hist_find_slice

    subroutine bl_hist_push_fun(hist, f_st, tau, d, dt, uniform_lev, max_lev, k_max, min_lev_hint, status)
        type(bl_hist), intent(inout) :: hist
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev, k_max
        integer, intent(in), optional :: min_lev_hint
        integer, intent(out), optional :: status
        type(bl_slice) :: sl
        integer :: lx_min
        logical :: found

        lx_min = max(4,uniform_lev)
        if (present(min_lev_hint)) lx_min = max(lx_min,min_lev_hint)
        if (present(status)) status = 0
        call bl_hist_find_slice(hist,tau,k_max,lx_min,found,sl,d,dt,.false.,f_st,uniform_lev,max_lev)
        if (found) return
        call bl_extract_slice_fun(f_st, tau, d, dt, uniform_lev, max_lev, k_max, sl, &
            min_lev_hint=min_lev_hint)
        call bl_hist_insert(hist, sl, status)
    end subroutine bl_hist_push_fun

    subroutine bl_hist_push_pfield(hist, fld, tau, d, dt, uniform_lev, max_lev, k_max, &
        g_wall_fun, status)
        type(bl_hist), intent(inout) :: hist
        integer, intent(out), optional :: status
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev, k_max
        procedure(space_time_fun), optional :: g_wall_fun
        type(bl_slice) :: sl
        call bl_extract_slice_pfield(fld, tau, d, dt, uniform_lev, max_lev, k_max, sl, &
            g_wall_fun=g_wall_fun)
        call bl_hist_insert(hist, sl, status)
    end subroutine bl_hist_push_pfield

    ! Evaluate a 1D periodic piecewise-Chebyshev array phi(1:nx) (nx = nq * 2**lev_x) at x.
    real(rk) function eval_1d_per(lev_x, phi, x) result(val)
        integer, intent(in) :: lev_x
        real(rk), intent(in) :: phi(:), x
        integer :: nbx, ib, i0
        real(rk) :: xw, wx, cx, t_loc(1), m_row(1, nq)

        call ops_init()
        val = ieee_value(0._rk,ieee_quiet_nan)
        if (lev_x < 0 .or. lev_x > 20 .or. .not. ieee_is_finite(x)) return
        nbx = 2**lev_x
        if (size(phi) < nq*nbx) return
        wx = 1.0_rk / real(nbx, rk)
        xw = wrap_x_unit(x)
        ib = min(nbx, int(xw * real(nbx, rk)) + 1)
        cx = (real(ib, rk) - 0.5_rk) * wx
        t_loc(1) = 2.0_rk * (xw - cx) / wx
        call interp_matrix(t_loc, m_row)
        i0 = (ib - 1) * nq
        val = phi(i0+1) + dot_product(m_row(1,:), phi(i0+1:i0+nq)-phi(i0+1))
    end function eval_1d_per

    ! Resample a bl_slice's 1D arrays onto target dyadic level lev_target (for dynamic lev_x across steps).
    subroutine resample_slice_to_lev(sl_in, lev_target, m_max, c_out)
        type(bl_slice), intent(in) :: sl_in
        integer, intent(in) :: lev_target, m_max
        real(rk), intent(out) :: c_out(nq * (2**lev_target), 0:m_max, 0:1)

        integer :: nbx, ib, j, ix, k, w
        real(rk) :: wx, cx, xj

        c_out = 0.0_rk
        if (sl_in%lev_x == lev_target) then
            c_out(:, 0:min(m_max, sl_in%k_max), :) = sl_in%c(:, 0:min(m_max, sl_in%k_max), :)
            return
        end if

        nbx = 2**lev_target
        wx = 1.0_rk / real(nbx, rk)
        do ib = 1, nbx
            cx = (real(ib, rk) - 0.5_rk) * wx
            do j = 1, nq
                ix = (ib - 1) * nq + j
                xj = cx + 0.5_rk * wx * snode(j)
                do w = 0, 1
                    do k = 0, min(m_max, sl_in%k_max)
                        c_out(ix, k, w) = eval_1d_per(sl_in%lev_x, sl_in%c(:, k, w), xj)
                    end do
                end do
            end do
        end do
    end subroutine resample_slice_to_lev

    ! Validate both the supplied timestamps and their representable normalized
    ! lags. Distinct absolute times may collapse after subtraction or scaling.
    logical function normalized_lags(slices, target, scale_s, u, newest_first) result(ok)
        type(bl_slice), intent(in) :: slices(:)
        real(rk), intent(in) :: target
        real(rk), intent(inout) :: scale_s
        real(rk), intent(out) :: u(0:)
        logical, intent(in) :: newest_first
        integer :: i,n
        logical :: descending

        ok = .false.
        n = size(slices)
        if (n < 1 .or. n > size(u) .or. .not. ieee_is_finite(target)) return
        do i = 1,n
            if (.not. bl_slice_valid(slices(i))) return
            if (slices(i)%tau > target) return
            u(i-1) = target - slices(i)%tau
        end do
        if (.not. all(ieee_is_finite(u(0:n-1)))) return
        scale_s = max(scale_s,maxval(u(0:n-1)))
        if (scale_s <= 0._rk) then
            ok = n == 1
            return
        end if
        u(0:n-1) = u(0:n-1)/scale_s
        if (n > 1) then
            descending = newest_first .or. slices(2)%tau < slices(1)%tau
            do i = 2,n
                if (descending) then
                    if (slices(i)%tau >= slices(i-1)%tau .or. u(i-1) <= u(i-2)) return
                else
                    if (slices(i)%tau <= slices(i-1)%tau .or. u(i-1) >= u(i-2)) return
                end if
            end do
        end if
        ok = .true.
    end function normalized_lags

    ! Use at most the latest three slices. A failed extrapolation leaves c unallocated.
    subroutine bl_extrapolate_slice(n_avail, sl_hist, t_target, sl_out, status)
        integer, intent(in) :: n_avail
        type(bl_slice), intent(in) :: sl_hist(:)
        real(rk), intent(in) :: t_target
        type(bl_slice), intent(out) :: sl_out
        integer, optional, intent(out) :: status
        integer :: n_use, i, j, lx_max, km, nx, io
        real(rk) :: weight(3), scale_s, u(0:MAX_HIST_SLICES-1)
        real(rk), allocatable :: buf(:,:,:), base(:,:,:)

        if (present(status)) status = 1
        if (n_avail < 1 .or. n_avail > min(size(sl_hist),MAX_HIST_SLICES)) return
        scale_s = 0._rk
        if (.not. normalized_lags(sl_hist(:n_avail),t_target,scale_s,u,.true.)) return
        n_use = min(n_avail,3)
        weight = 1._rk
        do i = 1,n_use
            do j = 1,n_use
                if (j == i) cycle
                weight(i) = weight(i) * u(j-1) / (u(j-1)-u(i-1))
            end do
        end do
        if (.not. all(ieee_is_finite(weight))) return

        call bl_init()
        lx_max = maxval(sl_hist(1:n_use)%lev_x)
        km = maxval(sl_hist(1:n_use)%k_max)
        nx = nq * 2**lx_max
        sl_out%tau = t_target
        sl_out%lev_x = lx_max
        sl_out%nx = nx
        sl_out%k_max = km
        sl_out%from_pfield = any(sl_hist(1:n_use)%from_pfield)
        allocate(buf(nx,0:km,0:1),base(nx,0:km,0:1),sl_out%c(nx,0:BL_M_MAX,0:1),stat=io)
        if (io /= 0) then
            sl_out = bl_slice()
            if (present(status)) status = 2
            return
        end if
        sl_out%c = 0._rk
        call resample_slice_to_lev(sl_hist(1),lx_max,km,base)
        sl_out%c(:,0:km,:) = base
        do i = 2,n_use
            call resample_slice_to_lev(sl_hist(i),lx_max,km,buf)
            sl_out%c(:,0:km,:) = sl_out%c(:,0:km,:) + weight(i)*(buf-base)
        end do
        if (.not. bl_slice_valid(sl_out)) then
            sl_out = bl_slice()
            return
        end if
        if (present(status)) status = 0
    end subroutine bl_extrapolate_slice

    ! Adaptive Markov-roundoff balanced symmetric 11-point periodic Chebyshev d_xx phi(x).
    subroutine apply_dxx_1d_per(lev_x, phi, d, dt, dxx_phi, smooth_pfield)
        integer, intent(in) :: lev_x
        real(rk), intent(in) :: phi(:), d, dt
        real(rk), intent(out) :: dxx_phi(size(phi))
        logical, intent(in), optional :: smooth_pfield

        real(rk), parameter :: eps_m = epsilon(1.0_rk)
        integer :: nbx, ib, j, ix, ix_pk, ix_cv, ib_pk, j_pk, m, ip, i_probe, ix_use
        integer :: mid_m, cell_off(nq, NCX), ib_t
        real(rk) :: wx, hx0, hx_min, hx, hx_best, hx_cand, x_pk, f_sten(NCX), c8(nq)
        real(rk) :: fsc, tail, est, best_est, max_cv, cv_b, inv_hx2, delta, u_frac, t_loc(1)
        real(rk) :: m_row(1, nq), w_sten(nq, nq, NCX), acc
        logical :: use_smooth

        dxx_phi = 0.0_rk
        if (all(phi == phi(1))) return

        nbx = 2**lev_x
        wx = 1.0_rk / real(nbx, rk)
        use_smooth = .false.
        if (present(smooth_pfield)) use_smooth = smooth_pfield

        if (use_smooth) then
            ! For discrete piecewise-Chebyshev pfield normal derivatives, span smoothly across
            ! quadtree element seams on the diffusive length scale sqrt(4*d*dt).
            hx_best = min(0.18_rk, max(0.03_rk, 1.8_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk))))
        else if (bl_legacy_win) then
            hx_best = min(0.18_rk, max(0.0625_rk, 1.8_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk))))
        else
            hx0 = min(0.0625_rk, max(wx, 0.8_rk * sqrt(4.0_rk * max(d, 0.0_rk) * max(dt, 1.0e-12_rk)), 1.0e-3_rk))
            hx_min = max(0.5_rk * wx, 5.0e-4_rk)

            ix_pk = maxloc(abs(phi), dim=1)
            ! Also locate cell with sharpest high-frequency Chebyshev modes so a small-amplitude
            ! localized spot superposed on a smooth background selects the fine local scale!
            ix_cv = ix_pk
            max_cv = -1.0_rk
            do ib = 1, nbx
                c8 = matmul(v2c, phi((ib - 1) * nq + 1 : ib * nq))
                cv_b = abs(c8(nq - 2)) + abs(c8(nq - 1)) + abs(c8(nq))
                if (cv_b > max_cv) then
                    max_cv = cv_b
                    ix_cv = (ib - 1) * nq + (nq / 2)
                end if
            end do

            hx_best = hx0
            do i_probe = 1, 2
                ix_use = merge(ix_pk, ix_cv, i_probe == 1)
                if (i_probe == 2 .and. ix_cv == ix_pk) cycle
                ib_pk = (ix_use - 1) / nq + 1
                j_pk = ix_use - (ib_pk - 1) * nq
                x_pk = ((real(ib_pk, rk) - 0.5_rk) + 0.5_rk * snode(j_pk)) * wx

                hx = hx0
                hx_cand = hx0
                best_est = huge(1.0_rk)
                do ip = 1, MAX_H_STEPS
                    do m = 1, NCX
                        if (m == (NCX + 1) / 2) then
                            f_sten(m) = phi(ix_use)
                        else
                            f_sten(m) = eval_1d_per(lev_x, phi, x_pk + hx * eta_cx(m))
                        end if
                    end do
                    fsc = max(maxval(abs(f_sten)), 1.0e-30_rk)
                    tail = abs(dot_product(v2c_cx_tail(1, :), f_sten)) &
                        + abs(dot_product(v2c_cx_tail(2, :), f_sten))
                    est = (1.0_rk / (hx * hx)) * (100.0_rk * tail + row_d2x_l1 * eps_m * fsc)
                    if (est < best_est) then
                        best_est = est
                        hx_cand = hx
                    end if
                    if (tail <= 1.0e-12_rk * fsc .or. hx <= hx_min) exit
                    hx = 0.5_rk * hx
                end do
                hx_best = min(hx_best, hx_cand)
            end do
        end if

        ! Shift-invariant stencil precomputation across the uniform periodic 1D dyadic grid:
        ! relative cell offsets and barycentric weights depend only on (j, m), not cell ib.
        mid_m = (NCX + 1) / 2
        inv_hx2 = 1.0_rk / (hx_best * hx_best)
        cell_off = 0
        w_sten = 0.0_rk
        do m = 1, NCX
            if (m == mid_m) cycle
            do j = 1, nq
                delta = 0.5_rk + 0.5_rk * snode(j) + (hx_best / wx) * eta_cx(m)
                cell_off(j, m) = floor(delta)
                u_frac = delta - real(cell_off(j, m), rk)
                t_loc(1) = max(-1.0_rk, min(1.0_rk, 2.0_rk * u_frac - 1.0_rk))
                call interp_matrix(t_loc, m_row)
                w_sten(:, j, m) = (row_d2x_mid(m) * inv_hx2) * m_row(1, :)
            end do
        end do

        do ib = 1, nbx
            do j = 1, nq
                ix = (ib - 1) * nq + j
                acc = 0._rk
                do m = 1, NCX
                    if (m == mid_m) cycle
                    ib_t = modulo(ib - 1 + cell_off(j, m), nbx)
                    acc = acc + dot_product(w_sten(:,j,m), phi(ib_t*nq+1:ib_t*nq+nq)-phi(ix))
                end do
                dxx_phi(ix) = acc
            end do
        end do
    end subroutine apply_dxx_1d_per

    ! Synthesize alpha_{k,q}^{(w)}(x) = (1/q!) * [(d*d_xx - d_tau)^q c_{2k}^{(w)}](x, t_np1)
    ! purely from time divided differences of slices (with tau <= t_np1) and adaptive 1D d_xx.
    subroutine bl_compute_alpha(n_slices, slices, t_np1, d, dt, m_max, lev_x_out, alpha_c, smooth_wall_value, status)
        integer, intent(in) :: n_slices, m_max
        type(bl_slice), intent(in) :: slices(:)
        real(rk), intent(in) :: t_np1, d, dt
        integer, intent(out) :: lev_x_out
        real(rk), allocatable, intent(out) :: alpha_c(:,:,:,:) ! (nx, 0:m_max, 0:m_max, 0:1)
        logical, optional, intent(in) :: smooth_wall_value
        integer, optional, intent(out) :: status
        logical :: smooth_zero

        integer :: deg, m_use, nx, i, j, k, q, r, w, io
        real(rk) :: u_scaled(0:MAX_HIST_SLICES-1), scale_s
        real(rk) :: d_dt, m0_scale, m_prev, m_cur
        real(rk), allocatable :: dd(:,:,:,:), mono(:,:,:,:), a_s(:,:,:,:)
        real(rk), allocatable :: cur(:), nxt(:)

        if (present(status)) status = 1
        lev_x_out = -1
        if (m_max < 0 .or. m_max > BL_M_MAX) return
        if (n_slices < 1 .or. n_slices > min(size(slices),MAX_HIST_SLICES)) return
        if (.not. valid_window(d,dt)) return
        scale_s = dt
        if (.not. normalized_lags(slices(:n_slices),t_np1,scale_s,u_scaled,.false.)) return
        call bl_init()
        smooth_zero = .false.
        if (present(smooth_wall_value)) smooth_zero = smooth_wall_value
        m_use = min(n_slices, m_max + 1)
        deg = m_use - 1
        lev_x_out = slices(1)%lev_x
        do i = 2, m_use
            lev_x_out = max(lev_x_out, slices(i)%lev_x)
        end do
        nx = nq * (2**lev_x_out)
        allocate(alpha_c(nx,0:m_max,0:m_max,0:1), dd(nx,0:m_max,0:1,0:deg), &
            mono(nx,0:m_max,0:1,0:deg), a_s(nx,0:m_max,0:1,0:m_max), cur(nx), nxt(nx), stat=io)
        if (io /= 0) then
            if (present(status)) status = 2
            go to 900
        end if
        alpha_c = 0._rk
        dd = 0.0_rk
        mono = 0.0_rk
        a_s = 0.0_rk

        do i = 0, deg
            call resample_slice_to_lev(slices(i + 1), lev_x_out, m_max, dd(:, 0:m_max, :, i))
        end do
        do j = 1, deg
            do i = deg, j, -1
                dd(:, :, :, i) = (dd(:, :, :, i) - dd(:, :, :, i - 1)) &
                    / (u_scaled(i) - u_scaled(i - j))
            end do
        end do

        mono(:, :, :, 0) = dd(:, :, :, deg)
        do k = deg - 1, 0, -1
            do q = deg - k, 1, -1
                mono(:, :, :, q) = mono(:, :, :, q - 1) - u_scaled(k) * mono(:, :, :, q)
            end do
            mono(:, :, :, 0) = dd(:, :, :, k) - u_scaled(k) * mono(:, :, :, 0)
        end do

        do j = 0, deg
            ! Divide in stages so a tiny scale_s**j cannot turn 0 into NaN.
            a_s(:,:,:,j) = mono(:,:,:,j)
            do r = 1,j
                a_s(:,:,:,j) = a_s(:,:,:,j)/scale_s
            end do
        end do
        if (.not. all(ieee_is_finite(a_s))) go to 900

        ! Superasymptotic optimal truncation guard when sqrt(4*d*dt) >> vertical spot width:
        d_dt = d*dt
        if (.not. bl_legacy_win .and. m_max >= 1 .and. d_dt > 0.0_rk) then
            do w = 0, 1
                m0_scale = maxval(abs(a_s(:, 0, w, 0)))
                if (m0_scale > 1.0e-12_rk) then
                    m_prev = m0_scale
                    do k = 1, m_max
                        m_cur = ((d_dt**k) / fact_tbl(k + 1)) * maxval(abs(a_s(:, k, w, 0)))
                        if (m_cur > 1.25_rk * m_prev) then
                            a_s(:, k:m_max, w, :) = 0.0_rk
                            exit
                        end if
                        if (m_cur > 1.0e-14_rk * m0_scale) m_prev = max(m_cur, 0.05_rk * m_prev)
                    end do
                else if (m_max >= 2) then
                    ! The first resolved coefficient can occur at order four or higher.
                    ! Anchor the ratio only once a lower-order contribution is resolved.
                    m_prev = 0.5_rk * d_dt * maxval(abs(a_s(:, 1, w, 0)))
                    m0_scale = m_prev
                    do k = 2, m_max
                        m_cur = ((d_dt**k) / fact_tbl(k + 1)) * maxval(abs(a_s(:, k, w, 0)))
                        if (m_prev > 1.0e-12_rk .and. m_cur > 1.25_rk * m_prev) then
                            a_s(:, k:m_max, w, :) = 0.0_rk
                            exit
                        end if
                        if (m_cur > 1.0e-14_rk * m0_scale) m_prev = max(m_cur, 0.05_rk * m_prev)
                    end do
                end if
            end do
        end if

        do w = 0, 1
            do k = 0, m_max
                do j = 0, m_max - k
                    cur = a_s(:, k, w, j)
                    if (maxval(abs(cur)) <= 0.0_rk) cycle
                    do r = 0, m_max - k - j
                        q = j + r
                        alpha_c(:, k, q, w) = alpha_c(:, k, q, w) + cur / fact_tbl(r)
                        if (r < m_max - k - j) then
                            call apply_dxx_1d_per(lev_x_out, cur, d, dt, nxt, &
                                smooth_pfield=((smooth_zero.or.k>=1) .and. any(slices(1:m_use)%from_pfield)))
                            if (.not. all(ieee_is_finite(nxt))) go to 900
                            if (.not. bl_legacy_win .and. &
                                d_dt * maxval(abs(nxt)) / real(r + 1, rk) > 4.0_rk * maxval(abs(cur))) exit
                            cur = d * nxt
                        end if
                    end do
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(alpha_c))) go to 900
        if (present(status)) status = 0
        return
900     lev_x_out = -1
        if (allocated(alpha_c)) deallocate(alpha_c)
    end subroutine bl_compute_alpha

    subroutine interp_alpha_x8(lev_x, alpha_c, m_max, lev_b, ic_b, cx, w_b, alp_x8)
        integer, intent(in) :: lev_x, m_max, lev_b, ic_b
        real(rk), intent(in) :: alpha_c(:, 0:, 0:, 0:), cx, w_b
        real(rk), intent(out) :: alp_x8(nq, 0:m_max, 0:m_max, 0:1)

        integer :: nbx, ib, i0, j, k, q, w
        real(rk) :: x8(nq), wx, cx_1d, t_loc(nq), m_mat(nq, nq)

        alp_x8 = 0.0_rk
        if (lev_b == lev_x) then
            i0 = (ic_b - 1) * nq
            alp_x8(:, 0:m_max, 0:m_max, :) = alpha_c(i0 + 1 : i0 + nq, 0:m_max, 0:m_max, :)
            return
        end if

        nbx = 2**lev_x
        wx = 1.0_rk / real(nbx, rk)
        x8 = cx + 0.5_rk * w_b * snode

        if (lev_b > lev_x) then
            ! All 8 nodes of box b lie strictly inside a single 1D interval of level lev_x!
            if (ic_b >= 1) then
                ib = min(nbx, max(1, (ic_b - 1) / (2**(lev_b - lev_x)) + 1))
            else
                ib = min(nbx, int(wrap_x_unit(cx) * real(nbx, rk)) + 1)
            end if
            cx_1d = (real(ib, rk) - 0.5_rk) * wx
            t_loc = 2.0_rk * (x8 - cx_1d) / wx
            call interp_matrix(t_loc, m_mat)
            i0 = (ib - 1) * nq
            do w = 0, 1
                do k = 0, m_max
                    do q = 0, m_max - k
                        alp_x8(:, k, q, w) = alpha_c(i0+1,k,q,w) + &
                            matmul(m_mat,alpha_c(i0+1:i0+nq,k,q,w)-alpha_c(i0+1,k,q,w))
                    end do
                end do
            end do
        else
            do j = 1, nq
                do w = 0, 1
                    do k = 0, m_max
                        do q = 0, m_max - k
                            alp_x8(j, k, q, w) = eval_1d_per(lev_x, alpha_c(:, k, q, w), x8(j))
                        end do
                    end do
                end do
            end do
        end if
    end subroutine interp_alpha_x8

    subroutine get_cached_deficit_z8(lev_b, ir_b, cz, w_b, d, h, n_q, s_nodes, w_nodes, &
        m_max, z_bl, cache_lev, cache_ir, cache_tab, cache_n, cache_ptr, d_tab)
        integer, intent(in) :: lev_b, ir_b, n_q, m_max
        real(rk), intent(in) :: cz, w_b, d, h, s_nodes(n_q), w_nodes(n_q), z_bl
        integer, intent(inout) :: cache_lev(ROW_CACHE_SZ), cache_ir(ROW_CACHE_SZ)
        real(rk), intent(inout) :: cache_tab(0:m_max, 0:m_max, 0:1, nq, ROW_CACHE_SZ)
        integer, intent(inout) :: cache_n, cache_ptr
        real(rk), intent(out) :: d_tab(0:m_max, 0:m_max, 0:1, nq)

        integer :: idx
        real(rk) :: z8(nq)

        if (lev_b >= 0 .and. ir_b >= 1) then
            do idx = 1, cache_n
                if (cache_lev(idx) == lev_b .and. cache_ir(idx) == ir_b) then
                    d_tab = cache_tab(:, :, :, :, idx)
                    return
                end if
            end do
        end if

        z8 = cz + 0.5_rk * w_b * snode
        call eval_deficit_z8(z8, d, h, n_q, s_nodes, w_nodes, m_max, z_bl, d_tab)

        if (lev_b >= 0 .and. ir_b >= 1) then
            cache_ptr = mod(cache_ptr, ROW_CACHE_SZ) + 1
            cache_n = max(cache_n, cache_ptr)
            cache_lev(cache_ptr) = lev_b
            cache_ir(cache_ptr) = ir_b
            cache_tab(:, :, :, :, cache_ptr) = d_tab
        end if
    end subroutine get_cached_deficit_z8

    subroutine eval_du_bl_box(lev_b, ic_b, ir_b, cx, cz, w_b, lev_x, alpha_c, d, h, &
        n_q, s_nodes, w_nodes, m_max, z_bl, cache_lev, cache_ir, cache_tab, cache_n, &
        cache_ptr, du88)
        integer, intent(in) :: lev_b, ic_b, ir_b, lev_x, n_q, m_max
        real(rk), intent(in) :: cx, cz, w_b, alpha_c(:, 0:, 0:, 0:), d, h
        real(rk), intent(in) :: s_nodes(n_q), w_nodes(n_q), z_bl
        integer, intent(inout) :: cache_lev(ROW_CACHE_SZ), cache_ir(ROW_CACHE_SZ)
        real(rk), intent(inout) :: cache_tab(0:m_max, 0:m_max, 0:1, nq, ROW_CACHE_SZ)
        integer, intent(inout) :: cache_n, cache_ptr
        real(rk), intent(out) :: du88(nq, nq)

        real(rk) :: d_tab(0:m_max, 0:m_max, 0:1, nq)
        real(rk) :: alp_x8(nq, 0:m_max, 0:m_max, 0:1), dk
        integer :: w, k, q, iz

        du88 = 0.0_rk
        if (cz - 0.5_rk * w_b > z_bl .and. 1.0_rk - (cz + 0.5_rk * w_b) > z_bl) return

        call get_cached_deficit_z8(lev_b, ir_b, cz, w_b, d, h, n_q, s_nodes, w_nodes, &
            m_max, z_bl, cache_lev, cache_ir, cache_tab, cache_n, cache_ptr, d_tab)
        call interp_alpha_x8(lev_x, alpha_c, m_max, lev_b, ic_b, cx, w_b, alp_x8)

        do w = 0, 1
            do k = 0, m_max
                dk = d**k
                do q = 0, m_max - k
                    do iz = 1, nq
                        if (abs(d_tab(k, q, w, iz)) > 0.0_rk) then
                            du88(:, iz) = du88(:, iz) - dk * alp_x8(:, k, q, w) * d_tab(k, q, w, iz)
                        end if
                    end do
                end do
            end do
        end do
    end subroutine eval_du_bl_box

    subroutine ensure_val_cap(fld, needed, io)
        integer, intent(out) :: io
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: needed
        real(rk), allocatable :: tmp(:,:)
        integer :: new_cap, old_cap

        io = 0
        old_cap = size(fld%val, 2)
        if (needed <= old_cap) return
        new_cap = min(fld%tr%hard_cap,tree_capacity_limit,max(fld%tr%cap,needed+64,2*old_cap))
        allocate(tmp(np, new_cap),stat=io)
        if (io /= 0) return
        tmp = 0.0_rk
        tmp(:, 1:old_cap) = fld%val
        call move_alloc(tmp, fld%val)
    end subroutine ensure_val_cap

    subroutine split_leaf_with_prolong(fld, b, io)
        integer, intent(out) :: io
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: b
        real(rk) :: vp(nq, nq), vc(nq, nq, 4)
        integer :: c, id

        vp = reshape(fld%val(:, b), [nq, nq])
        call prolong_to_children(vp, vc)
        call ensure_val_cap(fld, fld%tr%nbox+4, io)
        if (io /= 0) return
        call tree_split(fld%tr, b)
        do c = 1, 4
            id = fld%tr%child(c, b)
            fld%val(:, id) = reshape(vc(:, :, c), [np])
        end do
    end subroutine split_leaf_with_prolong

    ! tree_split appends each sibling quartet after its parent. Prolongating
    ! in append order also covers multi-level splits made by the balancer.
    subroutine field_balance_prolong(fld, max_boxes, ok, periodic_z)
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: max_boxes
        logical, intent(out) :: ok
        logical, optional, intent(in) :: periodic_z
        integer :: nb, b, id, io
        type(qtree) :: balanced
        real(rk) :: vc(nq, nq, 4)

        ok = .false.
        if (.not. field_valid(fld,periodic_z,max_boxes,require_balance=.false.)) return
        nb = fld%tr%nbox
        ! Do not leave the input with more boxes than value columns if
        ! balancing or enlarging the field fails.
        balanced = fld%tr
        call tree_balance_safe(balanced,max_boxes,ok,periodic_z)
        if (.not. ok .or. balanced%nbox == nb) return
        ok = .false.
        call ensure_val_cap(fld,balanced%nbox,io)
        if (io /= 0) return
        do id = nb + 1, balanced%nbox, 4
            b = balanced%parent(id)
            call prolong_to_children(reshape(fld%val(:, b), [nq, nq]), vc)
            if (.not. all(ieee_is_finite(vc))) return
            fld%val(:, id:id+3) = reshape(vc, [np, 4])
        end do
        fld%tr = balanced
        ok = .true.
    end subroutine field_balance_prolong

    ! At fixed z, the correction is piecewise degree <= 7 in x. Compare all
    ! eight roots on each common panel, plus its center and one-sided ends.
    ! This also checks narrow panels of alpha_c inside a coarser 2D wall box.
    subroutine wall_probe_error(lev_b, ic_b, cx, cz, w_b, du_p, lev_x, alpha_c, d, m_max, &
        nprobe, z_pr, d_pr, err)
        integer, intent(in) :: lev_b, ic_b, lev_x, m_max, nprobe
        real(rk), intent(in) :: cx, cz, w_b, du_p(nq,nq), alpha_c(:,0:,0:,0:), d, z_pr(nq)
        real(rk), intent(in) :: d_pr(0:m_max,0:m_max,0:1,nq)
        real(rk), intent(out) :: err
        real(rk) :: mz(nprobe,nq), poly(nq,nprobe), mx(nq,nq), diff(nq,nprobe)
        real(rk) :: alp(nq,0:m_max,0:m_max,0:1), xi, width, dk
        integer :: j, k, w, q, p, lev, nseg, col

        call interp_matrix(2.0_rk*(z_pr(:nprobe)-cz)/w_b, mz)
        poly = matmul(du_p, transpose(mz))
        lev = max(lev_x, lev_b)
        nseg = 2**(lev-lev_b)
        width = w_b/nseg
        err = 0.0_rk
        do j = 1, nseg
            col = (ic_b-1)*nseg+j
            xi = real(2*j-1-nseg,rk)/nseg
            call interp_alpha_x8(lev_x, alpha_c, m_max, lev, col, cx+0.5_rk*w_b*xi, width, alp)
            if (nseg == 1) then
                diff = poly
            else
                call interp_matrix(xi+snode/nseg, mx)
                diff = matmul(mx,poly)
            end if
            ! The true correction has a minus sign, hence poly - true adds the deficit.
            do w = 0, 1
                do k = 0, m_max
                    dk = d**k
                    do q = 0, m_max-k
                        do p = 1, nprobe
                            diff(:,p) = diff(:,p) + dk*alp(:,k,q,w)*d_pr(k,q,w,p)
                        end do
                    end do
                end do
            end do
            if (.not. all(ieee_is_finite(diff))) then
                err = huge(err)
                return
            end if
            err = max(err, maxval(abs(diff)), maxval(abs(matmul(m_wall_x,diff))))
        end do
        err = w_b*err
    end subroutine wall_probe_error

    ! Apply near-wall short-time deficit delta_u^BL to raw field u_in, with automatic
    ! adaptive near-wall quadtree refinement + 2:1 periodic seam balancing + optional coarsening.
    ! Request unresolved to test the correction on virtual children of every near-wall
    ! leaf, including leaves at the cap. A prescribed, non-refinable tree is
    ! also checked, without adding boxes. This check precedes optional coarsening.
    subroutine bl_apply_to_field(u_in, lev_x, alpha_c, d, dt, n_q, s_nodes, w_nodes, m_max, &
        tol_tree, min_lev, max_lev, max_boxes, adaptive_refine, do_coarsen, u_out, status, unresolved)
        type(pfield), intent(in) :: u_in
        integer, intent(in) :: lev_x, n_q, m_max, min_lev, max_lev, max_boxes
        real(rk), intent(in) :: alpha_c(:, 0:, 0:, 0:), d, dt, s_nodes(:), w_nodes(:), tol_tree
        logical, intent(in) :: adaptive_refine, do_coarsen
        type(pfield), intent(out) :: u_out
        integer, intent(out) :: status
        logical, optional, intent(out) :: unresolved

        type(pfield) :: u_work
        real(rk) :: s_max, z_bl, ref_l2, ref_linf, bl_l2_sq, delta_char
        real(rk) :: cx, cz, w_b, cw, ccx, ccz, err_b, err_inf, probe_err, tail_sum, tail_du
        real(rk) :: z8_pr(nq)
        real(rk), allocatable :: d_pr(:,:,:,:)
        real(rk) :: du_p(nq, nq), v_sum(nq, nq), c_sum(nq, nq), c_du(nq, nq)
        real(rk) :: vc_prol(nq, nq, 4), vc_true(nq, nq, 4)
        integer :: cache_lev(ROW_CACHE_SZ), cache_ir(ROW_CACHE_SZ), cache_n, cache_ptr
        real(rk), allocatable :: cache_tab(:,:,:,:,:), du_init(:,:)
        logical, allocatable :: has_du_init(:)
        integer, allocatable :: cand_b(:)
        integer :: pass, first_box, b, nb_init, nb_snap, n_split, k, c, lev_b, ic_b, ir_b, cic, cir, nprobe, io
        logical :: any_split, ok_bal, use_cached

        call bl_init()
        status = 1
        if (present(unresolved)) unresolved = .false.
        ! Validate all dimensions before exponentiation, scratch allocation
        ! and the zero-correction bypass. Embedded rules can use array prefixes.
        if (.not. valid_window(d,dt) .or. .not. ieee_is_finite(tol_tree)) return
        if (tol_tree < 0._rk .or. (present(unresolved) .and. tol_tree <= 0._rk)) return
        if (m_max < 0 .or. m_max > BL_M_MAX .or. n_q > MAX_QUAD_NODES) return
        if (.not. valid_quadrature(d,n_q,s_nodes,w_nodes)) return
        if (lev_x < 0 .or. lev_x > MAX_WALL_LEV) return
        if (size(alpha_c,1) /= nq*2**lev_x .or. size(alpha_c,4) /= 2) return
        if (min(size(alpha_c,2),size(alpha_c,3)) <= m_max) return
        if (.not. all(ieee_is_finite(alpha_c(:,0:m_max,0:m_max,:)))) return
        if (min_lev < 0 .or. max_lev < min_lev .or. max_lev > 20) return
        if (max_boxes < 1 .or. max_boxes > tree_capacity_limit) return
        if (.not. field_valid(u_in)) return
        if (u_in%tr%nbox > max_boxes) then
            status = 2
            return
        end if

        u_work = u_in
        u_work%tr%hard_cap = max_boxes

        ! Quick bypass if alpha_c is identically zero.
        if (maxval(abs(alpha_c(:, 0:m_max, 0:m_max, :))) <= 0.0_rk) then
            if (do_coarsen .and. tol_tree > 0.0_rk) then
                call field_coarsen(u_work, tol_tree, min_lev, u_out, status)
            else
                u_out = u_work
                status = 0
            end if
            return
        end if

        s_max = dt
        do k = 1, n_q
            s_max = max(s_max, s_nodes(k))
        end do
        delta_char = sqrt(4.0_rk * d * s_max)
        z_bl = 6.8_rk * delta_char

        nb_init = u_work%tr%nbox
        allocate(d_pr(0:m_max,0:m_max,0:1,nq),cache_tab(0:m_max,0:m_max,0:1,nq,ROW_CACHE_SZ), &
                 du_init(np,nb_init),has_du_init(nb_init),stat=io)
        if (io /= 0) then
            status = 2
            return
        end if
        cache_lev = -1
        cache_ir = -1
        cache_n = 0
        cache_ptr = 0

        du_init = 0.0_rk
        has_du_init = .false.

        if ((adaptive_refine .or. present(unresolved)) .and. tol_tree > 0.0_rk) then
            call tree_norms(u_work%tr, u_work%val(:, 1:nb_init), ref_l2, ref_linf)
            bl_l2_sq = 0.0_rk
            do b = 1, nb_init
                if (u_work%tr%child(1, b) /= 0) cycle
                call box_geom(u_work%tr, b, cx, cz, w_b)
                if (cz - 0.5_rk * w_b > z_bl .and. 1.0_rk - (cz + 0.5_rk * w_b) > z_bl) cycle
                call eval_du_bl_box(u_work%tr%level(b), u_work%tr%icol(b), u_work%tr%irow(b), &
                    cx, cz, w_b, lev_x, alpha_c, d, dt, n_q, s_nodes, w_nodes, m_max, z_bl, &
                    cache_lev, cache_ir, cache_tab, cache_n, cache_ptr, du_p)
                du_init(:, b) = reshape(du_p, [np])
                has_du_init(b) = .true.
                bl_l2_sq = bl_l2_sq + sum(du_p**2) * (w_b * w_b / real(np, rk))
            end do
            if (.not. all(ieee_is_finite([ref_l2,bl_l2_sq]))) return
            ref_l2 = max(ref_l2, sqrt(bl_l2_sq), 1.0e-14_rk)

            any_split = .false.
            first_box = 1
            pass = 0
            do
                pass = pass + 1
                nb_snap = u_work%tr%nbox
                allocate(cand_b(nb_snap - first_box + 1),stat=io)
                if (io /= 0) then
                    status = 2
                    return
                end if
                n_split = 0
                do b = first_box, nb_snap
                    if (u_work%tr%child(1, b) /= 0) cycle
                    lev_b = u_work%tr%level(b)
                    if (lev_b >= max_lev .and. .not. present(unresolved)) cycle
                    call box_geom(u_work%tr, b, cx, cz, w_b)
                    if (cz - 0.5_rk * w_b > z_bl .and. 1.0_rk - (cz + 0.5_rk * w_b) > z_bl) cycle

                    ic_b = u_work%tr%icol(b)
                    ir_b = u_work%tr%irow(b)
                    use_cached = .false.
                    if (b <= nb_init) use_cached = has_du_init(b)
                    if (use_cached) then
                        du_p = reshape(du_init(:, b), [nq, nq])
                    else
                        call eval_du_bl_box(lev_b, ic_b, ir_b, cx, cz, w_b, lev_x, alpha_c, &
                            d, dt, n_q, s_nodes, w_nodes, m_max, z_bl, &
                            cache_lev, cache_ir, cache_tab, cache_n, cache_ptr, du_p)
                    end if

                    ! A small tail of the sum can hide a large error in the correction.
                    ! Retain the shortcut only for callers that skip the resolution check.
                    if (.not. present(unresolved) .and. w_b <= 4.0_rk * delta_char) then
                        v_sum = reshape(u_work%val(:, b), [nq, nq]) + du_p
                        c_sum = matmul(v2c, matmul(v_sum, transpose(v2c)))
                        c_du = matmul(v2c, matmul(du_p, transpose(v2c)))
                        tail_sum = w_b * (maxval(abs(c_sum(nq - 1:nq, :))) &
                            + maxval(abs(c_sum(:, nq - 1:nq))))
                        tail_du = w_b * (maxval(abs(c_du(nq - 1:nq, :))) &
                            + maxval(abs(c_du(:, nq - 1:nq))))
                        if (tail_sum <= max(tol_tree * ref_l2, 0.25_rk * tail_du)) cycle
                    end if

                    call prolong_to_children(du_p, vc_prol)
                    cw = 0.5_rk * w_b
                    do c = 1, 4
                        cic = 2 * ic_b - 1 + mod(c - 1, 2)
                        cir = 2 * ir_b - 1 + (c - 1) / 2
                        ccx = cx + (real(mod(c - 1, 2), rk) - 0.5_rk) * cw
                        ccz = cz + (real((c - 1) / 2, rk) - 0.5_rk) * cw
                        call eval_du_bl_box(lev_b + 1, cic, cir, ccx, ccz, cw, lev_x, &
                            alpha_c, d, dt, n_q, s_nodes, w_nodes, m_max, z_bl, &
                            cache_lev, cache_ir, cache_tab, cache_n, cache_ptr, vc_true(:, :, c))
                    end do

                    if (.not. all(ieee_is_finite(vc_true)) .or. .not. all(ieee_is_finite(vc_prol))) return
                    err_b = box_l2_diff(vc_prol, vc_true, w_b)
                    err_inf = w_b * maxval(abs(vc_prol - vc_true))

                    probe_err = 0.0_rk
                    ! Resolve the wall and an interior point even when all open nodes miss the layer.
                    if ((ir_b == 1 .or. ir_b == 2**lev_b) .and. w_b > 2.0_rk * delta_char) then
                        z8_pr = 0.5_rk
                        z8_pr(1) = merge(0.0_rk, 1.0_rk, ir_b == 1)
                        z8_pr(2) = merge(min(0.4_rk * delta_char, 0.25_rk * w_b), &
                            1.0_rk - min(0.4_rk * delta_char, 0.25_rk * w_b), ir_b == 1)
                        nprobe = 2
                        if (lev_b == 0) then
                            ! The root touches both walls even when max_lev is zero.
                            z8_pr(3:4) = 1.0_rk - z8_pr(1:2)
                            nprobe = 4
                        end if
                        call eval_deficit_z8(z8_pr, d, dt, n_q, s_nodes, w_nodes, m_max, &
                            z_bl, d_pr)
                        call wall_probe_error(lev_b, ic_b, cx, cz, w_b, du_p, lev_x, alpha_c, d, m_max, &
                            nprobe, z8_pr, d_pr, probe_err)
                        if (probe_err >= huge(probe_err)) return
                    end if
                    if (.not. all(ieee_is_finite([err_b,err_inf,probe_err]))) return
                    if (max(err_b, err_inf, probe_err) > tol_tree * ref_l2) then
                        if (.not. adaptive_refine .or. lev_b >= max_lev) then
                            if (present(unresolved)) unresolved = .true.
                            cycle
                        end if
                        n_split = n_split + 1
                        cand_b(n_split) = b
                    end if
                end do

                do k = 1, n_split
                    b = cand_b(k)
                    if (u_work%tr%nbox + 4 > max_boxes) then
                        deallocate(cand_b)
                        status = 2
                        return
                    end if
                    call split_leaf_with_prolong(u_work, b, io)
                    if (io /= 0) then
                        status = 2
                        return
                    end if
                    any_split = .true.
                end do
                deallocate(cand_b)

                ! In checked mode the correction and its reference norm are fixed.
                ! Splits append boxes, so only new leaves require another comparison.
                if (n_split > 0) then
                    if (present(unresolved)) then
                        first_box = nb_snap + 1
                        cycle
                    else if (pass < max(1, max_lev - min_lev + 2)) then
                        cycle
                    end if
                end if
                if (.not. any_split) exit
                call field_balance_prolong(u_work, max_boxes, ok_bal)
                if (.not. ok_bal) then
                    status = 2
                    return
                end if
                if (.not. tree_valid(u_work%tr)) then
                    status = 3
                    return
                end if
                ! Balancing may expose new near-wall samples. Check these leaves
                ! too, then rebalance if any of them required refinement.
                if (.not. present(unresolved) .or. u_work%tr%nbox == nb_snap) exit
                first_box = nb_snap + 1
                any_split = .false.
            end do
        end if

        ! Superimpose delta_u^BL on all near-wall leaf boxes (reusing cached unsplit du_init!).
        do b = 1, u_work%tr%nbox
            if (u_work%tr%child(1, b) /= 0) cycle
            call box_geom(u_work%tr, b, cx, cz, w_b)
            if (cz - 0.5_rk * w_b > z_bl .and. 1.0_rk - (cz + 0.5_rk * w_b) > z_bl) cycle
            use_cached = .false.
            if (b <= nb_init) use_cached = has_du_init(b)
            if (use_cached) then
                u_work%val(:, b) = u_work%val(:, b) + du_init(:, b)
            else
                call eval_du_bl_box(u_work%tr%level(b), u_work%tr%icol(b), u_work%tr%irow(b), &
                    cx, cz, w_b, lev_x, alpha_c, d, dt, n_q, s_nodes, w_nodes, m_max, z_bl, &
                    cache_lev, cache_ir, cache_tab, cache_n, cache_ptr, du_p)
                u_work%val(:, b) = u_work%val(:, b) + reshape(du_p, [np])
            end if
            if (.not. all(ieee_is_finite(u_work%val(:, b)))) then
                status = 1
                return
            end if
        end do

        if (do_coarsen .and. tol_tree > 0.0_rk) then
            call field_coarsen(u_work, tol_tree, min_lev, u_out, status)
        else
            u_out = u_work
            status = 0
        end if
    end subroutine bl_apply_to_field

end module forced_wall_bl
