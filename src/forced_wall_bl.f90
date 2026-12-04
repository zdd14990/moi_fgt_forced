! Near-wall short-time asymptotic quadrature deficit correction for clipped MOI-FGT.
! Eliminates boundary-layer temporal order reduction when even wall-normal derivatives
! d_z^(2k) f|_{z=0,1} /= 0 (including f|_{z=0,1} /= 0), with 0 FMM calls and 0 extra FGT calls.
module forced_wall_bl
    use moi_cheb, only: rk, nq, np, pi, snode, v2c, cheb_init, interp_matrix
    use moi_tree, only: qtree, tree_split, tree_find, tree_leaf_at, box_geom, tree_norms, tree_valid
    use forced_tree_ops, only: pfield, space_time_fun, ops_init, field_eval_pt, &
        prolong_to_children, box_l2_diff, field_coarsen
    use iso_fortran_env, only: real32, real_kinds
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    integer, parameter :: qp_req = selected_real_kind(33, 4931)
    integer, parameter :: qp = merge(qp_req, real_kinds(size(real_kinds)), qp_req > 0)
    integer, parameter, public :: BL_M_MAX = 5
    integer, parameter :: NCZ = 11
    integer, parameter :: NCX = 11
    integer, parameter :: MAX_H_STEPS = 11
    integer, parameter :: MAX_HIST_SLICES = 8
    integer, parameter :: ROW_CACHE_SZ = 64

    type, public :: bl_slice
        real(rk) :: tau = 0.0_rk
        integer :: lev_x = 0
        integer :: nx = 0
        integer :: k_max = 0
        logical :: from_pfield = .false.
        real(rk), allocatable :: c(:,:,:)   ! (nx, 0:BL_M_MAX, 0:1)
    end type bl_slice

    type, public :: bl_hist
        integer :: count = 0
        type(bl_slice) :: sl(MAX_HIST_SLICES)
    end type bl_hist

    public :: bl_init, ierfc_vec, bl_moment_mu, bl_deficit_scalar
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
    real(rk), save :: m_zero_1d(1, nq)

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
        call interp_matrix([0.0_rk], m_zero_1d)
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
    pure subroutine ierfc_vec(n_max, xi, val)
        integer, intent(in) :: n_max
        real(rk), intent(in) :: xi
        real(rk), intent(out) :: val(0:n_max)

        real(rk), parameter :: two_over_sqrt_pi = 1.12837916709551257389615890312154517_rk
        real(rk) :: xi_c, xi_hi, xi_lo, i_m1, cur, up_hi, up_lo
        real(rk) :: g_next2, g_next1, g_cur, norm, wt_exp(64), u_pow(64)
        integer :: n, m, n_top

        val = 0.0_rk
        if (n_max < 0) return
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

    ! Exact closed-form moment mu_{k,q}(zeta, h) = int_0^h s^q * J_k(zeta, s) ds.
    real(rk) function bl_moment_mu(k, q, zeta, d, h) result(mu)
        integer, intent(in) :: k, q
        real(rk), intent(in) :: zeta, d, h
        real(rk) :: ie(0:2 * (BL_M_MAX + 2)), xi, sgn, j_val, qf
        integer :: n_need, r

        call bl_init()
        mu = 0.0_rk
        if (h <= 0.0_rk .or. d <= 0.0_rk) return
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
        real(rk), intent(in) :: zeta, d, h, s_nodes(n_q), w_nodes(n_q)
        real(rk) :: mu, qsum, sm, xi_m, ie_m(0:2 * BL_M_MAX)
        integer :: m

        call bl_init()
        mu = bl_moment_mu(k, q, zeta, d, h)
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

        real(rk) :: zeta_0, zeta_1, ie_h(0:2 * (BL_M_MAX + 2)), ie_m(0:2 * BL_M_MAX, 8)
        real(rk) :: xi_h, xi_m, sm, mu, qsum, sgn, qf, j_val
        integer :: iz, w, pass_img, k, q, r, m, n_need
        logical :: has_m(8)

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
                    g_scale = max(g_scale, maxval(abs(f_cell(:, il))))
                    c8 = matmul(v2c, f_cell(:, il))
                    max_tail = max(max_tail, abs(c8(nq - 1)) + abs(c8(nq)))
                    if (lx <= 7 .and. .not. bl_legacy_win) then
                        p_interp = matmul(m_probe3, f_cell(:, il))
                        do ip = 1, 3
                            x_pr = cx + 0.5_rk * wx * eta_pr(ip)
                            f_pr = f_st(x_pr, z_lines(il), tau)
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
                c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_hist(:, 1))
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
            c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_hist(:, best_ip))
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
            c_col(0) = field_eval_pt(fld, xj, z_w)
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
                fv_one(m) = field_eval_pt(fld, xj, zm)
            end do
            do k = 1, km
                sc2 = (2.0_rk / h_pf)**(2 * k)
                c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_one)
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
                fv_hist(m, ip) = field_eval_pt(fld, xj, zm)
            end do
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
            c_col(k) = sc2 * dot_product(row_d2k(k, :), fv_hist(:, best_ip))
        end do
    end subroutine extract_wall_col_pfield

    ! Pointwise condition-protected extraction of d_z^(2k) fld|_{z=0,1} at a given x (for testing & L=0..18 audit).
    subroutine bl_extract_wall_derivs_pt(fld, x, d, dt, k_max, c_wall)
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: x, d, dt
        integer, intent(in) :: k_max
        real(rk), intent(out) :: c_wall(0:k_max, 0:1)

        real(rk) :: xw
        integer :: km

        call bl_init()
        c_wall = 0.0_rk
        km = min(k_max, BL_M_MAX)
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

        integer :: lx, nbx, nx, ib, j, ix, km
        real(rk) :: wx, cx, xj, c_col0(0:BL_M_MAX), c_col1(0:BL_M_MAX)

        call bl_init()
        km = min(k_max, BL_M_MAX)
        lx = detect_lev_x_fun(f_st, tau, d, dt, uniform_lev, max_lev, min_lev_hint=min_lev_hint)
        nbx = 2**lx
        nx = nq * nbx
        sl%tau = tau
        sl%lev_x = lx
        sl%nx = nx
        sl%k_max = km
        sl%from_pfield = .false.
        allocate(sl%c(nx, 0:BL_M_MAX, 0:1))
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
    end subroutine bl_extract_slice_fun

    subroutine bl_extract_slice_pfield(fld, tau, d, dt, uniform_lev, max_lev, k_max, sl, &
        g_wall_fun, force_lev_x)
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev, k_max
        type(bl_slice), intent(out) :: sl
        procedure(space_time_fun), optional :: g_wall_fun
        integer, intent(in), optional :: force_lev_x

        integer :: lx, lx_g, nbx, nx, ib, j, ix, km
        real(rk) :: wx, cx, xj, c_col0(0:BL_M_MAX), c_col1(0:BL_M_MAX)

        call bl_init()
        km = min(k_max, BL_M_MAX)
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
                lx = max(lx, lx_g)
            end if
        end if

        nbx = 2**lx
        nx = nq * nbx
        sl%tau = tau
        sl%lev_x = lx
        sl%nx = nx
        sl%k_max = km
        sl%from_pfield = .true.
        allocate(sl%c(nx, 0:BL_M_MAX, 0:1))
        sl%c = 0.0_rk

        wx = 1.0_rk / real(nbx, rk)
        do ib = 1, nbx
            cx = (real(ib, rk) - 0.5_rk) * wx
            do j = 1, nq
                ix = (ib - 1) * nq + j
                xj = cx + 0.5_rk * wx * snode(j)
                call extract_wall_col_pfield(fld, xj, tau, d, dt, km, 0, c_col0(0:km), &
                    g_wall_fun=g_wall_fun, uniform_window=.true.)
                call extract_wall_col_pfield(fld, xj, tau, d, dt, km, 1, c_col1(0:km), &
                    g_wall_fun=g_wall_fun, uniform_window=.true.)
                sl%c(ix, 0:km, 0) = c_col0(0:km)
                sl%c(ix, 0:km, 1) = c_col1(0:km)
            end do
        end do
    end subroutine bl_extract_slice_pfield

    subroutine bl_hist_reset(hist)
        type(bl_hist), intent(inout) :: hist
        integer :: i
        hist%count = 0
        do i = 1, MAX_HIST_SLICES
            if (allocated(hist%sl(i)%c)) deallocate(hist%sl(i)%c)
            hist%sl(i)%tau = 0.0_rk
            hist%sl(i)%lev_x = 0
            hist%sl(i)%nx = 0
            hist%sl(i)%k_max = 0
            hist%sl(i)%from_pfield = .false.
        end do
    end subroutine bl_hist_reset

    subroutine bl_hist_insert(hist, sl_new)
        type(bl_hist), intent(inout) :: hist
        type(bl_slice), intent(in) :: sl_new
        real(rk) :: tol_t
        integer :: i, pos

        tol_t = 1.0e-13_rk * max(1.0_rk, abs(sl_new%tau))
        do i = 1, hist%count
            if (abs(hist%sl(i)%tau - sl_new%tau) <= tol_t) then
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

    subroutine bl_hist_find_slice(hist, tau, k_need, min_lx, found, sl_out)
        type(bl_hist), intent(in) :: hist
        real(rk), intent(in) :: tau
        integer, intent(in) :: k_need, min_lx
        logical, intent(out) :: found
        type(bl_slice), intent(out) :: sl_out
        real(rk) :: tol_t
        integer :: i

        found = .false.
        tol_t = 1.0e-13_rk * max(1.0_rk, abs(tau))
        do i = 1, hist%count
            if (abs(hist%sl(i)%tau - tau) <= tol_t .and. hist%sl(i)%k_max >= k_need &
                .and. hist%sl(i)%lev_x >= min_lx) then
                sl_out = hist%sl(i)
                found = .true.
                return
            end if
        end do
    end subroutine bl_hist_find_slice

    subroutine bl_hist_push_fun(hist, f_st, tau, d, dt, uniform_lev, max_lev, k_max, min_lev_hint)
        type(bl_hist), intent(inout) :: hist
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev, k_max
        integer, intent(in), optional :: min_lev_hint
        type(bl_slice) :: sl
        real(rk) :: tol_t
        integer :: i, lx_min

        lx_min = 4
        if (present(min_lev_hint)) lx_min = max(4, min_lev_hint)
        tol_t = 1.0e-13_rk * max(1.0_rk, abs(tau))
        do i = 1, hist%count
            if (abs(hist%sl(i)%tau - tau) <= tol_t .and. hist%sl(i)%k_max >= k_max &
                .and. hist%sl(i)%lev_x >= lx_min) return
        end do
        call bl_extract_slice_fun(f_st, tau, d, dt, uniform_lev, max_lev, k_max, sl, &
            min_lev_hint=min_lev_hint)
        call bl_hist_insert(hist, sl)
    end subroutine bl_hist_push_fun

    subroutine bl_hist_push_pfield(hist, fld, tau, d, dt, uniform_lev, max_lev, k_max, &
        g_wall_fun)
        type(bl_hist), intent(inout) :: hist
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: tau, d, dt
        integer, intent(in) :: uniform_lev, max_lev, k_max
        procedure(space_time_fun), optional :: g_wall_fun
        type(bl_slice) :: sl
        call bl_extract_slice_pfield(fld, tau, d, dt, uniform_lev, max_lev, k_max, sl, &
            g_wall_fun=g_wall_fun)
        call bl_hist_insert(hist, sl)
    end subroutine bl_hist_push_pfield

    ! Evaluate a 1D periodic piecewise-Chebyshev array phi(1:nx) (nx = nq * 2**lev_x) at x.
    real(rk) function eval_1d_per(lev_x, phi, x) result(val)
        integer, intent(in) :: lev_x
        real(rk), intent(in) :: phi(:), x
        integer :: nbx, ib, i0
        real(rk) :: xw, wx, cx, t_loc(1), m_row(1, nq)

        nbx = 2**lev_x
        wx = 1.0_rk / real(nbx, rk)
        xw = wrap_x_unit(x)
        ib = min(nbx, int(xw * real(nbx, rk)) + 1)
        cx = (real(ib, rk) - 0.5_rk) * wx
        t_loc(1) = 2.0_rk * (xw - cx) / wx
        call interp_matrix(t_loc, m_row)
        i0 = (ib - 1) * nq
        val = dot_product(m_row(1, :), phi(i0 + 1 : i0 + nq))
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

    ! Lagrange-extrapolate up to 3 historical wall slices (with dynamic lev_x resampling) to t_target.
    subroutine bl_extrapolate_slice(n_avail, sl_hist, t_target, sl_out)
        integer, intent(in) :: n_avail
        type(bl_slice), intent(in) :: sl_hist(n_avail)
        real(rk), intent(in) :: t_target
        type(bl_slice), intent(out) :: sl_out

        integer :: n_use, i, j, lx_max, km, nx
        real(rk) :: lj, denom
        real(rk), allocatable :: buf(:,:,:)

        call bl_init()
        n_use = min(max(1, n_avail), 3)
        lx_max = sl_hist(1)%lev_x
        km = sl_hist(1)%k_max
        do i = 2, n_use
            lx_max = max(lx_max, sl_hist(i)%lev_x)
            km = max(km, sl_hist(i)%k_max)
        end do
        km = min(km, BL_M_MAX)
        nx = nq * (2**lx_max)

        sl_out%tau = t_target
        sl_out%lev_x = lx_max
        sl_out%nx = nx
        sl_out%k_max = km
        sl_out%from_pfield = any(sl_hist(1:n_use)%from_pfield)
        allocate(sl_out%c(nx, 0:BL_M_MAX, 0:1))
        sl_out%c = 0.0_rk

        allocate(buf(nx, 0:km, 0:1))
        do i = 1, n_use
            call resample_slice_to_lev(sl_hist(i), lx_max, km, buf)
            lj = 1.0_rk
            do j = 1, n_use
                if (j == i) cycle
                denom = sl_hist(i)%tau - sl_hist(j)%tau
                if (abs(denom) > 1.0e-15_rk) then
                    lj = lj * (t_target - sl_hist(j)%tau) / denom
                end if
            end do
            sl_out%c(:, 0:km, :) = sl_out%c(:, 0:km, :) + lj * buf(:, 0:km, :)
        end do
        deallocate(buf)
    end subroutine bl_extrapolate_slice

    ! Adaptive Markov-roundoff balanced symmetric 11-point periodic Chebyshev d_xx phi(x).
    subroutine apply_dxx_1d_per(lev_x, phi, d, dt, dxx_phi, smooth_pfield)
        integer, intent(in) :: lev_x
        real(rk), intent(in) :: phi(:), d, dt
        real(rk), intent(out) :: dxx_phi(size(phi))
        logical, intent(in), optional :: smooth_pfield

        real(rk), parameter :: eps_m = epsilon(1.0_rk)
        integer :: nbx, ib, j, ix, ix_pk, ix_cv, ib_pk, j_pk, m, ip, i_probe, ix_use
        real(rk) :: wx, hx0, hx_min, hx, hx_best, hx_cand, cx, xj, x_pk, f_sten(NCX), c8(nq)
        real(rk) :: fsc, tail, est, best_est, max_cv, cv_b
        logical :: use_smooth

        dxx_phi = 0.0_rk
        if (maxval(abs(phi)) <= 0.0_rk) return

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

        do ib = 1, nbx
            cx = (real(ib, rk) - 0.5_rk) * wx
            do j = 1, nq
                ix = (ib - 1) * nq + j
                xj = cx + 0.5_rk * wx * snode(j)
                do m = 1, NCX
                    if (m == (NCX + 1) / 2) then
                        f_sten(m) = phi(ix)
                    else
                        f_sten(m) = eval_1d_per(lev_x, phi, xj + hx_best * eta_cx(m))
                    end if
                end do
                dxx_phi(ix) = dot_product(row_d2x_mid, f_sten) / (hx_best * hx_best)
            end do
        end do
    end subroutine apply_dxx_1d_per

    ! Synthesize alpha_{k,q}^{(w)}(x) = (1/q!) * [(d*d_xx - d_tau)^q c_{2k}^{(w)}](x, t_np1)
    ! purely from time divided differences of slices (with tau <= t_np1) and adaptive 1D d_xx.
    subroutine bl_compute_alpha(n_slices, slices, t_np1, d, dt, m_max, lev_x_out, alpha_c)
        integer, intent(in) :: n_slices, m_max
        type(bl_slice), intent(in) :: slices(n_slices)
        real(rk), intent(in) :: t_np1, d, dt
        integer, intent(out) :: lev_x_out
        real(rk), allocatable, intent(out) :: alpha_c(:,:,:,:) ! (nx, 0:m_max, 0:m_max, 0:1)

        integer :: deg, m_use, nx, i, j, k, q, r, w
        real(rk) :: s_lags(0:BL_M_MAX), u_scaled(0:BL_M_MAX), scale_s
        real(rk) :: d_dt, m0_scale, m_prev, m_cur
        real(rk), allocatable :: dd(:,:,:,:), mono(:,:,:,:), a_s(:,:,:,:)
        real(rk), allocatable :: cur(:), nxt(:)

        call bl_init()
        m_use = min(n_slices, m_max + 1)
        deg = m_use - 1
        lev_x_out = slices(1)%lev_x
        do i = 2, m_use
            lev_x_out = max(lev_x_out, slices(i)%lev_x)
        end do
        nx = nq * (2**lev_x_out)
        allocate(alpha_c(nx, 0:m_max, 0:m_max, 0:1))
        alpha_c = 0.0_rk

        do i = 0, deg
            s_lags(i) = t_np1 - slices(i + 1)%tau
        end do
        scale_s = max(maxval(abs(s_lags(0:deg))), dt, 1.0e-15_rk)
        u_scaled(0:deg) = s_lags(0:deg) / scale_s

        allocate(dd(nx, 0:m_max, 0:1, 0:deg))
        allocate(mono(nx, 0:m_max, 0:1, 0:deg))
        allocate(a_s(nx, 0:m_max, 0:1, 0:m_max))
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
            a_s(:, :, :, j) = mono(:, :, :, j) / (scale_s**j)
        end do

        ! Superasymptotic optimal truncation guard when sqrt(4*d*dt) >> vertical spot width:
        d_dt = max(d, 0.0_rk) * max(dt, 1.0e-15_rk)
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
                    m0_scale = max(0.5_rk * d_dt * maxval(abs(a_s(:, 1, w, 0))), 1.0e-30_rk)
                    m_prev = m0_scale
                    do k = 2, m_max
                        m_cur = ((d_dt**k) / fact_tbl(k + 1)) * maxval(abs(a_s(:, k, w, 0)))
                        if (m_cur > 1.25_rk * m_prev) then
                            a_s(:, k:m_max, w, :) = 0.0_rk
                            exit
                        end if
                        if (m_cur > 1.0e-14_rk * m0_scale) m_prev = max(m_cur, 0.05_rk * m_prev)
                    end do
                end if
            end do
        end if

        allocate(cur(nx), nxt(nx))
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
                                smooth_pfield=(k >= 1 .and. any(slices(1:m_use)%from_pfield)))
                            if (.not. bl_legacy_win .and. &
                                d_dt * maxval(abs(nxt)) / real(r + 1, rk) > 4.0_rk * maxval(abs(cur))) exit
                            cur = d * nxt
                        end if
                    end do
                end do
            end do
        end do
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
                        alp_x8(:, k, q, w) = matmul(m_mat, alpha_c(i0 + 1 : i0 + nq, k, q, w))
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

    subroutine ensure_val_cap(fld, needed)
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: needed
        real(rk), allocatable :: tmp(:,:)
        integer :: new_cap, old_cap

        old_cap = size(fld%val, 2)
        if (needed <= old_cap) return
        new_cap = max(fld%tr%cap, needed + 64, 2 * old_cap)
        allocate(tmp(np, new_cap))
        tmp = 0.0_rk
        tmp(:, 1:old_cap) = fld%val
        call move_alloc(tmp, fld%val)
    end subroutine ensure_val_cap

    subroutine split_leaf_with_prolong(fld, b)
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: b
        real(rk) :: vp(nq, nq), vc(nq, nq, 4)
        integer :: c, id

        vp = reshape(fld%val(:, b), [nq, nq])
        call prolong_to_children(vp, vc)
        call tree_split(fld%tr, b)
        call ensure_val_cap(fld, fld%tr%nbox)
        do c = 1, 4
            id = fld%tr%child(c, b)
            fld%val(:, id) = reshape(vc(:, :, c), [np])
        end do
    end subroutine split_leaf_with_prolong

    ! 2:1 balance across edges, corners, and periodic x=0/1 seam while prolongating fld%val!
    subroutine field_balance_prolong(fld, max_boxes, ok)
        type(pfield), intent(inout) :: fld
        integer, intent(in) :: max_boxes
        logical, intent(out) :: ok

        logical :: changed
        integer :: b, dx, dz, lev, ic, ir, n2, pc, pr, cov
        real(rk) :: px, pz, w

        ok = .true.
        do
            changed = .false.
            b = 1
            do while (b <= fld%tr%nbox)
                if (fld%tr%child(1, b) == 0 .and. fld%tr%level(b) >= 2) then
                    lev = fld%tr%level(b)
                    n2 = 2**lev
                    w = 1.0_rk / real(n2, rk)
                    do dz = -1, 1
                        do dx = -1, 1
                            if (dx == 0 .and. dz == 0) cycle
                            ir = fld%tr%irow(b) + dz
                            if (ir < 1 .or. ir > n2) cycle
                            ic = modulo(fld%tr%icol(b) + dx - 1, n2) + 1
                            pc = (ic + 1) / 2
                            pr = (ir + 1) / 2
                            if (tree_find(fld%tr, lev - 1, pc, pr) /= 0) cycle
                            px = (real(ic, rk) - 0.5_rk) * w
                            pz = (real(ir, rk) - 0.5_rk) * w
                            cov = tree_leaf_at(fld%tr, px, pz)
                            if (fld%tr%child(1, cov) == 0) then
                                if (fld%tr%nbox + 4 > max_boxes) then
                                    ok = .false.
                                    return
                                end if
                                call split_leaf_with_prolong(fld, cov)
                                changed = .true.
                            end if
                        end do
                    end do
                end if
                b = b + 1
            end do
            if (.not. changed) exit
        end do
    end subroutine field_balance_prolong

    ! Apply near-wall short-time deficit delta_u^BL to raw field u_in, with automatic
    ! adaptive near-wall quadtree refinement + 2:1 periodic seam balancing + optional coarsening.
    subroutine bl_apply_to_field(u_in, lev_x, alpha_c, d, dt, n_q, s_nodes, w_nodes, m_max, &
        tol_tree, min_lev, max_lev, max_boxes, adaptive_refine, do_coarsen, u_out, status)
        type(pfield), intent(in) :: u_in
        integer, intent(in) :: lev_x, n_q, m_max, min_lev, max_lev, max_boxes
        real(rk), intent(in) :: alpha_c(:, 0:, 0:, 0:), d, dt, s_nodes(n_q), w_nodes(n_q), tol_tree
        logical, intent(in) :: adaptive_refine, do_coarsen
        type(pfield), intent(out) :: u_out
        integer, intent(out) :: status

        type(pfield) :: u_work
        real(rk) :: s_max, z_bl, ref_l2, ref_linf, bl_l2_sq, delta_char
        real(rk) :: cx, cz, w_b, cw, ccx, ccz, err_b, err_inf, probe_err, tail_sum, tail_du
        real(rk) :: z_pr, tz_pr(1), mz_pr(1, nq), d_pr(0:m_max, 0:m_max, 0:1, nq)
        real(rk) :: z8_pr(nq), alp_mid(0:m_max, 0:m_max, 0:1), du_true_pr, du_poly_pr
        real(rk) :: du_p(nq, nq), v_sum(nq, nq), c_sum(nq, nq), c_du(nq, nq)
        real(rk) :: vc_prol(nq, nq, 4), vc_true(nq, nq, 4)
        integer :: cache_lev(ROW_CACHE_SZ), cache_ir(ROW_CACHE_SZ), cache_n, cache_ptr
        real(rk), allocatable :: cache_tab(:,:,:,:,:), du_init(:,:)
        logical, allocatable :: has_du_init(:)
        integer, allocatable :: cand_b(:)
        integer :: pass, b, nb_init, nb_snap, n_split, k, c, lev_b, ic_b, ir_b, cic, cir, ipr, w, q
        logical :: any_split, ok_bal, use_cached

        call bl_init()
        status = 1
        if (.not. all(ieee_is_finite([d, dt, tol_tree]))) return

        u_work = u_in
        u_work%tr%hard_cap = max(max_boxes, u_work%tr%nbox)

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

        allocate(cache_tab(0:m_max, 0:m_max, 0:1, nq, ROW_CACHE_SZ))
        cache_lev = -1
        cache_ir = -1
        cache_n = 0
        cache_ptr = 0

        nb_init = u_work%tr%nbox
        allocate(du_init(np, nb_init), has_du_init(nb_init))
        du_init = 0.0_rk
        has_du_init = .false.

        if (adaptive_refine .and. tol_tree > 0.0_rk) then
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
            ref_l2 = max(ref_l2, sqrt(bl_l2_sq), 1.0e-14_rk)

            any_split = .false.
            do pass = 1, max(1, max_lev - min_lev + 2)
                nb_snap = u_work%tr%nbox
                allocate(cand_b(nb_snap))
                n_split = 0
                do b = 1, nb_snap
                    if (u_work%tr%child(1, b) /= 0) cycle
                    lev_b = u_work%tr%level(b)
                    if (lev_b >= max_lev) cycle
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

                    ! Check sub-grid spectral-tail cancellation BEFORE evaluating 4 hypothetical children!
                    if (w_b <= 4.0_rk * delta_char) then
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

                    err_b = box_l2_diff(vc_prol, vc_true, w_b)
                    err_inf = w_b * maxval(abs(vc_prol - vc_true))

                    probe_err = 0.0_rk
                    ! Sub-nodal wall probe so very thin layers (delta_char << w_b) cannot hide.
                    if ((ir_b == 1 .or. ir_b == 2**lev_b) .and. w_b > 2.0_rk * delta_char) then
                        do w = 0, 1
                            do k = 0, m_max
                                do q = 0, m_max - k
                                    alp_mid(k, q, w) = eval_1d_per(lev_x, alpha_c(:, k, q, w), cx)
                                end do
                            end do
                        end do
                        z8_pr = 0.5_rk
                        z8_pr(1) = merge(0.0_rk, 1.0_rk, ir_b == 1)
                        z8_pr(2) = merge(min(0.4_rk * delta_char, 0.25_rk * w_b), &
                            1.0_rk - min(0.4_rk * delta_char, 0.25_rk * w_b), ir_b == 1)
                        call eval_deficit_z8(z8_pr, d, dt, n_q, s_nodes, w_nodes, m_max, &
                            z_bl, d_pr)
                        do ipr = 1, 2
                            z_pr = z8_pr(ipr)
                            tz_pr(1) = 2.0_rk * (z_pr - cz) / w_b
                            call interp_matrix(tz_pr, mz_pr)
                            du_poly_pr = dot_product(m_zero_1d(1, :), matmul(du_p, mz_pr(1, :)))
                            du_true_pr = 0.0_rk
                            do w = 0, 1
                                do k = 0, m_max
                                    do q = 0, m_max - k
                                        du_true_pr = du_true_pr - (d**k) * alp_mid(k, q, w) &
                                            * d_pr(k, q, w, ipr)
                                    end do
                                end do
                            end do
                            probe_err = max(probe_err, w_b * abs(du_true_pr - du_poly_pr))
                        end do
                    end if
                    if (max(err_b, err_inf, probe_err) > tol_tree * ref_l2) then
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
                    if (u_work%tr%nbox + 4 > max_boxes) then
                        deallocate(cand_b)
                        status = 2
                        return
                    end if
                    call split_leaf_with_prolong(u_work, b)
                    any_split = .true.
                end do
                deallocate(cand_b)
            end do

            if (any_split) then
                call field_balance_prolong(u_work, max_boxes, ok_bal)
                if (.not. ok_bal) then
                    status = 2
                    return
                end if
                if (.not. tree_valid(u_work%tr)) then
                    status = 3
                    return
                end if
            end if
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
