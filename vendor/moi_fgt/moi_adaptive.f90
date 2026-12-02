! Single-call adaptive MOI-FGT heat propagation operator on [0,1]^2.
module moi_adaptive
    use moi_heat, only: rk, nq, np, pi, qtree
    use moi_map, only: optree, build_optree, phys_to_ext, MODE_MOI, MODE_DP
    use moi_tree, only: tree_new, tree_split, tree_max_level, tree_valid
    use iso_fortran_env, only: int64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    public :: adaptive_heat, adaptive_stats
    public :: MOI_FULL, MOI_CLIP, UNIT_PERIODIC
    public :: ADAPTIVE_FULL, ADAPTIVE_CLIP, ADAPTIVE_PERIODIC
    public :: ADAPTIVE_OK, ADAPTIVE_BAD_ARG, ADAPTIVE_CAPACITY, ADAPTIVE_BAD_TREE

    ! Route selectors (distinct from status codes: route=2 is intentionally unused/rejected).
    integer, parameter :: MOI_FULL = 1
    integer, parameter :: MOI_CLIP = 3
    integer, parameter :: UNIT_PERIODIC = 4

    integer, parameter :: ADAPTIVE_FULL = MOI_FULL
    integer, parameter :: ADAPTIVE_CLIP = MOI_CLIP
    integer, parameter :: ADAPTIVE_PERIODIC = UNIT_PERIODIC

    ! Return status codes.
    integer, parameter :: ADAPTIVE_OK = 0
    integer, parameter :: ADAPTIVE_BAD_ARG = 1
    integer, parameter :: ADAPTIVE_CAPACITY = 2
    integer, parameter :: ADAPTIVE_BAD_TREE = 3

    type adaptive_stats
        integer :: nb = 0, actual = 0, cap = 0, sources = 0
        integer(int64) :: calls = 0_int64, work(6) = 0_int64
        integer :: meta(6) = 0
        real(rk) :: audit(6) = 0.0_rk, kernel_ms = 0.0_rk, total_ms = 0.0_rk
    end type adaptive_stats

contains

    ! Scalar heat u_t = d * Laplace(u) over step s on [0,1]^2.
    ! MOI_FULL / MOI_CLIP enforce periodic x and zero Dirichlet walls at z=0,1.
    ! UNIT_PERIODIC solves the doubly-periodic [0,1]^2 reference problem.
    ! Input tree src must be a valid 2:1-balanced qtree with finite leaf values v(64, :).
    ! Optional extra_levels (default 1) sets writable refinement depth above input max level.
    ! Optional max_boxes bounds the extended-tree box workspace capacity.
    ! Optional clamp_level (default .false.) caps multi-wave refinement at input_max + extra_levels
    ! instead of returning ADAPTIVE_CAPACITY when finer resolution would exceed that ceiling.
    subroutine adaptive_heat(src, v, d, s, eps, route, out, u, status, q, max_boxes, &
        extra_levels, clamp_level)
        type(qtree), intent(in) :: src
        real(rk), intent(in) :: v(:,:), d, s, eps
        integer, intent(in) :: route
        type(qtree), intent(out) :: out
        real(rk), allocatable, intent(out) :: u(:,:)
        integer, intent(out) :: status
        type(adaptive_stats), intent(out), optional :: q
        integer, intent(in), optional :: max_boxes, extra_levels
        logical, intent(in), optional :: clamp_level

        type(optree) :: o
        real(rk), allocatable :: fv(:,:), pot(:,:), cent(:,:), sizes(:)
        real(rk) :: g(2, 1, 1), hg(3, 1, 1)
        integer, allocatable :: it(:), phys(:), mask(:)
        integer, parameter :: stride(6) = [1, 1, 1, 4, 1, 9]
        integer :: ip(8), l, cap, nb, last, actual, mode, nadd, io, b, e, j, k, adapt_flag
        integer :: nlp, nb_init
        logical :: dp, do_clamp
        integer(int64) :: ta, tb, tc, td, hz, wide, full_boxes, max_int_boxes, req
        real(rk) :: delta, dummy(2), times(100)

        integer(int64) :: calls, work(6)
        integer :: meta(6)
        real(rk) :: audit(6)
        external boxfgt, boxfgt_target, moi_reset_entries, moi_get_full_trace

        status = ADAPTIVE_BAD_ARG
        if (.not. all(ieee_is_finite([d, s, eps]))) return
        if (min(d, s) <= 0.0_rk .or. eps < 1.0e-15_rk .or. eps >= 1.0_rk) return
        delta = 4.0_rk * (d * s)
        if (.not. ieee_is_finite(delta) .or. delta <= 0.0_rk) return

        if (route /= MOI_FULL .and. route /= MOI_CLIP &
            .and. route /= UNIT_PERIODIC) return
        dp = (route == UNIT_PERIODIC)
        mode = merge(MODE_DP, MODE_MOI, dp)

        nadd = 1
        if (present(extra_levels)) nadd = extra_levels
        if (nadd < 0) return
        do_clamp = .false.
        if (present(clamp_level)) do_clamp = clamp_level
        if (present(max_boxes)) then
            if (max_boxes < 1) return
        end if

        if (.not. tree_valid(src, dp)) return
        if (size(v, 1) /= np .or. size(v, 2) < src%nbox) return
        do b = 1, src%nbox
            if (src%child(1, b) == 0) then
                if (.not. all(ieee_is_finite(v(:, b)))) return
            end if
        end do

        status = ADAPTIVE_CAPACITY
        nlp = tree_max_level(src)
        last = nlp + merge(0, 1, dp) + nadd
        if (last < merge(0, 1, dp) .or. last > 19) return

        nb_init = merge(src%nbox, 1 + 4*src%nbox, dp)
        full_boxes = (4_int64**(last + 1) - 1_int64) / 3_int64
        max_int_boxes = (int(huge(cap), int64) - 2_int64*(last + 1) - 1_int64) / 17_int64

        if (present(max_boxes)) then
            req = int(max_boxes, int64)
            if (req < int(nb_init, int64) .or. req > max_int_boxes) return
            wide = min(req, full_boxes)
        else
            if (last <= 8) then
                wide = full_boxes
            else
                wide = min(full_boxes, max(16_int64*int(nb_init, int64) + 4096_int64, &
                    262144_int64))
            end if
            if (wide < int(nb_init, int64) .or. wide > max_int_boxes) return
        end if

        call moi_reset_entries()
        call system_clock(ta, hz)
        call build_optree(src, mode, o)

        cap = int(wide)
        nb = o%nb
        ip(1) = 1
        ip(2) = 1 + 2*(last + 1)
        do k = 1, 6
            ip(k + 2) = ip(k + 1) + stride(k)*cap
        end do

        allocate(it(ip(8)), cent(2, cap), sizes(0:last), fv(np, cap), pot(np, cap), &
            stat=io)
        if (io /= 0) return

        it = -1
        cent = 0.0_rk
        fv = 0.0_rk
        pot = 0.0_rk
        g = 0.0_rk
        hg = 0.0_rk
        it(ip(1) : ip(1) + 2*(o%nlev + 1) - 1) = &
            o%itree(o%iptr(1) : o%iptr(1) + 2*(o%nlev + 1) - 1)
        do l = o%nlev + 1, last
            it(2*l + 1 : 2*l + 2) = [nb + 1, nb]
        end do
        do k = 1, 6
            it(ip(k + 1) : ip(k + 1) + stride(k)*nb - 1) = &
                o%itree(o%iptr(k + 1) : o%iptr(k + 1) + stride(k)*nb - 1)
        end do
        cent(:, :nb) = o%centers
        sizes(0:o%nlev) = o%boxsize
        do l = o%nlev + 1, last
            sizes(l) = sizes(l - 1) * 0.5_rk
        end do

        call phys_to_ext(o, v, fv(:, :nb))
        times = 0.0_rk
        dummy = 0.0_rk
        adapt_flag = merge(2, 1, do_clamp)
        k = 1

        call system_clock(tb)
        if (route == MOI_CLIP) then
            allocate(mask(cap), stat=io)
            if (io /= 0) return
            mask = 0
            where (o%quad == 0) mask(:nb) = 1
            call boxfgt_target(1, 2, delta, eps, 1, k, nq, np, cap, last, ip(8), &
                it, ip, cent, sizes, fv, 1, pot, g, hg, adapt_flag, 0, dummy, &
                0, dummy, dummy, dummy, times, mask)
            deallocate(mask)
        else
            call boxfgt(1, 2, delta, eps, 1, k, nq, np, cap, last, ip(8), &
                it, ip, cent, sizes, fv, 1, pot, g, hg, adapt_flag, 0, dummy, &
                0, dummy, dummy, dummy, times)
        end if
        call system_clock(tc)

        if (adapt_flag == -2) return
        status = ADAPTIVE_BAD_TREE
        if (adapt_flag /= 1) return

        actual = it(2*last + 2)
        if (actual < 1 .or. actual > cap) return
        allocate(phys(actual), stat=io)
        if (io /= 0) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        phys = 0
        e = 1
        if (mode == MODE_MOI) e = it(ip(5))
        if (e < 1 .or. e > actual) return
        phys(e) = 1

        call tree_new(out, count(maxval(cent(:, :actual), dim=1) < 1.0_rk))
        allocate(u(np, out%cap), stat=io)
        if (io /= 0) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        u = 0.0_rk

        do l = 0, last
            do e = it(2*l + 1), it(2*l + 2)
                b = phys(e)
                if (b == 0) cycle
                if (it(ip(4) + e - 1) == 0) then
                    u(:, b) = pot(:, e) / (pi * delta)
                    if (.not. all(ieee_is_finite(u(:, b)))) return
                else
                    if (out%nbox + 4 > out%cap) return
                    call tree_split(out, b)
                    do j = 1, 4
                        k = it(ip(5) + 4*(e - 1) + j - 1)
                        if (k < 1 .or. k > actual) return
                        phys(k) = out%child(j, b)
                    end do
                end if
            end do
        end do
        if (count(phys /= 0) /= out%cap .or. out%nbox /= out%cap) return
        if (.not. tree_valid(out, dp)) return

        status = ADAPTIVE_OK
        call system_clock(td)
        if (present(q)) then
            call moi_get_full_trace(calls, work, meta, audit)
            q = adaptive_stats(nb, actual, cap, o%nleaf_ext, calls, work, meta, &
                audit, 1000.0_rk*(tc - tb)/hz, 1000.0_rk*(td - ta)/hz)
        end if
    end subroutine adaptive_heat

end module moi_adaptive
