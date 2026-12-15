! Single-call and multi-field adaptive MOI-FGT heat propagation operator on [0,1]^2.
module moi_adaptive
    use moi_heat, only: rk, nq, np, pi, qtree
    use moi_map, only: optree, build_optree, phys_to_ext, phys_to_ext_vec, MODE_MOI, MODE_DP, channel_shift
    use moi_tree, only: tree_new, tree_split, tree_max_level, tree_valid
    use iso_fortran_env, only: int64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    public :: adaptive_heat, adaptive_heat_vec, adaptive_stats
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
        logical :: wall_underresolved = .false.
    end type adaptive_stats

    ! Persistent grow-only scratch workspace pool (eliminates per-call tens-of-MB allocation/zeroing).
    type(optree), save :: ws_optree
    integer, allocatable, save :: ws_it(:), ws_mask(:), ws_phys(:)
    real(rk), allocatable, save :: ws_cent(:,:), ws_fv(:), ws_pot(:)

contains

    ! Both the topology offsets and the flattened field indices in BoxFGT
    ! are default integers. Check the actual reservation before expanding
    ! the tree, including the optional levels and all image copies.
    subroutine workspace_bounds(src, dp, nadd, nd, max_boxes, last, cap)
        type(qtree), intent(in) :: src
        logical, intent(in) :: dp
        integer, intent(in) :: nadd, nd
        integer, intent(in), optional :: max_boxes
        integer, intent(out) :: last, cap
        integer(int64) :: nb_init, full_boxes, max_int_boxes, wide
        integer(int64), parameter :: index_limit = int(huge(0), int64)

        cap = 0
        last = tree_max_level(src) + merge(0, 1, dp)
        if (nadd > 19 - last) return
        last = last + nadd
        nb_init = int(src%nbox, int64)
        if (.not. dp) nb_init = 1_int64 + 4_int64 * nb_init
        full_boxes = (4_int64**(last + 1) - 1_int64) / 3_int64
        max_int_boxes = (index_limit - 2_int64*(last + 1) - 1_int64) / 17_int64
        if (present(max_boxes)) then
            if (max_boxes > max_int_boxes) return
            wide = min(int(max_boxes, int64), full_boxes)
        else if (last <= 8) then
            wide = full_boxes
        else
            wide = min(full_boxes, max(16_int64*nb_init + 4096_int64, 262144_int64))
        end if
        if (wide < nb_init .or. wide > max_int_boxes) return
        if (wide > index_limit / (int(nd,int64)*np)) return
        cap = int(wide)
    end subroutine workspace_bounds

    subroutine ensure_pool(cap, ltree_req, nd, io)
        integer, intent(in) :: cap, ltree_req, nd
        integer, intent(out) :: io
        integer :: ntot
        integer, allocatable :: new_it(:), new_mask(:), new_phys(:)
        real(rk), allocatable :: new_cent(:,:), new_fv(:), new_pot(:)
        logical :: grow
        io = 0
        if (cap > huge(ntot) / (int(nd,int64)*np)) then
            io = 1
            return
        end if
        ntot = nd * np * cap

        ! Nothing in the persistent pool changes until all reservations succeed.
        ! On any failure the local replacements are released automatically.
        grow = .not.allocated(ws_it)
        if (.not.grow) grow = size(ws_it) < ltree_req
        if (grow) then
            allocate(new_it(ltree_req), stat=io)
            if (io /= 0) return
        end if
        grow = .not.allocated(ws_cent)
        if (.not.grow) grow = size(ws_cent, 2) < cap
        if (grow) then
            allocate(new_cent(2, cap), stat=io)
            if (io /= 0) return
        end if
        grow = .not.allocated(ws_fv)
        if (.not.grow) grow = size(ws_fv) < ntot
        if (grow) then
            allocate(new_fv(ntot), stat=io)
            if (io /= 0) return
        end if
        grow = .not.allocated(ws_pot)
        if (.not.grow) grow = size(ws_pot) < ntot
        if (grow) then
            allocate(new_pot(ntot), stat=io)
            if (io /= 0) return
        end if
        grow = .not.allocated(ws_mask)
        if (.not.grow) grow = size(ws_mask) < cap
        if (grow) then
            allocate(new_mask(cap), stat=io)
            if (io /= 0) return
        end if
        grow = .not.allocated(ws_phys)
        if (.not.grow) grow = size(ws_phys) < cap
        if (grow) then
            allocate(new_phys(cap), stat=io)
            if (io /= 0) return
        end if
        if (allocated(new_it)) call move_alloc(new_it, ws_it)
        if (allocated(new_cent)) call move_alloc(new_cent, ws_cent)
        if (allocated(new_fv)) call move_alloc(new_fv, ws_fv)
        if (allocated(new_pot)) call move_alloc(new_pot, ws_pot)
        if (allocated(new_mask)) call move_alloc(new_mask, ws_mask)
        if (allocated(new_phys)) call move_alloc(new_phys, ws_phys)
    end subroutine ensure_pool

    ! Scalar heat u_t = d * Laplace(u) over step s on [0,1]^2.
    subroutine adaptive_heat(src, v, d, s, eps, route, out, u, status, q, max_boxes, &
        extra_levels, clamp_level, external_wall_check)
        type(qtree), intent(in) :: src
        real(rk), intent(in) :: v(:,:), d, s, eps
        integer, intent(in) :: route
        type(qtree), intent(out) :: out
        real(rk), allocatable, intent(out) :: u(:,:)
        integer, intent(out) :: status
        type(adaptive_stats), intent(out), optional :: q
        integer, intent(in), optional :: max_boxes, extra_levels
        logical, intent(in), optional :: clamp_level, external_wall_check

        integer, parameter :: stride(6) = [1, 1, 1, 4, 1, 9]
        real(rk) :: sizes(0:20), g(2, np, 1), hg(3, np, 1), dummy(2), times(100)
        integer :: ip(8), l, cap, nb, last, actual, mode, nadd, io, b, e, j, k, adapt_flag
        integer :: nphys_cnt
        logical :: dp, do_clamp
        integer(int64) :: ta, tb, tc, td, hz
        real(rk) :: delta, inv_norm, peak
        integer :: shift

        integer(int64) :: calls, work(6)
        integer :: meta(6)
        real(rk) :: audit(6)
        logical :: wall_missed
        external boxfgt, boxfgt_target, moi_reset_entries, moi_get_full_trace

        status = ADAPTIVE_BAD_ARG
        if (.not. all(ieee_is_finite([d, s, eps]))) return
        if (min(d, s) <= 0.0_rk .or. eps < 1.0e-15_rk .or. eps >= 1.0_rk) return
        delta = 4.0_rk * (d * s)
        if (.not. ieee_is_finite(delta) .or. delta < tiny(delta)) return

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
        if (size(v, 1, kind=int64) /= np .or. size(v, 2, kind=int64) < src%nbox) return
        call workspace_bounds(src, dp, nadd, 1, max_boxes, last, cap)
        if (cap == 0) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        peak = 0.0_rk
        do b = 1, src%nbox
            if (src%child(1, b) == 0) then
                if (.not. all(ieee_is_finite(v(:, b)))) return
                peak = max(peak, maxval(abs(v(:, b))))
            end if
        end do
        shift = channel_shift(peak, .false., delta)

        status = ADAPTIVE_CAPACITY
        call moi_reset_entries()
        call system_clock(ta, hz)
        call build_optree(src, mode, ws_optree, 1, io)
        if (io/=0) return

        nb = ws_optree%nb
        ip(1) = 1
        ip(2) = 1 + 2*(last + 1)
        do k = 1, 6
            ip(k + 2) = ip(k + 1) + stride(k)*cap
        end do

        call ensure_pool(cap, ip(8), 1, io)
        if (io /= 0) return

        g = 0.0_rk
        hg = 0.0_rk
        ws_it(ip(1) : ip(1) + 2*(ws_optree%nlev + 1) - 1) = &
            ws_optree%itree(ws_optree%iptr(1) : ws_optree%iptr(1) + 2*(ws_optree%nlev + 1) - 1)
        do l = ws_optree%nlev + 1, last
            ws_it(2*l + 1 : 2*l + 2) = [nb + 1, nb]
        end do
        ws_it(ip(3)) = -1
        do k = 1, 5
            ws_it(ip(k + 1) : ip(k + 1) + stride(k)*nb - 1) = &
                ws_optree%itree(ws_optree%iptr(k + 1) : ws_optree%iptr(k + 1) + stride(k)*nb - 1)
        end do
        ws_cent(:, 1:nb) = ws_optree%centers(:, 1:nb)
        sizes(0:ws_optree%nlev) = ws_optree%boxsize(0:ws_optree%nlev)
        do l = ws_optree%nlev + 1, last
            sizes(l) = sizes(l - 1) * 0.5_rk
        end do

        call phys_to_ext(ws_optree, v, ws_fv(1 : np*nb))
        if (shift /= 0) ws_fv(1:np*nb) = scale(ws_fv(1:np*nb), shift)
        ws_pot(1 : np*nb) = 0.0_rk
        times = 0.0_rk
        dummy = 0.0_rk
        ! Retain the legacy keyword for source compatibility only.
        ! The propagator always checks its own wall traces.
        adapt_flag = merge(2,1,do_clamp)
        k = 1

        call system_clock(tb)
        if (route == MOI_CLIP) then
            do e = 1, nb
                ws_mask(e) = merge(1, 0, ws_optree%quad(e) == 0)
            end do
            call boxfgt_target(1, 2, delta, eps, 1, k, nq, np, cap, last, ip(8), &
                ws_it, ip, ws_cent, sizes, ws_fv, 1, ws_pot, g, hg, adapt_flag, 0, dummy, &
                0, dummy, dummy, dummy, times, ws_mask)
        else
            call boxfgt(1, 2, delta, eps, 1, k, nq, np, cap, last, ip(8), &
                ws_it, ip, ws_cent, sizes, ws_fv, 1, ws_pot, g, hg, adapt_flag, 0, dummy, &
                0, dummy, dummy, dummy, times)
        end if
        call system_clock(tc)
        if (present(q)) then
            call moi_get_entries(q%calls)
            call moi_get_wall_missed(wall_missed)
            q%wall_underresolved=wall_missed
        end if

        if (adapt_flag == -2) return
        status = ADAPTIVE_BAD_TREE
        if (adapt_flag /= 1) return

        actual = ws_it(2*last + 2)
        if (actual < 1 .or. actual > cap) return
        ws_phys(1:actual) = 0
        e = 1
        if (mode == MODE_MOI) e = ws_it(ip(5))
        if (e < 1 .or. e > actual) return
        ws_phys(e) = 1

        nphys_cnt = 0
        do io = 1, actual
            if (ws_cent(1, io) < 1.0_rk .and. ws_cent(2, io) < 1.0_rk) nphys_cnt = nphys_cnt + 1
        end do
        call tree_new(out, nphys_cnt, io)
        if (io/=0) then
            status=ADAPTIVE_CAPACITY
            return
        end if
        allocate(u(np, out%cap), stat=io)
        if (io /= 0) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        u = 0.0_rk
        inv_norm = 1.0_rk / (pi * delta)

        do l = 0, last
            do e = ws_it(2*l + 1), ws_it(2*l + 2)
                b = ws_phys(e)
                if (b == 0) cycle
                if (ws_it(ip(4) + e - 1) == 0) then
                    u(:, b) = ws_pot((e-1)*np + 1 : e*np) * inv_norm
                    if (shift /= 0) u(:, b) = scale(u(:, b), -shift)
                    if (.not. all(ieee_is_finite(u(:, b)))) return
                else
                    if (out%nbox + 4 > out%cap) return
                    call tree_split(out, b)
                    do j = 1, 4
                        k = ws_it(ip(5) + 4*(e - 1) + j - 1)
                        if (k < 1 .or. k > actual) return
                        ws_phys(k) = out%child(j, b)
                    end do
                end if
            end do
        end do
        if (count(ws_phys(1:actual) /= 0) /= out%cap .or. out%nbox /= out%cap) return
        if (.not. tree_valid(out, dp)) return

        status = ADAPTIVE_OK
        call system_clock(td)
        if (present(q)) then
            call moi_get_full_trace(calls, work, meta, audit)
            q = adaptive_stats(nb, actual, cap, ws_optree%nleaf_ext, calls, work, meta, &
                audit, 1000.0_rk*(tc - tb)/hz, 1000.0_rk*(td - ta)/hz, wall_missed)
        end if
    end subroutine adaptive_heat

    ! Batched multi-field heat propagation u^{(m)}_t = d * Laplace(u^{(m)}) over common step s
    ! for m = 1..nd sharing input tree src and output adaptive tree out.
    ! v has shape (np, >= src%nbox, nd); u is allocated to (np, out%cap, nd).
    ! Equilibration uses a power of two per nonzero channel. Regardless of
    ! scaling, every channel has its own relative adaptation threshold.
    subroutine adaptive_heat_vec(src, v, d, s, eps, route, out, u, status, q, max_boxes, &
        extra_levels, clamp_level, equilibrate, external_wall_check)
        type(qtree), intent(in) :: src
        real(rk), intent(in) :: v(:,:,:), d, s, eps
        integer, intent(in) :: route
        type(qtree), intent(out) :: out
        real(rk), allocatable, intent(out) :: u(:,:,:)
        integer, intent(out) :: status
        type(adaptive_stats), intent(out), optional :: q
        integer, intent(in), optional :: max_boxes, extra_levels
        logical, intent(in), optional :: clamp_level, equilibrate, external_wall_check

        integer, parameter :: stride(6) = [1, 1, 1, 4, 1, 9]
        real(rk) :: sizes(0:20), dummy(2), times(100)
        real(rk), allocatable :: g_dummy(:), hg_dummy(:), ch_scales(:)
        integer, allocatable :: shifts(:)
        integer :: ip(8), l, cap, nb, last, actual, mode, nadd, io, b, e, j, k, adapt_flag
        integer :: nd, m, ipt, base_e, nphys_cnt
        logical :: dp, do_clamp, do_equil
        integer(int64) :: ta, tb, tc, td, hz
        real(rk) :: delta, peak, inv_norm

        integer(int64) :: calls, work(6)
        integer :: meta(6)
        real(rk) :: audit(6)
        logical :: wall_missed
        external boxfgt, boxfgt_target, moi_reset_entries, moi_get_full_trace

        status = ADAPTIVE_BAD_ARG
        if (.not. all(ieee_is_finite([d, s, eps]))) return
        if (min(d, s) <= 0.0_rk .or. eps < 1.0e-15_rk .or. eps >= 1.0_rk) return
        delta = 4.0_rk * (d * s)
        if (.not. ieee_is_finite(delta) .or. delta < tiny(delta)) return

        if (route /= MOI_FULL .and. route /= MOI_CLIP &
            .and. route /= UNIT_PERIODIC) return
        dp = (route == UNIT_PERIODIC)
        mode = merge(MODE_DP, MODE_MOI, dp)

        if (size(v, 3, kind=int64) > huge(nd)) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        nd = size(v, 3)
        if (nd < 1) return

        nadd = 1
        if (present(extra_levels)) nadd = extra_levels
        if (nadd < 0) return
        do_clamp = .false.
        if (present(clamp_level)) do_clamp = clamp_level
        do_equil = (nd > 1)
        if (present(equilibrate)) do_equil = equilibrate .and. (nd > 1)
        if (present(max_boxes)) then
            if (max_boxes < 1) return
        end if

        if (.not. tree_valid(src, dp)) return
        if (size(v, 1, kind=int64) /= np .or. size(v, 2, kind=int64) < src%nbox) return
        call workspace_bounds(src, dp, nadd, nd, max_boxes, last, cap)
        if (cap == 0 .or. size(v, 2, kind=int64) > huge(cap)) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        allocate(ch_scales(nd), shifts(nd), g_dummy(2_int64*nd*np), hg_dummy(3_int64*nd*np), stat=io)
        if (io /= 0) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        do m = 1, nd
            peak = 0.0_rk
            do b = 1, src%nbox
                if (src%child(1, b) == 0) then
                    if (.not. all(ieee_is_finite(v(:, b, m)))) return
                    peak = max(peak, maxval(abs(v(:, b, m))))
                end if
            end do
            shifts(m) = channel_shift(peak, do_equil, delta)
            ch_scales(m) = scale(1.0_rk, min(shifts(m),maxexponent(peak)-1))
        end do

        status = ADAPTIVE_CAPACITY
        inv_norm = 1.0_rk / (pi * delta)

        call moi_reset_entries()
        call system_clock(ta, hz)
        call build_optree(src, mode, ws_optree, nd, io)
        if (io/=0) return

        nb = ws_optree%nb
        ip(1) = 1
        ip(2) = 1 + 2*(last + 1)
        do k = 1, 6
            ip(k + 2) = ip(k + 1) + stride(k)*cap
        end do

        call ensure_pool(cap, ip(8), nd, io)
        if (io /= 0) return

        g_dummy = 0.0_rk
        hg_dummy = 0.0_rk
        ws_it(ip(1) : ip(1) + 2*(ws_optree%nlev + 1) - 1) = &
            ws_optree%itree(ws_optree%iptr(1) : ws_optree%iptr(1) + 2*(ws_optree%nlev + 1) - 1)
        do l = ws_optree%nlev + 1, last
            ws_it(2*l + 1 : 2*l + 2) = [nb + 1, nb]
        end do
        ws_it(ip(3)) = -1
        do k = 1, 5
            ws_it(ip(k + 1) : ip(k + 1) + stride(k)*nb - 1) = &
                ws_optree%itree(ws_optree%iptr(k + 1) : ws_optree%iptr(k + 1) + stride(k)*nb - 1)
        end do
        ws_cent(:, 1:nb) = ws_optree%centers(:, 1:nb)
        sizes(0:ws_optree%nlev) = ws_optree%boxsize(0:ws_optree%nlev)
        do l = ws_optree%nlev + 1, last
            sizes(l) = sizes(l - 1) * 0.5_rk
        end do

        call phys_to_ext_vec(ws_optree, nd, size(v, 2), v, ws_fv(1 : nd*np*nb), ch_scales)
        ! For subnormal inputs the complete binary multiplier may be too
        ! large to materialise as a real. Finish scaling only those channels.
        do m=1,nd
            if (shifts(m) < maxexponent(peak)) cycle
            ws_fv(m:nd*np*nb:nd) = scale(ws_fv(m:nd*np*nb:nd), shifts(m)-(maxexponent(peak)-1))
        end do
        ws_pot(1 : nd*np*nb) = 0.0_rk
        times = 0.0_rk
        dummy = 0.0_rk
        ! Retain the legacy keyword for source compatibility only.
        ! The propagator always checks its own wall traces.
        adapt_flag = merge(2,1,do_clamp)
        k = 1

        call system_clock(tb)
        if (route == MOI_CLIP) then
            do e = 1, nb
                ws_mask(e) = merge(1, 0, ws_optree%quad(e) == 0)
            end do
            call boxfgt_target(nd, 2, delta, eps, 1, k, nq, np, cap, last, ip(8), &
                ws_it, ip, ws_cent, sizes, ws_fv, 1, ws_pot, g_dummy, hg_dummy, &
                adapt_flag, 0, dummy, 0, dummy, dummy, dummy, times, ws_mask)
        else
            call boxfgt(nd, 2, delta, eps, 1, k, nq, np, cap, last, ip(8), &
                ws_it, ip, ws_cent, sizes, ws_fv, 1, ws_pot, g_dummy, hg_dummy, &
                adapt_flag, 0, dummy, 0, dummy, dummy, dummy, times)
        end if
        call system_clock(tc)
        if (present(q)) then
            call moi_get_entries(q%calls)
            call moi_get_wall_missed(wall_missed)
            q%wall_underresolved=wall_missed
        end if

        if (adapt_flag == -2) return
        status = ADAPTIVE_BAD_TREE
        if (adapt_flag /= 1) return

        actual = ws_it(2*last + 2)
        if (actual < 1 .or. actual > cap) return
        ws_phys(1:actual) = 0
        e = 1
        if (mode == MODE_MOI) e = ws_it(ip(5))
        if (e < 1 .or. e > actual) return
        ws_phys(e) = 1

        nphys_cnt = 0
        do io = 1, actual
            if (ws_cent(1, io) < 1.0_rk .and. ws_cent(2, io) < 1.0_rk) nphys_cnt = nphys_cnt + 1
        end do
        call tree_new(out, nphys_cnt, io)
        if (io/=0) then
            status=ADAPTIVE_CAPACITY
            return
        end if
        allocate(u(np, out%cap, nd), stat=io)
        if (io /= 0) then
            status = ADAPTIVE_CAPACITY
            return
        end if
        u = 0.0_rk

        do l = 0, last
            do e = ws_it(2*l + 1), ws_it(2*l + 2)
                b = ws_phys(e)
                if (b == 0) cycle
                if (ws_it(ip(4) + e - 1) == 0) then
                    base_e = (e - 1) * nd * np
                    do m = 1, nd
                        do ipt = 1, np
                            u(ipt, b, m) = ws_pot(base_e + (ipt - 1)*nd + m) * inv_norm
                        end do
                        if (shifts(m) /= 0) u(:, b, m) = scale(u(:, b, m), -shifts(m))
                        if (.not. all(ieee_is_finite(u(:, b, m)))) return
                    end do
                else
                    if (out%nbox + 4 > out%cap) return
                    call tree_split(out, b)
                    do j = 1, 4
                        k = ws_it(ip(5) + 4*(e - 1) + j - 1)
                        if (k < 1 .or. k > actual) return
                        ws_phys(k) = out%child(j, b)
                    end do
                end if
            end do
        end do
        if (count(ws_phys(1:actual) /= 0) /= out%cap .or. out%nbox /= out%cap) return
        if (.not. tree_valid(out, dp)) return

        status = ADAPTIVE_OK
        call system_clock(td)
        if (present(q)) then
            call moi_get_full_trace(calls, work, meta, audit)
            q = adaptive_stats(nb, actual, cap, ws_optree%nleaf_ext, calls, work, meta, &
                audit, 1000.0_rk*(tc - tb)/hz, 1000.0_rk*(td - ta)/hz, wall_missed)
        end if
    end subroutine adaptive_heat_vec

end module moi_adaptive
