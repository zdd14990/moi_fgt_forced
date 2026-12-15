! Physical-to-physical fixed-tree heat propagation. All FGT coordinates are unscaled.
module moi_heat
    use moi_cheb, only: rk, nq, np, pi
    use moi_tree, only: qtree, tree_uniform, tree_nleaves, tree_max_level, &
        box_nodes, tree_balance, tree_new, tree_split, box_geom, tree_valid
    use moi_map
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: rk, nq, np, pi, qtree, tree_uniform, tree_patch
    public :: tree_nleaves, tree_max_level, box_nodes
    public :: heat_plan, heat_times, prepare_heat, heat_full, heat_clipped, heat_periodic

    type heat_plan
        type(optree) :: moi, dp
        integer :: nbox = 0
    end type heat_plan

    type heat_times
        real(rk) :: backend = 0.0_rk, total = 0.0_rk
    end type heat_times

contains

    subroutine prepare_heat(t, p)
        type(qtree), intent(in) :: t
        type(heat_plan), intent(out) :: p
        p%nbox = t%nbox
        call build_optree(t, MODE_MOI, p%moi)
        ! A wall-balanced tree need not be balanced across the z seam.
        if (tree_valid(t,.true.)) call build_optree(t, MODE_DP, p%dp)
    end subroutine prepare_heat

    subroutine tree_patch(t)
        type(qtree), intent(out) :: t
        integer :: b
        real(rk) :: x, z, w
        call tree_new(t, 400)
        b = 1
        do while (b <= t%nbox)
            call box_geom(t, b, x, z, w)
            if (t%level(b) < 3 .or. (t%level(b) == 3 .and. &
                (x - 0.32_rk)**2 + (z - 0.41_rk)**2 < 0.22_rk**2)) then
                call tree_split(t, b)
            end if
            b = b + 1
        end do
        call tree_balance(t)
    end subroutine tree_patch

    subroutine heat_clipped(p, d, s, eps, v, u, timing)
        type(heat_plan), intent(in) :: p
        real(rk), intent(in) :: d, s, eps, v(:,:)
        real(rk), intent(out) :: u(:,:)
        type(heat_times), intent(out), optional :: timing
        call apply(p%moi, d, s, eps, v, u, .true., timing)
    end subroutine heat_clipped

    subroutine heat_full(p, d, s, eps, v, u, timing)
        type(heat_plan), intent(in) :: p
        real(rk), intent(in) :: d, s, eps, v(:,:)
        real(rk), intent(out) :: u(:,:)
        type(heat_times), intent(out), optional :: timing
        call apply(p%moi, d, s, eps, v, u, .false., timing)
    end subroutine heat_full

    subroutine heat_periodic(p, d, s, eps, v, u, timing)
        type(heat_plan), intent(in) :: p
        real(rk), intent(in) :: d, s, eps, v(:,:)
        real(rk), intent(out) :: u(:,:)
        type(heat_times), intent(out), optional :: timing
        if (.not.allocated(p%dp%e_of_p)) error stop "heat_periodic requires a doubly balanced tree"
        call apply(p%dp, d, s, eps, v, u, .false., timing)
    end subroutine heat_periodic

    subroutine apply(o, d, s, eps, v, u, clipped, timing)
        type(optree), intent(in) :: o
        real(rk), intent(in) :: d, s, eps, v(:,:)
        real(rk), intent(out) :: u(:,:)
        logical, intent(in) :: clipped
        type(heat_times), intent(out), optional :: timing
        integer :: b, e, nb, nlev, ltree, iptr(8), shift, io
        integer :: knd, kdim, kpoly, kper, kord, knp, kpgh, knew, knt, kpght
        integer, allocatable :: itree(:), target(:)
        real(rk), allocatable :: fe(:,:,:), pe(:,:,:), centers(:,:), bsz(:)
        real(rk) :: grad(1,2,np,1), hess(1,3,np,1)
        real(rk) :: delta, ee, targ(2,1), pt(1,1), gt(1,2,1), ht(1,3,1)
        real(rk) :: times(100), t0, t1, inner
        external boxfgt, boxfgt_target

        t0 = wall_time()
        if (.not. all(ieee_is_finite([d, s, eps])) .or. min(d, s) <= 0.0_rk &
            .or. eps < 1.0e-15_rk .or. eps >= 1.0_rk) error stop 'invalid d,s,eps'
        if (.not. allocated(o%e_of_p)) error stop 'prepare_heat required'
        if (any(shape(v) /= [np, size(o%e_of_p)]) .or. any(shape(u) /= shape(v))) &
            error stop 'physical array shape mismatch'
        delta = 4.0_rk * (d * s)
        ee = eps
        if (.not. ieee_is_finite(delta) .or. delta < tiny(delta)) &
            error stop 'unrepresentable Gaussian width'

        nb = o%nb
        nlev = o%nlev
        ltree = o%ltree
        iptr = o%iptr
        allocate(fe(1, np, nb), pe(1, np, nb), itree(ltree), centers(2,nb), bsz(0:nlev), stat=io)
        if (io /= 0) error stop 'fixed heat workspace allocation failed'
        ! F77 may modify tree scratch and scalar arguments; pass copies only.
        itree = o%itree(1:ltree)
        centers = o%centers(:,1:nb)
        bsz = o%boxsize(0:nlev)
        call phys_to_ext(o, v, fe(1, :, :))
        if (.not.all(ieee_is_finite(fe))) error stop 'nonfinite heat input'
        shift = channel_shift(maxval(abs(fe)), .false., delta)
        if (shift/=0) fe = scale(fe, shift)

        if (clipped) then
            allocate(target(nb), stat=io)
            if (io/=0) error stop "fixed heat target mask allocation failed"
            target = 0
            do b = 1, size(o%e_of_p)
                e = o%e_of_p(b)
                if (o%child(1, e) /= 0) cycle
                do while (e > 0)
                    if (target(e) == 1) exit
                    target(e) = 1
                    e = o%parent(e)
                end do
            end do
        end if

        pe = 0.0_rk; grad = 0.0_rk; hess = 0.0_rk
        targ = 0.0_rk; pt = 0.0_rk; gt = 0.0_rk; ht = 0.0_rk; times = 0.0_rk
        knd = 1; kdim = 2; kpoly = 1; kper = 1; kord = nq
        knp = np; kpgh = 1; knew = 0; knt = 0; kpght = 0
        t1 = wall_time()
        if (clipped) then
            call boxfgt_target(knd, kdim, delta, ee, kpoly, kper, kord, knp, &
                nb, nlev, ltree, itree, iptr, centers, bsz, fe, kpgh, pe, &
                grad, hess, knew, knt, targ, kpght, pt, gt, ht, times, target)
            if (knew /= 0) error stop 'boxfgt_target failed'
        else
            call boxfgt(knd, kdim, delta, ee, kpoly, kper, kord, knp, &
                nb, nlev, ltree, itree, iptr, centers, bsz, fe, kpgh, pe, &
                grad, hess, knew, knt, targ, kpght, pt, gt, ht, times)
            if (knew /= 0) error stop 'boxfgt failed'
        end if
        inner = wall_time() - t1

        u = 0.0_rk
        do b = 1, size(o%e_of_p)
            e = o%e_of_p(b)
            if (o%child(1, e) == 0) then
                u(:, b) = pe(1, :, e) / (pi * delta)
                if (shift/=0) u(:, b)=scale(u(:, b),-shift)
                if (.not.all(ieee_is_finite(u(:, b)))) error stop 'nonfinite heat output'
            end if
        end do
        if (present(timing)) then
            timing%backend = inner
            timing%total = wall_time() - t0
        end if
    end subroutine apply

end module moi_heat
