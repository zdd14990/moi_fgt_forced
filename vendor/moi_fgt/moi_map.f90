! Fixed-tree BoxFGT packing extracted from hho_ops; indices are 1-based.
module moi_map
 use moi_cheb
 use moi_tree
 implicit none
 private
 public :: build_optree,phys_to_ext,ext_to_phys,wall_time
 integer, parameter, public :: MODE_MOI=1,MODE_DP=2
    type, public :: optree
        integer :: mode = MODE_MOI
        integer :: nb = 0, nlev = 0, nleaf_ext = 0
        real(rk) :: side = 2.0_rk, origin = 0.0_rk
        integer, allocatable :: level(:), icol(:), irow(:), parent(:), child(:,:)
        integer, allocatable :: src(:), quad(:)      ! physical box and quadrant (0..3)
        integer, allocatable :: e_of_p(:)            ! ext index of physical box (quadrant 0)
        ! advisor boxfgt arrays
        integer, allocatable :: itree(:)
        integer :: iptr(8) = 0, ltree = 0
        real(rk), allocatable :: centers(:,:), boxsize(:)
    end type optree
contains
    real(rk) function wall_time()
        integer(ik8) :: c, r
        call system_clock(c, r)
        wall_time = real(c, rk)/real(r, rk)
    end function wall_time
    subroutine build_optree(t, mode, o)
        type(qtree), intent(in) :: t
        integer, intent(in) :: mode
        type(optree), intent(out) :: o
        integer, allocatable :: bylev(:), lstart(:), lcount(:)
        integer :: nlp, b, L, q, nb, i, e, c, cp, qx, qz, lev, j
        real(rk) :: w
        o%mode = mode
        nlp = tree_max_level(t)
        ! physical boxes sorted by level
        allocate(lcount(0:nlp), lstart(0:nlp+1), bylev(t%nbox))
        lcount = 0
        do b = 1, t%nbox
            lcount(t%level(b)) = lcount(t%level(b)) + 1
        end do
        lstart(0) = 1
        do L = 0, nlp
            lstart(L+1) = lstart(L) + lcount(L)
        end do
        lcount = 0
        do b = 1, t%nbox
            L = t%level(b)
            bylev(lstart(L)+lcount(L)) = b
            lcount(L) = lcount(L) + 1
        end do

        if (mode == MODE_MOI) then
            o%nb = 1 + 4*t%nbox
            o%nlev = nlp + 1
            o%side = 2.0_rk
        else
            o%nb = t%nbox
            o%nlev = nlp
            o%side = 1.0_rk
        end if
        nb = o%nb
        allocate(o%level(nb), o%icol(nb), o%irow(nb), o%parent(nb), o%child(4,nb))
        allocate(o%src(nb), o%quad(nb), o%e_of_p(t%nbox))
        o%child = 0
        o%parent = 0
        o%src = 0
        o%quad = 0

        if (mode == MODE_MOI) then
            o%level(1) = 0; o%icol(1) = 1; o%irow(1) = 1
            e = 1
            ! ext index of (q, physical box b) = 1 + (level offset) ...  build explicit map
            block
                integer, allocatable :: emap(:,:)
                allocate(emap(0:3, t%nbox))
                do L = 0, nlp
                    do q = 0, 3
                        do i = lstart(L), lstart(L+1)-1
                            b = bylev(i)
                            e = e + 1
                            emap(q, b) = e
                            qx = mod(q, 2); qz = q/2
                            o%level(e) = L + 1
                            o%icol(e) = t%icol(b) + qx*2**L
                            if (qz == 0) then
                                o%irow(e) = t%irow(b)
                            else
                                o%irow(e) = 2**(L+1) + 1 - t%irow(b)
                            end if
                            o%src(e) = b
                            o%quad(e) = q
                        end do
                    end do
                end do
                do e = 2, nb
                    b = o%src(e); q = o%quad(e); qz = q/2
                    if (t%parent(b) == 0) then
                        o%parent(e) = 1
                        o%child(1 + mod(q,2) + 2*qz, 1) = e
                    else
                        o%parent(e) = emap(q, t%parent(b))
                    end if
                    if (t%child(1,b) /= 0) then
                        do c = 1, 4
                            cp = c
                            if (qz == 1) cp = ieor(c-1, 2) + 1
                            o%child(c, e) = emap(q, t%child(cp, b))
                        end do
                    end if
                end do
                o%e_of_p = emap(0, :)
            end block
        else
            e = 0
            block
                integer, allocatable :: emap(:)
                allocate(emap(t%nbox))
                do L = 0, nlp
                    do i = lstart(L), lstart(L+1)-1
                        b = bylev(i)
                        e = e + 1
                        emap(b) = e
                        o%level(e) = L; o%icol(e) = t%icol(b); o%irow(e) = t%irow(b)
                        o%src(e) = b
                    end do
                end do
                do e = 1, nb
                    b = o%src(e)
                    if (t%parent(b) /= 0) o%parent(e) = emap(t%parent(b))
                    if (t%child(1,b) /= 0) then
                        do c = 1, 4
                            o%child(c,e) = emap(t%child(c,b))
                        end do
                    end if
                end do
                o%e_of_p = emap
            end block
        end if
        o%nleaf_ext = count(o%child(1,:) == 0)

        integer_counts: block
        integer, allocatable :: nblevel(:),istartlev(:)
        allocate(nblevel(0:o%nlev),istartlev(0:o%nlev))
        nblevel = 0
        do e = 1, nb
            nblevel(o%level(e)) = nblevel(o%level(e)) + 1
        end do
        istartlev(0) = 1
        do lev = 1, o%nlev
            istartlev(lev) = istartlev(lev-1) + nblevel(lev-1)
        end do
        ! sanity: boxes are sorted by level
        do e = 2, nb
            if (o%level(e) < o%level(e-1)) error stop "optree not level sorted"
        end do

        ! ---- advisor boxfgt arrays
        o%iptr(1) = 1
        o%iptr(2) = o%iptr(1) + 2*(o%nlev+1)
        o%iptr(3) = o%iptr(2) + nb
        o%iptr(4) = o%iptr(3) + nb
        o%iptr(5) = o%iptr(4) + nb
        o%iptr(6) = o%iptr(5) + 4*nb
        o%iptr(7) = o%iptr(6) + nb
        o%iptr(8) = o%iptr(7) + 9*nb
        o%ltree = o%iptr(8)
        allocate(o%itree(o%ltree), o%centers(2,nb), o%boxsize(0:o%nlev))
        o%itree = -1
        o%itree(o%iptr(6):o%iptr(6)+nb-1) = 0
        do lev = 0, o%nlev
            o%itree(o%iptr(1)+2*lev) = istartlev(lev)
            o%itree(o%iptr(1)+2*lev+1) = istartlev(lev) + nblevel(lev) - 1
            o%boxsize(lev) = o%side/2.0_rk**lev
        end do
        do e = 1, nb
            w = o%boxsize(o%level(e))
            o%centers(1,e) = o%origin + (o%icol(e)-0.5_rk)*w
            o%centers(2,e) = o%origin + (o%irow(e)-0.5_rk)*w
            o%itree(o%iptr(2)+e-1) = o%level(e)
            if (e > 1) o%itree(o%iptr(3)+e-1) = o%parent(e)
            if (o%child(1,e) == 0) then
                o%itree(o%iptr(4)+e-1) = 0
            else
                o%itree(o%iptr(4)+e-1) = 4
                do j = 1, 4
                    o%itree(o%iptr(5)+4*(e-1)+j-1) = o%child(j,e)
                end do
            end if
        end do
        end block integer_counts
    end subroutine build_optree

    ! physical leaf values -> ext leaf values (images: copy in x, odd reflection in z)
    subroutine phys_to_ext(o, vin, vext)
        type(optree), intent(in) :: o
        real(rk), intent(in) :: vin(np, *)
        real(rk), intent(out) :: vext(np, o%nb)
        integer :: e, b, iz
        vext = 0.0_rk
        do e = 1, o%nb
            if (o%child(1,e) /= 0) cycle
            b = o%src(e)
            if (o%quad(e) >= 2) then
                do iz = 1, nq
                    vext((iz-1)*nq+1:iz*nq, e) = -vin((nq-iz)*nq+1:(nq-iz+1)*nq, b)
                end do
            else
                vext(:,e) = vin(:,b)
            end if
        end do
    end subroutine phys_to_ext

    subroutine ext_to_phys(o, t, vext, vout)
        type(optree), intent(in) :: o
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: vext(np, o%nb)
        real(rk), intent(inout) :: vout(np, *)
        integer :: b
        do b = 1, t%nbox
            if (t%child(1,b) /= 0) cycle
            vout(:,b) = vext(:, o%e_of_p(b))
        end do
    end subroutine ext_to_phys
end module moi_map
