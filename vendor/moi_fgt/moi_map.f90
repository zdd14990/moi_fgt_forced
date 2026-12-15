! Fixed-tree BoxFGT packing extracted from hho_ops; indices are 1-based.
module moi_map
 use moi_cheb
 use moi_tree
 implicit none
 private
 public :: build_optree,phys_to_ext,phys_to_ext_vec,ext_to_phys,wall_time,channel_shift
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
    ! A narrow 2-D kernel contributes another factor of delta to the
    ! unnormalised potential. Leave room for tolerances and cancellation.
    pure integer function channel_shift(peak, equilibrate, delta) result(shift)
        real(rk), intent(in) :: peak, delta
        logical, intent(in) :: equilibrate
        shift = 0
        if (peak <= 0.0_rk) return
        if (.not.equilibrate .and. abs(exponent(peak)) <= 400 .and. &
            exponent(peak)+exponent(delta) >= -800) return
        shift = -exponent(peak)
    end function channel_shift

    subroutine build_optree(t, mode, o, nd, status)
        type(qtree), intent(in) :: t
        integer, intent(in) :: mode
        type(optree), intent(inout) :: o
        integer, intent(in), optional :: nd
        integer, intent(out), optional :: status
        integer(ik8) :: boxes, channels
        integer :: io
        integer, allocatable, save :: bylev(:), emap_moi(:,:), emap_dp(:)
        integer :: lstart(0:22), lcount(0:21), nblevel(0:22), istartlev(0:22)
        integer :: nlp, b, L, q, nb, i, e, c, cp, qx, qz, lev, j
        real(rk) :: w
        ! BoxFGT addresses the flattened arrays with default integers.
        ! Check the products before allocating, multiplying or narrowing.
        if (present(status)) status=1
        if (mode /= MODE_MOI .and. mode /= MODE_DP) goto 900
        channels=1
        if (present(nd)) channels=nd
        if (channels<1 .or. t%nbox<1) goto 900
        boxes=t%nbox
        if (mode==MODE_MOI) boxes=1_ik8+4_ik8*boxes
        if (boxes>huge(0)/(channels*np)) goto 900
        if (.not.tree_valid(t, mode==MODE_DP)) goto 900
        o%mode = mode
        o%origin = 0.0_rk
        nlp = tree_max_level(t)
        if (.not. allocated(bylev)) then
            allocate(bylev(t%nbox), stat=io)
            if (io/=0) goto 900
        else if (size(bylev) < t%nbox) then
            deallocate(bylev)
            allocate(bylev(t%nbox), stat=io)
            if (io/=0) goto 900
        end if
        ! physical boxes sorted by level
        lcount(0:nlp) = 0
        do b = 1, t%nbox
            lcount(t%level(b)) = lcount(t%level(b)) + 1
        end do
        lstart(0) = 1
        do L = 0, nlp
            lstart(L+1) = lstart(L) + lcount(L)
        end do
        lcount(0:nlp) = 0
        do b = 1, t%nbox
            L = t%level(b)
            bylev(lstart(L)+lcount(L)) = b
            lcount(L) = lcount(L) + 1
        end do

        if (mode == MODE_MOI) then
            o%nb = int(boxes)
            o%nlev = nlp + 1
            o%side = 2.0_rk
        else
            o%nb = t%nbox
            o%nlev = nlp
            o%side = 1.0_rk
        end if
        nb = o%nb
        if (1_ik8+2*(o%nlev+1)+17_ik8*boxes > huge(0)) goto 900
        if (.not. allocated(o%level)) then
            allocate(o%level(nb), o%icol(nb), o%irow(nb), o%parent(nb), o%child(4,nb), &
                o%src(nb), o%quad(nb), stat=io)
            if (io/=0) goto 900
        else if (size(o%level) < nb) then
            deallocate(o%level, o%icol, o%irow, o%parent, o%child, o%src, o%quad)
            allocate(o%level(nb), o%icol(nb), o%irow(nb), o%parent(nb), o%child(4,nb), &
                o%src(nb), o%quad(nb), stat=io)
            if (io/=0) goto 900
        end if
        if (.not. allocated(o%e_of_p)) then
            allocate(o%e_of_p(t%nbox), stat=io)
            if (io/=0) goto 900
        else if (size(o%e_of_p) /= t%nbox) then
            deallocate(o%e_of_p)
            allocate(o%e_of_p(t%nbox), stat=io)
            if (io/=0) goto 900
        end if
        o%child(:, 1:nb) = 0
        o%parent(1:nb) = 0
        o%src(1:nb) = 0
        o%quad(1:nb) = 0

        if (mode == MODE_MOI) then
            o%level(1) = 0; o%icol(1) = 1; o%irow(1) = 1
            e = 1
            if (.not. allocated(emap_moi)) then
                allocate(emap_moi(0:3, t%nbox), stat=io)
                if (io/=0) goto 900
            else if (size(emap_moi, 2) < t%nbox) then
                deallocate(emap_moi)
                allocate(emap_moi(0:3, t%nbox), stat=io)
                if (io/=0) goto 900
            end if
            do L = 0, nlp
                do q = 0, 3
                    do i = lstart(L), lstart(L+1)-1
                        b = bylev(i)
                        e = e + 1
                        emap_moi(q, b) = e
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
                    o%parent(e) = emap_moi(q, t%parent(b))
                end if
                if (t%child(1,b) /= 0) then
                    do c = 1, 4
                        cp = c
                        if (qz == 1) cp = ieor(c-1, 2) + 1
                        o%child(c, e) = emap_moi(q, t%child(cp, b))
                    end do
                end if
            end do
            o%e_of_p(1:t%nbox) = emap_moi(0, 1:t%nbox)
        else
            e = 0
            if (.not. allocated(emap_dp)) then
                allocate(emap_dp(t%nbox), stat=io)
                if (io/=0) goto 900
            else if (size(emap_dp) < t%nbox) then
                deallocate(emap_dp)
                allocate(emap_dp(t%nbox), stat=io)
                if (io/=0) goto 900
            end if
            do L = 0, nlp
                do i = lstart(L), lstart(L+1)-1
                    b = bylev(i)
                    e = e + 1
                    emap_dp(b) = e
                    o%level(e) = L; o%icol(e) = t%icol(b); o%irow(e) = t%irow(b)
                    o%src(e) = b
                end do
            end do
            do e = 1, nb
                b = o%src(e)
                if (t%parent(b) /= 0) o%parent(e) = emap_dp(t%parent(b))
                if (t%child(1,b) /= 0) then
                    do c = 1, 4
                        o%child(c,e) = emap_dp(t%child(c,b))
                    end do
                end if
            end do
            o%e_of_p(1:t%nbox) = emap_dp(1:t%nbox)
        end if
        o%nleaf_ext = count(o%child(1, 1:nb) == 0)

        nblevel(0:o%nlev) = 0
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
        if (.not. allocated(o%itree)) then
            allocate(o%itree(o%ltree), stat=io)
            if (io/=0) goto 900
        else if (size(o%itree) < o%ltree) then
            deallocate(o%itree)
            allocate(o%itree(o%ltree), stat=io)
            if (io/=0) goto 900
        end if
        if (.not. allocated(o%centers)) then
            allocate(o%centers(2, nb), stat=io)
            if (io/=0) goto 900
        else if (size(o%centers, 2) < nb) then
            deallocate(o%centers)
            allocate(o%centers(2, nb), stat=io)
            if (io/=0) goto 900
        end if
        if (.not. allocated(o%boxsize)) then
            allocate(o%boxsize(0:o%nlev), stat=io)
            if (io/=0) goto 900
        else if (ubound(o%boxsize, 1) < o%nlev) then
            deallocate(o%boxsize)
            allocate(o%boxsize(0:o%nlev), stat=io)
            if (io/=0) goto 900
        end if
        o%itree(1:o%iptr(6)-1) = -1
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
        if (present(status)) status=0
        return
900     o=optree()
        if (.not.present(status)) error stop 'invalid, oversized or unallocatable BoxFGT tree'
    end subroutine build_optree

    ! physical leaf values -> ext leaf values (images: copy in x, odd reflection in z)
    subroutine phys_to_ext(o, vin, vext)
        type(optree), intent(in) :: o
        real(rk), intent(in) :: vin(np, *)
        real(rk), intent(out) :: vext(np, o%nb)
        integer :: e, b, iz
        do e = 1, o%nb
            if (o%child(1,e) /= 0) then
                vext(:, e) = 0.0_rk
                cycle
            end if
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

    ! Multi-field physical leaf values vin(np, nbox, nd) -> ext leaf values vext(nd, np, o%nb)
    subroutine phys_to_ext_vec(o, nd, nbox_in, vin, vext, scales)
        type(optree), intent(in) :: o
        integer, intent(in) :: nd, nbox_in
        real(rk), intent(in) :: vin(np, nbox_in, nd)
        real(rk), intent(out) :: vext(nd, np, o%nb)
        real(rk), intent(in) :: scales(nd)
        integer :: e, b, iz, ix, idx_dst, idx_src, m
        real(rk) :: sc
        do e = 1, o%nb
            if (o%child(1,e) /= 0) then
                vext(:, :, e) = 0.0_rk
                cycle
            end if
            b = o%src(e)
            if (o%quad(e) >= 2) then
                do iz = 1, nq
                    do ix = 1, nq
                        idx_dst = (iz-1)*nq + ix
                        idx_src = (nq-iz)*nq + ix
                        do m = 1, nd
                            sc = scales(m)
                            vext(m, idx_dst, e) = -sc * vin(idx_src, b, m)
                        end do
                    end do
                end do
            else
                do idx_dst = 1, np
                    do m = 1, nd
                        vext(m, idx_dst, e) = scales(m) * vin(idx_dst, b, m)
                    end do
                end do
            end if
        end do
    end subroutine phys_to_ext_vec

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
