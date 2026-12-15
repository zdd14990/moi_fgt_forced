! Physical quadtree on the unit square [0,1]^2 (x periodic, z walls).
! Box b: level L, column icol, row irow (1..2^L, row counted upward from z=0),
! width 2^-L.  Children c=1..4: c-1 = bx + 2*bz (bx,bz = 0 low / 1 high half),
! i.e. boxfgt order (-,-),(+,-),(-,+),(+,+).  child(1,b)==0 <=> leaf.
! Leaf data: vals(64,b), ordering of moi_cheb.
module moi_tree
    use moi_cheb
    implicit none
    private

    type, public :: qtree
        integer :: nbox = 0, cap = 0, nlev = 0
        integer, allocatable :: level(:), icol(:), irow(:), parent(:), child(:,:)
        integer(ik8), allocatable :: hkey(:)
        integer, allocatable :: hval(:)
        integer :: hmask = 0, hard_cap = 0
    end type qtree

    abstract interface
        real(rk) function box_indicator(x, z, lev)
            import rk, nq
            real(rk), intent(in) :: x(nq), z(nq)
            integer, intent(in) :: lev
        end function box_indicator
        real(rk) function point_fun(x, z)
            import rk
            real(rk), intent(in) :: x, z
        end function point_fun
    end interface

    integer, parameter :: pow2_tbl(0:21) = [ &
        1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, &
        4096, 8192, 16384, 32768, 65536, 131072, 262144, 524288, 1048576, 2097152]
    real(rk), parameter :: inv_pow2_tbl(0:21) = 1.0_rk / real(pow2_tbl, rk)
    ! The next power of two above 4*cap must fit a signed 32-bit slot.
    integer, parameter, public :: tree_capacity_limit = 2**28
    public :: uniform_box_count

    public :: box_indicator, point_fun
    public :: tree_new, tree_split, tree_find, tree_leaf_at, box_geom, box_nodes
    public :: tree_balance, tree_build, tree_uniform, tree_leaves, tree_nleaves
    public :: tree_sample, tree_eval_pt, tree_transfer, tree_norms, tree_copy
    public :: tree_max_level, tree_eval_box, tree_valid

contains

    integer(ik8) function mkkey(lev, ic, ir)
        integer, intent(in) :: lev, ic, ir
        mkkey = int(lev, ik8)*2_ik8**42 + int(ic-1, ik8)*2_ik8**21 + int(ir-1, ik8)
    end function mkkey

    integer function hslot(t, key)
        type(qtree), intent(in) :: t
        integer(ik8), intent(in) :: key
        integer(ik8) :: h
        h = ieor(ieor(key, ishft(key, -20)), ishft(key, -41))
        h = iand(h, 2147483647_ik8)*40503_ik8
        h = ieor(h, ishft(h, -15))
        hslot = int(iand(h, int(t%hmask, ik8))) + 1
    end function hslot

    subroutine hinsert(t, key, val)
        type(qtree), intent(inout) :: t
        integer(ik8), intent(in) :: key
        integer, intent(in) :: val
        integer :: s, probe
        s = hslot(t, key)
        do probe = 1, size(t%hval)
            if (t%hval(s) == 0 .or. t%hkey(s) == key) then
                t%hkey(s) = key
                t%hval(s) = val
                return
            end if
            s = s + 1
            if (s > size(t%hval)) s = 1
        end do
        error stop 'qtree hash table is full'
    end subroutine hinsert

    logical function hash_shape_ok(t) result(ok)
        type(qtree), intent(in) :: t
        integer :: n
        ok = .false.
        if (.not.allocated(t%hkey) .or. .not.allocated(t%hval)) return
        n = size(t%hval)
        if (n < 2 .or. n > 4*tree_capacity_limit) return
        ok = lbound(t%hkey,1)==1 .and. lbound(t%hval,1)==1 .and. size(t%hkey)==n &
            .and. t%hmask==n-1 .and. iand(n,n-1)==0
    end function hash_shape_ok

    integer function tree_find(t, lev, ic, ir) result(b)
        type(qtree), intent(in) :: t
        integer, intent(in) :: lev, ic, ir
        integer(ik8) :: key
        integer :: s, probe
        b = 0
        if (lev < 0 .or. lev > 21) return
        if (ic < 1 .or. ir < 1 .or. ic > pow2_tbl(lev) .or. ir > pow2_tbl(lev)) return
        if (.not.hash_shape_ok(t)) return
        key = mkkey(lev, ic, ir)
        s = hslot(t, key)
        do probe = 1, size(t%hval)
            if (t%hval(s) == 0) return
            if (t%hkey(s) == key) then
                if (t%hval(s)>0 .and. t%hval(s)<=t%nbox) b = t%hval(s)
                return
            end if
            s = s + 1
            if (s > size(t%hval)) s = 1
        end do
    end function tree_find

    subroutine tree_new(t, cap, status)
        type(qtree), intent(out) :: t
        integer, intent(in) :: cap
        integer, intent(out), optional :: status
        integer :: hs, io
        if (present(status)) status=0
        if (cap < 1 .or. cap > tree_capacity_limit) error stop 'qtree capacity out of range'
        call cheb_init()
        t%hard_cap = cap
        t%cap = cap
        allocate(t%level(cap), t%icol(cap), t%irow(cap), t%parent(cap), t%child(4,cap), stat=io)
        if (io /= 0) goto 900
        hs = 1
        do while (hs < 4*cap)
            hs = hs*2
        end do
        t%hmask = hs-1
        allocate(t%hkey(hs), t%hval(hs), stat=io)
        if (io /= 0) goto 900
        t%hkey = 0
        t%hval = 0
        t%nbox = 1
        t%nlev = 0
        t%level(1) = 0
        t%icol(1) = 1
        t%irow(1) = 1
        t%parent(1) = 0
        t%child(:,1) = 0
        call hinsert(t, mkkey(0,1,1), 1)
        return
900     t = qtree()
        if (.not.present(status)) error stop 'qtree allocation failed'
        status=io
    end subroutine tree_new

    subroutine grow_tree(t)
        type(qtree), intent(inout) :: t
        type(qtree) :: larger
        integer :: n, b
        n = t%nbox
        call tree_new(larger, min(tree_capacity_limit, t%hard_cap, max(n+4, 2*t%cap)))
        larger%level(:n) = t%level(:n)
        larger%icol(:n) = t%icol(:n)
        larger%irow(:n) = t%irow(:n)
        larger%parent(:n) = t%parent(:n)
        larger%child(:,:n) = t%child(:,:n)
        do b = 2, n
            call hinsert(larger, mkkey(t%level(b), t%icol(b), t%irow(b)), b)
        end do
        t%cap = larger%cap
        t%hmask = larger%hmask
        call move_alloc(larger%level, t%level)
        call move_alloc(larger%icol, t%icol)
        call move_alloc(larger%irow, t%irow)
        call move_alloc(larger%parent, t%parent)
        call move_alloc(larger%child, t%child)
        call move_alloc(larger%hkey, t%hkey)
        call move_alloc(larger%hval, t%hval)
    end subroutine grow_tree

    subroutine tree_copy(a, b)
        type(qtree), intent(in) :: a
        type(qtree), intent(out) :: b
        b = a
    end subroutine tree_copy

    pure real(rk) function wrap_x(x) result(xw)
        real(rk), intent(in) :: x
        xw = modulo(x, 1.0_rk)
        if (xw < 0.0_rk .or. xw >= 1.0_rk) xw = 0.0_rk
    end function wrap_x

    pure real(rk) function clamp_z(z) result(zc)
        real(rk), intent(in) :: z
        zc = min(1.0_rk, max(0.0_rk, z))
    end function clamp_z

    subroutine tree_split(t, b)
        type(qtree), intent(inout) :: t
        integer, intent(in) :: b
        integer :: c, id
        if (b < 1 .or. b > t%nbox) error stop 'qtree invalid box index'
        if (t%child(1,b) /= 0) return
        if (t%level(b) >= 20) error stop 'qtree maximum level exceeded'
        if (t%nbox > min(t%hard_cap,tree_capacity_limit)-4) error stop 'qtree hard budget exceeded'
        if (t%nbox+4 > t%cap) call grow_tree(t)
        do c = 1, 4
            id = t%nbox + c
            t%level(id) = t%level(b) + 1
            t%icol(id) = 2*t%icol(b) - 1 + mod(c-1,2)
            t%irow(id) = 2*t%irow(b) - 1 + (c-1)/2
            t%parent(id) = b
            t%child(:,id) = 0
            t%child(c,b) = id
            call hinsert(t, mkkey(t%level(id), t%icol(id), t%irow(id)), id)
        end do
        t%nbox = t%nbox + 4
        t%nlev = max(t%nlev, t%level(b)+1)
    end subroutine tree_split

    subroutine box_geom(t, b, cx, cz, w)
        type(qtree), intent(in) :: t
        integer, intent(in) :: b
        real(rk), intent(out) :: cx, cz, w
        w = inv_pow2_tbl(t%level(b))
        cx = (t%icol(b)-0.5_rk)*w
        cz = (t%irow(b)-0.5_rk)*w
    end subroutine box_geom

    subroutine box_nodes(t, b, x, z)
        type(qtree), intent(in) :: t
        integer, intent(in) :: b
        real(rk), intent(out) :: x(nq), z(nq)
        real(rk) :: cx, cz, w
        call box_geom(t, b, cx, cz, w)
        x = cx + 0.5_rk*w*snode
        z = cz + 0.5_rk*w*snode
    end subroutine box_nodes

    integer function tree_leaf_at(t, x, z) result(b)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: x, z
        real(rk) :: xw, zc, cx, cz, hw
        integer :: c
        xw = wrap_x(x)
        zc = clamp_z(z)
        b = 1
        cx = 0.5_rk
        cz = 0.5_rk
        hw = 0.25_rk
        do while (t%child(1,b) /= 0)
            c = 1
            if (xw >= cx) then
                c = c + 1
                cx = cx + hw
            else
                cx = cx - hw
            end if
            if (zc >= cz) then
                c = c + 2
                cz = cz + hw
            else
                cz = cz - hw
            end if
            hw = 0.5_rk * hw
            b = t%child(c,b)
        end do
    end function tree_leaf_at

    integer function tree_max_level(t)
        type(qtree), intent(in) :: t
        tree_max_level = maxval(t%level(1:t%nbox))
    end function tree_max_level

    ! 2:1 balance across edges and corners, periodic in x, walls in z.
    ! Each leaf at lev >= 2 touches at most 3 unique neighbor parent cells at lev - 1.
    subroutine tree_balance(t)
        type(qtree), intent(inout) :: t
        logical :: changed
        integer :: b, lev, ic, ir, np2, pc0, pr0, pc1, pr1, cov
        real(rk) :: wp
        do
            changed = .false.
            b = 1
            do while (b <= t%nbox)
                if (t%child(1,b) == 0 .and. t%level(b) >= 2) then
                    lev = t%level(b)
                    np2 = pow2_tbl(lev - 1)
                    wp = inv_pow2_tbl(lev - 1)
                    ic = t%icol(b)
                    ir = t%irow(b)
                    pc0 = ishft(ic + 1, -1)
                    pr0 = ishft(ir + 1, -1)
                    if (iand(ic, 1) == 1) then
                        pc1 = pc0 - 1
                        if (pc1 < 1) pc1 = np2
                    else
                        pc1 = pc0 + 1
                        if (pc1 > np2) pc1 = 1
                    end if
                    if (iand(ir, 1) == 1) then
                        pr1 = pr0 - 1
                    else
                        pr1 = pr0 + 1
                    end if

                    if (tree_find(t, lev-1, pc1, pr0) == 0) then
                        cov = tree_leaf_at(t, (pc1-0.5_rk)*wp, (pr0-0.5_rk)*wp)
                        call tree_split(t, cov)
                        changed = .true.
                    end if
                    if (pr1 >= 1 .and. pr1 <= np2) then
                        if (tree_find(t, lev-1, pc0, pr1) == 0) then
                            cov = tree_leaf_at(t, (pc0-0.5_rk)*wp, (pr1-0.5_rk)*wp)
                            call tree_split(t, cov)
                            changed = .true.
                        end if
                        if (tree_find(t, lev-1, pc1, pr1) == 0) then
                            cov = tree_leaf_at(t, (pc1-0.5_rk)*wp, (pr1-0.5_rk)*wp)
                            call tree_split(t, cov)
                            changed = .true.
                        end if
                    end if
                end if
                b = b + 1
            end do
            if (.not. changed) exit
        end do
    end subroutine tree_balance

    ! Validate dyadic partition, parent-child links, hash table, and 2:1 balance.
    logical function tree_valid(t, periodic_z, require_balance) result(ok)
        type(qtree), intent(in) :: t
        logical, intent(in), optional :: periodic_z, require_balance
        logical :: dp
        logical, allocatable :: seen(:)
        integer :: b, c, id, lev, n2, np2, ic, ir, pc0, pr0, pc1, pr1
        ok = .false.
        dp = .false.
        if (present(periodic_z)) dp = periodic_z
        if (t%nbox < 1 .or. t%nbox > tree_capacity_limit) return
        if (t%cap < t%nbox .or. t%cap > tree_capacity_limit .or. t%hard_cap < t%nbox) return
        if (.not.hash_shape_ok(t)) return
        if (.not. (allocated(t%level) .and. allocated(t%icol) .and. allocated(t%irow) &
            .and. allocated(t%parent) .and. allocated(t%child) &
            .and. allocated(t%hkey) .and. allocated(t%hval))) return
        if (size(t%level) < t%cap .or. size(t%icol) < t%cap .or. size(t%irow) < t%cap &
            .or. size(t%parent) < t%cap .or. size(t%child, 1) /= 4 &
            .or. size(t%child, 2) < t%cap) return
        if (lbound(t%level,1)/=1 .or. lbound(t%icol,1)/=1 .or. lbound(t%irow,1)/=1 &
            .or. lbound(t%parent,1)/=1 .or. any(lbound(t%child)/=1)) return
        if (t%cap >= size(t%hval)) return
        if (count(t%hval/=0) /= t%nbox) return
        if (t%level(1) /= 0 .or. t%icol(1) /= 1 .or. t%irow(1) /= 1 .or. t%parent(1) /= 0) return

        allocate(seen(t%nbox),stat=id)
        if (id/=0) return
        seen = .false.
        seen(1) = .true.
        do b = 1, t%nbox
            lev = t%level(b)
            if (lev < 0 .or. lev > 20) return
            n2 = pow2_tbl(lev)
            if (t%icol(b) < 1 .or. t%icol(b) > n2) return
            if (t%irow(b) < 1 .or. t%irow(b) > n2) return
            if (tree_find(t, lev, t%icol(b), t%irow(b)) /= b) return
            if (all(t%child(:, b) == 0)) cycle
            if (lev == 20) return
            do c = 1, 4
                id = t%child(c, b)
                if (id <= 1 .or. id > t%nbox) return
                if (seen(id)) return
                seen(id) = .true.
                if (t%parent(id) /= b .or. t%level(id) /= lev + 1) return
                if (t%icol(id) /= 2*t%icol(b) - 1 + mod(c-1, 2)) return
                if (t%irow(id) /= 2*t%irow(b) - 1 + (c-1)/2) return
            end do
        end do
        if (.not. all(seen)) return
        if (present(require_balance)) then
            if (.not.require_balance) then
                ok=.true.
                return
            end if
        end if

        do b = 1, t%nbox
            if (t%child(1, b) /= 0 .or. t%level(b) < 2) cycle
            lev = t%level(b)
            np2 = pow2_tbl(lev - 1)
            ic = t%icol(b)
            ir = t%irow(b)
            pc0 = ishft(ic + 1, -1)
            pr0 = ishft(ir + 1, -1)
            if (iand(ic, 1) == 1) then
                pc1 = pc0 - 1
                if (pc1 < 1) pc1 = np2
            else
                pc1 = pc0 + 1
                if (pc1 > np2) pc1 = 1
            end if
            if (iand(ir, 1) == 1) then
                pr1 = pr0 - 1
            else
                pr1 = pr0 + 1
            end if
            if (dp) then
                if (pr1 < 1) pr1 = np2
                if (pr1 > np2) pr1 = 1
            end if
            if (tree_find(t, lev - 1, pc1, pr0) == 0) return
            if (pr1 >= 1 .and. pr1 <= np2) then
                if (tree_find(t, lev - 1, pc0, pr1) == 0) return
                if (tree_find(t, lev - 1, pc1, pr1) == 0) return
            end if
        end do
        ok = .true.
    end function tree_valid

    ! Adaptive build: split while lev<minlev, or (lev<maxlev and ind>tol).
    subroutine tree_build(t, cap, ind, tol, minlev, maxlev)
        type(qtree), intent(out) :: t
        integer, intent(in) :: cap, minlev, maxlev
        procedure(box_indicator) :: ind
        real(rk), intent(in) :: tol
        integer :: b
        real(rk) :: x(nq), z(nq)
        call tree_new(t, cap)
        b = 1
        do while (b <= t%nbox)
            if (t%level(b) < minlev) then
                call tree_split(t, b)
            else if (t%level(b) < maxlev) then
                call box_nodes(t, b, x, z)
                if (ind(x, z, t%level(b)) > tol) call tree_split(t, b)
            end if
            b = b + 1
        end do
        call tree_balance(t)
    end subroutine tree_build

    ! Zero signals an invalid level or an unrepresentable hash table.
    pure integer function uniform_box_count(lev) result(n)
        integer, intent(in) :: lev
        integer(ik8) :: boxes
        n = 0
        if (lev < 0 .or. lev > 20) return
        boxes = (4_ik8**(lev+1)-1_ik8)/3_ik8
        if (boxes <= tree_capacity_limit-8) n = int(boxes)
    end function uniform_box_count

    subroutine tree_uniform(t, lev)
        type(qtree), intent(out) :: t
        integer, intent(in) :: lev
        integer :: b, boxes
        boxes = uniform_box_count(lev)
        if (boxes == 0) error stop 'qtree uniform level exceeds capacity'
        call tree_new(t, boxes + 8)
        b = 1
        do while (b <= t%nbox)
            if (t%level(b) < lev) call tree_split(t, b)
            b = b + 1
        end do
    end subroutine tree_uniform

    integer function tree_nleaves(t)
        type(qtree), intent(in) :: t
        tree_nleaves = count(t%child(1,1:t%nbox) == 0)
    end function tree_nleaves

    subroutine tree_leaves(t, leaves, n)
        type(qtree), intent(in) :: t
        integer, allocatable, intent(out) :: leaves(:)
        integer, intent(out) :: n
        integer :: b
        n = tree_nleaves(t)
        allocate(leaves(n))
        n = 0
        do b = 1, t%nbox
            if (t%child(1,b) == 0) then
                n = n + 1
                leaves(n) = b
            end if
        end do
    end subroutine tree_leaves

    subroutine tree_sample(t, f, vals)
        type(qtree), intent(in) :: t
        procedure(point_fun) :: f
        real(rk), intent(inout) :: vals(np, *)
        integer :: b, i, j
        real(rk) :: x(nq), z(nq)
        do b = 1, t%nbox
            if (t%child(1,b) /= 0) cycle
            call box_nodes(t, b, x, z)
            do j = 1, nq
                do i = 1, nq
                    vals(i+nq*(j-1), b) = f(x(i), z(j))
                end do
            end do
        end do
    end subroutine tree_sample

    real(rk) function tree_eval_pt(t, vals, x, z) result(u)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: vals(np, *), x, z
        integer :: b
        real(rk) :: xw, zc, cx, cz, w, xi, zeta, mx(1,nq), mz(1,nq), v(nq,nq)
        xw = wrap_x(x)
        zc = clamp_z(z)
        b = tree_leaf_at(t, xw, zc)
        call box_geom(t, b, cx, cz, w)
        xi = max(-1.0_rk, min(1.0_rk, 2.0_rk*(xw-cx)/w))
        zeta = max(-1.0_rk, min(1.0_rk, 2.0_rk*(zc-cz)/w))
        call interp_matrix([xi], mx)
        call interp_matrix([zeta], mz)
        v = reshape(vals(:,b), [nq,nq])
        ! Preserve constants exactly, including on extrapolated faces.
        u = v(1,1) + dot_product(mx(1,:), matmul(v - v(1,1), mz(1,:)))
    end function tree_eval_pt

    ! Evaluate field (on tree t) at the nodes of a box of geometry (cx,cz,w).
    subroutine tree_eval_box(t, vals, cx, cz, w, out)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: vals(np, *), cx, cz, w
        real(rk), intent(out) :: out(nq, nq)
        integer :: i, j, b0
        logical :: single_leaf
        real(rk) :: x(nq), z(nq), bx, bz, bw, mx(nq,nq), mz(nq,nq), v(nq,nq), tmp(nq,nq)
        x = cx + 0.5_rk*w*snode
        z = cz + 0.5_rk*w*snode
        single_leaf = (x(1) >= 0.0_rk .and. x(nq) < 1.0_rk .and. &
            z(1) >= 0.0_rk .and. z(nq) <= 1.0_rk)
        if (single_leaf) then
            b0 = tree_leaf_at(t, cx, cz)
            call box_geom(t, b0, bx, bz, bw)
            single_leaf = (x(1) >= bx - 0.5_rk*bw .and. x(nq) <= bx + 0.5_rk*bw .and. &
                z(1) >= bz - 0.5_rk*bw .and. z(nq) <= bz + 0.5_rk*bw)
        end if
        if (single_leaf) then
            call interp_matrix(max(-1.0_rk, min(1.0_rk, 2.0_rk*(x-bx)/bw)), mx)
            call interp_matrix(max(-1.0_rk, min(1.0_rk, 2.0_rk*(z-bz)/bw)), mz)
            v = reshape(vals(:,b0), [nq,nq])
            tmp = matmul(mx, v)
            out = matmul(tmp, transpose(mz))
        else
            do j = 1, nq
                do i = 1, nq
                    out(i,j) = tree_eval_pt(t, vals, x(i), z(j))
                end do
            end do
        end if
    end subroutine tree_eval_box

    ! Transfer nf fields from (told,vold) to the leaves of tnew.
    subroutine tree_transfer(told, vold, tnew, vnew, nf)
        type(qtree), intent(in) :: told, tnew
        integer, intent(in) :: nf
        real(rk), intent(in) :: vold(:,:,:)
        real(rk), intent(out) :: vnew(:,:,:)
        integer :: b, bo, k
        real(rk) :: cx, cz, w, out(nq,nq)
        vnew = 0.0_rk
        do b = 1, tnew%nbox
            if (tnew%child(1,b) /= 0) cycle
            bo = tree_find(told, tnew%level(b), tnew%icol(b), tnew%irow(b))
            if (bo /= 0) then
                if (told%child(1,bo) == 0) then
                    vnew(:,b,:) = vold(:,bo,:)
                    cycle
                end if
            end if
            call box_geom(tnew, b, cx, cz, w)
            do k = 1, nf
                call tree_eval_box(told, vold(:,:,k), cx, cz, w, out)
                vnew(:,b,k) = reshape(out, [np])
            end do
        end do
    end subroutine tree_transfer

    ! Discrete L2 (Fejer quadrature) and max-node norms over leaves.
    subroutine tree_norms(t, vals, l2, linf)
        type(qtree), intent(in) :: t
        real(rk), intent(in) :: vals(np, *)
        real(rk), intent(out) :: l2, linf
        integer :: b, i, j
        real(rk) :: w, s
        l2 = 0.0_rk
        linf = 0.0_rk
        do b = 1, t%nbox
            if (t%child(1,b) /= 0) cycle
            w = inv_pow2_tbl(t%level(b))
            s = 0.0_rk
            do j = 1, nq
                do i = 1, nq
                    s = s + fejer(i)*fejer(j)*vals(i+nq*(j-1),b)**2
                end do
            end do
            l2 = l2 + s*w*w/4.0_rk
            linf = max(linf, maxval(abs(vals(:,b))))
        end do
        l2 = sqrt(l2)
    end subroutine tree_norms

end module moi_tree
