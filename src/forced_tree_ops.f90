! Adaptive 2:1-balanced physical quadtree field algebra on D = [0,1)^2.
! Provides exact dyadic Chebyshev prolongation, multi-tree linear combination,
! adaptive source tree construction, and 2:1-preserving coarsening.
module forced_tree_ops
    use moi_cheb, only: rk, nq, np, snode, fejer, cheb_init, interp_matrix
    use moi_tree, only: qtree, tree_new, tree_split, tree_find, tree_leaf_at, &
        box_geom, box_nodes, tree_uniform, tree_norms, tree_valid, &
        tree_nleaves, tree_max_level, uniform_box_count, tree_capacity_limit
    use ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private

    type, public :: pfield
        type(qtree) :: tr
        real(rk), allocatable :: val(:,:)
    end type pfield

    abstract interface
        real(rk) function space_time_fun(x, z, t)
            import rk
            real(rk), intent(in) :: x, z, t
        end function space_time_fun
    end interface

    public :: space_time_fun, field_valid
    public :: ops_init, field_uniform, field_build_adaptive, field_eval_pt
    public :: field_prolong_box, field_lincomb, field_coarsen, field_error_grid
    public :: tree_balance_safe, prolong_to_children, restrict_from_children, box_l2_diff

    logical, save :: ops_ready = .false.
    real(rk), save :: p_lo(nq, nq), p_hi(nq, nq)
    real(rk), save :: p_lo_t(nq, nq), p_hi_t(nq, nq)
    real(rk), save :: r_lo(4, nq), r_hi(4, nq)
    real(rk), save :: r_lo_t(nq, 4), r_hi_t(nq, 4)
    real(rk), save :: m_zero(1, nq), m_sub4(4, nq)

contains

    subroutine ops_init()
        real(rk) :: t_lo(nq), t_hi(nq), eta_lo(4), eta_hi(4), sub4(4)
        if (ops_ready) return
        call cheb_init()
        t_lo = 0.5_rk * (snode - 1.0_rk)
        t_hi = 0.5_rk * (snode + 1.0_rk)
        call interp_matrix(t_lo, p_lo)
        call interp_matrix(t_hi, p_hi)
        p_lo_t = transpose(p_lo)
        p_hi_t = transpose(p_hi)

        eta_lo = 2.0_rk * snode(1:4) + 1.0_rk
        eta_hi = 2.0_rk * snode(5:8) - 1.0_rk
        call interp_matrix(eta_lo, r_lo)
        call interp_matrix(eta_hi, r_hi)
        r_lo_t = transpose(r_lo)
        r_hi_t = transpose(r_hi)

        call interp_matrix([0.0_rk], m_zero)
        sub4 = [-0.75_rk, -0.25_rk, 0.25_rk, 0.75_rk]
        call interp_matrix(sub4, m_sub4)
        ops_ready = .true.
    end subroutine ops_init

    ! Non-leaf values are scratch space. Require a fully indexed field and
    ! finite values on every leaf before any public operation descends the tree.
    logical function field_valid(fld, periodic_z, max_boxes, require_balance) result(ok)
        type(pfield), intent(in) :: fld
        logical, optional, intent(in) :: periodic_z, require_balance
        integer, optional, intent(in) :: max_boxes
        integer :: b
        ok = .false.
        if (present(max_boxes)) then
            if (fld%tr%nbox > max_boxes) return
        end if
        if (.not. allocated(fld%val)) return
        if (any(lbound(fld%val) /= 1)) return
        if (size(fld%val,1) /= np .or. size(fld%val,2) < fld%tr%nbox) return
        if (.not. tree_valid(fld%tr, periodic_z, require_balance)) return
        do b = 1, fld%tr%nbox
            if (fld%tr%child(1,b) /= 0) cycle
            if (.not. all(ieee_is_finite(fld%val(:,b)))) return
        end do
        ok = .true.
    end function field_valid

    ! Non-aborting 2:1 balance across edges, corners, and periodic seams
    ! via 3 unique coarse parent neighbor slots per leaf.
    subroutine tree_balance_safe(t, max_boxes, ok, periodic_z)
        type(qtree), intent(inout) :: t
        integer, intent(in) :: max_boxes
        logical, intent(out) :: ok
        logical, optional, intent(in) :: periodic_z
        logical :: changed, wrap_z
        integer :: b, k, lev, np2, pc, pr, sx, sz, pc_adj, pr_adj, cand_c(3), cand_r(3), n_cand, cov
        real(rk) :: px, pz, wp

        wrap_z = .false.
        if (present(periodic_z)) wrap_z = periodic_z
        ok = .false.
        if (t%nbox > max_boxes) return
        if (.not. tree_valid(t, wrap_z, require_balance=.false.)) return
        ok = .true.
        do
            changed = .false.
            b = 1
            do while (b <= t%nbox)
                if (t%child(1, b) == 0 .and. t%level(b) >= 2) then
                    lev = t%level(b)
                    np2 = 2**(lev - 1)
                    wp = 1.0_rk / real(np2, rk)
                    pc = (t%icol(b) + 1) / 2
                    pr = (t%irow(b) + 1) / 2
                    sx = merge(-1, 1, mod(t%icol(b), 2) == 1)
                    sz = merge(-1, 1, mod(t%irow(b), 2) == 1)
                    pc_adj = modulo(pc + sx - 1, np2) + 1
                    pr_adj = pr + sz
                    if (wrap_z) pr_adj = modulo(pr_adj - 1, np2) + 1

                    cand_c(1) = pc_adj
                    cand_r(1) = pr
                    n_cand = 1
                    if (pr_adj >= 1 .and. pr_adj <= np2) then
                        cand_c(2) = pc
                        cand_r(2) = pr_adj
                        cand_c(3) = pc_adj
                        cand_r(3) = pr_adj
                        n_cand = 3
                    end if

                    do k = 1, n_cand
                        if (tree_find(t, lev - 1, cand_c(k), cand_r(k)) /= 0) cycle
                        px = (real(cand_c(k), rk) - 0.5_rk) * wp
                        pz = (real(cand_r(k), rk) - 0.5_rk) * wp
                        cov = tree_leaf_at(t, px, pz)
                        if (t%child(1, cov) == 0) then
                            if (t%nbox + 4 > min(max_boxes, t%hard_cap, tree_capacity_limit)) then
                                ok = .false.
                                return
                            end if
                            call tree_split(t, cov)
                            changed = .true.
                        end if
                    end do
                end if
                b = b + 1
            end do
            if (.not. changed) exit
        end do
    end subroutine tree_balance_safe

    subroutine field_uniform(f_st, t, lev, fld, status, max_boxes)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: t
        integer, intent(in) :: lev
        type(pfield), intent(out) :: fld
        integer, optional, intent(out) :: status
        integer, optional, intent(in) :: max_boxes
        integer :: b, nboxes, limit, alloc_stat

        if (present(status)) status = 1
        if (.not. ieee_is_finite(t)) then
            if (present(status)) return
            error stop 'field_uniform: nonfinite time'
        end if
        ! Check the inclusive count (root plus internal boxes and leaves) before allocation.
        if (present(status)) status = 2
        limit = tree_capacity_limit
        if (present(max_boxes)) limit = min(limit,max_boxes)
        nboxes = uniform_box_count(lev)
        if (nboxes <= 0 .or. nboxes > limit) then
            if (present(status)) return
            error stop 'field_uniform: unsupported level or tree exceeds capacity'
        end if
        call ops_init()
        call tree_uniform(fld%tr, lev)
        allocate(fld%val(np, nboxes),stat=alloc_stat)
        if (alloc_stat /= 0) then
            if (present(status)) return
            error stop 'field_uniform: cannot allocate field'
        end if
        fld%val = 0.0_rk
        do b = 1, fld%tr%nbox
            if (fld%tr%child(1, b) /= 0) cycle
            call sample_box_st(fld%tr,b,f_st,t,fld%val(:,b))
            if (.not. all(ieee_is_finite(fld%val(:,b)))) then
                if (.not. present(status)) error stop 'field_uniform: nonfinite sample'
                status = 1
                return
            end if
        end do
        if (present(status)) status = 0
    end subroutine field_uniform

    subroutine sample_box_st(tr, b, f_st, t, v64)
        type(qtree), intent(in) :: tr
        integer, intent(in) :: b
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: t
        real(rk), intent(out) :: v64(np)
        real(rk) :: x(nq), z(nq)
        integer :: i, j
        call box_nodes(tr, b, x, z)
        do j = 1, nq
            do i = 1, nq
                v64(i + nq*(j - 1)) = f_st(x(i), z(j), t)
            end do
        end do
    end subroutine sample_box_st

    subroutine sample_box_geom_st(cx, cz, w, f_st, t, v88)
        real(rk), intent(in) :: cx, cz, w, t
        procedure(space_time_fun) :: f_st
        real(rk), intent(out) :: v88(nq, nq)
        real(rk) :: x(nq), z(nq)
        integer :: i, j
        x = cx + 0.5_rk * w * snode
        z = cz + 0.5_rk * w * snode
        do j = 1, nq
            do i = 1, nq
                v88(i, j) = f_st(x(i), z(j), t)
            end do
        end do
    end subroutine sample_box_geom_st

    ! Prolongate an 8x8 parent array to its 4 children (c = 1 + bx + 2*bz).
    subroutine prolong_to_children(vp, vc)
        real(rk), intent(in) :: vp(nq, nq)
        real(rk), intent(out) :: vc(nq, nq, 4)
        real(rk) :: tmp_lo(nq, nq), tmp_hi(nq, nq)
        real(rk) :: offset
        call ops_init()
        ! Interpolate deviations so that constants survive repeated transfers exactly.
        offset = vp(1,1)
        tmp_lo = matmul(p_lo, vp - offset)
        tmp_hi = matmul(p_hi, vp - offset)
        vc(:, :, 1) = matmul(tmp_lo, p_lo_t)
        vc(:, :, 2) = matmul(tmp_hi, p_lo_t)
        vc(:, :, 3) = matmul(tmp_lo, p_hi_t)
        vc(:, :, 4) = matmul(tmp_hi, p_hi_t)
        vc = vc + offset
    end subroutine prolong_to_children

    ! Reconstruct 8x8 parent values from its 4 leaf children at parent Chebyshev roots.
    subroutine restrict_from_children(vc, vp)
        real(rk), intent(in) :: vc(nq, nq, 4)
        real(rk), intent(out) :: vp(nq, nq)
        real(rk) :: offset
        call ops_init()
        offset = vc(1,1,1)
        vp(1:4, 1:4) = matmul(r_lo, matmul(vc(:, :, 1) - offset, r_lo_t))
        vp(5:8, 1:4) = matmul(r_hi, matmul(vc(:, :, 2) - offset, r_lo_t))
        vp(1:4, 5:8) = matmul(r_lo, matmul(vc(:, :, 3) - offset, r_hi_t))
        vp(5:8, 5:8) = matmul(r_hi, matmul(vc(:, :, 4) - offset, r_hi_t))
        vp = vp + offset
    end subroutine restrict_from_children

    real(rk) function box_l2_diff(vc_a, vc_b, w_parent) result(err_l2)
        real(rk), intent(in) :: vc_a(nq, nq, 4), vc_b(nq, nq, 4), w_parent
        real(rk) :: wc, acc, d
        integer :: c, i, j
        call ops_init()
        wc = 0.5_rk * w_parent
        acc = 0.0_rk
        do c = 1, 4
            do j = 1, nq
                do i = 1, nq
                    d = vc_a(i, j, c) - vc_b(i, j, c)
                    acc = acc + fejer(i) * fejer(j) * d * d
                end do
            end do
        end do
        err_l2 = sqrt(acc * wc * wc * 0.25_rk)
    end function box_l2_diff

    ! Request unresolved to also test the deepest leaves against one virtual
    ! refinement. These samples are never installed beyond the configured cap.
    ! With a continuous function, probe_vertices catches extrema on dyadic
    ! corners that are missed by every open Chebyshev node. Leave it off
    ! for piecewise derivatives with distinct one-sided traces.
    ! A seed mesh preserves support already resolved by input fields.
    ! Optional probes(2,n) supply known feature locations. No finite sample
    ! set can guarantee detection of all peaks or cancellations in a black box.
    subroutine field_build_adaptive(f_st, t, tol, min_lev, max_lev, max_boxes, fld, status, unresolved, &
                                    probe_vertices, seed, periodic_z, probes)
        procedure(space_time_fun) :: f_st
        real(rk), intent(in) :: t, tol
        integer, intent(in) :: min_lev, max_lev, max_boxes
        type(pfield), intent(out) :: fld
        integer, intent(out) :: status
        logical, optional, intent(out) :: unresolved
        logical, optional, intent(in) :: probe_vertices, periodic_z
        type(qtree), optional, intent(in) :: seed
        real(rk), optional, intent(in) :: probes(:,:)

        real(rk), allocatable :: buf(:,:), cand_vc(:,:,:,:), cand_err(:)
        integer, allocatable :: lev_boxes(:)
        integer :: first, ip, io
        logical :: ok_bal, check_vertices, wrap_z
        real(rk) :: weights(2,nq), dx, dz
        real(rk) :: ends(2,nq), corners(2,2)
        integer :: b, c, id, cap0, lev, n_cand, k, ix, iz
        real(rk) :: cx, cz, w, ccx, ccz, cw, ref_l2, norm_linf, err_b, err_inf
        real(rk) :: lev_l2_sq, probe_err, f_pt, p_pt, px, pz
        real(rk) :: vp(nq, nq), vc_prol(nq, nq, 4), vc_true(nq, nq, 4), p_sub4(4, 4)
        real(rk), parameter :: off4(4) = [-0.375_rk, -0.125_rk, 0.125_rk, 0.375_rk]

        call ops_init()
        status = 1
        if (present(unresolved)) unresolved = .false.
        if (.not. all(ieee_is_finite([t, tol]))) return
        if (min_lev < 0 .or. max_lev < min_lev .or. max_lev > 18) return
        if (max_boxes < 5 .or. max_boxes > tree_capacity_limit .or. tol <= 0.0_rk) return
        if (present(probes)) then
            if (size(probes,1) /= 2) return
            if (.not. all(ieee_is_finite(probes))) return
            if (any(probes < 0._rk) .or. any(probes > 1._rk)) return
        end if
        wrap_z = .false.
        if (present(periodic_z)) wrap_z = periodic_z
        check_vertices = .false.
        if (present(probe_vertices)) check_vertices = probe_vertices
        if (check_vertices) call interp_matrix([-1._rk,1._rk],ends)
        cap0 = min(max_boxes, max(64, (4**(min(min_lev, 5) + 1)) / 3 + 64))
        if (present(seed)) then
            if (.not. tree_valid(seed, wrap_z, require_balance=.false.)) return
            if (seed%nbox>max_boxes .or. tree_max_level(seed)>max_lev) then
                status=2
                return
            end if
            fld%tr=seed
        else
            call tree_new(fld%tr, cap0, status=io)
            if (io /= 0) then
                status = 2
                return
            end if
        end if
        fld%tr%hard_cap = max_boxes
        b = 1
        do while (b <= fld%tr%nbox)
            if (fld%tr%level(b) < min_lev .and. fld%tr%child(1,b)==0) then
                if (fld%tr%nbox + 4 > max_boxes) then
                    status = 2
                    return
                end if
                call tree_split(fld%tr, b)
            end if
            b = b + 1
        end do

        ! Splits only append boxes. Recheck newly exposed leaves after
        ! balancing, reusing all older samples and error tests.
        first = 1
        waves: do
            call ensure_capacity()
            if (status == 2) return
            do b = first, fld%tr%nbox
                if (fld%tr%child(1,b) /= 0) cycle
                call sample_box_st(fld%tr, b, f_st, t, buf(:, b))
                if (.not. all(ieee_is_finite(buf(:, b)))) return
            end do

            ! Level-synchronous refinement: ref_l2 includes every leaf.
            do lev = min_lev, max_lev
                if (lev == max_lev) then
                    first = fld%tr%nbox + 1
                    call tree_balance_safe(fld%tr, max_boxes, ok_bal, periodic_z)
                    if (.not. ok_bal) then
                        status = 2
                        return
                    end if
                    if (first <= fld%tr%nbox) cycle waves
                    ! Check ALL capped leaves once, with a common final scale.
                    if (.not. present(unresolved) .and. .not. check_vertices .and. .not. present(probes)) exit waves
                    first = 1
                end if
                n_cand = 0
                do b = first, fld%tr%nbox
                    if (fld%tr%child(1, b) == 0 .and. fld%tr%level(b) == lev) n_cand = n_cand + 1
                end do
                if (n_cand == 0) cycle

                call tree_norms(fld%tr, buf, ref_l2, norm_linf)
                allocate(lev_boxes(n_cand), cand_vc(nq, nq, 4, n_cand), cand_err(n_cand), stat=io)
                if (io /= 0) then
                    status = 2
                    return
                end if
                k = 0
                lev_l2_sq = 0.0_rk

                do b = first, fld%tr%nbox
                    if (fld%tr%child(1, b) /= 0 .or. fld%tr%level(b) /= lev) cycle
                    k = k + 1
                    lev_boxes(k) = b
                    call box_geom(fld%tr, b, cx, cz, w)
                    vp = reshape(buf(:, b), [nq, nq])
                    call prolong_to_children(vp, vc_prol)
                    cw = 0.5_rk * w
                    do c = 1, 4
                        ccx = cx + (real(mod(c - 1, 2), rk) - 0.5_rk) * cw
                        ccz = cz + (real((c - 1) / 2, rk) - 0.5_rk) * cw
                        call sample_box_geom_st(ccx, ccz, cw, f_st, t, vc_true(:, :, c))
                        if (.not. all(ieee_is_finite(vc_true(:, :, c)))) then
                            status = 1
                            return
                        end if
                    end do
                    cand_vc(:, :, :, k) = vc_true
                    err_b = box_l2_diff(vc_prol, vc_true, w)
                    err_inf = w * maxval(abs(vc_prol - vc_true))
                    probe_err = 0.0_rk

                    if (check_vertices) then
                        corners = vp(1,1) + matmul(ends,matmul(vp-vp(1,1),transpose(ends)))
                        do iz=1,2
                            pz=cz+(2*iz-3)*cw
                            if (wrap_z) pz=modulo(pz,1._rk)
                            do ix=1,2
                                px=modulo(cx+(2*ix-3)*cw,1._rk)
                                f_pt=f_st(px,pz,t)
                                if (.not.ieee_is_finite(f_pt)) return
                                probe_err=max(probe_err,w*abs(f_pt-corners(ix,iz)))
                            end do
                        end do
                    end if

                    if (present(probes)) then
                        do ip = 1, size(probes,2)
                            px = modulo(probes(1,ip),1._rk)
                            pz = probes(2,ip)
                            if (wrap_z) pz = modulo(pz,1._rk)
                            dx = px - cx
                            dz = pz - cz
                            dx = dx - anint(dx)
                            if (wrap_z) dz = dz - anint(dz)
                            if (abs(dx) > cw .or. abs(dz) > cw) cycle
                            f_pt = f_st(px,pz,t)
                            if (.not. ieee_is_finite(f_pt)) return
                            call interp_matrix([dx/cw,dz/cw],weights)
                            p_pt = vp(1,1) + dot_product(weights(1,:),matmul(vp-vp(1,1),weights(2,:)))
                            probe_err = max(probe_err,w*abs(f_pt-p_pt))
                        end do
                    end if

                    ! Include center and sub-centers on every level, including capped leaves.
                    f_pt = f_st(cx, cz, t)
                    if (.not. ieee_is_finite(f_pt)) then
                        status = 1
                        return
                    end if
                    p_pt = vp(1,1) + dot_product(m_zero(1,:), matmul(vp-vp(1,1), m_zero(1,:)))
                    probe_err = max(probe_err, w * abs(f_pt - p_pt))
                    lev_l2_sq = lev_l2_sq + (0.25_rk * w * f_pt)**2
                    p_sub4 = vp(1,1) + matmul(m_sub4, matmul(vp-vp(1,1), transpose(m_sub4)))
                    do iz = 1, 4
                        pz = cz + off4(iz) * w
                        do ix = 1, 4
                            px = cx + off4(ix) * w
                            f_pt = f_st(px, pz, t)
                            if (.not. ieee_is_finite(f_pt)) then
                                status = 1
                                return
                            end if
                            probe_err = max(probe_err, w * abs(f_pt - p_sub4(ix, iz)))
                            lev_l2_sq = lev_l2_sq + (0.25_rk * w * f_pt)**2
                        end do
                    end do

                    lev_l2_sq = lev_l2_sq + sum(vc_true**2) * (cw * cw / real(np, rk))
                    cand_err(k) = max(err_b, err_inf, probe_err)
                end do

                if (.not. all(ieee_is_finite([ref_l2,lev_l2_sq]))) return
                if (.not. all(ieee_is_finite(cand_err))) return
                ref_l2 = max(ref_l2, sqrt(lev_l2_sq), 1.0e-14_rk)

                if (lev == max_lev) then
                    if (any(cand_err > tol * ref_l2)) then
                        if (.not. present(unresolved)) then
                            status = 2
                            return
                        end if
                        unresolved = .true.
                    end if
                    deallocate(lev_boxes, cand_vc, cand_err)
                    exit
                end if
                do k = 1, n_cand
                    if (cand_err(k) > tol * ref_l2) then
                        b = lev_boxes(k)
                        if (fld%tr%nbox + 4 > max_boxes) then
                            deallocate(lev_boxes, cand_vc, cand_err)
                            status = 2
                            return
                        end if
                        call tree_split(fld%tr, b)
                        call ensure_capacity()
                        if (status == 2) return
                        do c = 1, 4
                            id = fld%tr%child(c, b)
                            buf(:, id) = reshape(cand_vc(:, :, c, k), [np])
                        end do
                    end if
                end do
                deallocate(lev_boxes, cand_vc, cand_err)
            end do
            exit waves
        end do waves

        allocate(fld%val(np, fld%tr%nbox), source=0.0_rk, stat=io)
        if (io /= 0) then
            status = 2
            return
        end if
        do b = 1, fld%tr%nbox
            if (fld%tr%child(1,b) == 0) fld%val(:, b) = buf(:, b)
        end do
        if (.not. tree_valid(fld%tr, periodic_z)) then
            status = 3
            return
        end if
        status = 0
    contains
        subroutine ensure_capacity()
            real(rk), allocatable :: tmp_buf(:,:)
            if (allocated(buf)) then
                if (fld%tr%nbox <= size(buf,2)) return
            end if
            allocate(tmp_buf(np,min(fld%tr%cap,max_boxes)), source=0.0_rk, stat=io)
            if (io /= 0) then
                status = 2
                return
            end if
            if (allocated(buf)) tmp_buf(:,:size(buf,2)) = buf
            call move_alloc(tmp_buf,buf)
        end subroutine ensure_capacity
    end subroutine field_build_adaptive

    ! Exact dyadic prolongation of fld onto a target box (lev_d, ic_d, ir_d)
    ! assuming fld's covering leaf at that box center has level <= lev_d.
    subroutine field_prolong_box(fld, lev_d, ic_d, ir_d, out88, status)
        type(pfield), intent(in) :: fld
        integer, intent(in) :: lev_d, ic_d, ir_d
        real(rk), intent(out) :: out88(:,:)
        integer, optional, intent(out) :: status
        integer :: b
        if (present(status)) status = 1
        out88 = ieee_value(0._rk,ieee_quiet_nan)
        if (any(shape(out88) /= [nq,nq])) return
        if (lev_d < 0 .or. lev_d > 20) return
        if (min(ic_d,ir_d) < 1 .or. max(ic_d,ir_d) > 2**lev_d) return
        if (.not. field_valid(fld)) return
        b = tree_find(fld%tr,lev_d,ic_d,ir_d)
        if (b /= 0) then
            ! Sampling a coarser destination needs restriction, not prolongation.
            if (fld%tr%child(1,b) /= 0) return
        end if
        call prolong_box_validated(fld,lev_d,ic_d,ir_d,out88)
        if (present(status)) then
            if (all(ieee_is_finite(out88))) status = 0
        end if
    end subroutine field_prolong_box

    subroutine prolong_box_validated(fld, lev_d, ic_d, ir_d, out88)
        type(pfield), intent(in) :: fld
        integer, intent(in) :: lev_d, ic_d, ir_d
        real(rk), intent(out) :: out88(nq, nq)
        integer :: b, lev_s, dlev, rx, rz, k
        real(rk) :: w_d, cx, cz, offset

        call ops_init()
        b = tree_find(fld%tr, lev_d, ic_d, ir_d)
        if (b /= 0) then
            if (fld%tr%child(1, b) == 0) then
                out88 = reshape(fld%val(:, b), [nq, nq])
                return
            end if
        end if

        w_d = 0.5_rk**lev_d
        cx = (real(ic_d, rk) - 0.5_rk) * w_d
        cz = (real(ir_d, rk) - 0.5_rk) * w_d
        b = tree_leaf_at(fld%tr, cx, cz)
        lev_s = fld%tr%level(b)
        out88 = reshape(fld%val(:, b), [nq, nq])
        dlev = lev_d - lev_s
        if (dlev <= 0) return

        rx = (ic_d - 1) - (fld%tr%icol(b) - 1) * (2**dlev)
        rz = (ir_d - 1) - (fld%tr%irow(b) - 1) * (2**dlev)
        offset = out88(1,1)
        out88 = out88 - offset
        do k = dlev - 1, 0, -1
            if (ibits(rx, k, 1) == 0) then
                out88 = matmul(p_lo, out88)
            else
                out88 = matmul(p_hi, out88)
            end if
            if (ibits(rz, k, 1) == 0) then
                out88 = matmul(out88, p_lo_t)
            else
                out88 = matmul(out88, p_hi_t)
            end if
        end do
        out88 = out88 + offset
    end subroutine prolong_box_validated

    ! A lower-level merge may already have spent part of the error budget.
    ! Compare the final candidate on the original leaves, scaling every
    ! pointwise error by the width of the candidate, not its descendant.
    recursive logical function original_leaves_ok(fld, b, trial, width, budget) result(ok)
        type(pfield), intent(in) :: fld
        integer, intent(in) :: b
        real(rk), intent(in) :: trial(nq,nq), width, budget
        real(rk) :: children(nq,nq,4)
        integer :: c
        ok = .false.
        if (.not. all(ieee_is_finite(trial))) return
        if (fld%tr%child(1,b) == 0) then
            ok = width * maxval(abs(reshape(trial,[np]) - fld%val(:,b))) <= budget
            return
        end if
        call prolong_to_children(trial,children)
        do c = 1, 4
            if (.not. original_leaves_ok(fld,fld%tr%child(c,b),children(:,:,c),width,budget)) return
        end do
        ok = .true.
    end function original_leaves_ok

    ! Bottom-up 2:1-preserving coarsening on a balanced pfield.
    subroutine field_coarsen(fld_in, tol, min_lev, fld_out, status, periodic_z)
        type(pfield), intent(in) :: fld_in
        real(rk), intent(in) :: tol
        integer, intent(in) :: min_lev
        type(pfield), intent(out) :: fld_out
        integer, intent(out) :: status
        logical, optional, intent(in) :: periodic_z

        integer :: nb, max_lev, lev, b, c, id, k, n2_c, ic, ir, ic1, ir1, dx, dz, b1, io
        logical, allocatable :: active(:), is_leaf(:)
        integer, allocatable :: new_id(:)
        real(rk), allocatable :: work(:,:)
        real(rk) :: ref_l2, ref_linf, cx, cz, w, err_b, err_inf
        real(rk) :: vp(nq, nq), vc_in(nq, nq, 4), vc_prol(nq, nq, 4)
        logical :: can_merge, wrap_z

        call ops_init()
        wrap_z = .false.
        if (present(periodic_z)) wrap_z = periodic_z
        status = 1
        if (.not. ieee_is_finite(tol)) return
        if (tol < 0._rk .or. min_lev < 0 .or. min_lev > 20) return
        if (.not. field_valid(fld_in,wrap_z)) return
        status = 0
        nb = fld_in%tr%nbox
        max_lev = tree_max_level(fld_in%tr)
        if (tol <= 0.0_rk .or. max_lev <= min_lev) then
            fld_out = fld_in
            return
        end if

        allocate(active(nb), is_leaf(nb), work(np, nb), stat=io)
        if (io /= 0) then
            status = 2
            return
        end if
        active = .true.
        is_leaf = (fld_in%tr%child(1, 1:nb) == 0)
        work = fld_in%val(:, 1:nb)
        call tree_norms(fld_in%tr, work, ref_l2, ref_linf)
        if (.not. ieee_is_finite(ref_l2)) then
            status = 1
            return
        end if
        ref_l2 = max(ref_l2, 1.0e-14_rk)

        do lev = max_lev - 1, max(0, min_lev), -1
            n2_c = 2**(lev + 1)
            do b = 1, nb
                if (.not. active(b)) cycle
                if (fld_in%tr%level(b) /= lev .or. is_leaf(b)) cycle
                can_merge = .true.
                do c = 1, 4
                    id = fld_in%tr%child(c, b)
                    if (.not. (active(id) .and. is_leaf(id))) then
                        can_merge = .false.
                        exit
                    end if
                end do
                if (.not. can_merge) cycle

                ! Check 2:1 balance perimeter at level lev+1 around box b's 2x2 children.
                ic = fld_in%tr%icol(b)
                ir = fld_in%tr%irow(b)
                outer: do dz = -1, 2
                    ir1 = 2 * ir - 1 + dz
                    if (wrap_z) ir1 = modulo(ir1 - 1, n2_c) + 1
                    if (ir1 < 1 .or. ir1 > n2_c) cycle
                    do dx = -1, 2
                        if (dx >= 0 .and. dx <= 1 .and. dz >= 0 .and. dz <= 1) cycle
                        ic1 = modulo(2 * ic - 1 + dx - 1, n2_c) + 1
                        b1 = tree_find(fld_in%tr, lev + 1, ic1, ir1)
                        if (b1 /= 0) then
                            if (active(b1) .and. (.not. is_leaf(b1))) then
                                can_merge = .false.
                                exit outer
                            end if
                        end if
                    end do
                end do outer
                if (.not. can_merge) cycle

                do c = 1, 4
                    id = fld_in%tr%child(c, b)
                    vc_in(:, :, c) = reshape(work(:, id), [nq, nq])
                end do
                call restrict_from_children(vc_in, vp)
                call prolong_to_children(vp, vc_prol)
                call box_geom(fld_in%tr, b, cx, cz, w)
                err_b = box_l2_diff(vc_prol, vc_in, w)
                err_inf = w * maxval(abs(vc_prol - vc_in))
                if (.not. all(ieee_is_finite(vc_prol))) cycle
                if (max(err_b, err_inf) <= tol * ref_l2) then
                    do c = 1, 4
                        id = fld_in%tr%child(c,b)
                        if (fld_in%tr%child(1,id) == 0) cycle
                        can_merge = original_leaves_ok(fld_in,id,vc_prol(:,:,c),w,tol*ref_l2)
                        if (.not. can_merge) exit
                    end do
                    if (.not. can_merge) cycle
                    work(:, b) = reshape(vp, [np])
                    is_leaf(b) = .true.
                    do c = 1, 4
                        active(fld_in%tr%child(c, b)) = .false.
                    end do
                end if
            end do
        end do

        if (all(active)) then
            fld_out = fld_in
            return
        end if

        ! Compact active boxes into a clean qtree via BFS.
        call tree_new(fld_out%tr, count(active), status=io)
        if (io /= 0) then
            status = 2
            return
        end if
        allocate(new_id(nb), stat=io)
        if (io /= 0) then
            status = 2
            return
        end if
        new_id = 0
        new_id(1) = 1
        do lev = 0, max_lev
            do b = 1, nb
                if (.not. active(b)) cycle
                if (fld_in%tr%level(b) /= lev) cycle
                k = new_id(b)
                if (k == 0) then
                    status = 3
                    return
                end if
                if (.not. is_leaf(b)) then
                    call tree_split(fld_out%tr, k)
                    do c = 1, 4
                        new_id(fld_in%tr%child(c, b)) = fld_out%tr%child(c, k)
                    end do
                end if
            end do
        end do

        allocate(fld_out%val(np, fld_out%tr%nbox), stat=io)
        if (io /= 0) then
            status = 2
            return
        end if
        fld_out%val = 0.0_rk
        do b = 1, nb
            if (active(b) .and. is_leaf(b)) then
                fld_out%val(:, new_id(b)) = work(:, b)
            end if
        end do
        if (.not. tree_valid(fld_out%tr, periodic_z)) status = 3
    end subroutine field_coarsen

    ! Exact linear combination out_fld = sum_{r=1}^n weights(r) * fields(r)
    ! on the balanced finest common refinement, optionally followed by coarsening.
    subroutine field_lincomb(n, weights, fields, tol_coarsen, min_lev, max_boxes, &
        do_coarsen, out_fld, status, periodic_z)
        integer, intent(in) :: n, min_lev, max_boxes
        real(rk), intent(in) :: weights(:), tol_coarsen
        type(pfield), intent(in) :: fields(:)
        logical, intent(in) :: do_coarsen
        type(pfield), intent(out) :: out_fld
        integer, intent(out) :: status
        logical, optional, intent(in) :: periodic_z

        type(pfield) :: union_fld
        integer :: b, r, br, lev, ic, ir, cap0, nb0, io
        logical :: need_split, ok_bal, same_tree
        real(rk) :: acc(nq, nq), part(nq, nq), acc_vec(np)

        call ops_init()
        status = 1
        if (n < 1 .or. n > size(weights) .or. n > size(fields)) return
        if (min_lev < 0 .or. min_lev > 20 .or. max_boxes < 5 .or. max_boxes > tree_capacity_limit) return
        if (.not. all(ieee_is_finite(weights(:n))) .or. .not. ieee_is_finite(tol_coarsen)) return
        if (tol_coarsen < 0._rk) return
        do r = 1, n
            if (.not. field_valid(fields(r),periodic_z)) return
            if (fields(r)%tr%nbox > max_boxes) then
                status = 2
                return
            end if
        end do

        nb0 = fields(1)%tr%nbox
        same_tree = (nb0 >= 1 .and. nb0 <= max_boxes)
        if (same_tree) then
            do r = 2, n
                if (fields(r)%tr%nbox /= nb0) then
                    same_tree = .false.
                    exit
                end if
                if (any(fields(r)%tr%level(1:nb0) /= fields(1)%tr%level(1:nb0)) .or. &
                    any(fields(r)%tr%icol(1:nb0) /= fields(1)%tr%icol(1:nb0)) .or. &
                    any(fields(r)%tr%irow(1:nb0) /= fields(1)%tr%irow(1:nb0)) .or. &
                    any((fields(r)%tr%child(1, 1:nb0) == 0) .neqv. &
                        (fields(1)%tr%child(1, 1:nb0) == 0))) then
                    same_tree = .false.
                    exit
                end if
            end do
        end if

        if (same_tree) then
            union_fld%tr = fields(1)%tr
            union_fld%tr%hard_cap = max_boxes
            call tree_balance_safe(union_fld%tr, max_boxes, ok_bal, periodic_z)
            if (.not. ok_bal) then
                status = 2
                return
            end if
            if (union_fld%tr%nbox == nb0) then
                if (.not. tree_valid(union_fld%tr, periodic_z)) then
                    status = 3
                    return
                end if
                allocate(union_fld%val(np, nb0), stat=io)
                if (io /= 0) then
                    status = 2
                    return
                end if
                union_fld%val = 0.0_rk
                do b = 1, nb0
                    if (union_fld%tr%child(1, b) /= 0) cycle
                    acc_vec = 0.0_rk
                    do r = 1, n
                        if (.not. (abs(weights(r)) > 0.0_rk)) cycle
                        acc_vec = acc_vec + weights(r) * fields(r)%val(:, b)
                    end do
                    union_fld%val(:, b) = acc_vec
                    if (.not. all(ieee_is_finite(acc_vec))) then
                        status = 1
                        return
                    end if
                end do
                if (do_coarsen .and. tol_coarsen > 0.0_rk) then
                    call field_coarsen(union_fld, tol_coarsen, min_lev, out_fld, status, periodic_z)
                else
                    out_fld = union_fld
                    status = 0
                end if
                return
            end if
        end if

        cap0 = 1
        do r = 1, n
            cap0 = max(cap0, fields(r)%tr%nbox)
        end do
        cap0 = min(max_boxes, max(cap0 + 64, 64))
        call tree_new(union_fld%tr, cap0, status=io)
        if (io /= 0) then
            status = 2
            return
        end if
        union_fld%tr%hard_cap = max_boxes

        b = 1
        do while (b <= union_fld%tr%nbox)
            lev = union_fld%tr%level(b)
            ic = union_fld%tr%icol(b)
            ir = union_fld%tr%irow(b)
            need_split = .false.
            do r = 1, n
                br = tree_find(fields(r)%tr, lev, ic, ir)
                if (br /= 0) then
                    if (fields(r)%tr%child(1, br) /= 0) then
                        need_split = .true.
                        exit
                    end if
                end if
            end do
            if (need_split) then
                if (union_fld%tr%nbox + 4 > max_boxes) then
                    status = 2
                    return
                end if
                call tree_split(union_fld%tr, b)
            end if
            b = b + 1
        end do

        call tree_balance_safe(union_fld%tr, max_boxes, ok_bal, periodic_z)
        if (.not. ok_bal) then
            status = 2
            return
        end if
        if (.not. tree_valid(union_fld%tr, periodic_z)) then
            status = 3
            return
        end if

        allocate(union_fld%val(np, union_fld%tr%nbox), stat=io)
        if (io /= 0) then
            status = 2
            return
        end if
        union_fld%val = 0.0_rk
        do b = 1, union_fld%tr%nbox
            if (union_fld%tr%child(1, b) /= 0) cycle
            lev = union_fld%tr%level(b)
            ic = union_fld%tr%icol(b)
            ir = union_fld%tr%irow(b)
            acc = 0.0_rk
            do r = 1, n
                if (.not. (abs(weights(r)) > 0.0_rk)) cycle
                call prolong_box_validated(fields(r), lev, ic, ir, part)
                acc = acc + weights(r) * part
            end do
            union_fld%val(:, b) = reshape(acc, [np])
            if (.not. all(ieee_is_finite(union_fld%val(:, b)))) then
                status = 1
                return
            end if
        end do

        if (do_coarsen .and. tol_coarsen > 0.0_rk) then
            call field_coarsen(union_fld, tol_coarsen, min_lev, out_fld, status, periodic_z)
        else
            out_fld = union_fld
            status = 0
        end if
    end subroutine field_lincomb

    real(rk) function field_eval_pt(fld, x, z) result(u)
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: x, z
        u = ieee_value(0._rk,ieee_quiet_nan)
        if (.not. all(ieee_is_finite([x,z]))) return
        if (.not. field_valid(fld)) return
        call ops_init()
        u = eval_point_validated(fld,x,z)
    end function field_eval_pt

    real(rk) function eval_point_validated(fld, x, z) result(u)
        type(pfield), intent(in) :: fld
        real(rk), intent(in) :: x, z
        integer :: b
        real(rk) :: cx, cz, w, mx(1, nq), mz(1, nq), v(nq, nq), xw, zw
        xw = modulo(x, 1.0_rk)
        if (xw < 0.0_rk .or. xw >= 1.0_rk) xw = 0.0_rk
        zw = min(1.0_rk, max(0.0_rk, z))
        b = tree_leaf_at(fld%tr, xw, zw)
        call box_geom(fld%tr, b, cx, cz, w)
        call interp_matrix([2.0_rk * (xw - cx) / w], mx)
        call interp_matrix([2.0_rk * (zw - cz) / w], mz)
        v = reshape(fld%val(:, b), [nq, nq])
        u = v(1,1) + dot_product(mx(1,:), matmul(v-v(1,1), mz(1,:)))
    end function eval_point_validated

    ! Compute sampled L_inf, L_2 error vs exact space_time_fun, plus wall & seam residuals.
    subroutine field_error_grid(fld, f_ex, t, nx, nz, err_linf, err_l2, wall_res, seam_res)
        type(pfield), intent(in) :: fld
        procedure(space_time_fun) :: f_ex
        real(rk), intent(in) :: t
        integer, intent(in) :: nx, nz
        real(rk), intent(out) :: err_linf, err_l2, wall_res, seam_res

        integer :: ix, iz, b
        real(rk) :: x, z, u_num, u_ex, diff, acc_l2, cx, cz, w
        real(rk) :: mz_lo(1, nq), mz_hi(1, nq), mx_lo(1, nq), mx_hi(1, nq), v(nq, nq)
        real(rk) :: seam_lo, seam_hi

        call ops_init()
        err_linf = ieee_value(0._rk,ieee_quiet_nan)
        err_l2 = err_linf
        wall_res = err_linf
        seam_res = err_linf
        if (nx < 1 .or. nz < 1 .or. .not. ieee_is_finite(t)) return
        if (.not. field_valid(fld)) return
        err_linf = 0.0_rk
        acc_l2 = 0.0_rk
        do iz = 1, nz
            z = (real(iz, rk) - 0.5_rk) / real(nz, rk)
            do ix = 1, nx
                x = (real(ix, rk) - 0.5_rk) / real(nx, rk)
                u_num = eval_point_validated(fld, x, z)
                u_ex = f_ex(x, z, t)
                if (.not. all(ieee_is_finite([u_num,u_ex]))) then
                    err_linf = err_l2
                    return
                end if
                diff = abs(u_num - u_ex)
                err_linf = max(err_linf, diff)
                acc_l2 = acc_l2 + diff * diff
            end do
        end do
        err_l2 = sqrt(acc_l2 / (real(nx,rk)*real(nz,rk)))

        ! Exact polynomial trace residuals at walls z=0,1 and periodic seam x=0,1.
        call interp_matrix([-1.0_rk], mz_lo)
        call interp_matrix([1.0_rk], mz_hi)
        call interp_matrix([-1.0_rk], mx_lo)
        call interp_matrix([1.0_rk], mx_hi)

        wall_res = 0.0_rk
        do b = 1, fld%tr%nbox
            if (fld%tr%child(1, b) /= 0) cycle
            v = reshape(fld%val(:, b), [nq, nq])
            if (fld%tr%irow(b) == 1) then
                wall_res = max(wall_res, maxval(abs(matmul(v, mz_lo(1, :)))))
            end if
            if (fld%tr%irow(b) == 2**fld%tr%level(b)) then
                wall_res = max(wall_res, maxval(abs(matmul(v, mz_hi(1, :)))))
            end if
        end do

        seam_res = 0.0_rk
        do iz = 1, nz
            z = (real(iz, rk) - 0.5_rk) / real(nz, rk)
            b = tree_leaf_at(fld%tr, 1.0e-15_rk, z)
            call box_geom(fld%tr, b, cx, cz, w)
            call interp_matrix([2.0_rk * (z - cz) / w], mz_lo)
            v = reshape(fld%val(:, b), [nq, nq])
            seam_lo = dot_product(mx_lo(1, :), matmul(v, mz_lo(1, :)))

            b = tree_leaf_at(fld%tr, 1.0_rk - 1.0e-15_rk, z)
            call box_geom(fld%tr, b, cx, cz, w)
            call interp_matrix([2.0_rk * (z - cz) / w], mz_hi)
            v = reshape(fld%val(:, b), [nq, nq])
            seam_hi = dot_product(mx_hi(1, :), matmul(v, mz_hi(1, :)))
            seam_res = max(seam_res, abs(seam_lo - seam_hi))
        end do
    end subroutine field_error_grid

end module forced_tree_ops
