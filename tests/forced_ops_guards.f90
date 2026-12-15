! Standalone invariants for the low-level Forced interfaces.
program forced_ops_guards
    use ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use moi_cheb, only: rk, nq, np, snode, pi
    use forced_tree_ops
    use forced_wall_bl
    implicit none
    real(rk) :: p(nq,nq), v(nq,nq,4), ie(0:1)

    ! No explicit initialization. The wall table and the four transfer
    ! matrices must work on first use.
    p = -0.25_rk
    call prolong_to_children(p,v)
    if (any(v /= -0.25_rk)) error stop 'constant prolongation'
    call restrict_from_children(v,p)
    if (any(p /= -0.25_rk)) error stop 'constant restriction'
    call ierfc_vec(1,0._rk,ie)
    if (.not. all(ieee_is_finite(ie))) error stop 'ierfc first call'
    if (abs(ie(1)-1._rk/sqrt(pi)) > 1.e-14_rk) error stop 'ierfc initialization'
    call check_fields()
    call check_coarsening()
    call check_slices()
    call check_quadrature()
    print '(a)', 'FORCED_OPS_GUARDS_OK'
contains
    real(rk) function one(x,z,t)
        real(rk), intent(in) :: x,z,t
        one = 1._rk
    end function

    real(rk) function localized(x,z,t)
        real(rk), intent(in) :: x,z,t
        localized = exp(-1.e14_rk*((x-0.30271_rk)**2+(z-0.79183_rk)**2))
    end function

    subroutine check_fields()
        type(pfield) :: a,b,c
        logical :: missed
        integer :: st
        real(rk) :: probes(2,1)
        if (field_valid(a)) error stop 'unallocated field'
        if (ieee_is_finite(field_eval_pt(a,0._rk,0._rk))) error stop 'empty point read'
        call field_prolong_box(a,0,1,1,p,st)
        if (st == 0) error stop 'empty prolongation'
        call field_uniform(one,0._rk,1,a,st)
        if (st /= 0) error stop 'uniform field'
        if (field_valid(a,max_boxes=4)) error stop 'field capacity'
        b = a
        deallocate(b%val)
        allocate(b%val(np-1,b%tr%nbox),source=0._rk)
        call field_lincomb(2,[1._rk,0._rk],[a,b],0._rk,0,64,.false.,c,st)
        if (st == 0) error stop 'malformed zero-weight operand'
        b = a
        b%val(1,2) = ieee_value(0._rk,ieee_quiet_nan)
        call field_coarsen(b,1.e-4_rk,0,c,st)
        if (st == 0) error stop 'nonfinite leaf'
        probes(:,1) = [0.30271_rk,0.79183_rk]
        call field_build_adaptive(localized,0._rk,1.e-6_rk,0,5,1024,c,st,missed,probes=probes)
        if (st /= 0 .or. .not. missed .or. c%tr%nbox <= 1) error stop 'off-grid probe'
    end subroutine

    subroutine check_coarsening()
        type(pfield) :: a,b
        real(rk), parameter :: tol=1.e-5_rk
        real(rk) :: delta(nq)
        integer :: i,j,leaf,st
        call field_uniform(one,0._rk,2,a,st)
        if (st /= 0) error stop 'coarsening input'
        ! This perturbation vanishes at the four parent abscissae in the
        ! lower-left child. The first merge passes (width 1/2), but the root
        ! must still see the full 1.5*tol error against the original leaf.
        do i = 1,nq
            delta(i) = product(snode(i)-(2._rk*snode(1:4)+1._rk))
        end do
        delta = delta*(1.5_rk*tol/maxval(abs(delta)))
        leaf = a%tr%child(1,a%tr%child(1,1))
        do j = 1,nq
            a%val(1+(j-1)*nq:j*nq,leaf) = 1._rk+delta
        end do
        call field_coarsen(a,tol,0,b,st)
        if (st /= 0 .or. b%tr%nbox /= 5) error stop 'cumulative coarsening'
    end subroutine

    subroutine check_slices()
        type(bl_slice) :: sl(2),out
        type(bl_hist) :: hist
        real(rk), allocatable :: alpha(:,:,:,:)
        real(rk), parameter :: dt=1.e-19_rk
        logical :: found
        integer :: st,lx
        call bl_extract_slice_fun(one,dt,1._rk,dt,4,4,1,sl(1))
        if (.not. bl_slice_valid(sl(1))) error stop 'source slice'
        call bl_hist_insert(hist,sl(1),st)
        if (st /= 0) error stop 'history insert'
        call bl_hist_find_slice(hist,dt,1,4,found,out,1._rk,dt,.false.,one)
        if (.not. found) error stop 'matching cache key'
        call bl_hist_find_slice(hist,dt,1,4,found,out,1._rk,2*dt,.false.,one)
        if (found) error stop 'changed sampling window'
        call bl_hist_find_slice(hist,dt,1,4,found,out,1._rk,dt,.false.,localized)
        if (found) error stop 'changed callback'
        call bl_hist_find_slice(hist,dt,1,4,found,out,1._rk,dt,.true.,one)
        if (found) error stop 'changed source kind'
        sl(2) = sl(1)
        sl(2)%tau = 0._rk
        call bl_extrapolate_slice(2,sl,2*dt,out,st)
        if (st /= 0) error stop 'small-step extrapolation'
        if (any(out%c(:,0,:) /= 1._rk)) error stop 'constant extrapolation'
        call bl_compute_alpha(2,sl,2*dt,1._rk,dt,1,lx,alpha,status=st)
        if (st /= 0) error stop 'small-step divided differences'
        if (any(alpha(:,0,1,:) /= 0._rk)) error stop 'constant derivative'
        sl(2)%tau = dt
        call bl_compute_alpha(2,sl,2*dt,1._rk,dt,1,lx,alpha,status=st)
        if (st == 0 .or. allocated(alpha)) error stop 'repeated time'
        call bl_extrapolate_slice(2,sl,2*dt,out,st)
        if (st == 0 .or. allocated(out%c)) error stop 'repeated extrapolation node'
        call bl_extrapolate_slice(0,sl(:0),dt,out,st)
        if (st == 0) error stop 'empty history'
        call bl_compute_alpha(0,sl(:0),dt,1._rk,dt,1,lx,alpha,status=st)
        if (st == 0) error stop 'empty alpha'
        call bl_compute_alpha(1,sl,dt,1._rk,dt,BL_M_MAX+1,lx,alpha,status=st)
        if (st == 0) error stop 'excess order'
        hist%count = size(hist%sl)+1
        if (bl_hist_valid(hist)) error stop 'history bounds'
    end subroutine

    subroutine check_quadrature()
        type(pfield) :: a,b
        real(rk) :: alpha(nq,0:0,0:0,0:1),nodes(9)
        integer :: st
        nodes = 1._rk
        alpha = 0._rk
        if (ieee_is_finite(bl_moment_mu(5,2,0._rk,1._rk,1._rk))) error stop 'moment bounds'
        if (ieee_is_finite(bl_deficit_scalar(6,0,0._rk,1._rk,1._rk,1,nodes,nodes))) error stop 'deficit bounds'
        call field_uniform(one,0._rk,0,a,st)
        if (st /= 0) error stop 'correction input'
        call bl_apply_to_field(a,0,alpha,1._rk,1._rk,9,nodes,nodes,0,1.e-6_rk,0,4,512,.false.,.false.,b,st)
        if (st == 0) error stop 'fixed quadrature buffer'
        call bl_apply_to_field(a,0,alpha,1._rk,1._rk,2,nodes(:1),nodes,0,1.e-6_rk,0,4,512,.false.,.false.,b,st)
        if (st == 0) error stop 'short node array'
        call bl_apply_to_field(a,0,alpha,1._rk,1._rk,1,nodes,nodes,1,1.e-6_rk,0,4,512,.false.,.false.,b,st)
        if (st == 0) error stop 'short alpha'
    end subroutine
end program
