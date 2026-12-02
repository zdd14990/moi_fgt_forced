! 8-point Chebyshev (first kind, roots) utilities shared by FMM and FGT.
! Node ordering = advisor getxyclassical8 = advisor boxfgt(ipoly=1):
!   s_j = cos((17-2j)*pi/16), j=1..8, ascending on [-1,1];
!   leaf value index m = ix + 8*(iz-1)  (x fastest).
module moi_cheb
    use iso_fortran_env, only: real64, int64
    implicit none
    private
    integer, parameter, public :: rk = real64, ik8 = int64
    integer, parameter, public :: nq = 8, np = 64
    real(rk), parameter, public :: pi = 3.141592653589793238462643383279502884_rk
    real(rk), public, protected :: snode(nq)       ! nodes on [-1,1], ascending
    real(rk), public, protected :: fejer(nq)       ! Fejer-1 weights on [-1,1] (sum 2)
    real(rk), public, protected :: v2c(nq,nq)      ! coeff(k+1) = sum_j v2c(k+1,j) f(j)
    real(rk), public, protected :: c2v(nq,nq)      ! f(j) = sum_k c2v(j,k+1) coeff(k+1)
    logical, save :: ready = .false.
    public :: cheb_init, interp_matrix, coeffs2d, tail2d, eval_matrix_pts

contains

    subroutine cheb_init()
        integer :: j, k
        real(rk) :: th
        if (ready) return
        do j = 1, nq
            th = real(17-2*j, rk)*pi/16.0_rk
            snode(j) = cos(th)
            do k = 0, nq-1
                c2v(j,k+1) = cos(k*th)
                v2c(k+1,j) = 2.0_rk/nq*cos(k*th)
            end do
            v2c(1,j) = v2c(1,j)/2.0_rk
            fejer(j) = 1.0_rk
            do k = 1, nq/2
                fejer(j) = fejer(j) - 2.0_rk*cos(2*k*th)/real(4*k*k-1, rk)
            end do
            fejer(j) = fejer(j)*2.0_rk/nq
        end do
        ready = .true.
    end subroutine cheb_init

    ! Interpolation matrix from the 8 nodes to targets t(:) in [-1,1] (Chebyshev sums).
    subroutine interp_matrix(t, m)
        real(rk), intent(in) :: t(:)
        real(rk), intent(out) :: m(size(t), nq)
        real(rk) :: tk(0:nq-1)
        integer :: i, k
        if (.not. ready) call cheb_init()
        do i = 1, size(t)
            tk(0) = 1.0_rk
            tk(1) = t(i)
            do k = 2, nq-1
                tk(k) = 2.0_rk*t(i)*tk(k-1) - tk(k-2)
            end do
            m(i,:) = matmul(tk, v2c)
        end do
    end subroutine interp_matrix

    subroutine eval_matrix_pts(t, m)
        real(rk), intent(in) :: t(:)
        real(rk), intent(out) :: m(size(t), nq)
        call interp_matrix(t, m)
    end subroutine eval_matrix_pts

    ! 2D coefficients c(kx,kz) of leaf values v(64)
    subroutine coeffs2d(v, c)
        real(rk), intent(in) :: v(nq,nq)
        real(rk), intent(out) :: c(nq,nq)
        if (.not. ready) call cheb_init()
        c = matmul(v2c, matmul(v, transpose(v2c)))
    end subroutine coeffs2d

    ! Resolution indicator: sum of |c| over the highest two total degrees.
    real(rk) function tail2d(v) result(e)
        real(rk), intent(in) :: v(nq,nq)
        real(rk) :: c(nq,nq)
        integer :: i, j
        call coeffs2d(v, c)
        e = 0.0_rk
        do j = 1, nq
            do i = 1, nq
                if (i+j-2 >= nq-2) e = e + abs(c(i,j))
            end do
        end do
    end function tail2d

end module moi_cheb
