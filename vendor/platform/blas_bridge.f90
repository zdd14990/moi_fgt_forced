! Project symbol bridge to the reference BLAS already shipped by the advisor.
subroutine dgemm(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
  implicit none
  character :: ta,tb
  integer :: m,n,k,lda,ldb,ldc
  double precision :: alpha,beta,a(lda,*),b(ldb,*),c(ldc,*)
  call dgemm_f77(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
end subroutine
subroutine zgemm(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
  implicit none
  character :: ta,tb
  integer :: m,n,k,lda,ldb,ldc
  complex(kind=8) :: alpha,beta,a(lda,*),b(ldb,*),c(ldc,*)
  call zgemm_f77(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
end subroutine
