C     This file contains routines for handling plane wave expansions
c     used in the box fgt in general n dimensions, including tensor
c     product function values to plane wave expansions, plane wave
C     expansions to potential/gradient/hessian values at tensor grid
c     or arbritrary targets, and plane wave merge (mp to mp), split
c     (loc to loc), and translation (mp to loc).
c
c
c
C*********************************************************************C
c
c     convert function values on a tensor product grid in each leaf
c     box to the plane wave expansion
c
C*********************************************************************C
      subroutine gnd_tens_prod_to_pw(ndim,nd,n,fvals,npw,
     1    tab_poly2pw,pwexp)
C*********************************************************************C
c     This routine computes the plane wave expansion from
c     tenosr product function values in general n dimensions
c
c     INPUT:
c     ndim         dimension of underlying space
c     nd           vector length (for multiple RHS)
c     n            number of points on tensor grid along each dimension
c     fvals        function values at a tensor product grid
c     npw          number of plane waves along each dimension
c                  NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_poly2pw  precomputed table of 1D conversion factors
c                  (n,j) entry is: ws(j)*(D/2)* 
c                  int_{-1}^1 P_n(x)exp(- i ts(j)Dx/(2 \sqrt{delta}))dx
c                  where D is box dimension at current level in
c                  tree hierarchy.
c     OUTPUT:
c     pwexp        plane wave expansion
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 fvals(nd,n**ndim)
      complex *16 tab_poly2pw(n,npw)
      complex *16 pwexp(((npw+1)/2)*npw**(ndim-1),nd)

      if (ndim.eq.1) then
         call g1d_tens_prod_to_pw(nd,n,fvals,npw,tab_poly2pw,pwexp)
      elseif (ndim.eq.2) then
         call g2d_tens_prod_to_pw(nd,n,fvals,npw,tab_poly2pw,pwexp)
      elseif (ndim.eq.3) then
         call g3d_tens_prod_to_pw(nd,n,fvals,npw,tab_poly2pw,pwexp)
      endif
      return
      end subroutine
c
c
C*********************************************************************C
      subroutine g1d_tens_prod_to_pw(nd,n,fvals,npw,tab_poly2pw,pwexp)
C*********************************************************************C
c     This routine computes the plane wave expansion from
c     function values on a tensor product grid (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        dimension of coeff array
c     fvals    function values on tensor product grid
c     npw      number of plane waves
c                 NOTE 1D convention is pwexp(((npw+1)/2))
c     tab_poly2pw  precomputed table of 1D conversion factors
c                 (n,j) entry is: ws(j)*(D/2)* 
c                 int_{-1}^1 P_n(x)exp(- i ts(j)Dx/(2 \sqrt{delta}))dx
c                 where D is box dimension at current level in
c                 tree hierarchy.
c     OUTPUT:
c     pwexp    plane wave expansion
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 fvals(nd,n)
      complex *16 tab_poly2pw(n,npw)
      complex *16 pwexp(((npw+1)/2),nd),cd
c
      do ind = 1,nd
         do k1 = 1,((npw+1)/2)
            cd = 0.0d0
            do m1 = 1,n
               cd = cd+tab_poly2pw(m1,k1)*fvals(ind,m1)
            enddo
            pwexp(k1,ind) = cd
         enddo
      enddo
      
      return
      end subroutine
c
c
c
c
c
c
c
C*********************************************************************C
      subroutine g2d_tens_prod_to_pw(nd,n,fvals,npw,tab_poly2pw,pwexp)
C*********************************************************************C
c     This routine computes the plane wave expansion from
c     function values on a tensor product grid (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        dimension of coeff array
c     fvals    function values on tensor grid
c     npw      number of plane waves
c                 NOTE 2D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_poly2pw  precomputed table of 1D conversion factors
c                 (n,j) entry is: ws(j)*(D/2)* 
c                 int_{-1}^1 P_n(x)exp(- i ts(j)Dx/(2 \sqrt{delta}))dx
c                 where D is box dimension at current level in
c                 tree hierarchy.
c     OUTPUT:
c     pwexp    plane wave expansion
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 fvals(nd,n,n)
      complex *16 tab_poly2pw(n,npw)
      complex *16 pwexp(npw,((npw+1)/2),nd)
      complex *16 ff(nd,n,((npw+1)/2)),cd,cdv(nd),tb,z1,z2,z3,z4
c
      if (nd.eq.1) then
         do m1 = 1,n
            do k2 = 1,((npw+1)/2)
               cd = 0.0d0
               do m2 = 1,n
                  cd = cd+tab_poly2pw(m2,k2)*fvals(1,m1,m2)
               enddo
               ff(1,m1,k2) = cd
            enddo
         enddo
         do k2 = 1,((npw+1)/2)
            do k1 = 1,npw
               cd = 0.0d0
               do m1 = 1,n
                  cd = cd+tab_poly2pw(m1,k1)*ff(1,m1,k2)
               enddo
               pwexp(k1,k2,1) = cd
            enddo
         enddo
      elseif (nd.eq.2) then
         do k2 = 1,((npw+1)/2)
            do m1 = 1,n
               z1 = 0.0d0
               z2 = 0.0d0
               do m2 = 1,n
                  tb = tab_poly2pw(m2,k2)
                  z1 = z1+tb*fvals(1,m1,m2)
                  z2 = z2+tb*fvals(2,m1,m2)
               enddo
               ff(1,m1,k2) = z1
               ff(2,m1,k2) = z2
            enddo
         enddo
         do k2 = 1,((npw+1)/2)
            do k1 = 1,npw
               z1 = 0.0d0
               z2 = 0.0d0
               do m1 = 1,n
                  tb = tab_poly2pw(m1,k1)
                  z1 = z1+tb*ff(1,m1,k2)
                  z2 = z2+tb*ff(2,m1,k2)
               enddo
               pwexp(k1,k2,1) = z1
               pwexp(k1,k2,2) = z2
            enddo
         enddo
      elseif (nd.eq.4) then
         do k2 = 1,((npw+1)/2)
            do m1 = 1,n
               z1 = 0.0d0
               z2 = 0.0d0
               z3 = 0.0d0
               z4 = 0.0d0
               do m2 = 1,n
                  tb = tab_poly2pw(m2,k2)
                  z1 = z1+tb*fvals(1,m1,m2)
                  z2 = z2+tb*fvals(2,m1,m2)
                  z3 = z3+tb*fvals(3,m1,m2)
                  z4 = z4+tb*fvals(4,m1,m2)
               enddo
               ff(1,m1,k2) = z1
               ff(2,m1,k2) = z2
               ff(3,m1,k2) = z3
               ff(4,m1,k2) = z4
            enddo
         enddo
         do k2 = 1,((npw+1)/2)
            do k1 = 1,npw
               z1 = 0.0d0
               z2 = 0.0d0
               z3 = 0.0d0
               z4 = 0.0d0
               do m1 = 1,n
                  tb = tab_poly2pw(m1,k1)
                  z1 = z1+tb*ff(1,m1,k2)
                  z2 = z2+tb*ff(2,m1,k2)
                  z3 = z3+tb*ff(3,m1,k2)
                  z4 = z4+tb*ff(4,m1,k2)
               enddo
               pwexp(k1,k2,1) = z1
               pwexp(k1,k2,2) = z2
               pwexp(k1,k2,3) = z3
               pwexp(k1,k2,4) = z4
            enddo
         enddo
      else
         do k2 = 1,((npw+1)/2)
            do m1 = 1,n
               do ind = 1,nd
                  cdv(ind) = 0.0d0
               enddo
               do m2 = 1,n
                  tb = tab_poly2pw(m2,k2)
                  do ind = 1,nd
                     cdv(ind) = cdv(ind)+tb*fvals(ind,m1,m2)
                  enddo
               enddo
               do ind = 1,nd
                  ff(ind,m1,k2) = cdv(ind)
               enddo
            enddo
         enddo
         do k2 = 1,((npw+1)/2)
            do k1 = 1,npw
               do ind = 1,nd
                  cdv(ind) = 0.0d0
               enddo
               do m1 = 1,n
                  tb = tab_poly2pw(m1,k1)
                  do ind = 1,nd
                     cdv(ind) = cdv(ind)+tb*ff(ind,m1,k2)
                  enddo
               enddo
               do ind = 1,nd
                  pwexp(k1,k2,ind) = cdv(ind)
               enddo
            enddo
         enddo
      endif
      
      return
      end subroutine
c
c
c
c
C*********************************************************************C
      subroutine g3d_tens_prod_to_pw_old(nd,n,fvals,npw,
     1    tab_poly2pw,pwexp)
C*********************************************************************C
c     This routine computes the plane wave expansion from
c     tenosr product function values.
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        dimension of coeff array
c     fvals    function values at Legendre tensor product grid
c
c     npw      number of plane waves
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_poly2pw  precomputed table of 1D conversion factors
c                 (n,j) entry is: ws(j)*(D/2)* 
c                 int_{-1}^1 P_n(x)exp(- i ts(j)Dx/(2 \sqrt{delta}))dx
c                 where D is box dimension at current level in
c                 tree hierarchy.
c     OUTPUT:
c     pwexp    plane wave expansion
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 fvals(nd,n,n,n)
      complex *16 tab_poly2pw(n,npw)
      complex *16 pwexp(npw,npw,((npw+1)/2),nd)

      complex *16 ff(n,n,((npw+1)/2))
      complex *16 ff2(n,npw,((npw+1)/2))
      complex *16 cd
c
      do ind = 1,nd
         do k3 = 1,((npw+1)/2)
         do m2 = 1,n
         do m1 = 1,n
            cd = 0.0d0
            do m3 = 1,n
               cd = cd+tab_poly2pw(m3,k3)*fvals(ind,m1,m2,m3)
            enddo
            ff(m1,m2,k3) = cd
         enddo
         enddo
         enddo
c
         do k3 = 1,((npw+1)/2)
         do k2 = 1,npw
         do m1 = 1,n
            cd = 0.0d0
            do m2 = 1,n
               cd = cd+tab_poly2pw(m2,k2)*ff(m1,m2,k3)
            enddo
            ff2(m1,k2,k3) = cd
         enddo
         enddo
         enddo
c
         do k3 = 1,((npw+1)/2)
         do k2 = 1,npw
         do k1 = 1,npw
            cd = 0.0d0
            do m1 = 1,n
               cd = cd+tab_poly2pw(m1,k1)*ff2(m1,k2,k3)
            enddo
            pwexp(k1,k2,k3,ind) = cd
         enddo
         enddo
         enddo
c
      enddo
      
      return
      end subroutine
c
c
c
c
c
C*********************************************************************C
      subroutine g3d_tens_prod_to_pw(nd,n,fvals,npw,
     1    tab_poly2pw,pwexp)
C*********************************************************************C
c     This routine computes the plane wave expansion from
c     tenosr product function values.
c     calls zgemv to compute the matrix-vector product
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        dimension of coeff array
c     fvals    function values at Legendre tensor product grid
c
c     npw      number of plane waves
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_poly2pw  precomputed table of 1D conversion factors
c                 (n,j) entry is: ws(j)*(D/2)* 
c                 int_{-1}^1 P_n(x)exp(- i ts(j)Dx/(2 \sqrt{delta}))dx
c                 where D is box dimension at current level in
c                 tree hierarchy.
c     OUTPUT:
c     pwexp    plane wave expansion
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 fvals(nd,n,n,n)
      complex *16 tab_poly2pw(n,npw)
      complex *16 pwexp(npw,npw,((npw+1)/2),nd)

      complex *16 ff(n,n,((npw+1)/2))
      complex *16 fft(n,((npw+1)/2),n)
      complex *16 ff2(npw,((npw+1)/2),n)
      complex *16 cd
      complex *16 alpha,beta
c
      complex *16 cfvals(n,n,n)

      alpha=1.0d0
      beta=0.0d0
      do ind = 1,nd
         do m3=1,n
         do m2=1,n
         do m1=1,n
            cfvals(m1,m2,m3)=fvals(ind,m1,m2,m3)
         enddo
         enddo
         enddo
c        transform in z
         call zgemm('n','n',n*n,((npw+1)/2),n,alpha,cfvals,n*n,
     1       tab_poly2pw,n,beta,ff,n*n)
c
         do m1 = 1,n
         do k3 = 1,((npw+1)/2)
         do m2 = 1,n
            fft(m2,k3,m1) = ff(m1,m2,k3)
         enddo
         enddo
         enddo
c        transform in y
         call zgemm('t','n',npw,((npw+1)/2)*n,n,alpha,
     1       tab_poly2pw,n,fft,n,
     2       beta,ff2,npw)
c        transform in x
         call zgemm('t','t',npw,((npw+1)/2)*npw,n,alpha,
     1       tab_poly2pw,n,ff2,npw*((npw+1)/2),
     2       beta,pwexp(1,1,1,ind),npw)
c     
      enddo
      
      return
      end subroutine
c
c
c
c
c
c*******************************************************************************
c
c     Plane-wave expansion to potential+gradient+hessian
c     
C*********************************************************************C
      subroutine gnd_pw2pgh(ndim,nd,n,npw,pwexp,tab_pw2pot,
     1           tab_pw2der,tab_pw2dxx,ifpgh,pot,grad,hess)
C*********************************************************************C
c     This routine computes the potential, gradient, and hessian on a tensor 
c     grid from the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     ndim     dimension of underlying space
c     nd       vector length (for multiple RHS)
c     n        number of Legendre nodes
c     npw      number of plane wave expansion along each dimension
c     pwexp    plane wave expansion
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion for potential evaluation
c     tab_pw2der  precomputed table of 1D conversion for gradient evaluation
c     tab_pw2dxx  precomputed table of 1D conversion for hessian evaluation
c
c     ifpgh: 1 -> pot only
c            2 -> pot+grad
c            3 -> pot+grad+hessian
c
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c     grad     gradient values on the tensor grid
c     hess     hessian values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      complex *16 pwexp(((npw+1)/2)*npw**(ndim-1),nd)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tab_pw2der(npw,n)
      complex *16 tab_pw2dxx(npw,n)
      real *8 pot(nd,n**ndim)
      real *8 grad(nd,ndim,n**ndim)
      real *8 hess(nd,ndim*(ndim+1)/2,n**ndim)
c
      if (ifpgh.eq.1) then
        if (ndim.eq.1) then
          call g1d_pw2pot(nd,n,npw,pwexp,tab_pw2pot,pot)
        elseif (ndim.eq.2) then
          call g2d_pw2pot(nd,n,npw,pwexp,tab_pw2pot,pot)
        elseif (ndim.eq.3) then
          call g3d_pw2pot(nd,n,npw,pwexp,tab_pw2pot,pot)
        endif
      elseif (ifpgh.eq.2) then
        if (ndim.eq.1) then
          call g1d_pw2pg(nd,n,npw,pwexp,tab_pw2pot,tab_pw2der,pot,grad)
        elseif (ndim.eq.2) then
          call g2d_pw2pg(nd,n,npw,pwexp,tab_pw2pot,tab_pw2der,pot,grad)
        elseif (ndim.eq.3) then
          call g3d_pw2pg(nd,n,npw,pwexp,tab_pw2pot,tab_pw2der,pot,grad)
        endif
      elseif (ifpgh.eq.3) then
        if (ndim.eq.1) then
          call g1d_pw2pgh(nd,n,npw,pwexp,tab_pw2pot,tab_pw2der,
     1         tab_pw2dxx,pot,grad,hess)
        elseif (ndim.eq.2) then
          call g2d_pw2pgh(nd,n,npw,pwexp,tab_pw2pot,tab_pw2der,
     1         tab_pw2dxx,pot,grad,hess)
        elseif (ndim.eq.3) then
          call g3d_pw2pgh(nd,n,npw,pwexp,tab_pw2pot,tab_pw2der,
     1         tab_pw2dxx,pot,grad,hess)
        endif
      endif
      
      return
      end subroutine
c
c
c
c************************************************************************
c
c     1d pw2pot,pg,pgh
c
c*************************************************************************
      subroutine g1d_pw2pot(nd,n,npw,pwexp,tab_pw2pot,pot)
C*********************************************************************C
c     This routine computes the potential on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 1D convention is pwexp(((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 pot(nd,n)
      complex *16 tab_pw2pot(npw,n)
      complex *16 pwexp(((npw+1)/2),nd),cd
c
      npw2=npw/2
      
      do ind = 1,nd
         do k1 = 1,n
            cd=0.0d0
            do m1 = 1,npw2
               cd = cd+tab_pw2pot(m1,k1)*pwexp(m1,ind)
            enddo
c     when npw is an odd number, zero frequency needs special treatment
            m1=((npw+1)/2)
            if (m1.gt.npw2) then
               cd = cd+tab_pw2pot(m1,k1)*pwexp(m1,ind)/2
            endif
            pot(ind,k1) = pot(ind,k1)+dreal(cd)*2
         enddo
      enddo
c
      return
      end subroutine
c      
c      
c      
cC*********************************************************************C
      subroutine g1d_pw2pg(nd,n,npw,pwexp,tab_pw2pot,
     1           tab_pw2der,pot,grad)
C*********************************************************************C
c     This routine computes the potential and gradient on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 2D convention is pwexp(npw,(npw+1)/2)
c     tab_pw2pot    precomputed table of 1D conversion 
c     tab_pw2der  precomputed table of deriv of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c     grad     grad values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 pot(nd,n)
      real *8 grad(nd,n)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tab_pw2der(npw,n)
      complex *16 pwexp(((npw+1)/2),nd),cd,cdx
c
      npw2=npw/2
      
      do ind = 1,nd
         do k1 = 1,n
            cd=0.0d0
            cdx=0.0d0
            do m1 = 1,npw2
               cd  = cd  + tab_pw2pot(m1,k1)*pwexp(m1,ind)
               cdx = cdx + tab_pw2der(m1,k1)*pwexp(m1,ind)
            enddo
            
            m1=((npw+1)/2)
            if (m1.gt.npw2) then
               cd  = cd  + tab_pw2pot(m1,k1)*pwexp(m1,ind)/2
               cdx = cdx + tab_pw2der(m1,k1)*pwexp(m1,ind)/2
            endif
            pot(ind,k1)=pot(ind,k1)+dreal(cd)*2
            grad(ind,k1)=grad(ind,k1)+dreal(cdx)*2
         enddo
      enddo
c
      return
      end subroutine
c
c
c
c      
c      
c
c
C*********************************************************************C
      subroutine g1d_pw2pgh(nd,n,npw,pwexp,tab_pw2pot,
     1           tab_pw2der,tab_pw2dxx,pot,grad,hess)
C*********************************************************************C
c     This routine computes the potential and gradient on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c     tab_pw2pot    precomputed table of 1D conversion 
c     tab_pw2der  precomputed table of deriv of 1D conversion 
c     tab_pw2dxx  precomputed table of second deriv of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c     grad     grad values on the tensor grid
c     hess     hess values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 pot(nd,n)
      real *8 grad(nd,n)
      real *8 hess(nd,n)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tab_pw2der(npw,n)
      complex *16 tab_pw2dxx(npw,n)
      complex *16 pwexp(((npw+1)/2),nd),cd,cdx,cdxx
c
      npw2=npw/2
      do ind = 1,nd
         do k1 = 1,n
            cd=0.0d0
            cdx=0.0d0
            cdxx=0.0d0
            do m1 = 1,npw2
               cd   = cd   + tab_pw2pot(m1,k1)*pwexp(m1,ind)
               cdx  = cdx  + tab_pw2der(m1,k1)*pwexp(m1,ind)
               cdxx = cdxx + tab_pw2dxx(m1,k1)*pwexp(m1,ind)
            enddo
            m1=((npw+1)/2)
            if (m1.gt.npw2) then
               cd   = cd   + tab_pw2pot(m1,k1)*pwexp(m1,ind)/2
               cdx  = cdx  + tab_pw2der(m1,k1)*pwexp(m1,ind)/2
               cdxx = cdxx + tab_pw2dxx(m1,k1)*pwexp(m1,ind)/2
            endif
            pot(ind,k1)  = pot(ind,k1)  + dreal(cd)*2
            grad(ind,k1) = grad(ind,k1) + dreal(cdx)*2
            hess(ind,k1) = hess(ind,k1) + dreal(cdxx)*2
         enddo
      enddo
c
      return
      end subroutine
c
c
c
c
c
c************************************************************************
c
c     2d pw2pot,pg,pgh
c
C*********************************************************************C
      subroutine g2d_pw2pot(nd,n,npw,pwexp,tab_pw2pot,pot)
C*********************************************************************C
c     This routine computes the potential on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 2D convention is pwexp(npw,((npw+1)/2))
c     ff       complex workspace (n,((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 pot(nd,n,n)
      complex *16 tab_pw2pot(npw,n)
      complex *16 pwexp(npw,((npw+1)/2),nd),cd,tb,z1,z2,z3,z4
      complex *16 ff(((npw+1)/2),n),ff2(((npw+1)/2),n)
      complex *16 ff3(((npw+1)/2),n),ff4(((npw+1)/2),n)
c
      npw2=npw/2
      
      if (nd.eq.2) then
         do m2 = 1,((npw+1)/2)
         do k1 = 1,n
            z1=0.0d0
            z2=0.0d0
            do m1 = 1,npw
               tb = tab_pw2pot(m1,k1)
               z1 = z1+tb*pwexp(m1,m2,1)
               z2 = z2+tb*pwexp(m1,m2,2)
            enddo
            ff(m2,k1) = z1
            ff2(m2,k1) = z2
         enddo
         enddo
         do k2 = 1,n
         do k1 = 1,n
            z1 = 0.0d0
            z2 = 0.0d0
            do m2 = 1,npw2
               tb = tab_pw2pot(m2,k2)
               z1 = z1+tb*ff(m2,k1)
               z2 = z2+tb*ff2(m2,k1)
            enddo
            m2=((npw+1)/2)
            if (m2.gt.npw2) then
               tb = tab_pw2pot(m2,k2)
               z1 = z1+tb*ff(m2,k1)/2
               z2 = z2+tb*ff2(m2,k1)/2
            endif
            pot(1,k1,k2)=pot(1,k1,k2)+dreal(z1)*2
            pot(2,k1,k2)=pot(2,k1,k2)+dreal(z2)*2
         enddo
         enddo
         return
      elseif (nd.eq.4) then
         do m2 = 1,((npw+1)/2)
         do k1 = 1,n
            z1=0.0d0
            z2=0.0d0
            z3=0.0d0
            z4=0.0d0
            do m1 = 1,npw
               tb = tab_pw2pot(m1,k1)
               z1 = z1+tb*pwexp(m1,m2,1)
               z2 = z2+tb*pwexp(m1,m2,2)
               z3 = z3+tb*pwexp(m1,m2,3)
               z4 = z4+tb*pwexp(m1,m2,4)
            enddo
            ff(m2,k1) = z1
            ff2(m2,k1) = z2
            ff3(m2,k1) = z3
            ff4(m2,k1) = z4
         enddo
         enddo
         do k2 = 1,n
         do k1 = 1,n
            z1 = 0.0d0
            z2 = 0.0d0
            z3 = 0.0d0
            z4 = 0.0d0
            do m2 = 1,npw2
               tb = tab_pw2pot(m2,k2)
               z1 = z1+tb*ff(m2,k1)
               z2 = z2+tb*ff2(m2,k1)
               z3 = z3+tb*ff3(m2,k1)
               z4 = z4+tb*ff4(m2,k1)
            enddo
            m2=((npw+1)/2)
            if (m2.gt.npw2) then
               tb = tab_pw2pot(m2,k2)
               z1 = z1+tb*ff(m2,k1)/2
               z2 = z2+tb*ff2(m2,k1)/2
               z3 = z3+tb*ff3(m2,k1)/2
               z4 = z4+tb*ff4(m2,k1)/2
            endif
            pot(1,k1,k2)=pot(1,k1,k2)+dreal(z1)*2
            pot(2,k1,k2)=pot(2,k1,k2)+dreal(z2)*2
            pot(3,k1,k2)=pot(3,k1,k2)+dreal(z3)*2
            pot(4,k1,k2)=pot(4,k1,k2)+dreal(z4)*2
         enddo
         enddo
         return
      endif

      do ind = 1,nd
         do m2 = 1,((npw+1)/2)
         do k1 = 1,n
            cd=0.0d0
            do m1 = 1,npw
               cd = cd+tab_pw2pot(m1,k1)*pwexp(m1,m2,ind)
            enddo
            ff(m2,k1) = cd
         enddo
         enddo
c
         do k2 = 1,n
         do k1 = 1,n
            cd = 0.0d0
            do m2 = 1,npw2
               cd = cd+tab_pw2pot(m2,k2)*ff(m2,k1)
            enddo
            m2=((npw+1)/2)
            if (m2.gt.npw2) then
               cd = cd+tab_pw2pot(m2,k2)*ff(m2,k1)/2
            endif
            pot(ind,k1,k2)=pot(ind,k1,k2)+dreal(cd)*2
         enddo
         enddo
c
      enddo

      return
      end subroutine
c      
c      
c      
c      
cC*********************************************************************C
      subroutine g2d_pw2pg(nd,n,npw,pwexp,tab_pw2pot,
     1           tab_pw2der,pot,grad)
C*********************************************************************C
c     This routine computes the potential and gradient on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 2D convention is pwexp(npw,(npw+1)/2)
c     tab_pw2pot    precomputed table of 1D conversion 
c     tab_pw2der  precomputed table of deriv of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c     grad     grad values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 pot(nd,n,n)
      real *8 grad(nd,2,n,n)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tab_pw2der(npw,n)
      complex *16 ff(((npw+1)/2),n)
      complex *16 ffx(((npw+1)/2),n)
      complex *16 pwexp(npw,((npw+1)/2),nd),cd,cdx,cdy
c
      npw2=npw/2
      
      do ind = 1,nd
         do m2 = 1,((npw+1)/2)
         do k1 = 1,n
            cd=0.0d0
            cdx=0.0d0
            do m1 = 1,npw
               cd  = cd  + tab_pw2pot(m1,k1)*pwexp(m1,m2,ind)
               cdx = cdx + tab_pw2der(m1,k1)*pwexp(m1,m2,ind)
            enddo
            ff(m2,k1) = cd
            ffx(m2,k1) = cdx
         enddo
         enddo
c
         do k2 = 1,n
         do k1 = 1,n
            cd = 0.0d0
            cdx = 0.0d0
            cdy = 0.0d0
            do m2 = 1,npw2
               cd  = cd  + tab_pw2pot(m2,k2)*ff(m2,k1)
               cdy = cdy + tab_pw2der(m2,k2)*ff(m2,k1)
               
               cdx = cdx + tab_pw2pot(m2,k2)*ffx(m2,k1)
            enddo
            m2=((npw+1)/2)
            if (m2.gt.npw2) then
               cd  = cd  + tab_pw2pot(m2,k2)*ff(m2,k1)/2
               cdy = cdy + tab_pw2der(m2,k2)*ff(m2,k1)/2
               
               cdx = cdx + tab_pw2pot(m2,k2)*ffx(m2,k1)/2
            endif
            pot(ind,k1,k2)=pot(ind,k1,k2)+dreal(cd)*2
            grad(ind,1,k1,k2)=grad(ind,1,k1,k2)+dreal(cdx)*2
            grad(ind,2,k1,k2)=grad(ind,2,k1,k2)+dreal(cdy)*2
         enddo
         enddo
c
      enddo
c
      return
      end subroutine
c
c
c
c      
c      
c
c
C*********************************************************************C
      subroutine g2d_pw2pgh(nd,n,npw,pwexp,tab_pw2pot,
     1           tab_pw2der,tab_pw2dxx,pot,grad,hess)
C*********************************************************************C
c     This routine computes the potential and gradient on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd           vector length (for multiple RHS)
c     n            number of nodes
c     npw          number of plane waves
c     pwexp        plane wave expansion
c                  NOTE 2D convention is pwexp(npw,(npw+1)/2)
c     tab_pw2pot   precomputed table of 1D conversion 
c     tab_pw2der   precomputed table of deriv of 1D conversion 
c     tab_pw2dxx   precomputed table of second deriv of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c     grad     grad values on the tensor grid
c     hess     hess values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      real *8 pot(nd,n,n)
      real *8 grad(nd,2,n,n)
      real *8 hess(nd,3,n,n)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tab_pw2der(npw,n)
      complex *16 tab_pw2dxx(npw,n)
      complex *16 ff(((npw+1)/2),n)
      complex *16 ffx(((npw+1)/2),n)
      complex *16 ffxx(((npw+1)/2),n)
      complex *16 pwexp(npw,((npw+1)/2),nd),cd,cdx,cdy
      complex *16 cdxx,cdxy,cdyy
c
      npw2=npw/2
      
      do ind = 1,nd
         do m2 = 1,((npw+1)/2)
         do k1 = 1,n
            cd=0.0d0
            cdx=0.0d0
            cdxx=0.0d0
            do m1 = 1,npw
               cd   = cd   + tab_pw2pot(m1,k1)*pwexp(m1,m2,ind)
               cdx  = cdx  + tab_pw2der(m1,k1)*pwexp(m1,m2,ind)
               cdxx = cdxx + tab_pw2dxx(m1,k1)*pwexp(m1,m2,ind)
            enddo
            ff(m2,k1) = cd
            ffx(m2,k1) = cdx
            ffxx(m2,k1) = cdxx
         enddo
         enddo
c
         do k2 = 1,n
         do k1 = 1,n
            cd = 0.0d0
            cdx = 0.0d0
            cdy = 0.0d0
            cdxx = 0.0d0
            cdxy = 0.0d0
            cdyy = 0.0d0
            do m2 = 1,npw2
               cd   = cd   + tab_pw2pot(m2,k2)*ff(m2,k1)
               cdy  = cdy  + tab_pw2der(m2,k2)*ff(m2,k1)
               cdyy = cdyy + tab_pw2dxx(m2,k2)*ff(m2,k1)

               cdx  = cdx  + tab_pw2pot(m2,k2)*ffx(m2,k1)
               cdxy = cdxy + tab_pw2der(m2,k2)*ffx(m2,k1)

               cdxx = cdxx + tab_pw2pot(m2,k2)*ffxx(m2,k1)
            enddo
            m2=((npw+1)/2)
            if (m2.gt.npw2) then
               cd   = cd   + tab_pw2pot(m2,k2)*ff(m2,k1)/2
               cdy  = cdy  + tab_pw2der(m2,k2)*ff(m2,k1)/2
               cdyy = cdyy + tab_pw2dxx(m2,k2)*ff(m2,k1)/2

               cdx  = cdx  + tab_pw2pot(m2,k2)*ffx(m2,k1)/2
               cdxy = cdxy + tab_pw2der(m2,k2)*ffx(m2,k1)/2

               cdxx = cdxx + tab_pw2pot(m2,k2)*ffxx(m2,k1)/2
            endif
            pot(ind,k1,k2)=pot(ind,k1,k2)+dreal(cd)*2

            grad(ind,1,k1,k2)=grad(ind,1,k1,k2)+dreal(cdx)*2
            grad(ind,2,k1,k2)=grad(ind,2,k1,k2)+dreal(cdy)*2

            hess(ind,1,k1,k2)=hess(ind,1,k1,k2)+dreal(cdxx)*2
            hess(ind,2,k1,k2)=hess(ind,2,k1,k2)+dreal(cdxy)*2
            hess(ind,3,k1,k2)=hess(ind,3,k1,k2)+dreal(cdyy)*2
         enddo
         enddo
c
      enddo
c
      return
      end subroutine
c
c
c
c
c
c************************************************************************
c
c     3d pw2pot,pg,pgh
c
C*********************************************************************C
      subroutine g3d_pw2pot_old(nd,n,npw,pwexp,tab_pw2pot,pot)
C*********************************************************************C
c     This routine computes the potential on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of Legendre nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      complex *16 pwexp(npw,npw,((npw+1)/2),nd)
      complex *16 tab_pw2pot(npw,n)
      real *8 pot(nd,n,n,n)

      complex *16 ff(n,npw,((npw+1)/2))
      complex *16 ff2(n,n,((npw+1)/2))
      complex *16 cd
c
      npw2=npw/2
      
      do ind = 1,nd
         do m3 = 1,((npw+1)/2)
         do m2 = 1,npw
         do k1 = 1,n
            cd=0.0d0
            do m1 = 1,npw
               cd = cd+tab_pw2pot(m1,k1)*pwexp(m1,m2,m3,ind)
            enddo
            ff(k1,m2,m3) = cd
         enddo
         enddo
         enddo
c
         do m3 = 1,((npw+1)/2)
         do k2 = 1,n
         do k1 = 1,n
            cd = 0.0d0
            do m2 = 1,npw
               cd = cd+tab_pw2pot(m2,k2)*ff(k1,m2,m3)
            enddo
            ff2(k1,k2,m3) = cd
         enddo
         enddo
         enddo
c
         do k3 = 1,n
         do k2 = 1,n
         do k1 = 1,n
            cd = 0.0d0
            do m3 = 1,npw2
               cd = cd+tab_pw2pot(m3,k3)*ff2(k1,k2,m3)
            enddo
            m3=((npw+1)/2)
            if (m3.gt.npw2) then
               cd = cd+tab_pw2pot(m3,k3)*ff2(k1,k2,m3)/2
            endif
            pot(ind,k1,k2,k3)=pot(ind,k1,k2,k3)+dreal(cd)*2
         enddo
         enddo
         enddo
c
      enddo
      
      return
      end subroutine
c
c
c
c
C*********************************************************************C
      subroutine g3d_pw2pot(nd,n,npw,pwexp,tab_pw2pot,pot)
C*********************************************************************C
c     This routine computes the potential on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     uses BLAS zgemm!
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of Legendre nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      complex *16 pwexp(npw,npw,((npw+1)/2),nd)
      complex *16 tab_pw2pot(npw,n)
      real *8 pot(nd,n,n,n)

      complex *16 ff(n,npw,((npw+1)/2))
      complex *16 fft(npw,((npw+1)/2),n)
      complex *16 ff2t(n,((npw+1)/2),n)
      complex *16 ff2(n,n,((npw+1)/2))
      complex *16 zpot(n,n,n)
      complex *16 cd
      complex *16 alpha,beta
c
      npw2=npw/2
      alpha=1.0d0
      beta=0.0d0
      
      do ind = 1,nd
c        transform in x
         call zgemm('t','n',n,npw*((npw+1)/2),npw,alpha,
     1       tab_pw2pot,npw,pwexp(1,1,1,ind),npw,beta,ff,n)

c
         do k1 = 1,n
         do m3 = 1,((npw+1)/2)
         do m2 = 1,npw
            fft(m2,m3,k1)=ff(k1,m2,m3)
         enddo
         enddo
         enddo
c        transform in y
         call zgemm('t','n',n,n*((npw+1)/2),npw,alpha,
     1       tab_pw2pot,npw,fft,npw,beta,ff2t,n)
         
         do m3 = 1,((npw+1)/2)
         do k2 = 1,n
         do k1 = 1,n
            ff2(k1,k2,m3) = ff2t(k2,m3,k1)
            if (m3.gt.npw2) then
               ff2(k1,k2,m3) = ff2t(k2,m3,k1)/2
            endif
         enddo
         enddo
         enddo
c        transform in z
         call zgemm('n','n',n*n,n,((npw+1)/2),alpha,
     1       ff2,n*n,tab_pw2pot,npw,beta,zpot,n*n)
c
         do k3 = 1,n
         do k2 = 1,n
         do k1 = 1,n
            pot(ind,k1,k2,k3)=pot(ind,k1,k2,k3)
     1          +dreal(zpot(k1,k2,k3))*2
         enddo
         enddo
         enddo
c
      enddo
      
      return
      end subroutine
c
c
c
c
c
c
c
c
C*********************************************************************C
      subroutine g3d_pw2pot_blas_slow(nd,n,npw,pwexp,tab_pw2pot,pot)
C*********************************************************************C
c     This routine computes the potential on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     uses BLAS zgemm!
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of Legendre nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      complex *16 pwexp(npw,npw,((npw+1)/2),nd)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tabz(((npw+1)/2),n)
      real *8 pot(nd,n,n,n)

      complex *16 ff(npw,npw,n)
      complex *16 fft(npw,n,npw)
      complex *16 ff2(n,n,npw)
      complex *16 zpot(n,n,n)
      complex *16 cd
      complex *16 alpha,beta
c
      npw2=npw/2
      alpha=1.0d0
      beta=0.0d0

      do k=1,n
         do i=1,((npw+1)/2)
            tabz(i,k)=tab_pw2pot(i,k)
         enddo
      enddo
      
      do ind = 1,nd
c        transform in z
         call zgemm('n','n',npw*npw,n,((npw+1)/2),alpha,
     1       pwexp(1,1,1,ind),npw*npw,tabz,((npw+1)/2),beta,ff,npw*npw)
c
         do m1 = 1,npw
         do k3 = 1,n
         do m2 = 1,npw
            fft(m2,k3,m1)=ff(m1,m2,k3)
         enddo
         enddo
         enddo
c        transform in y
         call zgemm('t','n',n,n*npw,npw,alpha,
     1       tab_pw2pot,npw,fft,npw,beta,ff2,n)
         
c        transform in x
         call zgemm('t','t',n,n*n,npw,alpha,
     1       tab_pw2pot,npw,ff2,n*n,beta,zpot,n)
c
         do k3 = 1,n
         do k2 = 1,n
         do k1 = 1,n
            pot(ind,k1,k2,k3)=pot(ind,k1,k2,k3)
     1          +dreal(zpot(k1,k2,k3))*2
         enddo
         enddo
         enddo
c
      enddo
      
      return
      end subroutine
c
c
c
c
C*********************************************************************C
      subroutine g3d_pw2pg(nd,n,npw,pwexp,tab_pw2pot,
     1           tab_pw2der,pot,grad)
C*********************************************************************C
c     This routine computes the potential and gradient on a tensor grid from 
c     the plane wave expansion coefficients (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of Legendre nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion 
c     tab_pw2deriv  precomputed table of deriv of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c     grad     grad values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      complex *16 pwexp(npw,npw,((npw+1)/2),nd)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tab_pw2der(npw,n)
      real *8 pot(nd,n,n,n)
      real *8 grad(nd,3,n,n,n)

      complex *16 ff(n,npw,((npw+1)/2))
      complex *16 ffx(n,npw,((npw+1)/2))
      
      complex *16 ff2(n,n,((npw+1)/2))
      complex *16 ff2x(n,n,((npw+1)/2))
      complex *16 ff2y(n,n,((npw+1)/2))
      complex *16 cd,cdx,cdy,cdz
c
      npw2=npw/2
      
      do ind = 1,nd
        do m3 = 1,((npw+1)/2)
        do m2 = 1,npw
        do k1 = 1,n
           cd=0.0d0
           cdx=0.0d0
           do m1 = 1,npw
              cd  = cd  + tab_pw2pot(m1,k1)*pwexp(m1,m2,m3,ind)
              cdx = cdx + tab_pw2der(m1,k1)*pwexp(m1,m2,m3,ind)
           enddo
           ff(k1,m2,m3) = cd
           ffx(k1,m2,m3) = cdx
        enddo
        enddo
        enddo
c
        do m3 = 1,((npw+1)/2)
        do k2 = 1,n
        do k1 = 1,n
           cd = 0.0d0
           cdx = 0.0d0
           cdy = 0.0d0
           do m2 = 1,npw
              cd = cd   + tab_pw2pot(m2,k2)*ff(k1,m2,m3)
              cdy = cdy + tab_pw2der(m2,k2)*ff(k1,m2,m3)

              cdx = cdx + tab_pw2pot(m2,k2)*ffx(k1,m2,m3)
           enddo
           ff2(k1,k2,m3) = cd
           ff2x(k1,k2,m3) = cdx
           ff2y(k1,k2,m3) = cdy
        enddo
        enddo
        enddo
c
        do k3 = 1,n
        do k2 = 1,n
        do k1 = 1,n
           cd = 0.0d0
           cdx = 0.0d0
           cdy = 0.0d0
           cdz = 0.0d0
           do m3 = 1,npw2
              cd  = cd  + tab_pw2pot(m3,k3)*ff2(k1,k2,m3)
              cdz = cdz + tab_pw2der(m3,k3)*ff2(k1,k2,m3)
              
              cdx = cdx + tab_pw2pot(m3,k3)*ff2x(k1,k2,m3)
              cdy = cdy + tab_pw2pot(m3,k3)*ff2y(k1,k2,m3)
           enddo
           m3=((npw+1)/2)
           if (m3.gt.npw2) then
              cd  = cd  + tab_pw2pot(m3,k3)*ff2(k1,k2,m3)/2
              cdz = cdz + tab_pw2der(m3,k3)*ff2(k1,k2,m3)/2
              
              cdx = cdx + tab_pw2pot(m3,k3)*ff2x(k1,k2,m3)/2
              cdy = cdy + tab_pw2pot(m3,k3)*ff2y(k1,k2,m3)/2
           endif
           pot(ind,k1,k2,k3)=pot(ind,k1,k2,k3)+dreal(cd)*2
           grad(ind,1,k1,k2,k3)=grad(ind,1,k1,k2,k3)+dreal(cdx)*2
           grad(ind,2,k1,k2,k3)=grad(ind,2,k1,k2,k3)+dreal(cdy)*2
           grad(ind,3,k1,k2,k3)=grad(ind,3,k1,k2,k3)+dreal(cdz)*2
        enddo
        enddo
        enddo
c
      enddo
      
      return
      end subroutine
c
c
c
c
C*********************************************************************C
      subroutine g3d_pw2pgh(nd,n,npw,pwexp,tab_pw2pot,
     1           tab_pw2der,tab_pw2dxx,pot,grad,hess)
C*********************************************************************C
c     This routine computes the potential, gradient and hessian on a 
c     tensor grid from the plane wave expansion coefficients
c     (implicitly about the box center).
c
c     INPUT:
c     nd       vector length (for multiple RHS)
c     n        number of Legendre nodes
c     npw      number of plane waves
c     pwexp    plane wave expansion
c                 NOTE 3D convention is pwexp(npw,npw,((npw+1)/2))
c     tab_pw2pot  precomputed table of 1D conversion 
c     tab_pw2der  precomputed table of first deriv of 1D conversion 
c     tab_pw2dxx  precomputed table of second deriv of 1D conversion 
c
c     OUTPUT:
c     pot      potential values on the tensor grid
c     grad     grad values on the tensor grid
c     hess     hess values on the tensor grid
c----------------------------------------------------------------------c
      implicit real *8 (a-h,o-z)
      complex *16 pwexp(npw,npw,((npw+1)/2),nd)
      complex *16 tab_pw2pot(npw,n)
      complex *16 tab_pw2der(npw,n)
      complex *16 tab_pw2dxx(npw,n)
      real *8 pot(nd,n,n,n)
      real *8 grad(nd,3,n,n,n)
      real *8 hess(nd,6,n,n,n)

      complex *16 ff(n,npw,((npw+1)/2))
      complex *16 ffx(n,npw,((npw+1)/2))
      complex *16 ffxx(n,npw,((npw+1)/2))
      
      complex *16 ff2(n,n,((npw+1)/2))
      complex *16 ff2x(n,n,((npw+1)/2))
      complex *16 ff2xy(n,n,((npw+1)/2))
      complex *16 ff2xx(n,n,((npw+1)/2))
      complex *16 ff2y(n,n,((npw+1)/2))
      complex *16 ff2yy(n,n,((npw+1)/2))
      
      complex *16 cd,cdx,cdy,cdz,cdxx,cdyy,cdzz,cdxy,cdxz,cdyz
c
      npw2=npw/2
      
      do ind = 1,nd
c       transformation in x
        do m3 = 1,((npw+1)/2)
        do m2 = 1,npw
        do k1 = 1,n
           cd=0.0d0
           cdx=0.0d0
           cdxx=0.0d0
           do m1 = 1,npw
              cd =   cd   + tab_pw2pot(m1,k1)*pwexp(m1,m2,m3,ind)
              cdx  = cdx  + tab_pw2der(m1,k1)*pwexp(m1,m2,m3,ind)
              cdxx = cdxx + tab_pw2dxx(m1,k1)*pwexp(m1,m2,m3,ind)
           enddo
           ff(k1,m2,m3) = cd
           ffx(k1,m2,m3) = cdx
           ffxx(k1,m2,m3) = cdxx
        enddo
        enddo
        enddo
c       transformation in y
        do m3 = 1,((npw+1)/2)
        do k2 = 1,n
        do k1 = 1,n
           cd = 0.0d0
           cdx = 0.0d0
           cdy = 0.0d0
           cdxx = 0.0d0
           cdxy = 0.0d0
           cdyy = 0.0d0
           do m2 = 1,npw
              cd   = cd   + tab_pw2pot(m2,k2)*ff(k1,m2,m3)
              cdy  = cdy  + tab_pw2der(m2,k2)*ff(k1,m2,m3)
              cdyy = cdyy + tab_pw2dxx(m2,k2)*ff(k1,m2,m3)

              cdx  = cdx  + tab_pw2pot(m2,k2)*ffx(k1,m2,m3)
              cdxy = cdxy + tab_pw2der(m2,k2)*ffx(k1,m2,m3)

              cdxx = cdxx  + tab_pw2pot(m2,k2)*ffxx(k1,m2,m3)
           enddo
           ff2(k1,k2,m3) = cd
           ff2x(k1,k2,m3) = cdx
           ff2xx(k1,k2,m3) = cdxx
           ff2y(k1,k2,m3) = cdy
           ff2yy(k1,k2,m3) = cdyy
           ff2xy(k1,k2,m3) = cdxy
        enddo
        enddo
        enddo
c       transformation in z
        do k3 = 1,n
        do k2 = 1,n
        do k1 = 1,n
           cd = 0.0d0
           cdx = 0.0d0
           cdy = 0.0d0
           cdz = 0.0d0
           cdxx = 0.0d0
           cdyy = 0.0d0
           cdzz = 0.0d0
           cdxy = 0.0d0
           cdxz = 0.0d0
           cdyz = 0.0d0
           do m3 = 1,npw2
              cd   = cd  +  tab_pw2pot(m3,k3)*ff2(k1,k2,m3)
              cdz  = cdz +  tab_pw2der(m3,k3)*ff2(k1,k2,m3)
              cdzz = cdzz + tab_pw2dxx(m3,k3)*ff2(k1,k2,m3)

              cdx  = cdx  + tab_pw2pot(m3,k3)*ff2x(k1,k2,m3)
              cdxz = cdxz + tab_pw2der(m3,k3)*ff2x(k1,k2,m3)

              cdy  = cdy  + tab_pw2pot(m3,k3)*ff2y(k1,k2,m3)
              cdyz = cdyz + tab_pw2der(m3,k3)*ff2y(k1,k2,m3)

              cdxx = cdxx + tab_pw2pot(m3,k3)*ff2xx(k1,k2,m3)
              cdxy = cdxy + tab_pw2pot(m3,k3)*ff2xy(k1,k2,m3)
              cdyy = cdyy + tab_pw2pot(m3,k3)*ff2yy(k1,k2,m3)
           enddo
           m3=((npw+1)/2)
           if (m3.gt.npw2) then
              cd   = cd  +  tab_pw2pot(m3,k3)*ff2(k1,k2,m3)/2
              cdz  = cdz +  tab_pw2der(m3,k3)*ff2(k1,k2,m3)/2
              cdzz = cdzz + tab_pw2dxx(m3,k3)*ff2(k1,k2,m3)/2

              cdx  = cdx  + tab_pw2pot(m3,k3)*ff2x(k1,k2,m3)/2
              cdxz = cdxz + tab_pw2der(m3,k3)*ff2x(k1,k2,m3)/2

              cdy  = cdy  + tab_pw2pot(m3,k3)*ff2y(k1,k2,m3)/2
              cdyz = cdyz + tab_pw2der(m3,k3)*ff2y(k1,k2,m3)/2

              cdxx = cdxx + tab_pw2pot(m3,k3)*ff2xx(k1,k2,m3)/2
              cdxy = cdxy + tab_pw2pot(m3,k3)*ff2xy(k1,k2,m3)/2
              cdyy = cdyy + tab_pw2pot(m3,k3)*ff2yy(k1,k2,m3)/2
           endif
           pot(ind,k1,k2,k3)=pot(ind,k1,k2,k3)+dreal(cd)*2
           
           grad(ind,1,k1,k2,k3)=grad(ind,1,k1,k2,k3)+dreal(cdx)*2
           grad(ind,2,k1,k2,k3)=grad(ind,2,k1,k2,k3)+dreal(cdy)*2
           grad(ind,3,k1,k2,k3)=grad(ind,3,k1,k2,k3)+dreal(cdz)*2

           hess(ind,1,k1,k2,k3)=hess(ind,1,k1,k2,k3)+dreal(cdxx)*2
           hess(ind,2,k1,k2,k3)=hess(ind,2,k1,k2,k3)+dreal(cdyy)*2
           hess(ind,3,k1,k2,k3)=hess(ind,3,k1,k2,k3)+dreal(cdzz)*2

           hess(ind,4,k1,k2,k3)=hess(ind,4,k1,k2,k3)+dreal(cdxy)*2
           hess(ind,5,k1,k2,k3)=hess(ind,5,k1,k2,k3)+dreal(cdxz)*2
           hess(ind,6,k1,k2,k3)=hess(ind,6,k1,k2,k3)+dreal(cdyz)*2
        enddo
        enddo
        enddo
c
      enddo
      
      return
      end subroutine
c
c
C
c
C
c************************************************************************
C
C     make plane-wave translation matrices at the cutoff level (mp to loc)
C
C************************************************************************
      subroutine gnd_mk_pw_translation_matrices(ndim,xmin,npw,ts,nmax,
     1              wshift)
C
C     This subroutine precomputes all translation matrices for PW
C     expansions for mp to loc at the cutoff level.
c      
C     INPUT
C     ndim    = dimension of underlying space
c     xmin    = scaled (by 1/sqrt(delta) boxsize at the cutoff level
C     npw     = number of terms in 1d plane wave expansion
C     ts      = 1d pw expansion nodes
C     nmax    = number of different translation lengths in the whole scheme 
c      
C     OUTPUT:
C
C     wshift  = table of translation matrices for PW shift 
C
      implicit real *8 (a-h,o-z)
      real *8 ts(npw)
      
      complex *16 wshift(((npw+1)/2)*npw**(ndim-1),(2*nmax+1)**ndim)

      if (ndim.eq.1) then
         call  g1d_mk_pw_translation_matrices(xmin,npw,ts,nmax,
     1       wshift)
      elseif (ndim.eq.2) then
         call  g2d_mk_pw_translation_matrices(xmin,npw,ts,nmax,
     1       wshift)
      elseif (ndim.eq.3) then
         call  g3d_mk_pw_translation_matrices(xmin,npw,ts,nmax,
     1       wshift)
      endif
      
      return
      end
c
c
c     
c
      subroutine g1d_mk_pw_translation_matrices(xmin,npw,ts,nmax,
     1              wshift)
C
C     This subroutine precomputes all translation matrices for PW
C     expansions for mp to loc at the cutoff level.
c      
C     INPUT
C
c     xmin    = scaled (by 1/sqrt(delta) boxsize at the cutoff level
C     npw     = number of terms in 1d plane wave expansion
C     ts      = 1d pw expansion nodes
C     nmax    = number of different translation lengths in the whole scheme 
c      
C     OUTPUT:
C
C     wshift  = table of translation matrices for PW shift 
C
      implicit real *8 (a-h,o-z)
      real *8 ts(npw)
      
      complex *16 wshift(((npw+1)/2),(2*nmax+1))
      
      complex *16,allocatable:: ww(:,:)

      complex *16 eye,ztmp
C
      eye = dcmplx(0,1)
      
      allocate(ww(npw,-nmax:nmax))


      do j1=1,npw
         ztmp = exp(eye*ts(j1)*xmin)
         ww(j1,0)=1
         do k1=1,nmax
            ww(j1,k1) = ztmp
            ztmp = ztmp*ztmp
            ww(j1,-k1) = dconjg(ww(j1,k1))
         enddo
      enddo

      k=0
      do k1=-nmax,nmax
         k=k+1
         j=0   
         do j1=1,((npw+1)/2)
            j=j+1
            wshift(j,k) = ww(j1,k1)
         enddo
      enddo
c
      return
      end
c
c
c     
c
      subroutine g2d_mk_pw_translation_matrices(xmin,npw,ts,nmax,
     1              wshift)
C
C     This subroutine precomputes all translation matrices for PW
C     expansions for mp to loc at the cutoff level.
c      
C     INPUT
C
c     xmin    = scaled (by 1/sqrt(delta) boxsize at the cutoff level
C     npw     = number of terms in 1d plane wave expansion
C     ts      = 1d pw expansion nodes
C     nmax    = number of different translation lengths in the whole scheme 
c      
C     OUTPUT:
C
C     wshift  = table of translation matrices for PW shift 
C
      implicit real *8 (a-h,o-z)
      real *8 ts(npw)
      
      complex *16 wshift(npw*((npw+1)/2),(2*nmax+1)**2)
      
      complex *16,allocatable:: ww(:,:)

      complex *16 eye,ztmp
C
      eye = dcmplx(0,1)
      
      allocate(ww(npw,-nmax:nmax))


      do j1=1,npw
         ztmp = exp(eye*ts(j1)*xmin)
         ww(j1,0)=1
         do k1=1,nmax
            ww(j1,k1) = ztmp
            ztmp = ztmp*ztmp
            ww(j1,-k1) = dconjg(ww(j1,k1))
         enddo
      enddo

      k=0
      do k1=-nmax,nmax
      do k2=-nmax,nmax
         k=k+1
         j=0   
         do j1=1,((npw+1)/2)
         do j2=1,npw
            j=j+1
            wshift(j,k) = ww(j2,k2)*ww(j1,k1)
         enddo
         enddo
      enddo
      enddo
c
      return
      end
c
c
c     
c
      subroutine g3d_mk_pw_translation_matrices(xmin,npw,ts,nmax,
     1              wshift)
C
C     This subroutine precomputes all translation matrices for PW
C     expansions for mp to loc at the cutoff level.
c      
C     INPUT
C
c     xmin    = scaled (by 1/sqrt(delta) boxsize at the cutoff level
C     npw     = number of terms in 1d plane wave expansion
C     ts      = 1d pw expansion nodes
C     nmax    = number of different translation lengths in the whole scheme 
c      
C     OUTPUT:
C
C     wshift  = table of translation matrices for PW shift 
C
      implicit real *8 (a-h,o-z)
      real *8 ts(npw)
      
      complex *16 wshift(npw*npw*((npw+1)/2),(2*nmax+1)**3)
      
      complex *16,allocatable:: ww(:,:)

      complex *16 eye,ztmp
C
      eye = dcmplx(0,1)
      
      allocate(ww(npw,-nmax:nmax))


      do j1=1,npw
         ztmp = exp(eye*ts(j1)*xmin)
         ww(j1,0)=1
         do k1=1,nmax
            ww(j1,k1) = ztmp
            ztmp = ztmp*ztmp
            ww(j1,-k1) = dconjg(ww(j1,k1))
         enddo
      enddo

      k=0
      do k1=-nmax,nmax
      do k2=-nmax,nmax
      do k3=-nmax,nmax
         k=k+1
         j=0   
         do j1=1,((npw+1)/2)
         do j2=1,npw
         do j3=1,npw
            j=j+1
            wshift(j,k) = ww(j3,k3)*ww(j2,k2)*ww(j1,k1)
         enddo
         enddo
         enddo
      enddo
      enddo
      enddo
c
      return
      end
c
c
c     
c
c************************************************************************
C
C     make plane-wave merge-split matrices from children to parent
c     and vice versa. That is, mp to mp from children to parent
c     and local to local from parent to children.
C
C************************************************************************
      subroutine gnd_mk_merge_split_pw_matrices(ndim,xmin,npw,ts,nmax,
     1           wshift)
C
C     This subroutine precomputes all translation matrices for 
c     PW translations from child to parent or vice versa.
C
C     INPUT
C     ndim     = dimension of the underlying space
c     xmin     = half of the scaled (by 1/sqrt(delta) size of the box 
c                at the finest level
C     npw      = number of terms in 1d PW expansion
C     ts    = real *8, 1d PW expansion nodes
C     nmax     = number of different translation lengths in the whole scheme 
C
C     OUTPUT:
C
C     wshift   = table of translation matrices for PW  shift used in
c                merge mp and split loc stage
C
      implicit real *8 (a-h,o-z)
      integer ndim
      real *8 xmin
      complex *16 wshift(((npw+1)/2)*npw**(ndim-1),2**ndim,nmax)
      real *8 ts(npw)

      if (ndim.eq.1) then
         call  g1d_mk_merge_split_pw_matrices(xmin,npw,ts,nmax,
     1       wshift)
      elseif (ndim.eq.2) then
         call  g2d_mk_merge_split_pw_matrices(xmin,npw,ts,nmax,
     1       wshift)
      elseif (ndim.eq.3) then
         call  g3d_mk_merge_split_pw_matrices(xmin,npw,ts,nmax,
     1       wshift)
      endif
      
      return
      end
c
c
c     
c
      subroutine g1d_mk_merge_split_pw_matrices(xmin,npw,ts,nmax,
     1           wshift)
C
C     This subroutine precomputes all translation matrices for 
c     PW translations from child to parent or vice versa.
C
C     INPUT
C
c     xmin     = half of the scaled (by 1/sqrt(delta) size of the box 
c                at the finest level
C     npw      = number of terms in 1d PW expansion
C     ws,ts    = real *8, 1d PW expansion weights and nodes
C     nmax     = number of different translation lengths in the whole scheme 
C
C     OUTPUT:
C
C     wshift   = table of translation matrices for PW  shift used in
c                merge mp and split loc stage
C
      implicit real *8 (a-h,o-z)
      real *8 xmin
      complex *16 wshift(((npw+1)/2),2,nmax)
      real *8 ts(npw)
      complex *16 ztmp
      complex *16 eye
      complex *16, allocatable:: ww(:,:)
C
      eye =dcmplx(0,1)
      
      allocate(ww(npw,nmax))


      do j1=1,npw
         ztmp = exp(eye*ts(j1)*xmin)
         do k1=1,nmax
            ww(j1,k1) = ztmp
            ztmp = ztmp*ztmp
         enddo
      enddo
      
      do k1=1,nmax
         do j1=1,((npw+1)/2)
c           p    
            wshift(j1,1,k1) = ww(j1,k1)
c           m
            wshift(j1,2,k1) = conjg(ww(j1,k1))
         enddo
      enddo

      return
      end
c
c
c
c      
      subroutine g2d_mk_merge_split_pw_matrices(xmin,npw,ts,nmax,
     1           wshift)
C
C     This subroutine precomputes all translation matrices for 
c     PW translations from child to parent or vice versa.
C
C     INPUT
C
c     xmin     = half of the scaled (by 1/sqrt(delta) size of the box 
c                at the finest level
C     npw      = number of terms in 1d PW expansion
C     ws,ts    = real *8, 1d PW expansion weights and nodes
C     nmax     = number of different translation lengths in the whole scheme 
C
C     OUTPUT:
C
C     wshift   = table of translation matrices for PW  shift used in
c                merge mp and split loc stage
C
      implicit real *8 (a-h,o-z)
      real *8 xmin
      complex *16 wshift(npw*((npw+1)/2),4,nmax)
      real *8 ts(npw)
      complex *16 ztmp
      complex *16 eye
      complex *16, allocatable:: ww(:,:)
C
      eye =dcmplx(0,1)
      
      allocate(ww(npw,nmax))


      do j1=1,npw
         ztmp = exp(eye*ts(j1)*xmin)
         do k1=1,nmax
            ww(j1,k1) = ztmp
            ztmp = ztmp*ztmp
         enddo
      enddo
      
      do k1=1,nmax
         j=0
         do j1=1,((npw+1)/2)
         do j2=1,npw
            j=j+1
c           pp            
            wshift(j,1,k1) = ww(j2,k1)*ww(j1,k1)
c           mp
            wshift(j,2,k1) = conjg(ww(j2,k1))*ww(j1,k1)
c           pm
            wshift(j,3,k1) = ww(j2,k1)*conjg(ww(j1,k1))
c           mm
            wshift(j,4,k1) = conjg(ww(j2,k1))*conjg(ww(j1,k1))
         enddo
         enddo
      enddo

      return
      end
c
c
c
c      
      subroutine g3d_mk_merge_split_pw_matrices(xmin,npw,ts,nmax,
     1           wshift)
C
C     This subroutine precomputes all translation matrices for 
c     PW translations from child to parent or vice versa.
C
C     INPUT
C
c     xmin     = half of the scaled (by 1/sqrt(delta) size of the box 
c                at the finest level
C     npw      = number of terms in 1d PW expansion
C     ws,ts    = real *8, 1d PW expansion weights and nodes
C     nmax     = number of different translation lengths in the whole scheme 
C
C     OUTPUT:
C
C     wshift   = table of translation matrices for PW  shift used in
c                merge mp and split loc stage
C
      implicit real *8 (a-h,o-z)
      real *8 xmin
      complex *16 wshift(npw*npw*((npw+1)/2),8,nmax)
      real *8 ts(npw)
      complex *16 ztmp
      complex *16 eye
      complex *16, allocatable:: ww(:,:)
C
      eye =dcmplx(0,1)
      
      allocate(ww(npw,nmax))


      do j1=1,npw
         ztmp = exp(eye*ts(j1)*xmin)
         do k1=1,nmax
            ww(j1,k1) = ztmp
            ztmp = ztmp*ztmp
         enddo
      enddo
      
      do k1=1,nmax
         j=0
         do j1=1,((npw+1)/2)
         do j2=1,npw
         do j3=1,npw
            j=j+1
c           ppp              
            wshift(j,1,k1) = ww(j3,k1)*ww(j2,k1)
     1          *ww(j1,k1)
c           mpp
            wshift(j,2,k1) = conjg(ww(j3,k1))*ww(j2,k1)
     1          *ww(j1,k1)
c           pmp
            wshift(j,3,k1) = ww(j3,k1)*conjg(ww(j2,k1))
     1          *ww(j1,k1)
c           mmp
            wshift(j,4,k1) = conjg(ww(j3,k1))*conjg(ww(j2,k1))
     1          *ww(j1,k1)
            
c           ppm              
            wshift(j,5,k1) = ww(j3,k1)*ww(j2,k1)
     1          *conjg(ww(j1,k1))
c           mpm
            wshift(j,6,k1) = conjg(ww(j3,k1))*ww(j2,k1)
     1          *conjg(ww(j1,k1))
c           pmm
            wshift(j,7,k1) = ww(j3,k1)*conjg(ww(j2,k1))
     1          *conjg(ww(j1,k1))
c           mmm
            wshift(j,8,k1) = conjg(ww(j3,k1))*conjg(ww(j2,k1))
     1          *conjg(ww(j1,k1))
            
         enddo
         enddo
         enddo
      enddo

      return
      end
c
c
c
c      
c
c************************************************************************
C
C     translate plane-wave expansion at the cutoff level (mp to loc)
C     or from children to parent (merge mp)
C
C************************************************************************
      subroutine gnd_shiftpw(nd,nexp,pwexp1,
     1              pwexp2,wshift)
C
C     This subroutine converts the PW expansion (pwexp1) about
C     the center (CENT1) into an PW expansion (pwexp2) about 
C     (CENT2) using precomputed translation matrix wshift.
C
C     INPUT
C
c     nd      = vector length (for vector input)
C     delta   = Gaussian variance
C     nn      = number of terms in PW expansion
C     pwexp1  = original expansion 
C     wshift  = precomputed PW exp translation matrix 
C
C     OUTPUT:
C
C     pwexp2 = shifted expansion 
C
      implicit none
      integer nd,j,ind,nexp
      complex *16 pwexp1(nexp,nd)
      complex *16 pwexp2(nexp,nd)
      complex *16 wshift(nexp),ws
      if (nd.eq.1) then
         do j=1,nexp
            pwexp2(j,1) = pwexp2(j,1) + pwexp1(j,1)*wshift(j)
         enddo
      elseif (nd.eq.2) then
         do j=1,nexp
            ws = wshift(j)
            pwexp2(j,1) = pwexp2(j,1) + pwexp1(j,1)*ws
            pwexp2(j,2) = pwexp2(j,2) + pwexp1(j,2)*ws
         enddo
      else
         do j=1,nexp
            ws = wshift(j)
            do ind=1,nd
               pwexp2(j,ind) = pwexp2(j,ind) + pwexp1(j,ind)*ws
            enddo
         enddo
      endif
c
      return
      end
c
C
c
      subroutine gnd_find_pwshift_ind(ndim,iperiod,tcenter,scenter,
     1   bs0,xmin,nmax,ind)
c     returns an index used in gnd_shiftpw
c
c     input:
c     ndim - dimension of the underlying space
c     iperiod - 0: free space; 1: doubly periodic
c     tcenter - target box center
c     scenter - source box center
c     bs0 - root box size
c     xmin - box size at npwlevel
c     nmax - (2*nmax+1) is the number of possible translations along
c            each direction
c     output
c     ind - index to determine which precomputed pwshift matrix 
c           should be used in plane-wave translation at the cut-off
c           level
c
      implicit real *8 (a-h,o-z)
      real *8 tcenter(ndim),scenter(ndim)
      integer jxyz(ndim),i

      do i=1,ndim
         jx= nint((tcenter(i) - scenter(i))/xmin)
         
         if (iperiod .eq. 1) then
            jxp1=nint((tcenter(i) - scenter(i) - bs0)/xmin)
            jxm1=nint((tcenter(i) - scenter(i) + bs0)/xmin)
            if (abs(jx).gt.abs(jxp1)) jx=jxp1
            if (abs(jx).gt.abs(jxm1)) jx=jxm1
         endif

         jxyz(i)=jx+nmax
      enddo
      
      n=2*nmax+1
      ind=1
      inc=1
      do i=1,ndim
         ind=ind+jxyz(i)*inc
         inc=inc*n
      enddo
      
      return
      end subroutine
c
c
C
c
C
C
c************************************************************************
C
C     translate plane-wave expansion 
c     from parent to children (split loc to loc)
C
C************************************************************************
      subroutine gnd_shiftpw_loc(nd,nexp,pwexp1,
     1              pwexp2,wshift)
C
C     This subroutine converts the PW expansion (pwexp1) about
C     the center (CENT1) into an PW expansion (pwexp2) about 
C     (CENT2) using precomputed translation matrix wshift.
C
C     INPUT
C
c     nd      = vector length (for vector input)
C     delta   = Gaussian variance
C     nn      = number of terms in PW expansion
C     pwexp1  = original expansion 
C     wshift  = precomputed PW exp translation matrix 
C
C     OUTPUT:
C
C     pwexp2 = shifted expansion 
C
      implicit none
      integer nd,j,ind,nexp
      complex *16 pwexp1(nexp,nd)
      complex *16 pwexp2(nexp,nd)
      complex *16 wshift(nexp),ws

C
      if (nd.eq.1) then
         do j=1,nexp
            pwexp2(j,1) = pwexp1(j,1)*wshift(j)
         enddo
      elseif (nd.eq.2) then
         do j=1,nexp
            ws = wshift(j)
            pwexp2(j,1) = pwexp1(j,1)*ws
            pwexp2(j,2) = pwexp1(j,2)*ws
         enddo
      else
         do j=1,nexp
            ws = wshift(j)
            do ind=1,nd
               pwexp2(j,ind) = pwexp1(j,ind)*ws
            enddo
         enddo
      endif
c
      return
      end
c
C
c
C
      subroutine gnd_find_msshift_ind(ndim,tcen,scen,k)
C
C     This subroutine returns the correct index so that 
C     the correct precomputed plane-wave merge-split
C     matrix is used. To be used either in merge multipole
c     or split local, i.e., translations between parent and children.
C
C     INPUT
C     ndim - dimension of the underlysing space
c     tcen - target box center
C     scen - original box center
C
C     OUTPUT:
C
C     k - index for plane-wave merge-split shift table 
C
      implicit real *8 (a-h,o-z)
      real *8 tcen(ndim),scen(ndim)
      integer k, i

C
      k=1
      inc=1
      do i=1,ndim
         dx = tcen(i)-scen(i)
         if (dx.lt.0) k=k+inc
         inc=inc*2
      enddo
c
      return
      end
c
C
c
c************************************************************************
C
C     translate the plane-wave expansion at the cutoff level (mp to loc)
c     from self to self
C
C************************************************************************
C
      subroutine gnd_copy_pwexp(nd,nexp,pwexp1,pwexp2)
C
C     This subroutine copy one PW expansion (pwexp1) 
C     to an PW expansion (pwexp2).
C
C     INPUT
C
c     nd      = vector length (for vector input)
C     nn      = number of terms in PW expansion
C     pwexp1  = original expansion 
C
C     OUTPUT:
C
C     pwexp2 = copied expansion 
C
      implicit none
      integer nd,nn,j,ind,nexp
      complex *16 pwexp1(nexp,nd)
      complex *16 pwexp2(nexp,nd)

C
      do ind=1,nd
      do j=1,nexp
         pwexp2(j,ind) = pwexp1(j,ind)
      enddo
      enddo
c
      return
      end
c
C
c
C
cC***********************************************************************
      subroutine gnd_pwzero(nd,pwexp,nexp)
      implicit none
C***********************************************************************
c
c     This subroutine sets a vector planewave expansion to zero.
c-----------------------------------------------------------------------
c     INPUT:
c
c     nd     :   vector length (number of mpole expansions)
c     nexp   :   number of terms in the planewave expansion
C---------------------------------------------------------------------
c     OUTPUT:
c
c     pwexp  :   coeffs for the expansion set to zero.
C---------------------------------------------------------------------
      integer nd,nexp,n,ind
      complex *16 pwexp(nexp,nd)
c
      do ind=1,nd
      do n=1,nexp
         pwexp(n,ind)=0.0d0
      enddo
      enddo
      
      return
      end
c      
c      
c      
c      
c
c
