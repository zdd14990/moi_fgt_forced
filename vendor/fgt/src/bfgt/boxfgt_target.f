c     
c    $Date$
c    $Revision$

c     Target-clipped MOI entry with 4-quadrant source PW symmetry.
c     itarget(nboxes): nonzero for requested leaves AND ancestors.
c     The caller must supply closure to at least the PW cutoff level;
c     closure to the root is safe. Never use this mask on sources.
c     Supports ifpgh=1, ifpghtarg=0 and ifnewtree=0 (fixed), 1/2
c     (strict/clamped), or 3/4 (same, caller checks the wall).
c     (ifnewtree>=1 requires 2D 2x2 MOI: nd>=1, ndim=2, bs0=2).
c     Inactive output leaves are not computed. Preserve the original
c     caller initialization of pot for additive direct interactions.
      subroutine boxfgt_target(nd,ndim,delta,eps,ipoly,iperiod,
     1    norder,npbox,
     1    nboxes,nlevels,ltree,itree,iptr,centers,boxsize,fvals,
     2    ifpgh,pot,grad,hess,ifnewtree,ntarg,targs,
     3    ifpghtarg,pote,grade,hesse,timeinfo,itarget)
c
c
c       This code computes the Gauss transform for a collection of functions
c       defined on a tensor product grid of each leaf node in an adaptive tree
c 
c       input
c         nd - integer
c            number of right hand sides
c         ndim - integer
c            dimension of the underlying space
c         delta - double precision
c            Gaussian variance 
c         eps - double precision
c            precision requested
c         ipoly - integer
c            0: Legendre polynomials
c            1: Chebyshev polynomials
c         iperiod - integer
c            0: free space
c            1: periodic
c         norder - integer
c           order of expansions for input function value array
c         npbox - integer
c           number of points per box where potential is to be dumped = (norder**ndim)
c         fvals - double precision (nd,npbox,nboxes)
c           function values tabulated on a tensor grid in each leaf node
c         ifpgh   : flag for computing pot/grad/hess
c                   ifpgh = 1, only potential is computed
c                   ifpgh = 2, potential and gradient are computed
c                   ifpgh = 3, potential, gradient, and hessian 
c                   are computed
c         ifpghtarg: flag for computing pottarg/gradtarg/hesstarg
c                    ifpghtarg = 1, only potential is computed at targets
c                    ifpghtarg = 2, potential and gradient are 
c                    computed at targets
c                    ifpghtarg = 3, potential, gradient, and hessian are 
c                    computed at targets
c         ifnewtree: whether a new tree should be constructed so that potentials
c                    at arbitrary targets are evaluated with the requested precision
c                    0: no; 1: yes
c
c       input and output
c         nboxes - integer
c            number of boxes
c         nlevels - integer
c            number of levels
c         ltree - integer
c            length of array containing the tree structure
c         itree - integer(ltree)
c            array containing the tree structure
c         iptr - integer(8)
c            pointer to various parts of the tree structure
c           iptr(1) - laddr
c           iptr(2) - ilevel
c           iptr(3) - iparent
c           iptr(4) - nchild
c           iptr(5) - ichild
c           iptr(6) - ncoll
c           iptr(7) - coll
c           iptr(8) - ltree
c         centers - double precision (ndim,nboxes)
c           xyz coordintes of boxes in the tree structure
c         boxsize - double precision (0:nlevels)
c           size of boxes at each of the levels
c
c     output:
c         pot - double precision (nd,npbox,nboxes)
c            volume potential on the tree structure (note that 
c            the potential is non-zero only in the leaf boxes of the new tree
c         grad - double precision (nd,ndim,npbox,nboxes)
c            gradient of the volume potential on the tree structure 
c         hess - double precision (nd,ndim*(ndim+1)/2,npbox,nboxes)
c            hessian of the volume potential on the tree structure 
c            in 2d, the order is xx, xy, yy 
c            in 3d, the order is xx, yy, zz, xy, xz, yz
c         pote - double precision (nd,ntarg)
c            volume potential at targets
c         grade - double precision (nd,ndim,ntarg)
c            gradient of the volume potential at targets
c         hesse - double precision (nd,ndim*(ndim+1)/2,ntarg)
c            hessian of the volume potential at targets
c
      implicit real *8 (a-h,o-z)
      integer moi_alloc
      real *8 eps
      integer nboxes,nlevels,ntarg,ifpgh,ifpghtarg
      integer iptr(8),ltree
      integer itree(ltree),norder,npbox
      real *8 targs(ndim,ntarg)
      real *8 fvals(nd,npbox,nboxes)

      real *8 pot(nd,npbox,nboxes)
      real *8 grad(nd,ndim,npbox,*)
      real *8 hess(nd,ndim*(ndim+1)/2,npbox,*)

      real *8 pote(nd,ntarg)
      real *8 grade(nd,ndim,*)
      real *8 hesse(nd,ndim*(ndim+1)/2,*)

      real *8 centers(ndim,nboxes)
      real *8 boxsize(0:nlevels)
      real *8 timeinfo(*)
      integer itarget(nboxes)
c
cc     additional fgt variables
c
      integer *8 lmptot
      integer *8, allocatable, save :: iaddr(:,:)
      real *8, allocatable :: rmlexp(:)

      real *8, allocatable :: pot2(:,:,:)
      real *8, allocatable :: grad2(:,:,:,:)
      real *8, allocatable :: hess2(:,:,:,:)
c
cc      temporary variables
c
      integer npwlevel
      integer i,ilev,lmptmp,idim,ndim
      integer nlocal0,npw,nadd,ifprint,ier,nlevstart
      real *8 dcutoff
      real *8 omp_get_wtime
      real *8 time1,time2,pi,done,pmax,bs0,bsize,pweps
c
      integer*8 calls, moiwork(6)
      integer*8 recv
      common /moi_receivers/ recv
      integer moimeta(6)
      common /moi_entries/ calls
      common /moi_work/ moiwork
      common /moi_meta/ moimeta
      recv=0_8
      calls=calls+1_8
      moiwork=0_8
      moimeta=0
      moimeta(1)=2
c     (debug print removed in rb_moi_highorder copy)
c     write(*,*) 'calling boxfgt_target'
c      write(*,*) nd, ndim, delta, eps
c      write(*,*) ipoly, iperiod, norder, npbox
c      write(*,*) nboxes, nlevels, ltree
c      write(*,*) ifpgh, ifnewtree, ntarg
c      write(*,*) ifpghtarg


c     Supports potential-only fixed-tree or 2x2 MOI native tree selection.
      if (ifpgh.ne.1.or.ifpghtarg.ne.0.or.
     1    (ifnewtree.lt.0.or.ifnewtree.gt.4)) then
         ifnewtree=-3
         return
      endif
      if (ifnewtree.ge.1.and.(ndim.ne.2.or.nd.lt.1.or.
     1    ipoly.ne.1.or.iperiod.ne.1.or.boxsize(0).ne.2d0)) then
         ifnewtree=-3
         return
      endif
      ifprint = 0

c     cutoff length      
      dcutoff = sqrt(delta*log(1.0d0/eps))
      if (ifprint.eq.1) call prin2(' dcutoff=*',dcutoff,1)
      
c     find the cutoff level
      npwlevel = nlevels+1
      do i=nlevels,0,-1
         if (boxsize(i).ge. dcutoff) then
            npwlevel=i
            exit
         endif
      enddo
c
      if (boxsize(nlevels).gt.dcutoff) npwlevel=nlevels+1
      if (boxsize(0) .le. dcutoff) npwlevel=0
      if (iperiod.eq.1) then
         if (nlevels.eq.0) then
            if (dcutoff.gt.0.125d0*boxsize(0)) npwlevel=0
         elseif (npwlevel.le.1) then
            npwlevel=0
            if (ifprint.ge.1) then
               call prinf("npwlevel=1,but artificially set to 0*",i,0)
            endif
         endif
      endif
      if(ifprint.eq.1) call prinf(' npwlevel =*',npwlevel,1)
      if(ifprint.eq.1) call prinf(' nlevels =*',nlevels,1)
c
c
c     compute the length of plane wave expansion
      npw=0
      if (npwlevel.le.nlevels) then
c         if (npwlevel.le.1.and.iperiod.eq.1) then
         if (npwlevel.le.0) then
c            bsize=2*boxsize(max(npwlevel,0))
            bsize=boxsize(0)
            call fgtpwterms(bsize,delta,eps,iperiod,pmax,npw)
         else
            bsize=2*boxsize(npwlevel)
            call fgtpwterms(bsize,delta,eps,0,pmax,npw)
         endif
      endif
      if (ifprint.eq.1) call prinf(' npw =*',npw,1)
c       
c     Multipole and local expansions will be held in workspace
c     in locations pointed to by array iaddr(2,nboxes).
c
c     iiaddr is pointer to iaddr array, itself contained in workspace.
c
c       ... allocate iaddr and temporary arrays
c
      if (.not.allocated(iaddr)) then
         allocate(iaddr(2,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      elseif (size(iaddr,2).lt.nboxes) then
         deallocate(iaddr)
         allocate(iaddr(2,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      endif
c
c
c     allocate memory need by multipole, local expansions at all levels
c     
c     iaddr is pointer for workspace need by various expansions.
c
      if (npwlevel.le.0.and.iperiod.eq.1) then
         call gnd_mpalloc_target(nd,ndim,itree,iaddr,
     1       nboxes,nlevels,0,lmptot,npw)
      else
         call gnd_mpalloc_target(nd,ndim,itree,iaddr,
     1       nboxes,nlevels,npwlevel,lmptot,npw)
      endif
      
      if(ifprint .eq. 1) call prinf_long(' lmptot is *',lmptot,1)
      
      call cpu_time(time1)
C$      time1=omp_get_wtime()
      allocate(rmlexp(max(1_8,lmptot)),stat=ier)
      if (ier.ne.0) then
         ifnewtree=-2
         return
      endif
      call cpu_time(time2)
C$        time2=omp_get_wtime()
      if( ifprint .eq. 1 ) call prin2('time in allocating rmlexp=*',
     1   time2-time1,1)
c

      nhess=ndim*(ndim+1)/2
      call cpu_time(time1)
C$    time1=omp_get_wtime()

      if (ifpgh.ge.ifpghtarg) then
         call bfgtmain_target(nd,ndim,delta,eps,ipoly,iperiod,
     1    norder,npbox,
     1       nboxes,nlevels,ltree,itree,iptr,centers,boxsize,fvals,
     2       iaddr,rmlexp,npwlevel,pmax,npw,
     3       ifpgh,pot,grad,hess,ifnewtree,
     4       ntarg,targs,ifpghtarg,pote,grade,hesse,timeinfo,itarget)
      elseif (ifpghtarg.eq.3 .and. ifpgh.eq.1) then
         allocate(grad2(nd,ndim,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         allocate(hess2(nd,nhess,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         do i=1,nboxes
         do j=1,npbox
         do k=1,ndim
         do ind=1,nd
            grad2(ind,k,j,i) = 0
         enddo
         enddo
         enddo
         enddo
      
         do i=1,nboxes
         do j=1,npbox
         do k=1,nhess
         do ind=1,nd
            hess2(ind,k,j,i) = 0
         enddo
         enddo
         enddo
         enddo

         ifpgh2=ifpghtarg

         call bfgtmain_target(nd,ndim,delta,eps,ipoly,iperiod,
     1    norder,npbox,
     1       nboxes,nlevels,ltree,itree,iptr,centers,boxsize,fvals,
     2       iaddr,rmlexp,npwlevel,pmax,npw,
     3       ifpgh2,pot,grad2,hess2,ifnewtree,
     4       ntarg,targs,ifpghtarg,pote,grade,hesse,timeinfo,itarget)
      elseif (ifpghtarg.eq.3 .and. ifpgh.eq.2) then
         allocate(hess2(nd,nhess,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         do i=1,nboxes
         do j=1,npbox
         do k=1,nhess
         do ind=1,nd
            hess2(ind,k,j,i) = 0
         enddo
         enddo
         enddo
         enddo
         ifpgh2=ifpghtarg
         call bfgtmain_target(nd,ndim,delta,eps,ipoly,iperiod,
     1    norder,npbox,
     1       nboxes,nlevels,ltree,itree,iptr,centers,boxsize,fvals,
     2       iaddr,rmlexp,npwlevel,pmax,npw,
     3       ifpgh2,pot,grad,hess2,ifnewtree,
     4       ntarg,targs,ifpghtarg,pote,grade,hesse,timeinfo,itarget)
      elseif (ifpghtarg.eq.2 .and. ifpgh.eq.1) then
         allocate(grad2(nd,ndim,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         do i=1,nboxes
         do j=1,npbox
         do k=1,ndim
         do ind=1,nd
            grad2(ind,k,j,i) = 0
         enddo
         enddo
         enddo
         enddo
         ifpgh2=ifpghtarg
         call bfgtmain_target(nd,ndim,delta,eps,ipoly,iperiod,
     1    norder,npbox,
     1       nboxes,nlevels,ltree,itree,iptr,centers,boxsize,fvals,
     2       iaddr,rmlexp,npwlevel,pmax,npw,
     3       ifpgh2,pot,grad2,hess,ifnewtree,
     4       ntarg,targs,ifpghtarg,pote,grade,hesse,timeinfo,itarget)
      endif
      
      call cpu_time(time2)
C$        time2=omp_get_wtime()
      if( ifprint .eq. 1 ) call prin2('time on box fgt main=*',
     1   time2-time1,1)

      deallocate(rmlexp)
      return
 9900 ifnewtree=-2
      return
      end
c
c
c
c
      subroutine bfgtmain_target(nd,ndim,delta,eps,ipoly,iperiod,
     1    norder,npbox,
     1    nboxes,nlevels,ltree,itree,iptr,centers,boxsize,fvals,
     2    iaddr,rmlexp,npwlevel,pmax,npw,
     3    ifpgh,pot,grad,hess,ifnewtree,
     4    ntarg,targs,ifpghtarg,pote,grade,hesse,timeinfo,itarget)
c
c
c       This code compute the Gauss transform for a collection of functions
c       defined on a tensor product grid of each leaf node in an adaptive tree
c 
c       input
c         nd - integer
c            number of right hand sides
c         ndim - integer
c            dimension of the underlying space
c         delta - double precision
c            Gaussian variance 
c         eps - double precision
c            precision requested
c         ipoly - integer
c            0: Legendre polynomials
c            1: Chebyshev polynomials
c         iperiod - integer
c            0: free space
c            1: periodic
c         norder - integer
c           order of expansions for input function value array
c         npbox - integer
c           number of points per box where potential is to be dumped = (norder**ndim)
c         fvals - double precision (nd,npbox,nboxes)
c           function values tabulated on a tensor grid in each leaf node
c         iaddr - (2,nboxes): pointer in rmlexp where multipole
c                      and local expansions for each
c                      box is stored
c                      iaddr(1,ibox) is the
c                      starting index in rmlexp for the 
c                      multipole PW expansion of ibox
c                      and iaddr(2,ibox) is the
c                      starting index in rmlexp
c                      for the local PW expansion of ibox
c         rmlexp - double precision, stores multipole and local PW expansions
c                  for each box below the cutoff level npwlevel
c         npwlevel - integer
c             cutoff level at which the PW expansion is valid
c         pmax - double precision,  cutoff limit in the planewave expansion
c         npw  - integer,  length of planewave expansions
      
c         ifpgh   : flag for computing pot/grad/hess
c                   ifpgh = 1, only potential is computed
c                   ifpgh = 2, potential and gradient are computed
c                   ifpgh = 3, potential, gradient, and hessian 
c                   are computed
c         ifpghtarg: flag for computing pottarg/gradtarg/hesstarg
c                    ifpghtarg = 1, only potential is computed at targets
c                    ifpghtarg = 2, potential and gradient are 
c                    computed at targets
c                    ifpghtarg = 3, potential, gradient, and hessian are 
c                    computed at targets
c         ifnewtree: whether a new tree should be constructed so that potentials
c                    at arbitrary targets are evaluated with the requested precision
c
c
c       input and output
c         nboxes - integer
c            number of boxes
c         nlevels - integer
c            number of levels
c         ltree - integer
c            length of array containing the tree structure
c         itree - integer(ltree)
c            array containing the tree structure
c         iptr - integer(8)
c            pointer to various parts of the tree structure
c           iptr(1) - laddr
c           iptr(2) - ilevel
c           iptr(3) - iparent
c           iptr(4) - nchild
c           iptr(5) - ichild
c           iptr(6) - ncoll
c           iptr(7) - coll
c           iptr(8) - ltree
c         centers - double precision (ndim,nboxes)
c           xyz coordintes of boxes in the tree structure
c         boxsize - double precision (0:nlevels)
c           size of boxes at each of the levels
c
c     output:
c         pot - double precision (nd,npbox,nboxes)
c            volume potential on the tree structure (note that 
c            the potential is non-zero only in the leaf boxes of the new tree
c         grad - double precision (nd,ndim,npbox,nboxes)
c            gradient of the volume potential on the tree structure 
c         hess - double precision (nd,ndim*(ndim+1)/2,npbox,nboxes)
c            hessian of the volume potential on the tree structure 
c            in 2d, the order is xx, xy, yy 
c            in 3d, the order is xx, yy, zz, xy, xz, yz
c         pote - double precision (nd,ntarg)
c            volume potential at targets
c         grade - double precision (nd,ndim,ntarg)
c            gradient of the volume potential at targets
c         hesse - double precision (nd,ndim*(ndim+1)/2,ntarg)
c            hessian of the volume potential at targets
c
      implicit real *8 (a-h,o-z)
      integer moi_alloc
      integer nd,ndim
      real *8 delta,eps
      integer nboxes,nlevels,ntarg
      integer iptr(8),ltree
      integer itree(ltree),npbox
      real *8 fvals(nd,npbox,nboxes)
      real *8 targs(ndim,ntarg)

      real *8 pot(nd,npbox,nboxes)
      real *8 grad(nd,ndim,npbox,*)
      real *8 hess(nd,ndim*(ndim+1)/2,npbox,*)

      real *8 pote(nd,ntarg)
      real *8 grade(nd,ndim,*)
      real *8 hesse(nd,ndim*(ndim+1)/2,*)

      real *8 boxsize(0:nlevels),centers(ndim,nboxes)
      integer *8 iaddr(2,nboxes)
      real *8 rmlexp(*)
      real *8 pmax





      real *8 timeinfo(*)
      integer itarget(nboxes)

c
cc        temporary variables
c
c     direction interaction list
      integer, allocatable, save :: nlist1(:),list1(:,:)
c     plane wave interaction list
      integer, allocatable :: nlistpw(:), listpw(:,:)
c     box flag array
      integer, allocatable, save :: ifpwexp(:)

      integer ndirect,itype
      integer ixyz(ndim)

      real *8, allocatable :: rmask(:)
      real *8, allocatable :: xq(:),wts(:),umat(:,:),vmat(:,:)
      real *8, allocatable :: umat_nd(:,:,:)

      real *8, allocatable :: ws(:),ts(:)

c     plane wave m2m,l2l, and m2l translation operators
      complex *16, allocatable :: wpwshift(:,:)
      complex *16, allocatable :: wpwmsshift(:,:,:)

c     1d plane wave related tables
      complex *16, allocatable :: tab_poly2pw(:,:,:)
      complex *16, allocatable :: tab_pw2pot(:,:,:)
      complex *16, allocatable :: tab_pw2der(:,:,:)
      complex *16, allocatable :: tab_pw2dxx(:,:,:)

c     for extra targets
      real *8, allocatable, save :: coefsp(:,:,:)
      real *8, allocatable :: coefsg(:,:,:,:)
      real *8, allocatable :: coefsh(:,:,:,:)

c     for asymptotic calculations
      real *8, allocatable :: fcoefs(:,:,:)
      real *8, allocatable :: gvals(:,:,:,:)
      real *8, allocatable :: hvals(:,:,:,:)

c     for refinement and coarsening
      integer, allocatable, save :: ifrefine(:),imaxrefinelev(:)
      integer, allocatable, save :: irefinelev(:)
      character*1 logdec
      logical ifclamp,wall_missed,limit_hit,probe_active
      common /moi_wall_audit/ wall_missed
      integer nprobe,image_id,moi_physical_leaf
      real*8 probe_ratio,source_peak(nd)
      real*8, allocatable :: probe(:,:)
      complex*16, allocatable :: probe_tab(:,:,:)
      complex*16 probe_der(max(1,npw),3),probe_dxx(max(1,npw),3)
      real*8 wall_h,wall_ratio,moi_wall_ratio
      real*8 audit(6),channel_norm(nd),channel_tol(nd)
      common /moi_native_audit/ audit
      integer iphase,ifirst,ilast,ier_moi,image_src
      integer nblock(0:nlevels),ilevstart(0:nlevels+1)
      integer isgn(ndim,2**ndim)
      integer, allocatable, save :: nboxid(:)
      integer, allocatable, save :: ifdelete(:)
      complex *16, allocatable :: pwchild(:),pwref(:,:),pwtmp(:,:)
      integer nrefpw,caprefpw,ier_pw,nwork0,ier_alloc,iflocref
      integer ifmoisym,ilev_sync,nblev,nqlev,ml1_req
      
c     1d direct evaluation tables
      real *8, allocatable :: tab_loc(:,:,:,:)
      real *8, allocatable :: tabx_loc(:,:,:,:)
      real *8, allocatable :: tabxx_loc(:,:,:,:)
      integer, allocatable :: ind_loc(:,:,:,:)

      real *8 centertmp(10,10),dxyz(10)
      integer iimage(10)
      integer*8 moiwork(6)
      integer*8 recv
      common /moi_receivers/ recv
      integer moimeta(6)
      common /moi_work/ moiwork
      common /moi_meta/ moimeta
      
c     Supports potential-only fixed-tree or 2x2 MOI native tree selection.
      if (ifpgh.ne.1.or.ifpghtarg.ne.0.or.
     1    (ifnewtree.lt.0.or.ifnewtree.gt.4)) then
         ifnewtree=-3
         return
      endif
      if (ifnewtree.ge.1.and.(ndim.ne.2.or.nd.lt.1.or.
     1    ipoly.ne.1.or.iperiod.ne.1.or.boxsize(0).ne.2d0)) then
         ifnewtree=-3
         return
      endif
      ifprint = 0



      done = 1
      pi = atan(done)*4
c     Every MOI wall is checked, regardless of kernel width.
      wall_missed=.false.
      wall_h=huge(1d0)
      if(ifnewtree.ge.1.and.ndim.eq.2.and.ipoly.eq.1.and.
     1   boxsize(0).eq.2d0) wall_h=0d0
      probe_active=ndim.eq.2.and.ipoly.eq.1.and.norder.eq.8.and.
     1   iperiod.eq.1
      ifclamp = (ifnewtree.eq.2.or.ifnewtree.eq.4)
      if (ifnewtree.ge.1) ifnewtree = 1

      bs0 = boxsize(0)
      mc = 2**ndim
      mnbors=3**ndim
      nhess=ndim*(ndim+1)/2
c
c
      if(ifprint .ge. 1)
     $     call prinf('=== STEP 0 (precomputation) =====*',i,0)

      call cpu_time(time1)
C$    time1=omp_get_wtime()
c      
c     get planewave nodes and weights
      iperiod0=iperiod
      npwlevel0=npwlevel
      delta0=delta
      allocate(ws(max(200,2*npw+8)),ts(max(200,2*npw+8)),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      if ((npwlevel.le.1).and.(npwlevel.le.nlevels)
     1    .and.(iperiod.eq.1)) then
c     Method: in this case, the periodic Green's function admits an efficient
c     seprable Fourier series expansion, which is used in the entire computational
c     box. 1. compute planewave expansion coefficients for each leaf box; 2. merge
c     pw exp. all the way to the root box - this is a valid expansion in the entire
c     box; 3. split the pw exp. into its child boxes; 4. evaluate the pw exp. in each
c     leaf box.
c
c     Remark 1: (a) Since periodic Green's function is used, there is no need to change
c     colleague list to accommodate periodicity. Thus we need to recompute the colleagues
c     using iperiod=0. npwlevel is set to 0 internally since the plane wave expansions are
c     valid in the entire computational box. (b) delta should be set to 1.0d0
c     in mk_poly2pw_tables, mk_pw2pgh_tables and gnd_mk_merge_split_pw_matrices.
c     Hence the use of delta0 in those routines.
c
c     Remark 2: when npwlevel >= 2 and iperiod == 1, periodic Green's function will require
c     too many terms of Fourier series. So we will compute G_P[f] using free-space Green's
c     function, but tile up the whole space via identical copies of sources. However, since
c     npwlevel >=2, the Gaussian kernel is sharply peaked. Thus, we only need to wrap the 
c     original computational box by small boxes at level 2, modify the colleague list, list 1, 
c     listpw, and make corresponding changes to accommodate these modifications when 
c     calculating plane wave and local direct interactions. This is done in 
c     gnd_find_pwshift_ind and gnd_find_loctab_ind.
c         
         call get_periodic_pwnodes(bs0,delta,eps,npw,ws,ts)
         iperiod=0
         npwlevel=0
         nboxes0=itree(2*nlevels+2)
         delta0=1.0d0
         call computecoll(ndim,nlevels,nboxes0,itree(iptr(1)),
     1       boxsize,centers,itree(iptr(3)),itree(iptr(4)),
     2       itree(iptr(5)),iperiod,itree(iptr(6)),itree(iptr(7)))
      else
         nboxes0=itree(2*nlevels+2)
         call computecoll(ndim,nlevels,nboxes0,itree(iptr(1)),
     1       boxsize,centers,itree(iptr(3)),itree(iptr(4)),
     2       itree(iptr(5)),iperiod,itree(iptr(6)),itree(iptr(7)))
         itype=0
         call get_pwnodes(itype,pmax,npw,ws,ts)
      endif
      
      moimeta(2:6)=(/npwlevel,npw,nlevels,iperiod0,iperiod/)
      if(ifprint.eq.1) call prinf('npw=*',npw,1)
      allocate(xq(norder),umat(norder,norder),
     1    vmat(norder,norder),wts(norder),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
     
      itype = 2
      if (ipoly.eq.0) call legeexps(itype,norder,xq,umat,vmat,wts)
      if (ipoly.eq.1) call chebexps(itype,norder,xq,umat,vmat,wts)
c      
      allocate(umat_nd(norder,norder,ndim),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      norder2=norder*norder
      do i=1,ndim
         call dcopy_f77(norder2,umat,1,umat_nd(1,1,i),1)
      enddo

      nlevend=nlevels
      if (npwlevel.lt.nlevels) nlevend=npwlevel
      if (npwlevel.eq.0 .and. iperiod0.eq.1) nlevend=-1
      
c     compute the number of leaf boxes
      nleafbox = 0
      do ilevel=1,nlevels
        do ibox=itree(2*ilevel+1),itree(2*ilevel+2)
          if(itree(iptr(4)+ibox-1).eq.0) nleafbox = nleafbox+1
        enddo
      enddo
      if(ifprint.eq.1) call prinf('nleafbox=*',nleafbox,1)
      
c     estimate number of direct evaluation boxes
      ndirect=0
      do ilev = 0,nlevend
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            nchild = itree(iptr(4)+ibox-1)
c           Check if the current box is a leaf box            
            if(nchild.eq.0) then
               ndirect = ndirect+1
            endif
         enddo
      enddo
      if(ifprint.eq.1) call 
     1    prinf('number of direct evaluation source boxes=*',ndirect,1)

      do i=1,20
         timeinfo(i)=0
      enddo

      if ((ifnewtree.eq.1).or.(ifpghtarg.gt.0)) then
         if (.not.allocated(coefsp)) then
            allocate(coefsp(nd,npbox,nboxes),stat=moi_alloc)
            if(moi_alloc.ne.0) goto 9900
         elseif (size(coefsp,1).ne.nd .or. size(coefsp,2).ne.npbox
     1       .or. size(coefsp,3).lt.nboxes) then
            deallocate(coefsp)
            allocate(coefsp(nd,npbox,nboxes),stat=moi_alloc)
            if(moi_alloc.ne.0) goto 9900
         endif
      endif
      
c      nasym=2
c      sigma=(delta/boxsize(nlevels)**2)**nasym/8
c      if(ifprint.eq.1) call 
c     1    prin2('estimated asymptotic expansion error=*',sigma,1)
      
c      if (nleafbox.eq.ndirect .and. sigma.le.2*eps) goto 3000
cccc      goto 3000
      

c
c
c       compute list info
c
c     check whether we need to create and evaluate planewave expansions 
c     for boxes
      if (.not.allocated(ifpwexp)) then
         allocate(ifpwexp(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      elseif (size(ifpwexp).lt.nboxes) then
         deallocate(ifpwexp)
         allocate(ifpwexp(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      endif
      call gnd_find_pwexp_boxes(ndim,npwlevel,nboxes0,
     1    nlevels,ltree,itree,iptr,iperiod,ifpwexp)
      
      isep = 1
      call compute_mnlist1(ndim,nboxes0,nlevels,itree(iptr(1)),centers,
     1    boxsize,itree(iptr(3)),itree(iptr(4)),itree(iptr(5)),
     2    isep,itree(iptr(6)),itree(iptr(7)),iperiod,mnlist1)
      
      ml1_req = max(1,mnlist1)
      if (.not.allocated(list1)) then
         allocate(list1(ml1_req,nboxes),nlist1(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      elseif (size(list1,1).lt.ml1_req .or. size(list1,2).lt.nboxes
     1    .or. size(nlist1).lt.nboxes) then
         deallocate(list1,nlist1)
         allocate(list1(ml1_req,nboxes),nlist1(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      endif

c     modified list1 for direct evaluation
c     list1 of a childless source box ibox at ilev<=npwlevel
c     contains all childless target boxes that are neighbors of ibox
c     at or above npwlevel
      call gnd_compute_modified_list1(ndim,npwlevel,ifpwexp,
     1    nboxes0,nlevels,ltree,itree,iptr,centers,boxsize,iperiod,
     2    size(list1,1),nlist1,list1)

c     compute the tables converting Legendre polynomial expansion to potential
c     values, used in direct evaluation

c     compute minimal initial direct-evaluation tables (|l_t - l_s| <= 1);
c     skip completely in the root-box Fourier / pure-PW regime (nl1 == 0).
      mrefinelev=0
      nloctab=2**(mrefinelev+1)*(mrefinelev+3)
      if (.not.(npwlevel.eq.0.and.iperiod.eq.0)) then
         allocate(tab_loc(norder,norder,-nloctab:nloctab,0:nlevels),
     1       tabx_loc(norder,norder,-nloctab:nloctab,0:nlevels),
     2       tabxx_loc(norder,norder,-nloctab:nloctab,0:nlevels),
     3       ind_loc(2,norder+1,-nloctab:nloctab,0:nlevels),
     4       stat=ier_alloc)
         if (ier_alloc.ne.0) then
            ifnewtree=-2
            return
         endif
         nnodes=50
         do ilev = 0,nlevels
            call mk_loctab_all(eps,ipoly,norder,nnodes,delta,
     1          boxsize(ilev),mrefinelev,nloctab,
     2          tab_loc(1,1,-nloctab,ilev),
     3          tabx_loc(1,1,-nloctab,ilev),
     4          tabxx_loc(1,1,-nloctab,ilev),
     5          ind_loc(1,1,-nloctab,ilev))
         enddo
      endif

      nexp=0
c     direct evaluation if the cutoff level is >= the maximum level 
      ifmoisym = 0
      if (npwlevel .ge. nlevels .and. npwlevel.gt.0) then
         call moi_check_source_sym(nd,ndim,norder,npbox,ipoly,iperiod0,
     1       bs0,nlevels,0,itree,iptr,centers,ifpwexp,fvals,ifmoisym)
         goto 1800
      endif



c     compute translation matrices for PW expansions
      nlevstart = max(npwlevel,0)

c     compute the tables converting Legendre polynomial expansion
c     to planewave expansion
      nnodes = 100
      allocate(tab_poly2pw(norder,npw,0:nlevels),stat=ier_alloc)
      if (ier_alloc.ne.0) then
         ifnewtree=-2
         return
      endif

      do ilev=nlevstart,nlevels
         call mk_poly2pw_tables(norder,ipoly,npw,nnodes,ws,ts,delta0,
     1       boxsize(ilev),tab_poly2pw(1,1,ilev))
      enddo

c     compute the tables converting planewave expansions to potential values
      allocate(tab_pw2pot(npw,norder,0:nlevels),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      allocate(tab_pw2der(npw,norder,0:nlevels),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      allocate(tab_pw2dxx(npw,norder,0:nlevels),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      
      do ilev=nlevstart,nlevels
         call mk_pw2pgh_tables(norder,npw,ts,xq,delta0,boxsize(ilev),
     1       tab_pw2pot(1,1,ilev),
     1       tab_pw2der(1,1,ilev),tab_pw2dxx(1,1,ilev))  
      enddo

      nexp=(npw+1)/2
      do i=1,ndim-1
         nexp = nexp*npw
      enddo
      
      nmax = nlevels-max(npwlevel,0)      
      allocate(wpwmsshift(nexp,mc,max(nmax,1)),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      xmin2 = boxsize(nlevels)/sqrt(delta0)/2
      if (nmax.gt.0) then
         call gnd_mk_merge_split_pw_matrices(ndim,xmin2,npw,ts,nmax,
     1       wpwmsshift)
      endif

      nmax = 1
      allocate(wpwshift(nexp,(2*nmax+1)**ndim),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      xmin  = boxsize(nlevstart)/sqrt(delta0)
      call gnd_mk_pw_translation_matrices(ndim,xmin,npw,ts,nmax,
     1    wpwshift)

c     xmin is used in shiftpw subroutines to
c     determine the right translation matrices
c
      xmin  = boxsize(nlevstart)
      xmin2 = boxsize(nlevels)/2
c
c     compute list info
c
      call gnd_compute_mnlistpw(ndim,nboxes0,nlevels,ltree,itree,
     1    iptr,centers,boxsize,mnlistpw)
      allocate(nlistpw(nboxes0),listpw(mnlistpw,nboxes0),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
c     listpw contains source boxes in the pw interaction
      call gnd_compute_listpw(ndim,npwlevel,nboxes0,nlevels,
     1    ltree,itree,iptr,centers,boxsize,itree(iptr(1)),
     3    mnlistpw,nlistpw,listpw)
      call moi_check_source_sym(nd,ndim,norder,npbox,ipoly,iperiod0,
     1    bs0,nlevels,nexp,itree,iptr,centers,ifpwexp,fvals,ifmoisym)
      
c
      call cpu_time(time2)
C$    time2=omp_get_wtime()
      timeinfo(1) = timeinfo(1) + time2-time1

      
      if (ifprint.eq.1) 
     1    call prin2('fgt precomputation time =*', time2-time1,1)
      
      if (ifprint.eq.1)
     1    call prinf('laddr=*',itree(iptr(1)),2*(nlevels+1))




      



      
c
c        step 1: convert function values to planewave expansions
c
    
      if(ifprint.eq.1) 
     1   call prinf("=== STEP 1 (values -> mp pwexps) ===*",i,0)
      

      call cpu_time(time1)
C$        time1=omp_get_wtime()
      if (ifmoisym.eq.1) then
        ilev_sync = max(nlevstart,1)
        do ilev = nlevels,ilev_sync,-1
          nblev = itree(2*ilev+2)-itree(2*ilev+1)+1
          if (nblev.gt.0) then
            nqlev = nblev/4
            do ibox = itree(2*ilev+1),itree(2*ilev+1)+nqlev-1
              if (ifpwexp(ibox).eq.1) then
                nchild = itree(iptr(4)+ibox-1)
                if (nchild.eq.0) then
                  moiwork(1)=moiwork(1)+1_8
                  call gnd_tens_prod_to_pw(ndim,nd,norder,
     1                fvals(1,1,ibox),npw,tab_poly2pw(1,1,ilev),
     2                rmlexp(iaddr(1,ibox)))
                endif
              endif
            enddo
          endif
        enddo
      else
        do 1100 ilev = nlevels,nlevstart,-1
C$OMP PARALLEL DO DEFAULT (SHARED)
C$OMP$PRIVATE(ibox,nchild)
C$OMP$SCHEDULE(DYNAMIC)
          do ibox=itree(2*ilev+1),itree(2*ilev+2)
            if (ifpwexp(ibox).eq.1) then
              nchild = itree(iptr(4)+ibox-1)
c             Check if current box is a leaf box
              if(nchild.eq.0) then
c               form PW expansion directly
                moiwork(1)=moiwork(1)+1_8
                call gnd_tens_prod_to_pw(ndim,nd,norder,fvals(1,1,ibox),
     1               npw,tab_poly2pw(1,1,ilev),rmlexp(iaddr(1,ibox)))
              endif
            endif
          enddo
C$OMP END PARALLEL DO
 1100   continue
      endif
      
      call cpu_time(time2)
C$       time2 = omp_get_wtime()
      timeinfo(2) = timeinfo(2) + time2-time1










      
      if(ifprint .ge. 1)
     1    call prinf('=== STEP 2 (merge mp pwexps) ====*',i,0)

      call cpu_time(time1)
C$    time1=omp_get_wtime()
c
      if (ifmoisym.eq.1) then
        ilev_sync = max(nlevstart,1)
        do ilev = nlevels-1,ilev_sync,-1
          klev = nlevels - ilev
          nblev = itree(2*ilev+2)-itree(2*ilev+1)+1
          if (nblev.gt.0) then
            nqlev = nblev/4
            do ibox = itree(2*ilev+1),itree(2*ilev+1)+nqlev-1
              nchild = itree(iptr(4)+ibox-1)
              if (nchild.gt.0) then
                call gnd_pwzero(nd,rmlexp(iaddr(1,ibox)),nexp)
              endif
              do i=1,nchild
                jbox = itree(iptr(5)+mc*(ibox-1)+i-1)
                call gnd_find_msshift_ind(ndim,centers(1,ibox),
     1              centers(1,jbox),k)
                moiwork(2)=moiwork(2)+1_8
                call gnd_shiftpw(nd,nexp,rmlexp(iaddr(1,jbox)),
     1              rmlexp(iaddr(1,ibox)),wpwmsshift(1,k,klev))
              enddo
            enddo
          endif
        enddo
        if (ilev_sync.le.nlevels) then
          nblev = itree(2*ilev_sync+2)-itree(2*ilev_sync+1)+1
          if (nblev.gt.0) then
            nqlev = nblev/4
            do ibox = itree(2*ilev_sync+1),
     1          itree(2*ilev_sync+1)+nqlev-1
              if (ifpwexp(ibox).eq.1) then
                call moi_sync_quad_pw(nd,npw,
     1              rmlexp(iaddr(1,ibox)),
     2              rmlexp(iaddr(1,ibox+nqlev)),
     3              rmlexp(iaddr(1,ibox+2*nqlev)),
     4              rmlexp(iaddr(1,ibox+3*nqlev)))
              endif
            enddo
          endif
        endif
        if (nlevstart.eq.0 .and. nlevels.ge.1) then
          ilev = 0
          klev = nlevels
          do ibox = itree(1),itree(2)
            nchild = itree(iptr(4)+ibox-1)
            if (nchild.gt.0) then
              call gnd_pwzero(nd,rmlexp(iaddr(1,ibox)),nexp)
            endif
            do i=1,nchild
              jbox = itree(iptr(5)+mc*(ibox-1)+i-1)
              call gnd_find_msshift_ind(ndim,centers(1,ibox),
     1            centers(1,jbox),k)
              moiwork(2)=moiwork(2)+1_8
              call gnd_shiftpw(nd,nexp,rmlexp(iaddr(1,jbox)),
     1            rmlexp(iaddr(1,ibox)),wpwmsshift(1,k,klev))
            enddo
          enddo
        endif
      else
        do 1200 ilev=nlevels-1,nlevstart,-1
          klev = nlevels - ilev
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(ibox,jbox,i,nchild,k)
C$OMP$SCHEDULE(DYNAMIC)
          do ibox = itree(2*ilev+1),itree(2*ilev+2)
             nchild = itree(iptr(4)+ibox-1)
             if (nchild .gt. 0) then
                call gnd_pwzero(nd,rmlexp(iaddr(1,ibox)),nexp)
             endif
             do i=1,nchild
                jbox = itree(iptr(5)+mc*(ibox-1)+i-1)
                call gnd_find_msshift_ind(ndim,centers(1,ibox),
     1              centers(1,jbox),k)
                moiwork(2)=moiwork(2)+1_8
                call gnd_shiftpw(nd,nexp,rmlexp(iaddr(1,jbox)),
     1              rmlexp(iaddr(1,ibox)),wpwmsshift(1,k,klev))
             enddo
          enddo
C$OMP END PARALLEL DO    
 1200   continue
      endif
     
      call cpu_time(time2)
C$    time2=omp_get_wtime()
      timeinfo(3)=timeinfo(3)+time2-time1






      


      
      if(ifprint.ge.1)
     1    call prinf('=== STEP 3 (mp to loc) ===*',i,0)
c      ... step 3, convert multipole expansions into local
c       expansions


      call cpu_time(time1)
C$    time1=omp_get_wtime()
      
      do 1300 ilev = nlevstart,nlevstart
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(ibox,jbox,j,ind)
C$OMP$SCHEDULE(DYNAMIC)
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
c           Mask destination only; keep every listed source.
            if (itarget(ibox).eq.0) cycle
            recv=recv+1_8
            call gnd_copy_pwexp(nd,nexp,rmlexp(iaddr(1,ibox)),
     1          rmlexp(iaddr(2,ibox)))
c           shift PW expansions
            do j=1,nlistpw(ibox)
               jbox=listpw(j,ibox)
               call gnd_find_pwshift_ind(ndim,iperiod,centers(1,ibox),
     1             centers(1,jbox),bs0,xmin,nmax,ind)
               moiwork(3)=moiwork(3)+1_8
               call gnd_shiftpw(nd,nexp,rmlexp(iaddr(1,jbox)),
     1             rmlexp(iaddr(2,ibox)),wpwshift(1,ind))
            enddo
        enddo
C$OMP END PARALLEL DO        
 1300 continue
c      
      call cpu_time(time2)
C$    time2=omp_get_wtime()
      timeinfo(4) = timeinfo(4)+time2-time1


cccc      call prin2('timeinfo4=*',time2-time1,1)








      
      if(ifprint.ge.1)
     1    call prinf('=== STEP 4 (split loc pwexps) ===*',i,0)


      call cpu_time(time1)
C$    time1=omp_get_wtime()


      do 1400 ilev = nlevstart,nlevels-1
        klev = nlevels - ilev
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(ibox,jbox,i,nchild,k)
C$OMP$SCHEDULE(DYNAMIC)
        do ibox = itree(2*ilev+1),itree(2*ilev+2)
           nchild = itree(iptr(4)+ibox-1)
           if (nchild.gt.0) then
              do i=1,nchild
                 jbox = itree(iptr(5)+mc*(ibox-1)+i-1)
c                Ancestor closure ensures parent local exists.
                 if (itarget(jbox).eq.0) cycle
                 call gnd_find_msshift_ind(ndim,centers(1,jbox),
     1               centers(1,ibox),k)
                 moiwork(4)=moiwork(4)+1_8
                 call gnd_shiftpw_loc(nd,nexp,rmlexp(iaddr(2,ibox)),
     1               rmlexp(iaddr(2,jbox)),wpwmsshift(1,k,klev))
              enddo
           endif
        enddo
C$OMP END PARALLEL DO        
 1400 continue
      
      call cpu_time(time2)
C$    time2=omp_get_wtime()
      timeinfo(5) = timeinfo(5)+time2-time1









      
      if(ifprint.ge.1)
     1    call prinf('=== STEP 5 (eval loc pwexps) ===*',i,0)

c     ... step 5, evaluate all local expansions

      call cpu_time(time1)
C$    time1=omp_get_wtime()

      do 1500 ilev = nlevstart,nlevels
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(ibox,nchild)
C$OMP$SCHEDULE(DYNAMIC)
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
           if (ifpwexp(ibox).eq.1) then
             nchild = itree(iptr(4)+ibox-1)
             if(nchild.eq.0) then
               if (itarget(ibox).eq.0) cycle
               moiwork(5)=moiwork(5)+1_8
               call gnd_pw2pgh(ndim,nd,norder,npw,
     1            rmlexp(iaddr(2,ibox)),tab_pw2pot(1,1,ilev),
     2            tab_pw2der(1,1,ilev),tab_pw2dxx(1,1,ilev),ifpgh,
     3            pot(1,1,ibox),grad(1,1,1,merge(ibox,1,ifpgh.ge.2)),hess(1,1,1,merge(ibox,1,ifpgh.ge.3)))
             endif
           endif
        enddo
C$OMP END PARALLEL DO        
 1500 continue
      
      call cpu_time(time2)
C$    time2 = omp_get_wtime()      
      timeinfo(6) = timeinfo(6)+time2-time1





      




      
 1800 continue

      if(ifprint .ge. 1)
     1     call prinf('=== STEP 6 (direct interactions) =====*',i,0)
c
cc

      call cpu_time(time1)
C$    time1=omp_get_wtime()
      if (npwlevel.eq.0.and.iperiod.eq.0) goto 2500
      
      do 2000 ilev = 0,nlevend
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(ibox,jbox,j,nl1,ixyz,jlev,bs)
C$OMP$PRIVATE(i,k,nimage,iimage,centertmp,iperiodtmp,bsh,dxyz)
C$OMP$SCHEDULE(DYNAMIC)  
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
c        ibox is the target box            
           if (itarget(ibox).eq.0) cycle
           nl1 = nlist1(ibox)
           do j=1,nl1
cccc       jbox is the source box
             jbox = list1(j,ibox)
             jlev = itree(iptr(2)+jbox-1)
             bs = boxsize(jlev)
             if (iperiod.eq.1.and.jlev.eq.0) then
                call gnd_pghloc_per0(ndim,nd,norder,
     1              fvals(1,1,jbox),ifpgh,pot(1,1,ibox),
     2              grad(1,1,1,merge(ibox,1,ifpgh.ge.2)),hess(1,1,1,merge(ibox,1,ifpgh.ge.3)),nloctab,
     3              tab_loc(1,1,-nloctab,ilev),
     4              tabx_loc(1,1,-nloctab,ilev),
     5              tabxx_loc(1,1,-nloctab,ilev),
     6              ind_loc(1,1,-nloctab,ilev),
     7              centers(1,ibox),centers(1,jbox),bs,bs0,
     8              mrefinelev,1,nwork0)
                moiwork(6)=moiwork(6)+nwork0
             elseif (iperiod.eq.1.and.jlev.eq.1) then
                iperiodtmp=0
                call gnd_find_loctab_ind(ndim,iperiodtmp,
     1              centers(1,ibox),centers(1,jbox),bs,bs0,
     2              mrefinelev,ixyz)
                moiwork(6)=moiwork(6)+1_8
                call gnd_tens_prod_to_pghloc(ndim,nd,norder,
     1              fvals(1,1,jbox),ifpgh,pot(1,1,ibox),
     2              grad(1,1,1,merge(ibox,1,ifpgh.ge.2)),hess(1,1,1,merge(ibox,1,ifpgh.ge.3)),nloctab,
     3              tab_loc(1,1,-nloctab,ilev),
     4              tabx_loc(1,1,-nloctab,ilev),
     5              tabxx_loc(1,1,-nloctab,ilev),
     6              ind_loc(1,1,-nloctab,ilev),
     5              ixyz)
                nimage=0
                bsh=bs*0.25d0
                do i=1,ndim
                   iimage(i)=0
                   dxyz(i)=centers(i,jbox)-centers(i,ibox)
                   if (abs(dxyz(i)).gt.bsh) iimage(i)=1
                   if (iimage(i).eq.1) nimage=nimage+1
                enddo
c add image boxes. There should be dimension independent way
c of doing this. For now, do it in the simplest way possible 
c for two and three dimensions!
                if (nimage.gt.0) then
c first image, always farthest from the original source box
                   do i=1,ndim
                      if (dxyz(i).lt.-bsh) then
                         centertmp(i,1)=centers(i,jbox)+bs0
                      elseif (dxyz(i).gt. bsh) then
                         centertmp(i,1)=centers(i,jbox)-bs0
                      else
                         centertmp(i,1)=centers(i,jbox)
                      endif
                   enddo
                   if (nimage.eq.2 .and.ndim.eq.2) then
                      centertmp(1,2)=centers(1,jbox)
                      centertmp(2,2)=centertmp(2,1)

                      centertmp(1,3)=centertmp(1,1)
                      centertmp(2,3)=centers(2,jbox)
                   endif

                   if (nimage.eq.2 .and.ndim.eq.3) then
                      if (iimage(1).eq.0) then
                         centertmp(1,2)=centers(1,jbox)
                         centertmp(1,3)=centers(1,jbox)

                         centertmp(2,2)=centers(2,jbox)
                         centertmp(3,2)=centertmp(3,1)

                         centertmp(2,3)=centertmp(2,1)
                         centertmp(3,3)=centers(3,jbox)
                      endif
                      if (iimage(2).eq.0) then
                         centertmp(2,2)=centers(2,jbox)
                         centertmp(2,3)=centers(2,jbox)

                         centertmp(1,2)=centers(1,jbox)
                         centertmp(3,2)=centertmp(3,1)

                         centertmp(1,3)=centertmp(1,1)
                         centertmp(3,3)=centers(3,jbox)
                      endif
                      if (iimage(3).eq.0) then
                         centertmp(3,2)=centers(3,jbox)
                         centertmp(3,3)=centers(3,jbox)

                         centertmp(1,2)=centers(1,jbox)
                         centertmp(2,2)=centertmp(2,1)

                         centertmp(1,3)=centertmp(1,1)
                         centertmp(2,3)=centers(2,jbox)
                      endif                      
                   endif
                   
                   if (nimage.eq.3 .and.ndim.eq.3) then
                      centertmp(1,2)=centertmp(1,1)
                      centertmp(2,2)=centers(2,jbox)
                      centertmp(3,2)=centers(3,jbox)

                      centertmp(1,3)=centers(1,jbox)
                      centertmp(2,3)=centertmp(2,1)
                      centertmp(3,3)=centers(3,jbox)
                      
                      centertmp(1,4)=centers(1,jbox)
                      centertmp(2,4)=centers(2,jbox)
                      centertmp(3,4)=centertmp(3,1)

                      centertmp(1,5)=centertmp(1,1)
                      centertmp(2,5)=centertmp(2,1)
                      centertmp(3,5)=centers(3,jbox)

                      centertmp(1,6)=centertmp(1,1)
                      centertmp(2,6)=centers(2,jbox)
                      centertmp(3,6)=centertmp(3,1)
                      
                      centertmp(1,7)=centers(1,jbox)
                      centertmp(2,7)=centertmp(2,1)
                      centertmp(3,7)=centertmp(3,1)
                   endif
                   
                   do k=1,2**nimage-1
                      call gnd_find_loctab_ind(ndim,iperiodtmp,
     1                    centers(1,ibox),centertmp(1,k),bs,bs0,
     2                    mrefinelev,ixyz)
                      moiwork(6)=moiwork(6)+1_8
                      call gnd_tens_prod_to_pghloc(ndim,nd,norder,
     1                    fvals(1,1,jbox),ifpgh,pot(1,1,ibox),
     2                    grad(1,1,1,merge(ibox,1,ifpgh.ge.2)),hess(1,1,1,merge(ibox,1,ifpgh.ge.3)),nloctab,
     3                    tab_loc(1,1,-nloctab,ilev),
     4                    tabx_loc(1,1,-nloctab,ilev),
     5                    tabxx_loc(1,1,-nloctab,ilev),
     6                    ind_loc(1,1,-nloctab,ilev),
     7                    ixyz)
                   enddo
                endif
             else
                call gnd_find_loctab_ind(ndim,iperiod,
     1              centers(1,ibox),centers(1,jbox),bs,bs0,
     2              mrefinelev,ixyz)
c                call prinf('ixyz=*',ixyz,ndim)
                moiwork(6)=moiwork(6)+1_8
                call gnd_tens_prod_to_pghloc(ndim,nd,norder,
     1              fvals(1,1,jbox),ifpgh,pot(1,1,ibox),
     2              grad(1,1,1,merge(ibox,1,ifpgh.ge.2)),hess(1,1,1,merge(ibox,1,ifpgh.ge.3)),nloctab,
     3              tab_loc(1,1,-nloctab,ilev),
     4              tabx_loc(1,1,-nloctab,ilev),
     5              tabxx_loc(1,1,-nloctab,ilev),
     6              ind_loc(1,1,-nloctab,ilev),
     5              ixyz)
             endif
            enddo
         enddo
C$OMP END PARALLEL DO         
 2000 continue
c
 2500 continue
      call cpu_time(time2)
C$    time2=omp_get_wtime()  
      timeinfo(7) = timeinfo(7)+time2-time1

      if (ifnewtree .eq.0) then
         goto 5000
      else
         goto 4000
      endif








      
 3000 continue
      if(ifprint .ge. 1)
     $     call prinf('=== STEP 7 (asymptotic regime) =====*',i,0)

      call cpu_time(time1)
C$    time1=omp_get_wtime()

c     evaluate potential
      call treedata_eval_pot_nd_asym(ndim,nd,delta,ipoly,nasym,
     1    nlevels,itree,iptr,boxsize,norder,fvals,pot)

      itype=0
      iffast=1
      if (iffast.eq.0) goto 3200 
c     use spectral differentiation to evaluate gradient and hessian
      if (ifpgh.eq.2) then
         allocate(fcoefs(nd,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         call treedata_trans_nd(ndim,nd,itype,nlevels,itree,
     1       iptr,boxsize,norder,pot,fcoefs,umat_nd)
         call treedata_evalg_nd(ndim,nd,ipoly,nlevels,itree,iptr,
     1       boxsize,norder,fcoefs,grad)
      endif
      
      if (ifpgh.eq.3) then
         allocate(fcoefs(nd,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         call treedata_trans_nd(ndim,nd,itype,nlevels,itree,
     1       iptr,boxsize,norder,pot,fcoefs,umat_nd)
         call treedata_evalgh_nd(ndim,nd,ipoly,nlevels,itree,iptr,
     1       boxsize,norder,fcoefs,grad,hess)
      endif
      goto 3500
      
 3200 continue

c     slow version of asymptotics
c     also use asymptotic expansion to evaluate gradient and hessian
      if (ifpgh.eq.2) then
         allocate(fcoefs(nd,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         allocate(gvals(nd,ndim,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900

         call treedata_trans_nd(ndim,nd,itype,nlevels,itree,
     1       iptr,boxsize,norder,fvals,fcoefs,umat_nd)
         call treedata_evalg_nd(ndim,nd,ipoly,nlevels,itree,iptr,
     1       boxsize,norder,fcoefs,gvals)
         ng=nd*ndim
         call treedata_eval_pot_nd_asym(ndim,ng,delta,ipoly,nasym,
     1       nlevels,itree,iptr,boxsize,norder,gvals,grad)
      endif
      
      if (ifpgh.eq.3) then
         allocate(fcoefs(nd,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         allocate(gvals(nd,ndim,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         allocate(hvals(nd,nhess,npbox,nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
         
         call treedata_trans_nd(ndim,nd,itype,nlevels,itree,
     1       iptr,boxsize,norder,fvals,fcoefs,umat_nd)
         call treedata_evalgh_nd(ndim,nd,ipoly,nlevels,itree,iptr,
     1       boxsize,norder,fcoefs,gvals,hvals)
         ng=nd*ndim
         nh=nd*nhess
         call treedata_eval_pot_nd_asym(ndim,ng,delta,ipoly,nasym,
     1       nlevels,itree,iptr,boxsize,norder,gvals,grad)
         call treedata_eval_pot_nd_asym(ndim,nh,delta,ipoly,nasym,
     1       nlevels,itree,iptr,boxsize,norder,hvals,hess)
      endif

 3500 continue
      call cpu_time(time2)
C$    time2=omp_get_wtime()  
      timeinfo(8) = timeinfo(8)+time2-time1

      if (ifnewtree .eq.0) then
         goto 5000
      else
         goto 4000
      endif






      
 4000 continue
      if(ifprint .ge. 1)
     $     call prinf('=== STEP 8 (refine if needed) ===*',i,0)

      call cpu_time(time1)
C$    time1=omp_get_wtime()

      mc=2**ndim
      call get_child_box_sign(ndim,isgn)

      if (.not.allocated(ifrefine)) then
         allocate(ifrefine(nboxes),irefinelev(nboxes),
     1       imaxrefinelev(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      elseif (size(ifrefine).lt.nboxes) then
         deallocate(ifrefine,irefinelev,imaxrefinelev)
         allocate(ifrefine(nboxes),irefinelev(nboxes),
     1       imaxrefinelev(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      endif

      iptype=2
      eta=1.0d0

      allocate(rmask(npbox),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      call tens_prod_get_rmask(ndim,iptype,norder,npbox,
     1    rmask,rsum)
      
      if(iptype.eq.2) rsc = sqrt(1.0d0/boxsize(0)**ndim)
      if(iptype.eq.1) rsc = (1.0d0/boxsize(0)**ndim)
      if(iptype.eq.0) rsc = 1.0d0

      if (ifmoisym.eq.1) then
         call moi_sync_quad_leaves(nd,norder,nlevels,itree,iptr,
     1       itarget,pot,coefsp,0)
      else
         do ibox=2,itree(2*nlevels+2)
            if (itarget(ibox).eq.0.and.itree(iptr(4)+ibox-1).eq.0) then
               call moi_image_leaf(nd,ibox,norder,itree,iptr,centers,
     1             pot,coefsp,0,ier_moi,image_src)
               if (ier_moi.ne.0) then
                  ifnewtree=-3
                  return
               endif
            endif
         enddo
      endif

c     The common tree is driven by the largest per-channel ratio.
      call moi_channel_norms(ndim,ipoly,nd,nlevels,itree,
     1    iptr,boxsize,norder,npbox,pot,channel_norm)
      channel_tol=eps*(rsc*channel_norm)
      reps=1d0
      call get_environment_variable('MOI_DECISIONS',logdec)
      audit=0d0
      audit(1)=maxval(channel_norm)
      
      nboxes0 = itree(2*nlevels+2)
      if(ifprint.ge.1) call prinf('before refinement, nboxes0=*',
     1    nboxes0,1)


      do ibox=1,nboxes0
         ifrefine(ibox)=0
         irefinelev(ibox)=0
         imaxrefinelev(ibox)=0
      enddo

c     convert potential to its polynomial expansion coefficients
      itype=0
      do ilev = 0,nlevels
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            if (itree(iptr(4)+ibox-1).eq.0.and.
     1          itarget(ibox).ne.0) then
               call ortho_trans_nd(ndim,nd,itype,norder,
     1             pot(1,1,ibox),coefsp(1,1,ibox),umat_nd)
            endif
         enddo
      enddo
      if (ifmoisym.eq.1) then
         call moi_sync_quad_leaves(nd,norder,nlevels,itree,iptr,
     1       itarget,pot,coefsp,1)
      else
         do ibox=2,itree(2*nlevels+2)
            if (itarget(ibox).eq.0.and.itree(iptr(4)+ibox-1).eq.0) then
               call moi_image_leaf(nd,ibox,norder,itree,iptr,centers,
     1             pot,coefsp,1,ier_moi,image_src)
               if (ier_moi.ne.0) then
                  ifnewtree=-3
                  return
               endif
            endif
         enddo
      endif

c     Extra samples use the same kernel and source tree on a closed
c     grid, never the potential interpolant being checked. Retain a
c     relative roundoff floor for each source channel independently.
      if(probe_active) then
         allocate(probe(nd,81),probe_tab(max(1,npw),3,0:nlevels),
     1        stat=ier_alloc)
         if(ier_alloc.ne.0) then
            ifnewtree=-2
            return
         endif
         if(nexp.gt.0) then
            do ilev=max(0,npwlevel),nlevels
               call mk_pw2pgh_tables(3,npw,ts,(/-1d0,0d0,1d0/),
     1            delta0,boxsize(ilev),probe_tab(1,1,ilev),
     2            probe_der,probe_dxx)
            enddo
         endif
         source_peak=0d0
         do ibox=1,nboxes0
            if(itree(iptr(4)+ibox-1).ne.0) cycle
            do i=1,npbox
               source_peak=max(source_peak,abs(fvals(:,i,ibox)))
            enddo
         enddo
         channel_tol=max(channel_tol,
     1       (128d0*epsilon(1d0)*pi*delta)*source_peak)
      endif
      audit(2)=maxval(channel_tol)

c     Initial MOI boxes are sorted by quadrant within each level.
c     Decide for physical receivers first, then reuse the decision for
c     the images. This also applies at the last permitted level.
      limit_hit=.false.
      do ilev=0,nlevels
         rscale=(boxsize(ilev)/2d0)**eta
         do ibox=itree(2*ilev+1),itree(2*ilev+2)
            if(itree(iptr(4)+ibox-1).ne.0) cycle
            if(wall_h.eq.0d0.and.maxval(centers(:,ibox)).gt.1d0) then
               image_id=moi_physical_leaf(ibox,itree,iptr,centers)
               if(image_id.lt.1.or.image_id.ge.ibox) then
                  ifnewtree=-3
                  return
               endif
               ifrefine(ibox)=ifrefine(image_id)
               imaxrefinelev(ibox)=imaxrefinelev(image_id)
               cycle
            endif
            call moi_tail_ratio(nd,npbox,coefsp(1,1,ibox),
     1           rmask,rscale,rsum,channel_tol,erra)
            wall_ratio=0d0
            if(boxsize(ilev).gt.wall_h) then
               wall_ratio=moi_wall_ratio(nd,norder,
     1             coefsp(1,1,ibox),centers(1,ibox),
     2             boxsize(ilev),channel_tol)
               erra=max(erra,wall_ratio)
            endif
            if(probe_active.and.erra.le.reps) then
               nprobe=3
               if(ifpwexp(ibox).eq.0.and.
     1            boxsize(ilev).ge.32d0*sqrt(delta)) nprobe=9
               probe(:,1:nprobe*nprobe)=0d0
               if(ifpwexp(ibox).eq.1) then
                  call moi_probe_packed(nd,npw,rmlexp(iaddr(2,ibox)),
     1               probe_tab(1,1,ilev),probe)
               endif
               call moi_probe_ratio(nd,norder,ibox,centers,boxsize,
     1             itree(iptr(2)),nlist1(ibox),list1(1,ibox),delta,
     2             fvals,umat,coefsp(1,1,ibox),channel_tol,nprobe,
     3             probe,probe_ratio)
               erra=max(erra,probe_ratio)
            endif
            if(logdec.eq.'1')write(*,*) 'DEC ',
     1          itree(iptr(2)+ibox-1),centers(:,ibox),erra,reps
            if(erra.le.reps) cycle
            if(ilev.eq.nlevels) then
               if(wall_ratio.gt.reps) wall_missed=.true.
               limit_hit=.true.
            else
               ifrefine(ibox)=1
               imaxrefinelev(ibox)=
     1            ceiling(log(erra/reps)/log(2.0d0)/norder)
            endif
         enddo
      enddo
      if(limit_hit.and..not.ifclamp) then
         ifnewtree=-2
         return
      endif
      nrefine=0
      maxrefinelev=0
      lev_minleaf=nlevels
      iflocref=0
      do ilev = 0,nlevels-1
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            if (ifrefine(ibox).eq.1) then
               nrefine=nrefine+1
               lev_minleaf=min(lev_minleaf,ilev)
               if (nlist1(ibox).gt.0) iflocref=1
            endif
            if (imaxrefinelev(ibox).gt. maxrefinelev)
     1          maxrefinelev=imaxrefinelev(ibox)
c     add irefaddr(2,ibox) for openmp refinement!
         enddo
      enddo

      if (nrefine.gt.0) then
         mrefinelev=min(6,max(3,nlevels-lev_minleaf))
         if (iflocref.eq.1) then
            if (allocated(tab_loc)) then
               deallocate(tab_loc,tabx_loc,tabxx_loc,ind_loc)
            endif
            nloctab=2**(mrefinelev+1)*(mrefinelev+3)
            allocate(tab_loc(norder,norder,-nloctab:nloctab,0:nlevels),
     1          tabx_loc(norder,norder,-nloctab:nloctab,0:nlevels),
     2          tabxx_loc(norder,norder,-nloctab:nloctab,0:nlevels),
     3          ind_loc(2,norder+1,-nloctab:nloctab,0:nlevels),
     4          stat=ier_alloc)
            if (ier_alloc.ne.0) then
               ifnewtree=-2
               return
            endif
            nnodes=50
            do ilev = 0,nlevels
               call mk_loctab_all(eps,ipoly,norder,nnodes,delta,
     1             boxsize(ilev),mrefinelev,nloctab,
     2             tab_loc(1,1,-nloctab,ilev),
     3             tabx_loc(1,1,-nloctab,ilev),
     4             tabxx_loc(1,1,-nloctab,ilev),
     5             ind_loc(1,1,-nloctab,ilev))
            enddo
         endif
      endif

      nmaxrefine=0
      do ilev = 0,nlevels-1
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            if (imaxrefinelev(ibox).eq.maxrefinelev)
     1          nmaxrefine=nmaxrefine+1
         enddo
      enddo
      
      if(ifprint.ge.1) call prinf('nrefine=*',nrefine,1)
      if(ifprint.ge.1) call prinf('nmaxrefine=*',nmaxrefine,1)
      if(ifprint.ge.1) call prinf('maxrefinelev=*',maxrefinelev,1)

cccc      call prinf('ifrefine=*',ifrefine,nboxes)

      do i=0,nlevels
         nblock(i)=0
      enddo

      nrefpw=0
      caprefpw=0
      if (nexp.gt.0) then
         allocate(pwchild(nexp*nd),stat=ier_pw)
         if (ier_pw.ne.0) then
            ifnewtree=-2
            return
         endif
      endif

c     recalculate pot, grad, hessian if necessary
      nnewboxes=0
      ifirst=1
      ilast=nboxes0
      do while(ifirst.le.ilast)
      do iphase=1,2
      do ibox=ifirst,ilast
         if ((maxval(centers(:,ibox)).lt.1d0).neqv.
     1       (iphase.eq.1)) cycle
         if (ifrefine(ibox).eq.1) then
            ilev=itree(iptr(2)+ibox-1)
            bsh = boxsize(ilev)/4
            rscale=bsh**eta
c           nchild of ibox
            itree(iptr(4)+ibox-1)=mc
            
            do j=1,mc
               nnewboxes=nnewboxes+1
               jbox = nboxes0+nnewboxes
               if(jbox.gt.nboxes.or.ilev.ge.nlevels)then
                  ifnewtree=-2
                  return
               endif
               audit(3)=nnewboxes
               ifrefine(jbox)=0
               imaxrefinelev(jbox)=0

c              copy list1,ifpwexp info
               ifpwexp(jbox)=ifpwexp(ibox)
               nl1=nlist1(ibox)
               nlist1(jbox)=nl1
               do i=1,nl1
                  list1(i,jbox)=list1(i,ibox)
               enddo
               
               irefinelev(jbox)=irefinelev(ibox)+1
cccc               print *, ibox, jbox
               do k=1,ndim
                  centers(k,jbox) = centers(k,ibox)+isgn(k,j)*bsh
               enddo
c              parent
               itree(iptr(3)+jbox-1)=ibox
c              nchild of jbox
               itree(iptr(4)+jbox-1)=0
c              jbox's children
               do l=1,mc
                  itree(iptr(5)+mc*(jbox-1)+l-1) = -1
               enddo
c              ibox's children
               itree(iptr(5)+mc*(ibox-1)+j-1)=jbox
c              jbox's level
               jlev=ilev+1
               itree(iptr(2)+jbox-1) = jlev
               nblock(jlev)=nblock(jlev)+1

               itarget(jbox)=0
               if(maxval(centers(:,jbox)).lt.1d0) itarget(jbox)=1
               if(itarget(jbox).eq.0) then
                  call moi_image_leaf(nd,jbox,norder,itree,iptr,
     1                centers,pot,coefsp,1,ier_moi,image_src)
                  if (ier_moi.ne.0) then
                     ifnewtree=-3
                     return
                  endif
                  ifrefine(jbox)=ifrefine(image_src)
                  cycle
               endif
               pot(1:nd,1:npbox,jbox)=0.0d0
c              evaluate plane wave expansion
               if (ifpwexp(jbox).eq.1) then
                  call gnd_find_msshift_ind(ndim,centers(1,jbox),
     1                centers(1,ibox),k)
                  if (ibox.le.nboxes0) then
                     call gnd_shiftpw_loc(nd,nexp,rmlexp(iaddr(2,ibox)),
     1                   pwchild,wpwmsshift(1,k,nlevels-ilev))
                  else
                     call gnd_shiftpw_loc(nd,nexp,
     1                   pwref(1,iaddr(2,ibox)),
     2                   pwchild,wpwmsshift(1,k,nlevels-ilev))
                  endif
                  call gnd_pw2pgh(ndim,nd,norder,npw,
     1                pwchild,tab_pw2pot(1,1,jlev),
     2                tab_pw2der(1,1,jlev),tab_pw2dxx(1,1,jlev),
     3                ifpgh,pot(1,1,jbox),grad(1,1,1,merge(jbox,1,ifpgh.ge.2)),
     4                hess(1,1,1,merge(jbox,1,ifpgh.ge.3)))
               endif
               audit(5)=audit(5)+nl1
c              evaluate local interactions
               do k=1,nl1
c              Note that jbox is the target box, kbox is the source box
c              list1 can be used without any change since it's symmetric
c              w.r.t source and target boxes
                  kbox = list1(k,jbox)
                  klev = itree(iptr(2)+kbox-1)
                  bs = boxsize(klev)
                  if (iperiod.eq.1.and.klev.eq.0) then
                     call gnd_pghloc_per0(ndim,nd,norder,
     1                   fvals(1,1,kbox),ifpgh,pot(1,1,jbox),
     2                   grad(1,1,1,merge(jbox,1,ifpgh.ge.2)),hess(1,1,1,merge(jbox,1,ifpgh.ge.3)),nloctab,
     3                   tab_loc(1,1,-nloctab,jlev),
     4                   tabx_loc(1,1,-nloctab,jlev),
     5                   tabxx_loc(1,1,-nloctab,jlev),
     6                   ind_loc(1,1,-nloctab,jlev),
     7                   centers(1,jbox),centers(1,kbox),bs,bs0,
     8                   mrefinelev,0,nwork0)
                  else
                     call gnd_find_loctab_ind(ndim,iperiod,
     1                   centers(1,jbox),centers(1,kbox),
     2                   bs,bs0,mrefinelev,ixyz)
                     call gnd_tens_prod_to_pghloc(ndim,nd,norder,
     1                   fvals(1,1,kbox),ifpgh,pot(1,1,jbox),
     2                   grad(1,1,1,merge(jbox,1,ifpgh.ge.2)),hess(1,1,1,merge(jbox,1,ifpgh.ge.3)),
     3                   nloctab,tab_loc(1,1,-nloctab,jlev),
     4                   tabx_loc(1,1,-nloctab,jlev),
     5                   tabxx_loc(1,1,-nloctab,jlev),
     6                   ind_loc(1,1,-nloctab,jlev),ixyz)
                  endif
               enddo
               
               call ortho_trans_nd(ndim,nd,0,norder,pot(1,1,jbox),
     1             coefsp(1,1,jbox),umat_nd)
               call moi_tail_ratio(nd,npbox,coefsp(1,1,jbox),
     1             rmask,rscale,rsum,channel_tol,erra)
               wall_ratio=0d0
               if (boxsize(jlev).gt.wall_h) then
                  wall_ratio=moi_wall_ratio(nd,norder,
     1                coefsp(1,1,jbox),centers(1,jbox),
     2                boxsize(jlev),channel_tol)
                  erra=max(erra,wall_ratio)
               endif
               probe_ratio=0d0
               if(probe_active.and.wall_ratio.le.reps.and.
     1             (erra.le.reps.or.(ifclamp.and.
     2              erra.le.4d0*2d0**norder*reps))) then
                  nprobe=3
                  if(ifpwexp(jbox).eq.0.and.
     1               boxsize(jlev).ge.32d0*sqrt(delta)) nprobe=9
                  probe(:,1:nprobe*nprobe)=0d0
                  if(ifpwexp(jbox).eq.1) then
                     call g2d_pw2pot(nd,3,npw,pwchild,
     1                   probe_tab(1,1,jlev),probe)
                  endif
                  call moi_probe_ratio(nd,norder,jbox,centers,boxsize,
     1                itree(iptr(2)),nlist1(jbox),list1(1,jbox),delta,
     2                fvals,umat,coefsp(1,1,jbox),channel_tol,nprobe,
     3                probe,probe_ratio)
                  erra=max(erra,probe_ratio)
               endif
               if(logdec.eq.'1')write(*,*) 'DEC ',
     1             itree(iptr(2)+jbox-1),centers(:,jbox),erra,reps
cccc               print *, 'erra=',erra, ibox, jbox
               if(erra.gt.reps) then
                  ifrefine(jbox)=1
                  kbox=jbox
                  do k=1,mrefinelev+1
                     kdad=itree(iptr(3)+kbox-1)
                     if (kdad.le.nboxes0) exit
                     kbox=kdad
                  enddo
c                 The predicted depth is only a hint. Relax the tail
c                 test in explicitly capped runs only, never the wall.
                  if (ifclamp.and.wall_ratio.le.reps.and.
     1                probe_ratio.le.reps.and.
     1                k.ge.imaxrefinelev(kdad).and.
     2                erra.le.4.0d0*(2.0d0**norder)*reps) then
                     ifrefine(jbox)=0
                  endif
                  if (ifrefine(jbox).eq.1.and.
     1                (k.ge.mrefinelev.or.jlev.ge.nlevels)) then
                     if (wall_ratio.gt.reps) wall_missed=.true.
                     if (.not.ifclamp.or.jlev.lt.nlevels) then
                        ifnewtree=-2
                        return
                     endif
                     ifrefine(jbox)=0
                  endif
               endif
               if (ifrefine(jbox).eq.1.and.jlev.lt.nlevels
     1             .and.itarget(jbox).ne.0.and.ifpwexp(jbox).eq.1) then
                  if (nrefpw.ge.caprefpw) then
                     if (caprefpw.eq.0) then
                        caprefpw=64
                        allocate(pwref(nexp*nd,caprefpw),stat=ier_pw)
                        if (ier_pw.ne.0) then
                           ifnewtree=-2
                           return
                        endif
                     else
                        allocate(pwtmp(nexp*nd,2*caprefpw),stat=ier_pw)
                        if (ier_pw.ne.0) then
                           ifnewtree=-2
                           return
                        endif
                        pwtmp(:,1:caprefpw)=pwref(:,1:caprefpw)
                        call move_alloc(pwtmp,pwref)
                        caprefpw=2*caprefpw
                     endif
                  endif
                  nrefpw=nrefpw+1
                  iaddr(2,jbox)=nrefpw
                  pwref(:,nrefpw)=pwchild
               endif
                  
            enddo
         endif
      enddo
      enddo
      ifirst=ilast+1
      ilast=nboxes0+nnewboxes
      enddo

      if (.not.allocated(nboxid)) then
         allocate(nboxid(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      elseif (size(nboxid).lt.nboxes) then
         deallocate(nboxid)
         allocate(nboxid(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      endif
      ilevstart(0)=0
      call cumsum(nlevels+1,nblock(0),ilevstart(1))

      do j=1,nnewboxes
         jbox=nboxes0+j
         jlev=itree(iptr(2)+jbox-1)
         ilevstart(jlev)=ilevstart(jlev)+1
         nboxid(ilevstart(jlev))=jbox
      enddo
      if(ifprint .ge. 1) call prinf('nnewboxes=*',nnewboxes,1)

c     call tree_reorg
      if (nnewboxes.eq.0) goto 4600
      call fgt_vol_tree_reorg(ndim,nboxes,nd,npbox,
     1    nblock,nboxid,nnewboxes,nboxes0,
     2    centers,nlevels,itree(iptr(1)),itree(iptr(2)),
     3    itree(iptr(3)),itree(iptr(4)),itree(iptr(5)),
     4    ifpgh,pot,coefsp,grad,hess)
      if(nnewboxes.lt.0) goto 9900

 4600 continue
      nboxes1=itree(2*nlevels+2)
      if(ifprint .ge. 1) then
         call prinf('after refinement, nlevels=*', nlevels,1)
         call prinf('and nboxes=*', nboxes1,1)
      endif
      
      call cpu_time(time2)
C$    time2=omp_get_wtime()  
      timeinfo(9) = timeinfo(9)+time2-time1

      if(ifprint.ge.1) call prinf('laddr=*',itree(iptr(1)),
     1    2*(nlevels+1))
      if (nlevels.lt.2.and.nnewboxes.eq.0) goto 5000
      
      




      

      if(ifprint .ge. 1)
     $     call prinf('=== STEP 9 (coarsen if possible) ===*',i,0)
c

      call cpu_time(time1)
C$    time1=omp_get_wtime()

      if (.not.allocated(ifdelete)) then
         allocate(ifdelete(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      elseif (size(ifdelete).lt.nboxes) then
         deallocate(ifdelete)
         allocate(ifdelete(nboxes),stat=moi_alloc)
         if(moi_alloc.ne.0) goto 9900
      endif
      call vol_tree_coarsen_moi(nd,ndim,channel_tol,ipoly,norder,
     3    npbox,
     1    nboxes,nlevels,ltree,itree,iptr,centers,boxsize,
     2    ifpgh,pot,coefsp,grad,hess,
     3    nblock,nboxid,ndelboxes,ifdelete,wall_h)
      if(ndelboxes.lt.0) goto 9900
      if(ifprint .ge. 1) call prinf('ndelboxes=*', ndelboxes,1)
      if(ifprint .ge. 1) call prinf('nblock=*', nblock,nlevels+1)
      audit(4)=ndelboxes
      if (ndelboxes.gt.0) then
         call fgt_vol_tree_reorg_after_coarsen(ndim,nboxes,nd,npbox,
     1       nblock,nboxid,ndelboxes,ifdelete,
     2       centers,nlevels,itree(iptr(1)),itree(iptr(2)),
     3       itree(iptr(3)),itree(iptr(4)),itree(iptr(5)),
     4       ifpgh,pot,coefsp,grad,hess)
         if(ndelboxes.lt.0) goto 9900
      endif
      call cpu_time(time2)
C$    time2=omp_get_wtime()  
      timeinfo(10) = timeinfo(10)+time2-time1

      if(ifprint.ge.1)
     1    call prinf('after coarsening, nlevels=*', nlevels,1)
      nboxes0=itree(2*nlevels+2)
      if(ifprint.ge.1)
     1    call prinf('and nboxes0=*', nboxes0,1)
cccc      call prinf('laddr=*', itree(iptr(1)),2*(nlevels+1))
cccc      goto 5000      


      





 4800 continue
      if (nnewboxes.eq.0.and.ndelboxes.eq.0) goto 5000
      if (nlevels.lt.2) goto 5000
      if(ifprint .ge. 1)
     1    call prinf('=== STEP 10 (2:1 rebalance) ===*',i,0)
c

      call cpu_time(time1)
C$    time1=omp_get_wtime()
      nboxes0=itree(2*nlevels+2)
      call computecoll(ndim,nlevels,nboxes0,itree(iptr(1)),
     1    boxsize,centers,itree(iptr(3)),itree(iptr(4)),
     2    itree(iptr(5)),iperiod0,itree(iptr(6)),itree(iptr(7)))

      call vol_tree_fix_lr_interp(ndim,nd,ipoly,iperiod0,norder,npbox,
     1    ifpgh,pot,coefsp,grad,hess,
     2    nboxes,nlevels,centers,boxsize,nboxes0,nlevels,
     3    itree(iptr(1)),itree(iptr(2)),itree(iptr(3)),itree(iptr(4)),
     4    itree(iptr(5)),itree(iptr(6)),itree(iptr(7)))
      if (nboxes0.lt.0) then
         ifnewtree=-2
         return
      endif
      call cpu_time(time2)
C$    time2=omp_get_wtime()  
      timeinfo(11) = timeinfo(11)+time2-time1

      nboxes0=itree(2*nlevels+2)
      if(ifprint .ge. 1)
     1    call prinf('after 2:1 rebalancing, nboxes=*', nboxes0,1)
cccc      call prinf('laddr=*', itree(iptr(1)),2*(nlevels+1))
      







      
 5000 continue
c     Coarsening and balancing move physical as well as image boxes.
      if(ifnewtree.eq.1)then
        do ibox=1,itree(2*nlevels+2)
          itarget(ibox)=0
          if(ibox.eq.1.or.maxval(centers(:,ibox)).lt.1d0)
     1       itarget(ibox)=1
        enddo
      endif
      if(ifprint .ge. 1)
     $     call prinf('=== STEP 11 (extra targets) ===*',i,0)
c

      call cpu_time(time1)
C$    time1=omp_get_wtime()

c     compute expansion coefficients for potential, gradient, and hessian

      iffast=0

      if (iffast.eq.0) then
         if (ifpghtarg.gt.1) then
            allocate(coefsg(nd,ndim,npbox,nboxes),stat=moi_alloc)
            if(moi_alloc.ne.0) goto 9900
         endif
         if (ifpghtarg.eq.3) then
            allocate(coefsh(nd,nhess,npbox,nboxes),stat=moi_alloc)
            if(moi_alloc.ne.0) goto 9900
         endif
      endif

      if (ifpghtarg.gt.0) then
         itype=0
         call treedata_trans_nd(ndim,nd,itype,nlevels,itree,
     1       iptr,boxsize,norder,pot,coefsp,umat_nd)
      endif
      
      if (iffast.eq.1) goto 5200
      
      if (ifpghtarg.ge.1) then
         call treedata_evalt_nd(ndim,nd,ipoly,norder,nboxes,nlevels,
     1       ltree,itree,iptr,centers,boxsize,coefsp,
     2       ntarg,targs,pote)
      endif
      if (ifpghtarg.ge.2) then
         call treedata_trans_nd(ndim,nd*ndim,itype,nlevels,itree,
     1       iptr,boxsize,norder,grad,coefsg,umat_nd)
         call treedata_evalt_nd(ndim,nd*ndim,ipoly,norder,nboxes,
     1       nlevels,ltree,itree,iptr,centers,boxsize,coefsg,
     2       ntarg,targs,grade)
      endif
      if (ifpghtarg.ge.3) then
         call treedata_trans_nd(ndim,nd*nhess,itype,nlevels,itree,
     1       iptr,boxsize,norder,hess,coefsh,umat_nd)
         call treedata_evalt_nd(ndim,nd*nhess,ipoly,norder,nboxes,
     1       nlevels,ltree,itree,iptr,centers,boxsize,coefsh,
     2       ntarg,targs,hesse)
      endif
      goto 5500
      
 5200 continue
c     evaluate the potential, gradient and hessian at targets
c     using coefficients for potential only
      if (ifpghtarg.eq.1) then
         call treedata_evalt_nd(ndim,nd,ipoly,norder,nboxes,nlevels,
     1       ltree,itree,iptr,centers,boxsize,coefsp,
     2       ntarg,targs,pote)
      elseif (ifpghtarg.eq.2) then
         call treedata_evalpgt_nd(ndim,nd,ipoly,norder,nboxes,nlevels,
     1       ltree,itree,iptr,centers,boxsize,coefsp,
     2       ntarg,targs,pote,grade)
      elseif (ifpghtarg.eq.3) then
         call treedata_evalpght_nd(ndim,nd,ipoly,norder,nboxes,nlevels,
     1       ltree,itree,iptr,centers,boxsize,coefsp,
     2       ntarg,targs,pote,grade,hesse)
      endif

 5500 continue
      call cpu_time(time2)
C$    time2=omp_get_wtime()  
      timeinfo(12) = timeinfo(12)+time2-time1

      





      npwlevel=npwlevel0
      iperiod=iperiod0
      
      if(ifprint.eq.1) then 
         call prin2('timeinfo=*',timeinfo,11)
         d= 0
         do i = 1,11
            d = d + timeinfo(i)
         enddo
         call prin2('time on tensor grid=*',d,1)
         call prin2('tensor grid speed in pps=*',
     1       (nleafbox*npbox*nd+0.0d0)/d,1)
         d=timeinfo(12)
         if (ifpghtarg.gt.0) then
            call prin2('time on extra targets=*',d,1)
            call prin2('extra targets speed in pps=*',
     1          (ntarg*nd+0.0d0)/d,1)
         endif
      endif
      
      return
 9900 ifnewtree=-2
c     A failed grouped ALLOCATE may leave only part of a saved
c     group allocated. Discard both groups before a later retry.
      if(allocated(list1)) deallocate(list1)
      if(allocated(nlist1)) deallocate(nlist1)
      if(allocated(ifrefine)) deallocate(ifrefine)
      if(allocated(irefinelev)) deallocate(irefinelev)
      if(allocated(imaxrefinelev)) deallocate(imaxrefinelev)
      return
      end
c
c
c
c
c
c------------------------------------------------------------------    
      subroutine moi_check_source_sym(nd,ndim,n,npbox,ipoly,iper0,
     1    bs0,nlevels,nexp,itree,iptr,centers,ifpwexp,fvals,ifmoisym)
      implicit none
      integer nd,ndim,n,npbox,ipoly,iper0,nlevels,nexp,itree(*)
      integer iptr(8),ifpwexp(*),ifmoisym
      real *8 bs0,centers(ndim,*),fvals(nd,n,n,*)
      integer ilev,ifst,ilst,nblev,nqlev,nqnext,m,b0,b1,b2,b3
      integer nch0,c,cp,ix,iz,ind
      ifmoisym = 0
      if (ndim.ne.2 .or. ipoly.ne.1 .or. iper0.ne.1) return
      if (abs(bs0-2.0d0).gt.1.0d-14 .or. nlevels.lt.1) return
      if (itree(1).ne.1 .or. itree(2).ne.1) return
      if (itree(iptr(4)).ne.4) return
      do ilev = 1,nlevels
         ifst = itree(2*ilev+1)
         ilst = itree(2*ilev+2)
         nblev = ilst - ifst + 1
         if (nblev.le.0) cycle
         if (mod(nblev,4).ne.0) return
         nqlev = nblev/4
         nqnext = 0
         if (ilev.lt.nlevels) then
            nqnext = max(0,itree(2*(ilev+1)+2)-itree(2*(ilev+1)+1)+1)/4
         endif
         do m = 0,nqlev-1
            b0 = ifst + m
            b1 = b0 + nqlev
            b2 = b0 + 2*nqlev
            b3 = b0 + 3*nqlev
            nch0 = itree(iptr(4)+b0-1)
            if (itree(iptr(4)+b1-1).ne.nch0 .or.
     1          itree(iptr(4)+b2-1).ne.nch0 .or.
     2          itree(iptr(4)+b3-1).ne.nch0) return
            if (ifpwexp(b1).ne.ifpwexp(b0) .or.
     1          ifpwexp(b2).ne.ifpwexp(b0) .or.
     2          ifpwexp(b3).ne.ifpwexp(b0)) return
            if (abs(centers(1,b1)-(centers(1,b0)+1.0d0)).gt.1.0d-14 .or.
     1          abs(centers(2,b1)-centers(2,b0)).gt.1.0d-14 .or.
     2          abs(centers(1,b2)-centers(1,b0)).gt.1.0d-14 .or.
     3          abs(centers(2,b2)-(2.0d0-centers(2,b0))).gt.1.0d-14 .or.
     4          abs(centers(1,b3)-(centers(1,b0)+1.0d0)).gt.1.0d-14 .or.
     5          abs(centers(2,b3)-(2.0d0-centers(2,b0))).gt.1.0d-14)
     6          return
            if (nch0.eq.4) then
               do c = 1,4
                  cp = ieor(c-1,2)+1
                  if (itree(iptr(5)+4*(b1-1)+c-1).ne.
     1                itree(iptr(5)+4*(b0-1)+c-1)+nqnext) return
                  if (itree(iptr(5)+4*(b2-1)+c-1).ne.
     1                itree(iptr(5)+4*(b0-1)+cp-1)+2*nqnext) return
                  if (itree(iptr(5)+4*(b3-1)+c-1).ne.
     1                itree(iptr(5)+4*(b0-1)+cp-1)+3*nqnext) return
               enddo
            elseif (nexp.gt.0 .and. ifpwexp(b0).eq.1) then
               do iz = 1,n
                  do ix = 1,n
                     do ind = 1,nd
                        if (fvals(ind,ix,iz,b1).ne.
     1                      fvals(ind,ix,iz,b0)) return
                        if (fvals(ind,ix,iz,b2).ne.
     1                      -fvals(ind,ix,n+1-iz,b0)) return
                        if (fvals(ind,ix,iz,b3).ne.
     1                      -fvals(ind,ix,n+1-iz,b0)) return
                     enddo
                  enddo
               enddo
            endif
         enddo
      enddo
      ifmoisym = 1
      return
      end

      subroutine moi_sync_quad_pw(nd,npw,p0,p1,p2,p3)
      implicit none
      integer nd,npw,npw2h,ind,k1,k2
      complex *16 p0(npw,(npw+1)/2,nd),p1(npw,(npw+1)/2,nd)
      complex *16 p2(npw,(npw+1)/2,nd),p3(npw,(npw+1)/2,nd)
      complex *16 zval
      npw2h = (npw+1)/2
      do ind = 1,nd
         do k2 = 1,npw2h
            do k1 = 1,npw
               p1(k1,k2,ind) = p0(k1,k2,ind)
               zval = -dconjg(p0(npw+1-k1,k2,ind))
               p2(k1,k2,ind) = zval
               p3(k1,k2,ind) = zval
            enddo
         enddo
      enddo
      return
      end

      subroutine moi_sync_quad_leaves(nd,n,nlevels,it,ip,itarget,p,cf,
     1    do_cf)
      implicit none
      integer nd,n,nlevels,it(*),ip(8),itarget(*),do_cf
      real *8 p(nd,n,n,*),cf(nd,n,n,*)
      integer ilev,ifst,ilst,nblev,nqlev,m,b0,b1,b2,b3,j
      do ilev = 1,nlevels
         ifst = it(2*ilev+1)
         ilst = it(2*ilev+2)
         nblev = ilst - ifst + 1
         if (nblev.le.0) cycle
         nqlev = nblev/4
         do m = 0,nqlev-1
            b0 = ifst + m
            if (it(ip(4)+b0-1).ne.0) cycle
            b1 = b0 + nqlev
            b2 = b0 + 2*nqlev
            b3 = b0 + 3*nqlev
            if (itarget(b1).eq.0) then
               p(:,:,:,b1) = p(:,:,:,b0)
               if (do_cf.ne.0) cf(:,:,:,b1) = cf(:,:,:,b0)
            endif
            if (itarget(b2).eq.0) then
               do j = 1,n
                  p(:,:,j,b2) = -p(:,:,n+1-j,b0)
               enddo
               if (do_cf.ne.0) then
                  do j = 1,n
                     if (mod(j,2).eq.1) then
                        cf(:,:,j,b2) = -cf(:,:,j,b0)
                     else
                        cf(:,:,j,b2) = cf(:,:,j,b0)
                     endif
                  enddo
               endif
            endif
            if (itarget(b3).eq.0) then
               do j = 1,n
                  p(:,:,j,b3) = -p(:,:,n+1-j,b0)
               enddo
               if (do_cf.ne.0) then
                  do j = 1,n
                     if (mod(j,2).eq.1) then
                        cf(:,:,j,b3) = -cf(:,:,j,b0)
                     else
                        cf(:,:,j,b3) = cf(:,:,j,b0)
                     endif
                  enddo
               endif
            endif
         enddo
      enddo
      return
      end

      subroutine moi_image_leaf(nd,e,n,it,ip,c,p,cf,do_cf,ier,curr)
      implicit none
      integer nd,e,n,it(*),ip(8),lev,curr,ch,j,do_cf,ier
      real*8 c(2,*),p(nd,n,n,*),cf(nd,n,n,*),x,z
      ier=0
      x=mod(c(1,e),1d0)
      z=min(c(2,e),2d0-c(2,e))
      curr=1
      do lev=1,it(ip(2)+e-1)
         ch=1
         if(x.gt.c(1,curr)) ch=ch+1
         if(z.gt.c(2,curr)) ch=ch+2
         curr=it(ip(5)+4*(curr-1)+ch-1)
         if(curr.lt.1) then
            ier=1
            return
         endif
      enddo
      if(c(1,curr).ne.x.or.c(2,curr).ne.z) then
         ier=2
         return
      endif
      if(c(2,e).gt.1d0)then
         do j=1,n
            p(:,:,j,e)=-p(:,:,n+1-j,curr)
         enddo
         if(do_cf.ne.0)then
            do j=1,n
               if(mod(j,2).eq.1)then
                  cf(:,:,j,e)=-cf(:,:,j,curr)
               else
                  cf(:,:,j,e)=cf(:,:,j,curr)
               endif
            enddo
         endif
      else
         p(:,:,:,e)=p(:,:,:,curr)
         if(do_cf.ne.0) cf(:,:,:,e)=cf(:,:,:,curr)
      endif
      end

      subroutine vol_tree_coarsen_moi(nd,ndim,channel_tol,ipoly,
     3    norder,npbox,
     1    nboxes,nlevels,ltree,itree,iptr,centers,boxsize,
     2    ifpgh,fvals,fcoefs,grad,hess,
     3    nblock,nboxid,ndelboxes,ifdelete,wall_h)
      implicit real *8 (a-h,o-z)
      integer moi_alloc
      real *8 reps,channel_tol(nd),wall_h,moi_wall_ratio
      real *8, allocatable :: p2c(:,:,:,:),score(:)
      integer, allocatable :: merged(:,:)
      integer nboxes,nlevels,iptr(8),ltree,itree(ltree),norder,npbox
      integer nblock(0:nlevels),nboxid(nboxes),ifdelete(nboxes)
      integer iphase,ier_moi,image_src
      character*1 logdec
      real *8 fvals(nd,npbox,nboxes),fcoefs(nd,npbox,nboxes)
      real *8 grad(nd,ndim,npbox,*),hess(nd,ndim*(ndim+1)/2,npbox,*)
      real *8 centers(ndim,nboxes),boxsize(0:nlevels)
      real *8 fvals2(nd,npbox/2**ndim)
      real *8, allocatable :: polyv(:,:,:,:)
      real *8 umat_nd(norder,norder,ndim),rmask(npbox)
      integer isgn(ndim,2**ndim)
      call get_environment_variable('MOI_DECISIONS',logdec)
      mc=2**ndim
      n2=norder/2
      call get_child_box_sign(ndim,isgn)
      allocate(polyv(norder,n2,ndim,mc),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      call get_c2p_interp_matrices(ndim,ipoly,norder,isgn,polyv)
      call get_val2coefs_matrices(ndim,ipoly,norder,umat_nd)
      allocate(p2c(norder,norder,ndim,mc),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      call get_p2c_interp_matrices(ndim,ipoly,norder,isgn,p2c)
c     The last permitted levels may be empty. Keep the root in range.
      nactive=min(nboxes,max(1,maxval(itree(2:2*nlevels+2:2))))
      allocate(merged(mc,nactive),score(nactive),stat=moi_alloc)
      if(moi_alloc.ne.0) goto 9900
      merged=0
      score=-1d0
      reps=1d0
      do i=1,nactive
         ifdelete(i)=0
      enddo
      do i=0,nlevels
         nblock(i)=0
      enddo
      iptype=2
      eta=0.0d0
      call tens_prod_get_rmask(ndim,iptype,norder,npbox,rmask,rsum)
      ndelboxes=0
      itype=0
      do ilev = nlevels-1,1,-1
        sc = boxsize(ilev)/2
        rscale = sc**eta
        do iphase = 1,2
          do ibox = itree(2*ilev+1),itree(2*ilev+2)
            if ((maxval(centers(:,ibox)).lt.1d0).neqv.
     1          (iphase.eq.1)) cycle
            nchild = itree(iptr(4) + ibox-1)
            if (nchild.eq.mc) then
              nleafkids=0
              do j=1,mc
                jbox=itree(iptr(5)+mc*(ibox-1)+j-1)
                if (itree(iptr(4) + jbox-1).eq.0) nleafkids=nleafkids+1
              enddo
              if (nleafkids.eq.mc) then
                ier_moi = 1
                if (iphase.eq.2) then
                  call moi_image_leaf(nd,ibox,norder,itree,iptr,
     1                centers,fvals,fcoefs,1,ier_moi,image_src)
c                 Image data are exact signed permutations, including
c                 descendants. Reuse the physical decision to prevent
c                 symmetry-breaking differences due to roundoff.
                  if(ier_moi.eq.0) then
                    erra=score(image_src)
                    if(erra.lt.0d0) ier_moi=1
                  endif
                endif
                if (iphase.eq.1 .or. ier_moi.ne.0) then
                  do j=1,mc
                    jbox=itree(iptr(5)+mc*(ibox-1)+j-1)
                    call ortho_eval_nd(ndim,nd,norder,
     1                  fcoefs(1,1,jbox),n2,fvals2,polyv(1,1,1,j))
                    call tree_data_c2p_copy_nd(ndim,nd,norder,
     1                  fvals2,fvals(1,1,ibox),j)
                  enddo
                  call ortho_trans_nd(ndim,nd,itype,norder,
     1                fvals(1,1,ibox),fcoefs(1,1,ibox),umat_nd)
                  call moi_tail_ratio(nd,npbox,fcoefs(1,1,ibox),
     1                rmask,rscale,rsum,channel_tol,erra)
                  if (boxsize(ilev).gt.wall_h) then
                     erra=max(erra,moi_wall_ratio(nd,norder,
     1                   fcoefs(1,1,ibox),centers(1,ibox),
     2                   boxsize(ilev),channel_tol))
                  endif
                  if(erra.le.reps) then
                    call moi_merge_error(nd,ndim,norder,npbox,mc,
     1                 itree(iptr(5)+mc*(ibox-1)),fcoefs(1,1,ibox),
     2                 fvals,merged,p2c,umat_nd,channel_tol,erra)
                  endif
                  score(ibox)=erra
                endif
                if(logdec.eq.'1')write(*,*) 'COARSE ',
     1              itree(iptr(2)+ibox-1),centers(:,ibox),erra,reps
                if(erra.le.reps) then
                  do j=1,mc
                    jbox=itree(iptr(5)+mc*(ibox-1)+j-1)
                    merged(j,ibox)=jbox
                    ndelboxes=ndelboxes+1
                    nboxid(ndelboxes)=jbox
                    nblock(ilev+1)=nblock(ilev+1)+1
                    itree(iptr(3)+jbox-1)=-1
                    itree(iptr(4)+jbox-1)=0
                    do l=1,mc
                      itree(iptr(5)+mc*(jbox-1)+l-1) = -1
                    enddo
                    ifdelete(jbox)=1
                  enddo
                  itree(iptr(4)+ibox-1)=0
                  do j=1,mc
                    itree(iptr(5)+mc*(ibox-1)+j-1)=-1
                  enddo
                endif
              endif
            endif
          enddo
        enddo
      enddo
      return
 9900 ndelboxes=-1
      return
      end

      subroutine gnd_mpalloc_target(nd,ndim,laddr,iaddr,
     1    nboxes,nlevels,npwlevel,lmptot,npw)
c     This subroutine determines the size of the array
c     to be allocated for multipole/local expansions
c
c     Input arguments
c     nd          in: integer
c                 number of expansions
c
c     ndim        in: integer
c                 dimension of the underlying space
c
c     laddr       in: Integer(2,0:nlevels)
c                 indexing array providing access to boxes at each
c                 level
c
c     nlevels     in: Integer
c                 Total numner of levels
c     
c     npwlevel    in: Integer
c                 cutoff level where the plane wave expansion is
c                 valid at or below ilev = npwlevel
c
c     npw         in: Integer
c                 Number of terms in the plane wave expansion
c
c
c------------------------------------------------------------------
c     Output arguments
c     iaddr: (2,nboxes): pointer in rmlexp where multipole
c                      and local expansions for each
c                      box is stored
c                      iaddr(1,ibox) is the
c                      starting index in rmlexp for the 
c                      multipole PW expansion of ibox
c                      and iaddr(2,ibox) is the
c                      starting index in rmlexp
c                      for the local PW expansion of ibox
c     lmptot      out: Integer
c                 Total length of expansions array required
c------------------------------------------------------------------

      implicit none
      integer nd,ndim,nlevels,npwlevel,npw,nboxes
      integer laddr(2,0:nlevels)
      integer *8 lmptot
      integer ibox,i,nlevstart,jbox
      integer *8 iaddr(2,*),istart,nn,itmp
c
      istart = 1
      if (npwlevel .gt. nlevels) then
         lmptot=0
         return
      endif
      
      nlevstart = 0
      if (npwlevel .ge. 0) nlevstart = npwlevel

      nn = (npw+1)/2
      do i=1,ndim-1
         nn = nn*npw
      enddo
      nn = nn*2*nd

      do i = nlevstart,nlevels
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(ibox,itmp)
         do ibox = laddr(1,i),laddr(2,i)
c          Allocate memory for the multipole PW expansion         
           itmp = ibox - laddr(1,i)
           iaddr(1,ibox) = istart + itmp*nn
         enddo
C$OMP END PARALLEL DO         
         istart = istart + (laddr(2,i)-laddr(1,i)+1)*nn
      enddo
c
      do i = nlevstart,nlevstart
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(ibox,itmp)
         do ibox = laddr(1,i),laddr(2,i)
c          Allocate memory for the local PW expansion at the cutoff level         
           itmp = ibox - laddr(1,i)
           iaddr(2,ibox) = istart + itmp*nn
         enddo
C$OMP END PARALLEL DO         
         istart = istart + (laddr(2,i)-laddr(1,i)+1)*nn
      enddo

      do i = nlevstart+1,nlevels
         do ibox = laddr(1,i),laddr(2,i)
c          reuse the memory for the local PW expansion below the cutoff level
           iaddr(2,ibox) = iaddr(1,ibox)
        enddo
      enddo
c     
c     refined-box local PW expansions are pooled on demand in step 8
      lmptot = istart

      return
      end
c
c     Research wall timer shared by original and target-clipped mains.
c     Integer*8 SYSTEM_CLOCK selects the high-resolution host clock.
c     Both instrumented objects must link this file exactly once.
