c
c
c     ###################################################
c     ##  COPYRIGHT (C)  1999  by  Jay William Ponder  ##
c     ##              All Rights Reserved              ##
c     ###################################################
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine kewald  --  setup for particle mesh Ewald sum  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "kewald" assigns particle mesh Ewald parameters and options
c     for a periodic system
c
c
      subroutine kewald
      use atoms
      use bound
      use boxes
      use chunks
      use ewald
      use fft
      use inform
      use iounit
      use keys
      use limits
      use openmp
      use pme
      use potent
      implicit none
      integer maxpower
      integer maxfft
      parameter (maxpower=63)
      parameter (maxfft=864)
      integer i,k,next
      integer nbig,minfft
      integer iefft1,idfft1
      integer iefft2,idfft2
      integer iefft3,idfft3
      integer multi(maxpower)
      real*8 delta,rmax
      real*8 eps,dens
      real*8 size,slope
      real*8 fft1,fft2,fft3
      logical small
      character*20 keyword
      character*240 record
      character*240 string
c
c     PME grid size must be even with factors of only 2, 3 and 5
c
      data multi  /   2,   4,   6,   8,  10,  12,  16,  18,  20,
     &               24,  30,  32,  36,  40,  48,  50,  54,  60,
     &               64,  72,  80,  90,  96, 100, 108, 120, 128,
     &              144, 150, 160, 162, 180, 192, 200, 216, 240,
     &              250, 256, 270, 288, 300, 320, 324, 360, 384,
     &              400, 432, 450, 480, 486, 500, 512, 540, 576,
     &              600, 640, 648, 720, 750, 768, 800, 810, 864 /
c
c
c     return if Ewald summation is not being used
c
      if (.not.use_ewald .and. .not.use_dewald)  return
c
c     set default values for Ewald options and parameters
c
      ffttyp = 'FFTPACK'
      if (nthread .gt. 1)  ffttyp = 'FFTW'
      boundary = 'TINFOIL'
      bseorder = 5
      bsporder = 5
      bsdorder = 4
      dens = 0.9d0
      if (.not. use_bounds) then
         boundary = 'NONE'
         dens = 0.7d0
      end if
      minfft = 16
c
c     set tolerance for the coefficients; the value balances real
c     space and reciprocal space errors for the default grid density
c
      eps = 5.0d-6
c
c     zero out coefficients and grid counts to be found if not given
c
      aeewald = 0.0d0
      apewald = 0.0d0
      adewald = 0.0d0
      iefft1 = 0
      iefft2 = 0
      iefft3 = 0
      idfft1 = 0
      idfft2 = 0
      idfft3 = 0
c
c     search keywords for Ewald summation commands
c
      do i = 1, nkey
         record = keyline(i)
         next = 1
         call upcase (record)
         call gettext (record,keyword,next)
         string = record(next:240)
         if (keyword(1:12) .eq. 'FFT-PACKAGE ') then
            call getword (record,ffttyp,next)
         else if (keyword(1:12) .eq. 'EWALD-ALPHA ') then
            read (string,*,err=70,end=70)  aeewald
         else if (keyword(1:13) .eq. 'PEWALD-ALPHA ') then
            read (string,*,err=70,end=70)  apewald
         else if (keyword(1:13) .eq. 'DEWALD-ALPHA ') then
            read (string,*,err=70,end=70)  adewald
         else if (keyword(1:10) .eq. 'EWALD-EPS ') then
            eps = 0.0d0
            read (string,*,err=10,end=10)  eps
   10       continue
            if (.not. (eps.gt.0.0d0 .and.
     &                 eps*max(ewaldcut,dewaldcut).lt.1.0d0)) then
               write (iout,20)
   20          format (/,' KEWALD  --  EWALD-EPS must be Positive and',
     &                    ' Less than 1/Cutoff')
               call fatal
            end if
         else if (keyword(1:15) .eq. 'EWALD-BOUNDARY ') then
            boundary = 'VACUUM'
         else if (keyword(1:12) .eq. 'PME-DENSITY ') then
            dens = 0.0d0
            read (string,*,err=30,end=30)  dens
   30       continue
            if (.not. (dens.gt.0.0d0 .and. dens.le.10.0d0)) then
               write (iout,40)
   40          format (/,' KEWALD  --  PME-DENSITY must be Positive',
     &                    ' and at most 10')
               call fatal
            end if
         else if (keyword(1:9) .eq. 'PME-GRID ') then
            fft1 = 0.0d0
            fft2 = 0.0d0
            fft3 = 0.0d0
            read (string,*,err=50,end=50)  fft1,fft2,fft3
   50       continue
            iefft1 = nint(fft1)
            iefft2 = nint(fft2)
            iefft3 = nint(fft3)
            if (iefft2 .eq. 0)  iefft2 = iefft1
            if (iefft3 .eq. 0)  iefft3 = iefft1
         else if (keyword(1:10) .eq. 'DPME-GRID ') then
            fft1 = 0.0d0
            fft2 = 0.0d0
            fft3 = 0.0d0
            read (string,*,err=60,end=60)  fft1,fft2,fft3
   60       continue
            idfft1 = nint(fft1)
            idfft2 = nint(fft2)
            idfft3 = nint(fft3)
            if (idfft2 .eq. 0)  idfft2 = idfft1
            if (idfft3 .eq. 0)  idfft3 = idfft1
         else if (keyword(1:10) .eq. 'PME-ORDER ') then
            read (string,*,err=70,end=70)  bseorder
         else if (keyword(1:11) .eq. 'PPME-ORDER ') then
            read (string,*,err=70,end=70)  bsporder
         else if (keyword(1:11) .eq. 'DPME-ORDER ') then
            read (string,*,err=70,end=70)  bsdorder
         end if
   70    continue
      end do
c
c     check that the Ewald coefficients given are not negative
c
      if (.not. (aeewald.ge.0.0d0 .and. apewald.ge.0.0d0 .and.
     &           adewald.ge.0.0d0)) then
         write (iout,80)
   80    format (/,' KEWALD  --  Ewald Coefficients must be Positive')
         call fatal
      end if
c
c     dispersion uses EWALD-ALPHA if given without DEWALD-ALPHA
c
      if (adewald .eq. 0.0d0)  adewald = aeewald
c
c     estimate optimal values for Ewald coefficients not given
c
      if (aeewald .eq. 0.0d0) then
         aeewald = 0.4d0
         if (use_ewald)  call ewaldcof (aeewald,ewaldcut,eps)
      end if
      if (adewald .eq. 0.0d0) then
         adewald = 0.4d0
         if (use_dewald)  call ewaldcof (adewald,dewaldcut,eps)
      end if
c
c     polarization uses the electrostatic coefficient if not given,
c     made larger for small unitcell dimensions
c
      small = .false.
      if (use_polar .and. use_bounds) then
         size = min(xbox,ybox,zbox)
         small = (size .lt. 6.0d0)
      end if
      if (apewald .eq. 0.0d0) then
         apewald = aeewald
         if (small) then
            slope = (1.0d0-apewald) / 2.0d0
            apewald = apewald + slope*(6.0d0-size)
         end if
      end if
      if (small) then
         minfft = 64
         if (verbose) then
            write (iout,90)
   90       format (/,' KEWALD  --  Warning, PME Grid Expanded',
     &                 ' due to Small Cell Size')
         end if
      end if
c
c     set the system extent for nonperiodic Ewald summation
c
      if (.not. use_bounds) then
         call extent (rmax)
         xbox = 2.0d0 * (rmax+max(ewaldcut,dewaldcut))
         ybox = xbox
         zbox = xbox
         alpha = 90.0d0
         beta = 90.0d0
         gamma = 90.0d0
         orthogonal = .true.
         call lattice
      end if
c
c     set defaults for electrostatic and dispersion grid sizes
c
      nefft1 = 0
      nefft2 = 0
      nefft3 = 0
      ndfft1 = 0
      ndfft2 = 0
      ndfft3 = 0
c
c     get grid counts not given from periodic system dimensions
c
      delta = 1.0d-8
      if (iefft1 .eq. 0) then
         iefft1 = int(xbox*dens-delta) + 1
         iefft2 = int(ybox*dens-delta) + 1
         iefft3 = int(zbox*dens-delta) + 1
      end if
      if (idfft1 .eq. 0) then
         idfft1 = int(xbox*dens-delta) + 1
         idfft2 = int(ybox*dens-delta) + 1
         idfft3 = int(zbox*dens-delta) + 1
      end if
c
c     determine electrostatic grid size from allowed values
c
      if (use_ewald) then
         nefft1 = maxfft
         nefft2 = maxfft
         nefft3 = maxfft
         do i = maxpower, 1, -1
            k = multi(i)
            if (k .le. maxfft) then
               if (k .ge. iefft1)  nefft1 = k
               if (k .ge. iefft2)  nefft2 = k
               if (k .ge. iefft3)  nefft3 = k
            end if
         end do
         if (nefft1 .lt. minfft)  nefft1 = minfft
         if (nefft2 .lt. minfft)  nefft2 = minfft
         if (nefft3 .lt. minfft)  nefft3 = minfft
      end if
c
c     determine dispersion grid size from allowed values
c
      if (use_dewald) then
         ndfft1 = maxfft
         ndfft2 = maxfft
         ndfft3 = maxfft
         do i = maxpower, 1, -1
            k = multi(i)
            if (k .le. maxfft) then
               if (k .ge. idfft1)  ndfft1 = k
               if (k .ge. idfft2)  ndfft2 = k
               if (k .ge. idfft3)  ndfft3 = k
            end if
         end do
         if (ndfft1 .lt. minfft)  ndfft1 = minfft
         if (ndfft2 .lt. minfft)  ndfft2 = minfft
         if (ndfft3 .lt. minfft)  ndfft3 = minfft
      end if
c
c     check the particle mesh Ewald grid dimensions
c
      nbig = max(nefft1,nefft2,nefft3,ndfft1,ndfft2,ndfft3)
      if (nbig .gt. maxfft) then
         write (iout,100)
  100    format (/,' KEWALD  --  PME Grid Size Too Large;',
     &              ' Increase MAXFFT')
         call fatal
      end if
      if (use_ewald .and. (nefft1.lt.iefft1.or.
     &       nefft2.lt.iefft2.or.nefft3.lt.iefft3)) then
         write (iout,110)
  110    format (/,' KEWALD  --  Warning, Small Electrostatic',
     &              ' PME Grid Size')
      end if
      if (use_dewald .and. (ndfft1.lt.idfft1.or.
     &       ndfft2.lt.idfft2.or.ndfft3.lt.idfft3)) then
         write (iout,120)
  120    format (/,' KEWALD  --  Warning, Small Dispersion',
     &              ' PME Grid Size')
      end if
c
c     set maximum sizes for PME grid and B-spline order
c
      nfft1 = max(nefft1,ndfft1)
      nfft2 = max(nefft2,ndfft2)
      nfft3 = max(nefft3,ndfft3)
      bsorder = max(bseorder,bsporder,bsdorder)
c
c     perform dynamic allocation of some global arrays
c
      if (allocated(bsmod1))  deallocate (bsmod1)
      if (allocated(bsmod2))  deallocate (bsmod2)
      if (allocated(bsmod3))  deallocate (bsmod3)
      if (allocated(bsbuild))  deallocate (bsbuild)
      if (allocated(thetai1))  deallocate (thetai1)
      if (allocated(thetai2))  deallocate (thetai2)
      if (allocated(thetai3))  deallocate (thetai3)
      if (allocated(pmetable))  deallocate (pmetable)
      allocate (bsmod1(nfft1))
      allocate (bsmod2(nfft2))
      allocate (bsmod3(nfft3))
      allocate (bsbuild(bsorder,bsorder))
      allocate (thetai1(4,bsorder,n))
      allocate (thetai2(4,bsorder,n))
      allocate (thetai3(4,bsorder,n))
      allocate (pmetable(n,6*nthread))
c
c     print a message listing some of the Ewald parameters
c
      if (verbose) then
         write (iout,130)
  130    format (/,' Particle Mesh Ewald Parameters :',
     &           //,5x,'Type',16x,'Ewald Alpha',4x,'Grid',
     &              ' Dimensions',4x,'Spline Order',/)
         if (use_ewald) then
            write (iout,140)  aeewald,nefft1,nefft2,nefft3,bseorder
  140       format (3x,'Electrostatics',9x,f8.4,5x,3i5,7x,i5)
            if (use_polar) then
               write (iout,150)  apewald,nefft1,nefft2,nefft3,bsporder
  150          format (3x,'Polarization',11x,f8.4,5x,3i5,7x,i5)
            end if
         end if
         if (use_dewald) then
            write (iout,160)  adewald,ndfft1,ndfft2,ndfft3,bsdorder
  160       format (3x,'Dispersion',13x,f8.4,5x,3i5,7x,i5)
         end if
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine ewaldcof  --  estimation of Ewald coefficient  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "ewaldcof" finds an Ewald coefficient such that all terms
c     beyond the specified cutoff distance will have a value less
c     than a specified tolerance
c
c
      subroutine ewaldcof (alpha,cutoff,eps)
      implicit none
      integer i,k
      real*8 alpha,cutoff,eps
      real*8 x,xlo,xhi,y
      real*8 ratio,erfc
      external erfc
c
c
c     get approximate value from cutoff and tolerance
c
      ratio = eps + 1.0d0
      x = 0.5d0
      i = 0
      do while (ratio .ge. eps)
         i = i + 1
         x = 2.0d0 * x
         y = x * cutoff
         ratio = erfc(y) / cutoff
      end do
c
c     use a binary search to refine the coefficient
c
      k = i + 60
      xlo = 0.0d0
      xhi = x
      do i = 1, k
         x = (xlo+xhi) / 2.0d0
         y = x * cutoff
         ratio = erfc(y) / cutoff
         if (ratio .ge. eps) then
            xlo = x
         else
            xhi = x
         end if
      end do
      alpha = x
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine extent  --  find maximum interatomic distance  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "extent" finds the largest interatomic distance in a system
c
c
      subroutine extent (rmax)
      use atoms
      implicit none
      integer i,k
      real*8 xi,yi,zi
      real*8 xk,yk,zk
      real*8 r2,rmax
c
c
c     search all atom pairs to find the largest distance
c
      rmax = 0.0d0
      do i = 1, n-1
         xi = x(i)
         yi = y(i)
         zi = z(i)
         do k = i+1, n
            xk = x(k)
            yk = y(k)
            zk = z(k)
            r2 = (xk-xi)**2 + (yk-yi)**2 + (zk-zi)**2
            rmax = max(r2,rmax)
         end do
      end do
      rmax = sqrt(rmax)
      return
      end
