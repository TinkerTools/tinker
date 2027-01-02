c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses Chung, Pengyu Ren, Jay Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ############################################################
c     ##                                                        ##
c     ##  program analyzelmda  --  lambda free energy analysis  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "analyzelmda" finds the free energy along lambda from the file
c     written by dynamics for the method chosen by the user; for an
c     orthogonal space tempering, metadynamics or adaptive biasing
c     force history, it writes the saved history and the final free
c     energy, along with the g kernel for orthogonal space tempering,
c     to separate files; for sequential free energy perturbation or
c     thermodynamic integration over lambda windows, it writes the
c     free energy of each window and the totals to a file; for the
c     torsional bias energies sampled by dynamics, or found from an
c     archive, it writes the free energy correction that removes the
c     bias at each fixed lambda value to a file
c
c
      program analyzelmda
      use dlmda
      use iounit
      use ost
      implicit none
      integer mode
      integer trimtext
      logical exist,query
      character*4 ext
      character*12 method
      character*24 prompt
      character*40 histtitle
      character*240 histfile
      character*240 string
c
c
c     find the lambda free energy method to analyze
c
      call initial
      mode = 0
      query = .true.
      call nextarg (string,exist)
      if (exist) then
         read (string,*,err=10,end=10)  mode
         if (mode.ge.1 .and. mode.le.6)  query = .false.
      end if
   10 continue
      if (query) then
         write (iout,20)
   20    format (/,' The Tinker Lambda Free Energy Analysis Utility',
     &              ' Can :',
     &           //,4x,'(1) Analyze Orthogonal Space Tempering (OST)',
     &              ' History',
     &           /,4x,'(2) Analyze Metadynamics History',
     &           /,4x,'(3) Analyze Adaptive Biasing Force (ABF)',
     &              ' History',
     &           /,4x,'(4) Analyze Sequential Free Energy',
     &              ' Perturbation (FEP)',
     &           /,4x,'(5) Analyze Sequential Thermodynamic',
     &              ' Integration (TI)',
     &           /,4x,'(6) Analyze Torsion Bias Correction')
         do while (mode.lt.1 .or. mode.gt.6)
            mode = 0
            write (iout,30)
   30       format (/,' Enter the Number of the Desired Choice :  ',$)
            read (input,40,err=50,end=50)  mode
   40       format (i10)
   50       continue
         end do
      end if
c
c     set the file extension and the name of the chosen method
c
      histtitle = ' '
      if (mode .eq. 1) then
         ext = 'ost'
         method = 'OST'
         prompt = 'OST History'
         histtitle = osttitle
         use_ost = .true.
      else if (mode .eq. 2) then
         ext = 'meta'
         method = 'Metadynamics'
         prompt = 'Metadynamics History'
         histtitle = metatitle
         use_meta = .true.
      else if (mode .eq. 3) then
         ext = 'abf'
         method = 'ABF'
         prompt = 'ABF History'
         histtitle = abftitle
         use_abf = .true.
      else if (mode .eq. 4) then
         ext = 'fep'
         method = 'FEP'
         prompt = 'FEP Trial Lambda Energy'
      else if (mode .eq. 5) then
         ext = 'ti'
         method = 'TI'
         prompt = 'TI Block Average'
      else
         ext = 'bias'
         method = 'Torsion Bias'
         prompt = 'Bias Energy or Archive'
      end if
c
c     get the name of the input file, then set the base filename
c     and read the keyfile
c
      call nextarg (histfile,exist)
      if (exist) then
         call basefile (histfile)
         call suffix (histfile,ext(1:trimtext(ext)),'old')
         inquire (file=histfile,exist=exist)
      end if
      do while (.not. exist)
         write (iout,60)  prompt(1:trimtext(prompt))
   60    format (/,' Enter ',a,' File Name :  ',$)
         read (input,70)  histfile
   70    format (a240)
         call basefile (histfile)
         call suffix (histfile,ext(1:trimtext(ext)),'old')
         inquire (file=histfile,exist=exist)
      end do
c
c     analyze the file with the chosen method
c
      if (mode .le. 3) then
         call biascalc (histfile,histtitle,method)
      else if (mode .eq. 4) then
         call fepcalc (histfile)
      else if (mode .eq. 5) then
         call ticalc (histfile)
      else
         call tbiascalc (histfile)
      end if
c
c     perform any final tasks before program exit
c
      call final
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine lmdaopen  --  open a new analysis output file  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "lmdaopen" opens a new file named from the base filename and
c     the given extension, using the next unused version so earlier
c     output is kept
c
c
      subroutine lmdaopen (ext,iunit,anafile)
      use files
      implicit none
      integer iunit
      integer freeunit
      character*(*) ext
      character*240 anafile
c
c
c     find the next unused version of the file and open it
c
      anafile = filename(1:leng)//'.'//ext
      call version (anafile,'new')
      iunit = freeunit ()
      open (unit=iunit,file=anafile,status='new')
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine biascalc  --  free energy from a bias history  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "biascalc" reads an orthogonal space tempering, metadynamics or
c     adaptive biasing force history, checks that the chosen method
c     wrote it, and writes the time series and the final free energy,
c     with a block bootstrap error except for metadynamics, along
c     with the g kernel for orthogonal space tempering
c
c
      subroutine biascalc (histfile,histtitle,method)
      use bath
      use dlmda
      use iounit
      use ost
      implicit none
      integer ihis
      integer iser,ifree,igk
      integer nbstin,nblkin
      integer nblk,nbst,nleft
      integer freeunit
      integer trimtext
      real*8 bave,berr
      logical found
      character*240 serfile
      character*240 freefile
      character*240 gkfile
      character*240 title
      character*(*) histfile
      character*(*) histtitle
      character*(*) method
c
c
c     get any requested bootstrap trials and blocks, which have no
c     use for metadynamics
c
      if (.not. use_meta)  call bootargs (nbstin,nblkin)
c
c     set default temperatures, where the lambda particle follows
c     the bath unless the history header stores its own
c
      kelvin = 298.0d0
      lmdakelvin = 0.0d0
c
c     read the history header, check that the chosen method wrote
c     the file, then read its rows
c
      ihis = freeunit ()
      open (unit=ihis,file=histfile,status='old')
      rewind (unit=ihis)
      call rdbiashead (ihis,histfile,title)
      found = (index(title,histtitle(1:trimtext(histtitle))) .gt. 0)
      if (.not. found) then
         close (unit=ihis)
         write (iout,10)  method(1:trimtext(method)),
     &                    histfile(1:trimtext(histfile))
   10    format (/,' BIASCALC  --  ',a,' History not Found in File :  ',
     &              a)
         call fatal
      end if
c
c     only the rows are read here, since the kernels of an ost
c     history are built once, row by row, by "ostseries"
c
      if (use_ost) then
         call rdosthist (ihis,histfile)
         call ostkey
      else if (use_meta) then
         call rdmetahist (ihis,histfile)
         call metakey
      else
         call rdabfhist (ihis,histfile)
         call abfkey
      end if
c
c     write the time series and the final free energy
c
      call lmdaopen ('series',iser,serfile)
      if (use_ost) then
         call ostseries (iser)
      else if (use_meta) then
         call metaseries (iser)
      else
         call abfseries (iser)
      end if
      close (unit=iser)
c
c     find the bootstrap error, which for orthogonal space tempering
c     uses the bias of each gaussian as saved by "ostseries"
c
      if (.not. use_meta) then
         call biasboot (nbstin,nblkin,nblk,nbst,nleft,bave,berr)
      end if
      call lmdaopen ('freeenergy',ifree,freefile)
      if (use_ost) then
         call ostfreeenergy (ifree,nblk,nbst,nleft,bave,berr)
      else if (use_meta) then
         call metafreeenergy (ifree)
      else
         call abffreeenergy (ifree,nblk,nbst,nleft,bave,berr)
      end if
      close (unit=ifree)
      write (iout,20)  serfile(1:trimtext(serfile))
   20 format (/,' Time Series Written To :  ',a)
      write (iout,30)  freefile(1:trimtext(freefile))
   30 format (' Free Energy Written To :  ',a)
c
c     write the g kernel of an orthogonal space tempering history
c
      if (use_ost) then
         call lmdaopen ('gkernel',igk,gkfile)
         call ostgkernel (igk)
         close (unit=igk)
         write (iout,40)  gkfile(1:trimtext(gkfile))
   40    format (' g Kernel Written To :  ',a)
      end if
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine bootargs  --  get the bootstrap settings  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "bootargs" reads the optional number of bootstrap trials and of
c     contiguous sample blocks from the command line; zero trials
c     asks for the default number, which depends on the method, and
c     zero blocks for the default of 20, while a single trial or
c     block is raised to two; a value that is not a whole number or
c     is too large stops the program, as a default used in its place
c     would change the error found
c
c
      subroutine bootargs (nbst,nblk)
      use iounit
      implicit none
      integer defblk
      parameter (defblk=20)
      integer i,nbst,nblk
      integer nval(2)
      integer trimtext
      logical exist
      character*240 string
c
c
c     read each value, allowing only digits since a list directed
c     read would accept other text after a number
c
      do i = 1, 2
         nval(i) = 0
         call nextarg (string,exist)
         if (exist) then
            if (verify(trim(string),'0123456789') .ne. 0)  goto 10
            read (string,*,err=30,end=10)  nval(i)
         end if
      end do
      nbst = nval(1)
      nblk = nval(2)
      if (nbst .eq. 1)  nbst = 2
      if (nblk .eq. 0)  nblk = defblk
      if (nblk .eq. 1)  nblk = 2
      return
c
c     stop if either value could not be used
c
   10 continue
      write (iout,20)  string(1:trimtext(string))
   20 format (/,' BOOTARGS  --  Bootstrap Trials and Blocks must be',
     &           ' Whole Numbers :  ',a)
      call fatal
   30 continue
      write (iout,40)  string(1:trimtext(string))
   40 format (/,' BOOTARGS  --  Number of Bootstrap Trials or Blocks',
     &           ' is too Large :  ',a)
      call fatal
      end
c
c
c     #####################################################
c     ##                                                 ##
c     ##  function bootdraw  --  draw a block at random  ##
c     ##                                                 ##
c     #####################################################
c
c
c     "bootdraw" draws one of "nblk" sample blocks at random, each
c     with the same chance
c
c
      function bootdraw (nblk)
      implicit none
      integer bootdraw
      integer nblk
      real*8 random
      external random
c
c
      bootdraw = min(nblk,int(dble(nblk)*random())+1)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine winscatter  --  error from window scatter  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "winscatter" finds the error of the integral of the values "y"
c     at the "n" lambda values "x" with integration weights "w", from
c     how far each value lies from the line between its neighbors;
c     the true values are smooth in lambda, so with many windows the
c     misses are mostly sampling error, including slow motions that
c     do not show within a window; "avail" is false for fewer than 50
c     windows, where the curvature of the values would count as error
c
c     note the miss y(i)-a*y(i-1)-b*y(i+1) has 1+a**2+b**2 times the
c     variance of a value if the errors are independent; if "pairs"
c     is set the values are slopes between adjacent windows, each
c     with the average error of its two windows, so neighbors share
c     a window and the factor is (a**2+b**2)/2 times the variance of
c     a window; the end values have only one neighbor, so the average
c     variance found from the others is used for every window
c
c
      subroutine winscatter (n,x,y,w,pairs,avail,err)
      implicit none
      integer minwin
      parameter (minwin=50)
      integer i,n,nwin
      real*8 a,b,d
      real*8 err,fac
      real*8 wall,wmid
      real*8 x(*),y(*),w(*)
      logical pairs,avail
c
c
      nwin = n
      if (pairs)  nwin = n + 1
      avail = (nwin .ge. minwin)
      err = 0.0d0
      if (.not. avail)  return
      wmid = 0.0d0
      do i = 2, n-1
         a = (x(i+1)-x(i)) / (x(i+1)-x(i-1))
         b = 1.0d0 - a
         d = y(i) - a*y(i-1) - b*y(i+1)
         fac = 1.0d0 + a*a + b*b
         if (pairs)  fac = 0.5d0 * (a*a+b*b)
         err = err + (w(i)*d)**2/fac
         wmid = wmid + w(i)**2
      end do
c
c     sum the squared weights of all values, or of all windows, each
c     with half the width of the pairs on either side of it
c
      if (.not. pairs) then
         wall = wmid + w(1)**2 + w(n)**2
      else
         wall = 0.25d0 * (w(1)**2+w(n)**2)
         do i = 2, n
            wall = wall + 0.25d0*(w(i-1)+w(i))**2
         end do
      end if
      err = sqrt(err*wall/wmid)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine scatprint  --  write the window scatter  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "scatprint" writes the window scatter error of a free energy
c     total as found by "winscatter"
c
c
      subroutine scatprint (iunit,avail,err)
      implicit none
      integer iunit
      real*8 err
      logical avail
c
c
      if (avail) then
         write (iunit,10)  err
   10    format (' Window Scatter Error',16x,f12.4,' kcal/mol')
      else
         write (iunit,20)
   20    format (' Window Scatter Error',22x,'not Available')
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine winprint  --  write the window resampling  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "winprint" writes the blocks and trials of a bootstrap over
c     "nwin" windows holding "wcnt" samples each, where the largest
c     number of blocks used for a window is given, which is less than
c     the "nblk" blocks asked for if no window has as many samples,
c     along with the number of windows whose samples were too few to
c     form that many blocks
c
c
      subroutine winprint (iunit,nwin,wcnt,nblk,nbst)
      implicit none
      integer i,iunit
      integer nwin,nblk,nbst
      integer nuse,nfew
      integer wcnt(*)
c
c
      nuse = 0
      do i = 1, nwin
         nuse = max(nuse,min(nblk,wcnt(i)))
      end do
      nfew = 0
      do i = 1, nwin
         if (wcnt(i).gt.0 .and. wcnt(i).lt.nuse)  nfew = nfew + 1
      end do
      if (nbst .gt. 0) then
         write (iunit,10)  nuse
   10    format (' Bootstrap Blocks :',11x,i8)
         if (nfew .gt. 0) then
            write (iunit,20)  nfew
   20       format (' Windows with Fewer Blocks :',2x,i8)
         end if
      end if
      write (iunit,30)  nbst
   30 format (' Bootstrap Trials :',11x,i8)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine biasboot  --  bootstrap error of a history  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "biasboot" finds the bootstrap error of the free energy of an
c     adaptive biasing force history, or of the sample estimate of an
c     orthogonal space tempering history, from trials that resample
c     contiguous blocks of the whole history, since successive
c     samples are correlated; it returns the blocks and trials used,
c     the trials left out, and the mean and error over the others
c
c     note the samples of all lambda bins are drawn by the same
c     blocks, as lambda moves during the run; each orthogonal space
c     tempering sample keeps the weight exp(g/RT) of "addfsample",
c     relative to the largest g of its bin so no weight exceeds one;
c     a bin without samples in the whole history has zero mean force
c     as in the reported estimate, while a trial without samples in
c     any other bin is left out
c
c
      subroutine biasboot (nbstin,nblkin,nblk,nbst,nleft,ave,err)
      use bath
      use dlmda
      use ost
      use units
      implicit none
      integer maxblk
      parameter (maxblk=1000)
      integer i,j,k,m
      integer nbstin,nblkin
      integer nblk,nbst,nleft
      integer ngood
      integer lo,hi,ibst
      integer barnbst
      integer bootdraw
      integer lmdabin
      integer, allocatable :: ndraw(:)
      real*8 ave,err
      real*8 rt,w,c
      real*8 dg,dfdl
      real*8 dsum,dsum2
      real*8 barsd
      real*8, allocatable :: fave(:)
      real*8, allocatable :: fwt(:)
      real*8, allocatable :: bsum(:,:)
      real*8, allocatable :: bwt(:,:)
      logical miss
      logical, allocatable :: used(:)
c
c
c     set the number of blocks, limited to keep the block sums of
c     each lambda bin small, and find whether an error can be found
c
      nblk = min(nblkin,maxblk,nlmdahist)
      nbst = 0
      nleft = 0
      ave = 0.0d0
      err = 0.0d0
      if (nblk .lt. 2)  return
      nbst = nbstin
      if (nbst .eq. 0)  nbst = barnbst (nblk*nlmda)
c
c     perform dynamic allocation of some local arrays
c
      allocate (ndraw(nblk))
      allocate (fave(nlmda))
      allocate (fwt(nlmda))
      allocate (bsum(nlmda,nblk))
      allocate (bwt(nlmda,nblk))
      allocate (used(nlmda))
c
c     sum the weighted samples of each block in each lambda bin
c
      rt = gasconst * kelvin
      do k = 1, nblk
         do j = 1, nlmda
            bsum(j,k) = 0.0d0
            bwt(j,k) = 0.0d0
         end do
         call bootblock (nlmdahist,nblk,k,lo,hi)
         do i = lo, hi
            j = lmdabin(lmdalhist(i))
            w = 1.0d0
            if (use_ost)  w = exp((ostghist(i)-gsamplemax(j))/rt)
            bsum(j,k) = bsum(j,k) + w*lmdafhist(i)
            bwt(j,k) = bwt(j,k) + w
         end do
      end do
c
c     find the lambda bins that hold samples in the whole history
c
      do j = 1, nlmda
         used(j) = .false.
         do k = 1, nblk
            if (bwt(j,k) .gt. 0.0d0)  used(j) = .true.
         end do
      end do
c
c     integrate the mean force of each bootstrap trial over lambda
c
      ngood = 0
      dsum = 0.0d0
      dsum2 = 0.0d0
      do ibst = 1, nbst
         do k = 1, nblk
            ndraw(k) = 0
         end do
         do k = 1, nblk
            m = bootdraw (nblk)
            ndraw(m) = ndraw(m) + 1
         end do
         do j = 1, nlmda
            fave(j) = 0.0d0
            fwt(j) = 0.0d0
         end do
         do k = 1, nblk
            if (ndraw(k) .gt. 0) then
               c = dble(ndraw(k))
               do j = 1, nlmda
                  fave(j) = fave(j) + c*bsum(j,k)
                  fwt(j) = fwt(j) + c*bwt(j,k)
               end do
            end if
         end do
         miss = .false.
         do j = 1, nlmda
            if (fwt(j) .gt. 0.0d0) then
               fave(j) = fave(j) / fwt(j)
            else if (used(j)) then
               miss = .true.
            end if
         end do
         if (miss) then
            nleft = nleft + 1
         else
            call efreeprof (1.0d0,fave,dg,dfdl)
            ngood = ngood + 1
            dsum = dsum + dg
            dsum2 = dsum2 + dg*dg
         end if
      end do
      if (ngood .gt. 0)  ave = dsum / dble(ngood)
      err = barsd (ngood,dsum,dsum2)
c
c     perform deallocation of some local arrays
c
      deallocate (ndraw)
      deallocate (fave)
      deallocate (fwt)
      deallocate (bsum)
      deallocate (bwt)
      deallocate (used)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine bootprint  --  write a history bootstrap  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "bootprint" writes the bootstrap mean and error of the free
c     energy of a bias history as found by "biasboot", with "label"
c     naming the estimate they belong to, and notes when many of the
c     trials were left out, since lambda then passed too few times
c     over bins that hold samples in only a few blocks, and an error
c     from the trials kept, which all hold those blocks, is too low
c
c
      subroutine bootprint (iunit,label,nblk,nbst,nleft,ave,err)
      implicit none
      real*8 maxleft
      parameter (maxleft=0.05d0)
      integer iunit
      integer nblk,nbst,nleft
      real*8 ave,err
      character*27 text
      character*(*) label
c
c
      write (iunit,10)  nblk,nbst,nleft
   10 format (/,1x,'Bootstrap Blocks',11x,i8,
     &        /,1x,'Bootstrap Trials',11x,i8,
     &        /,1x,'Bootstrap Trials Left Out',2x,i8)
      if (nbst-nleft .ge. 2) then
         text = label//'Bootstrap Mean'
         write (iunit,20)  text,ave
   20    format (1x,a27,1p,d14.4)
         text = label//'Bootstrap Error'
         write (iunit,20)  text,err
      else
         text = label//'Bootstrap Error'
         write (iunit,30)  text
   30    format (1x,a27,4x,'not Available')
      end if
      if (dble(nleft) .gt. maxleft*dble(nbst)) then
         write (iunit,40)
   40    format (/,' Many Trials Left Out as Lambda made too Few',
     &              ' Passes over some Bins',
     &           /,' for a Reliable Bootstrap Error')
      end if
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine ostkey  --  apply the ost analysis keys  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "ostkey" checks the keyfile for requested analysis grid settings,
c     the mean force reported as used to flatten the bias, whether the
c     sample weights leave out the level of the lambda bin and whether
c     the dynamics interpolated the bias, since this program never runs
c     the setup that reads these keywords for dynamics, and moves the
c     ost history onto the requested grid when it differs from the grid
c     of the restart, where "ostseries" then builds the kernels
c
c
      subroutine ostkey
      use dlmda
      use keys
      use ost
      implicit none
      integer i,next
      integer nlmda1
      integer lmdanbin
      real*8 wflmda1
      logical setnlmda,setwflmda
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     get the requested settings from the keyfile, keeping the grid
c     the restart was read with when none is given
c
      setnlmda = .false.
      setwflmda = .false.
      nlmda1 = nlmda
      wflmda1 = wflmda
      ostsampmean = .true.
      ostoffset = .true.
      ostinterpol = .true.
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:12) .eq. 'LAMBDA-NBIN ') then
            read (string,*,err=10,end=10)  nlmda1
            setnlmda = .true.
         else if (keyword(1:14) .eq. 'FLAMBDA-WIDTH ') then
            read (string,*,err=10,end=10)  wflmda1
            setwflmda = .true.
         else if (keyword(1:16) .eq. 'OST-INTERPOLATE ' .or.
     &            keyword(1:14) .eq. 'OST-MEANFORCE ' .or.
     &            keyword(1:11) .eq. 'OST-OFFSET ') then
            call ostkeys (keyword,record,next)
         end if
   10    continue
      end do
c
c     normalize the requested lambda grid to the standard convention
c
      if (setnlmda)  nlmda1 = lmdanbin(nlmda1)
      if (setwflmda) then
         if (wflmda1 .le. 0.0d0)  wflmda1 = wflmda
      end if
c
c     move to the requested grid if it differs from restart grid
c
      if ((setnlmda .and. nlmda1.ne.nlmda) .or.
     &    (setwflmda .and. wflmda1.ne.wflmda)) then
         call remeshost (nlmda1,wflmda1)
      end if
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine remeshost  --  remap ost onto a new grid  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "remeshost" changes the analysis grid while preserving the
c     saved gaussian centers, widths and heights from the restart
c
c
      subroutine remeshost (nlmda1,wflmda1)
      use dlmda
      use ost
      implicit none
      integer i
      integer lowbin,highbin
      integer nlmda1
      integer nflmda0,fli00
      real*8 wflmda1
      real*8 wflmda0
      real*8 flmin,flmax
      real*8 flow,fhigh
c
c
c     save old flambda grid range before changing the grid spacing
c
      nflmda0 = nflmda
      fli00 = fli0
      wflmda0 = wflmda
      flmin = dble(1-fli00) * wflmda0
      flmax = dble(nflmda0-fli00) * wflmda0
c
c     set the requested lambda and flambda grid spacings
c
      nlmda = nlmda1
      wlmda = 1.0d0 / dble(nlmda-1)
      wlmda2 = 0.5d0 * wlmda
      wflmda = wflmda1
      wflmda2 = 0.5d0 * wflmda
c
c     preserve old flambda range and all saved gaussian cutoffs
c
      do i = 1, nlmdahist
         flow = lmdafhist(i) - oststdev*ostwfhist(i) - wflmda2
         fhigh = lmdafhist(i) + oststdev*ostwfhist(i) + wflmda2
         flmin = min(flmin,flow)
         flmax = max(flmax,fhigh)
      end do
c
c     derive flambda bin limits that cover the requested range
c
      lowbin = int(flmin/wflmda)
      if (dble(lowbin)*wflmda .gt. flmin)  lowbin = lowbin - 1
      highbin = int(flmax/wflmda)
      if (dble(highbin)*wflmda .lt. flmax)  highbin = highbin + 1
      fli0 = 1 - lowbin
      nflmda = highbin - lowbin + 1
      if (nflmda .lt. 1)  nflmda = 1
c
c     reallocate grid-dependent arrays for the new analysis grid
c
      if (allocated(osthead))  deallocate (osthead)
      if (allocated(gfkernel))  deallocate (gfkernel)
      if (allocated(gkernel))  deallocate (gkernel)
      if (allocated(glfkernel))  deallocate (glfkernel)
      if (allocated(glkernel))  deallocate (glkernel)
      allocate (osthead(nlmda,nflmda))
      allocate (gfkernel(nlmda,nflmda))
      allocate (gkernel(nlmda,nflmda))
      allocate (glfkernel(nlmda,nflmda))
      allocate (glkernel(nlmda,nflmda))
      call allocostmean
      call clearkernels
c
c     rebuild the lookup table from saved gaussian centers, where
c     "ostseries" then builds the kernels on the new grid
c
      call buildostindex
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine ostseries  --  write OST time series data  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "ostseries" writes saved OST history entries and recomputes
c     the cumulative free energy estimates of the kernel and the
c     sample mean force after each deposited bias
c
c
      subroutine ostseries (iunit)
      use bath
      use dlmda
      use ost
      implicit none
      integer iunit
      integer i,j,ihist
      integer nsave
      real*8, allocatable :: gwt(:,:)
      real*8, allocatable :: gfsum(:)
      real*8, allocatable :: gwsum(:)
      logical inrange
      character*20 text(7)
c
c
c     write a column header for the history table
c
      nsave = nlmdahist
      write (iunit,10)  kelvin
   10 format (/,' OST Time Series :',
     &        //,3x,'Temperature Used',6x,1p,d20.10,' K')
      write (iunit,20)
   20 format (/,3x,'Hist',8x,'Step',4x,'Lambda',14x,'dU/dLambda',
     &           10x,'Kernel Delta G',6x,'Sample Delta G',6x,'Height',
     &           14x,'Width-Lambda',8x,'Width-dU/dL',/)
c
c     rebuild the kernels and both mean forces cumulatively over
c     the saved history, which also sets the free energy estimates
c
      allocate (gwt(nlmda,nflmda))
      allocate (gfsum(nlmda))
      allocate (gwsum(nlmda))
      do i = 1, nlmda
         gfsum(i) = 0.0d0
         gwsum(i) = 0.0d0
         do j = 1, nflmda
            gwt(i,j) = 1.0d0
         end do
      end do
      inrange = .true.
      nlmdahist = 0
      call clearkernels
      do ihist = 1, nsave
         nlmdahist = ihist
         call addfsample (ihist)
         if (inrange)  call addkernelseq (ihist,gwt,gfsum,gwsum,inrange)
         if (.not. inrange)  call addkernelhist (ihist,.true.)
         call ostmeanforce
         call numexp (lmdalhist(ihist),10,text(1))
         call numexp (lmdafhist(ihist),10,text(2))
         call numexp (deltagkernel,10,text(3))
         call numexp (deltagsample,10,text(4))
         call numexp (osthhist(ihist),10,text(5))
         call numexp (ostwlhist(ihist),10,text(6))
         call numexp (ostwfhist(ihist),10,text(7))
         write (iunit,30)  ihist,lmdaihist(ihist),text
   30    format (i7,i12,7a20)
      end do
      deallocate (gwt)
      deallocate (gfsum)
      deallocate (gwsum)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine ostfreeenergy  --  write final OST free energy  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "ostfreeenergy" writes the final free energy estimates from the
c     kernel and the sample mean force, with the bootstrap error of
c     the sample one, followed by both mean forces at each lambda bin
c
c     note the mean forces are read as "ostseries" leaves them, built
c     from the full history
c
c
      subroutine ostfreeenergy (iunit,nblk,nbst,nleft,bave,berr)
      use bath
      use dlmda
      use ost
      implicit none
      integer iunit
      integer ilmda
      integer nblk,nbst,nleft
      real*8 bave,berr
      real*8 lambda
      character*3 ksampled
      character*3 ssampled
      character*6 fused
      character*7 offset
c
c
c     print both free energy estimates, the mean force that
c     OST-MEANFORCE selects to flatten the bias, and the OST-OFFSET
c     level left out of the weights of the sample one
c
      fused = 'Kernel'
      if (ostsampmean)  fused = 'Sample'
      offset = 'None'
      if (ostoffset)  offset = 'Row Sum'
      offset = adjustr(offset)
      write (iunit,10)  nlmdahist,fused,offset,deltagkernel,
     &                  deltagsample,kelvin
   10 format (/,' OST Free Energy Estimate :',
     &        //,1x,'Number of Gaussians',i16,
     &         /,1x,'Mean Force Used',a20,
     &         /,1x,'Sample Weighting',a19,
     &         /,1x,'Kernel Delta G',13x,1p,d20.10,
     &         /,1x,'Sample Delta G',13x,d20.10,
     &         /,1x,'Temperature Used',11x,d20.10,' K')
c
c     print the bootstrap error, which only the sample estimate has,
c     as the g kernel cannot be split into blocks of the history
c
      call bootprint (iunit,'Sample ',nblk,nbst,nleft,bave,berr)
c
c     print both mean forces at each lambda bin, whose trapezoid
c     integrals are the free energy estimates, and whether the bin
c     has data: g kernel support along flambda for the kernel mean
c     force, or a saved gaussian centered in the bin for the sample
c     mean force, where a bin without data has zero mean force
c
      write (iunit,20)
   20 format (/,' OST Mean Force dU/dL(L) :',
     &        //,1x,'Lambda',8x,'Kernel dU/dL',5x,'Sampled',
     &           4x,'Sample dU/dL',5x,'Sampled',/)
      do ilmda = 1, nlmda
         lambda = dble(ilmda-1) * wlmda
         ksampled = ' No'
         if (fkernelwt(ilmda) .gt. 0.0d0)  ksampled = 'Yes'
         ssampled = ' No'
         if (fsamplewt(ilmda) .gt. 0.0d0)  ssampled = 'Yes'
         write (iunit,30)  lambda,fkernelmean(ilmda),ksampled,
     &                     fsamplemean(ilmda),ssampled
   30    format (1x,1p,d10.4,d16.4,9x,a3,d16.4,9x,a3)
      end do
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine ostgkernel  --  write OST g kernel grid  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "ostgkernel" writes the OST g kernel on its lambda/flambda grid
c     with header lines describing the grid origin and spacing
c
c     note the g kernel is read as "ostseries" leaves it, built from
c     the full history
c
c
      subroutine ostgkernel (iunit)
      use dlmda
      use ost
      implicit none
      integer iunit
      integer iflmda
      integer ilmda
      real*8 flstart
      real*8 flmda
      real*8 lambda
      character*24 ltext
      character*22 gtext
      character*22, allocatable :: ftext(:)
c
c
c     get the flambda origin of the grid
c
      flstart = dble(1-fli0) * wflmda
c
c     print the grid dimensions, spacings and flambda origin
c
      write (iunit,10)
   10 format (/,' OST g Kernel Setting :',
     &        //,1x,'nLambda',3x,'nFLambda',2x,'wLambda',
     &           15x,'wFLambda',14x,'sFLambda',/)
      write (iunit,20)  nlmda,nflmda,wlmda,wflmda,flstart
   20 format (i8,i11,1p,d20.12,2d22.12)
c
c     print all grid values as one row per lambda/flambda point
c
      write (iunit,30)
   30 format (/,' OST g Kernel Grid :',
     &        //,1x,'iLambda',7x,'iFLambda',6x,'Lambda',
     &           16x,'FLambda',15x,'gKernel',/)
      allocate (ftext(nflmda))
      do iflmda = 1, nflmda
         flmda = dble(iflmda-fli0) * wflmda
         call numexp (flmda,12,ftext(iflmda))
      end do
      do ilmda = 1, nlmda
         lambda = dble(ilmda-1) * wlmda
         call numexp (lambda,12,ltext)
         do iflmda = 1, nflmda
            call numexp (gkernel(ilmda,iflmda),12,gtext)
            write (iunit,40)  ilmda,iflmda,ltext,ftext(iflmda),gtext
   40       format (i8,i15,a24,2a22)
         end do
      end do
      deallocate (ftext)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine metakey  --  apply the metadynamics keys  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "metakey" checks the keyfile for a requested lambda grid, for
c     interpolation of the bias, for the theta map of the lambda
c     particle and for how lambda moved, since this program never
c     runs the setup that reads these keywords for dynamics, and
c     rebuilds the bias grid when it differs from the grid of the
c     history file
c
c     note neither the theta map nor the lambda propagation is saved
c     in the history, so the keyfile has to name the same map,
c     sharpness and propagation the dynamics used
c
c
      subroutine metakey
      use dlmda
      use keys
      use ost
      implicit none
      integer i,next
      integer ihist
      integer nlmda1
      integer lmdanbin
      real*8 metadeltag
      logical setnlmda
      character*20 keyword
      character*20 propword
      character*240 record
      character*240 string
c
c
c     get the requested lambda grid, keeping that of the history file
c     when none is given, whether to interpolate the bias, which is
c     the default as in dynamics, and whether lambda moved by Monte
c     Carlo trials rather than in theta
c
      setnlmda = .false.
      nlmda1 = nlmda
      ostinterpol = .true.
      use_lmdamc = .false.
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:12) .eq. 'LAMBDA-NBIN ') then
            read (string,*,err=10,end=10)  nlmda1
            setnlmda = .true.
         else if (keyword(1:16) .eq. 'OST-INTERPOLATE ') then
            call ostkeys (keyword,record,next)
         else if (keyword(1:17) .eq. 'LAMBDA-PROPAGATE ') then
            call getword (record,propword,next)
            call upcase (propword)
            use_lmdamc = (propword .eq. 'MC')
         end if
   10    continue
      end do
      if (setnlmda)  nlmda1 = lmdanbin(nlmda1)
c
c     get the theta map with the defaults of dynamics
c
      call lmdathkey
c
c     rebuild the bin lookup and the bias grid on the requested
c     lambda grid
c
      if (setnlmda .and. nlmda1.ne.nlmda) then
         nlmda = nlmda1
         wlmda = 1.0d0 / dble(nlmda-1)
         wlmda2 = 0.5d0 * wlmda
         if (allocated(metahead))  deallocate (metahead)
         if (allocated(vmetagrid))  deallocate (vmetagrid)
         if (allocated(dvmetagrid))  deallocate (dvmetagrid)
         allocate (metahead(nlmda))
         allocate (vmetagrid(nlmda))
         allocate (dvmetagrid(nlmda))
         do i = 1, nlmda
            vmetagrid(i) = 0.0d0
            dvmetagrid(i) = 0.0d0
         end do
         call buildmetaindex
         do ihist = 1, nmetahist
            call addmetagrid (ihist)
         end do
      end if
      lmdadeltag = metadeltag()
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine metaseries  --  write metadynamics time series  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "metaseries" writes the saved metadynamics gaussians and
c     recomputes the cumulative free energy estimate after each
c     deposited bias
c
c     note the free energy is read from the end points of the bias
c     grid, which holds every gaussian added so far
c
c
      subroutine metaseries (iunit)
      use bath
      use dlmda
      use ost
      implicit none
      integer iunit
      integer i
      integer ihist
      integer nsave
      real*8 metadeltag
      real*8 freeeng
      character*20 text(4)
c
c
c     write a column header for the history table
c
      nsave = nmetahist
      write (iunit,10)  kelvin
   10 format (/,' Metadynamics Time Series :',
     &        //,3x,'Temperature Used',6x,1p,d20.10,' K')
      write (iunit,20)
   20 format (/,3x,'Hist',8x,'Step',4x,'Lambda',14x,'Free Energy',
     &           9x,'Height',14x,'Width-Lambda',/)
c
c     rebuild the bias grid cumulatively over the saved history
c
      freeeng = 0.0d0
      do i = 1, nlmda
         vmetagrid(i) = 0.0d0
         dvmetagrid(i) = 0.0d0
      end do
      do ihist = 1, nsave
         nmetahist = ihist
         call addmetagrid (ihist)
         freeeng = metadeltag()
         call numexp (metalhist(ihist),10,text(1))
         call numexp (freeeng,10,text(2))
         call numexp (metahhist(ihist),10,text(3))
         call numexp (metawhist(ihist),10,text(4))
         write (iunit,30)  ihist,metaihist(ihist),text
   30    format (i7,i12,4a20)
      end do
c
c     restore the full saved history free energy
c
      nmetahist = nsave
      lmdadeltag = freeeng
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine metafreeenergy  --  write final free energy  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "metafreeenergy" writes the final free energy estimate from the
c     bias deposited over the full saved metadynamics history, followed
c     by the free energy profile at each lambda bin,
c
c        G(L) = Vbias(0) - Vbias(L) + kT ln(J(L)/J(0))
c
c     where J is the factor dtheta/dlambda by which the theta map of
c     the lambda particle weights its visits to each lambda, smoothed
c     by the deposited gaussian as found by "lmdathjac", and T is the
c     lambda particle temperature, at which theta samples the biased
c     free energy when lambda moves slowly against the atoms
c
c     note the factor is the same at both ends for the symmetric
c     theta maps, so the total free energy needs no correction, and
c     Monte Carlo trials move lambda itself, so their profile has no
c     theta map factor
c
c
      subroutine metafreeenergy (iunit)
      use bath
      use dlmda
      use ost
      use units
      implicit none
      integer iunit
      integer ihist
      integer ilmda
      real*8 lambda
      real*8 vbias0,vbias
      real*8 dvdl,rt
      real*8 sig,hsum
      real*8 jac0,jac
      real*8 metadeltag
      real*8 lmdathjac
      real*8 lmdatemp
c
c
c     recompute and write the total free energy estimate
c
      lmdadeltag = metadeltag()
      write (iunit,10)  nmetahist,lmdadeltag,kelvin,lmdatemp()
   10 format (/,' Metadynamics Free Energy Estimate :',
     &        //,1x,'Number of Gaussians',i16,
     &         /,1x,'Delta G',20x,1p,d20.10,
     &         /,1x,'Temperature Used',11x,d20.10,' K',
     &         /,1x,'Lambda Temperature',9x,d20.10,' K')
c
c     smooth the theta map factor with the height weighted mean
c     width of the deposited gaussians, which Monte Carlo trials
c     have no use for
c
      if (.not. use_lmdamc) then
         sig = 0.0d0
         hsum = 0.0d0
         do ihist = 1, nmetahist
            sig = sig + metahhist(ihist)*metawhist(ihist)
            hsum = hsum + metahhist(ihist)
         end do
         if (hsum .gt. 0.0d0)  sig = sig / hsum
         rt = gasconst * lmdatemp()
         jac0 = lmdathjac (0.0d0,sig,oststdev*sig)
      end if
c
c     write the free energy at each lambda bin as the negative of
c     the deposited bias with the theta map factor, shifted to zero
c     at lambda zero
c
      write (iunit,20)
   20 format (/,' Metadynamics Free Energy Profile G(L) :',
     &        //,1x,'Lambda',14x,'G(Lambda)',/)
      call emetabias (0.0d0,vbias0,dvdl)
      do ilmda = 1, nlmda
         lambda = dble(ilmda-1) * wlmda
         call emetabias (lambda,vbias,dvdl)
         if (.not. use_lmdamc) then
            jac = lmdathjac (lambda,sig,oststdev*sig)
            if (jac0.gt.0.0d0 .and. jac.gt.0.0d0) then
               vbias = vbias - rt*log(jac/jac0)
            end if
         end if
         write (iunit,30)  lambda,vbias0-vbias
   30    format (1x,1p,d10.4,d20.10)
      end do
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine abfkey  --  apply the abf analysis keys  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "abfkey" checks the keyfile for a requested lambda grid, since
c     this program never runs the setup that reads the keyword for
c     dynamics, and rebuilds the abf mean force on that grid when it
c     differs from the grid of the history file
c
c
      subroutine abfkey
      use dlmda
      use keys
      implicit none
      integer i,next
      integer nlmda1
      integer lmdanbin
      real*8 efreetot
      logical setnlmda
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     get the requested lambda grid, keeping that of the history file
c     when none is given
c
      setnlmda = .false.
      nlmda1 = nlmda
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:12) .eq. 'LAMBDA-NBIN ') then
            read (string,*,err=10,end=10)  nlmda1
            setnlmda = .true.
         end if
   10    continue
      end do
      if (setnlmda)  nlmda1 = lmdanbin(nlmda1)
c
c     rebuild the lambda bins on the requested grid
c
      if (setnlmda .and. nlmda1.ne.nlmda) then
         nlmda = nlmda1
         wlmda = 1.0d0 / dble(nlmda-1)
         wlmda2 = 0.5d0 * wlmda
         if (allocated(lmdafmean))  deallocate (lmdafmean)
         if (allocated(lmdafsum))  deallocate (lmdafsum)
         if (allocated(lmdafwt))  deallocate (lmdafwt)
         allocate (lmdafmean(nlmda))
         allocate (lmdafsum(nlmda))
         allocate (lmdafwt(nlmda))
         call buildabfkernel
         lmdadeltag = efreetot()
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine abfseries  --  write ABF time series data  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "abfseries" writes the saved ABF interval samples and recomputes
c     the cumulative free energy estimate after each sample
c
c
      subroutine abfseries (iunit)
      use dlmda
      implicit none
      integer iunit
      integer i
      integer ihist
      real*8 efreetot
      real*8 freeeng
      character*20 text(3)
c
c
c     write a column header for the sample table
c
      write (iunit,10)
   10 format (/,' ABF Time Series :')
      write (iunit,20)
   20 format (/,3x,'Hist',8x,'Step',4x,'Lambda',14x,'dU/dLambda',
     &           10x,'Free Energy',/)
c
c     rebuild the mean force cumulatively over the saved samples
c
      freeeng = 0.0d0
      do i = 1, nlmda
         lmdafmean(i) = 0.0d0
         lmdafsum(i) = 0.0d0
         lmdafwt(i) = 0.0d0
      end do
      do ihist = 1, nlmdahist
         call addabfhist (ihist)
         freeeng = efreetot()
         call numexp (lmdalhist(ihist),10,text(1))
         call numexp (lmdafhist(ihist),10,text(2))
         call numexp (freeeng,10,text(3))
         write (iunit,30)  ihist,lmdaihist(ihist),text
   30    format (i7,i12,3a20)
      end do
c
c     keep the free energy of the full saved history
c
      lmdadeltag = freeeng
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine abffreeenergy  --  write final ABF free energy  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "abffreeenergy" writes the final free energy estimate from the
c     mean force rebuilt from the full saved ABF history and its
c     bootstrap error, followed by the mean force at each lambda bin
c
c
      subroutine abffreeenergy (iunit,nblk,nbst,nleft,bave,berr)
      use dlmda
      implicit none
      integer iunit
      integer ilmda
      integer nblk,nbst,nleft
      real*8 bave,berr
      real*8 lambda
      real*8 efreetot
c
c
c     recompute and print the total free energy estimate
c
      call buildabfkernel
      lmdadeltag = efreetot()
      write (iunit,10)  nlmdahist,lmdadeltag
   10 format (/,' ABF Free Energy Estimate :',
     &        //,1x,'Number of Samples',i18,
     &         /,1x,'Delta G',20x,1p,d20.10)
      call bootprint (iunit,'',nblk,nbst,nleft,bave,berr)
c
c     print the sampled mean force at each lambda bin, whose
c     trapezoid integral is the free energy estimate, and the number
c     of samples, where a bin without samples has zero mean force
c
      write (iunit,20)
   20 format (/,' ABF Mean Force dU/dL(L) :',
     &        //,1x,'Lambda',10x,'dU/dLambda',5x,'Samples',/)
      do ilmda = 1, nlmda
         lambda = dble(ilmda-1) * wlmda
         write (iunit,30)  lambda,lmdafmean(ilmda),
     &                     nint(lmdafwt(ilmda))
   30    format (1x,1p,d10.4,d16.4,i12)
      end do
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine fepcalc  --  free energy from Tinker FEP file  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "fepcalc" reads the trial lambda energies of a Tinker FEP file
c     written by dynamics over a schedule of lambda windows, finds the
c     free energy change between each pair of adjacent windows via the
c     FEP and BAR methods, sums them over the whole schedule, and
c     writes the values to a file
c
c     note the windows are taken from the lambda values of the data
c     records, so a window without samples of its own is still found
c     from the trial energies of its neighbors; the windows are put
c     in order of increasing lambda for either direction of the
c     simulation, so the values are for lambda 0 --> 1, and all of
c     the samples of each window are used; the native and trial
c     energies of a sample share the same periodic box, whose volume
c     is in a fifth column of newer files, and the volumes are used
c     for the PV enthalpy terms only if the file header also gives
c     the pressure of an isobaric simulation; the errors come from
c     bootstrap trials that resample contiguous blocks of the samples
c     of every window at once, so the errors of the totals include
c     the correlation in time and that of pairs sharing a window; the
c     window scatter error also includes motions too slow to show
c     within a window, as "winscatter" describes
c
c
      subroutine fepcalc (fepfile)
      use iounit
      use units
      implicit none
      integer i,j,k,m,n
      integer ifep,nrow
      integer nsamp,nwin,nwhead
      integer npair,norphan
      integer nvol,nzero,izero
      integer nbst,nbstin
      integer na,nb,iw,istat
      integer ifree
      integer ntota,ntotb
      integer npboot,defbst
      parameter (defbst=10000)
      integer ntf,ntc,nlist
      integer nblkin
      integer freeunit
      integer trimtext
      integer nboot(2)
      integer nfield
      integer iend(5)
      integer ival(1)
      real*8 rval(4)
      integer, allocatable :: rstep(:)
      integer, allocatable :: sfirst(:)
      integer, allocatable :: slast(:)
      integer, allocatable :: swin(:)
      integer, allocatable :: wsel(:)
      integer, allocatable :: woff(:)
      integer, allocatable :: wsamp(:)
      integer, allocatable :: mapa(:)
      integer, allocatable :: mapb(:)
      integer, allocatable :: pstat(:)
      integer, allocatable :: pna(:)
      integer, allocatable :: pnb(:)
      integer, allocatable :: paoff(:)
      integer, allocatable :: pboff(:)
      integer, allocatable :: pskip(:)
      integer, allocatable :: pfail(:)
      integer, allocatable :: pconv(:)
      integer, allocatable :: ptry(:)
      integer, allocatable :: plist(:)
      real*8 temp,tol
      real*8 patm,pres,rt
      real*8 u0,u1
      real*8 lfirst,lsecond
      real*8 cumul
      real*8 barsd,hdir,tds
      real*8 sum(4)
      real*8 tsum(5),tsum2(5)
      real*8 dgfep(4),dgbar(4)
      real*8 sdu(2),uave(4)
      real*8 hbar(3)
      real*8 scat
      real*8, allocatable :: pmid(:)
      real*8, allocatable :: pslope(:)
      real*8, allocatable :: pwid(:)
      real*8, allocatable :: rsim(:)
      real*8, allocatable :: rtrl(:)
      real*8, allocatable :: rene(:)
      real*8, allocatable :: rvol(:)
      real*8, allocatable :: slmda(:)
      real*8, allocatable :: wlmda(:)
      real*8, allocatable :: hsamp(:)
      real*8, allocatable :: pa0(:)
      real*8, allocatable :: pa1(:)
      real*8, allocatable :: pva(:)
      real*8, allocatable :: pb0(:)
      real*8, allocatable :: pb1(:)
      real*8, allocatable :: pvb(:)
      real*8, allocatable :: pcref(:)
      real*8, allocatable :: pfep(:,:)
      real*8, allocatable :: pbar(:,:)
      real*8, allocatable :: psdu(:,:)
      real*8, allocatable :: phs(:,:)
      real*8, allocatable :: psum(:,:)
      logical header
      logical found,totals
      logical hasvol,usevol
      logical ok
      logical avail
      character*240 record
      character*240 freefile
      character*(*) fepfile
      character*80 line
      data iend  / 11, 25, 39, 59, 77 /
c
c
c     get any requested number of bootstrap trials and blocks
c
      call bootargs (nbstin,nblkin)
c
c     read the header values and count the data records
c
      ifep = freeunit ()
      open (unit=ifep,file=fepfile,status='old')
      rewind (unit=ifep)
      temp = 0.0d0
      patm = 0.0d0
      nwhead = 0
      nrow = 0
      hasvol = .false.
      header = .true.
   80 continue
      read (ifep,90,err=100,end=100)  record
   90 format (a240)
      if (header) then
         k = index(record,'Number of Lambda Windows')
         if (k .ne. 0)  read (record(k+24:240),*,err=80,end=80)  nwhead
         k = index(record,'Simulation Temperature')
         if (k .ne. 0)  read (record(k+22:240),*,err=80,end=80)  temp
         k = index(record,'Simulation Pressure')
         if (k .ne. 0)  read (record(k+19:240),*,err=80,end=80)  patm
         if (index(record,'Sim Lambda') .ne. 0) then
            header = .false.
            hasvol = (index(record,'Volume') .ne. 0)
         end if
      else if (record .ne. ' ') then
         nrow = nrow + 1
      end if
      goto 80
  100 continue
      if (header) then
         write (iout,110)
  110    format (/,' FEPCALC  --  No Trial Lambda Energies Found',
     &              ' in the FEP File')
         call fatal
      end if
      if (temp .le. 0.0d0) then
         write (iout,120)
  120    format (/,' FEPCALC  --  Simulation Temperature not Found',
     &              ' in the FEP File')
         call fatal
      end if
      usevol = (hasvol .and. patm.gt.0.0d0)
      if (.not. usevol)  patm = 1.0d0
      pres = 0.0d0
      if (usevol)  pres = patm / prescon
c
c     perform dynamic allocation of some local arrays
c
      n = max(1,nrow)
      allocate (rstep(n))
      allocate (rsim(n))
      allocate (rtrl(n))
      allocate (rene(n))
      allocate (rvol(n))
      allocate (sfirst(n))
      allocate (slast(n))
      allocate (swin(n))
      allocate (wlmda(2*n))
c
c     read the data records, ignoring a final record that was cut
c     short; a whole record holds 77 columns as written by "savefep",
c     or 59 columns in older files without the volume column
c
      rewind (unit=ifep)
  130 continue
      read (ifep,140,err=180,end=180)  record
  140 format (a240)
      if (index(record,'Sim Lambda') .eq. 0)  goto 130
      m = 0
      n = 0
      nfield = 4
      if (hasvol)  nfield = 5
      rval(4) = 0.0d0
  150 continue
      read (ifep,160,err=180,end=180)  record
  160 format (a240)
      if (record .eq. ' ')  goto 150
      m = m + 1
      if (m .eq. nrow) then
         if (trimtext(record) .lt. iend(nfield))  goto 180
      end if
      call rdrow (record,nfield,iend,'(i11,2f14.0,f20.0,f18.0)',1,
     &            nfield-1,ival,rval,ok)
      if (ok) then
         rstep(m) = ival(1)
         rsim(m) = rval(1)
         rtrl(m) = rval(2)
         rene(m) = rval(3)
         rvol(m) = rval(4)
         n = m
         goto 150
      end if
      if (m .lt. nrow) then
         write (iout,175)  record(1:trimtext(record))
  175    format (/,' FEPCALC  --  Unreadable Record in the FEP File :',
     &           //,' ',a)
         call fatal
      end if
  180 continue
      close (unit=ifep)
      nrow = n
c
c     a file with a pressure but only zero box volumes gets no PV
c     terms, while volumes missing from only some samples are an error
c
      tol = 1.0d-6
      if (usevol) then
         nvol = 0
         nzero = 0
         izero = 0
         do i = 1, nrow
            if (abs(rtrl(i)-rsim(i)) .lt. tol) then
               if (rvol(i) .ne. 0.0d0) then
                  nvol = nvol + 1
               else
                  nzero = nzero + 1
                  if (izero .eq. 0)  izero = i
               end if
            end if
         end do
         if (nvol .eq. 0) then
            usevol = .false.
            patm = 1.0d0
            pres = 0.0d0
            write (iout,182)
  182       format (/,' FEPCALC  --  File gives a Pressure but No Box',
     &                 ' Volumes;',
     &              /,' PV Terms are not Included')
         else if (nzero .gt. 0) then
            write (iout,184)  rstep(izero)
  184       format (/,' FEPCALC  --  Box Volume Missing at Step',i11,
     &              /,' in a File with Volumes for Other Samples')
            call fatal
         end if
      end if
c
c     group the records into samples, each with its native record
c     first, followed by those at the trial lambda values
c
      nsamp = 0
      norphan = 0
      do i = 1, nrow
         if (abs(rtrl(i)-rsim(i)) .lt. tol) then
            nsamp = nsamp + 1
            sfirst(nsamp) = i
            slast(nsamp) = i
         else if (nsamp .eq. 0) then
            norphan = norphan + 1
         else
            k = sfirst(nsamp)
            if (rstep(i).eq.rstep(k) .and. slast(nsamp).eq.i-1
     &             .and. abs(rsim(i)-rsim(k)).lt.tol) then
               slast(nsamp) = i
            else
               norphan = norphan + 1
            end if
         end if
      end do
c
c     at least two of the windows must have samples of their own
c
      found = .false.
      if (nsamp .gt. 0) then
         lfirst = rsim(sfirst(1))
         do i = 2, nsamp
            lsecond = rsim(sfirst(i))
            if (abs(lsecond-lfirst) .ge. tol) then
               found = .true.
               goto 190
            end if
         end do
      end if
  190 continue
      if (.not. found) then
         write (iout,200)
  200    format (/,' FEPCALC  --  Fewer than Two Lambda Windows',
     &              ' have Samples')
         return
      end if
c
c     find the windows from the simulation and trial lambda values,
c     in order of increasing lambda
c
      nwin = 0
      do i = 1, nrow
         call addlmdawin (rsim(i),tol,nwin,wlmda)
         call addlmdawin (rtrl(i),tol,nwin,wlmda)
      end do
      call sortlmdawin (nwin,wlmda)
c
c     assign each sample to its window, count those of each and
c     list the samples of each window in file order
c
      npair = nwin - 1
      allocate (slmda(max(1,nsamp)))
      allocate (wsel(nwin))
      allocate (woff(nwin+1))
      allocate (wsamp(max(1,nsamp)))
      do i = 1, nsamp
         slmda(i) = rsim(sfirst(i))
      end do
      call grouplmdawin (nsamp,slmda,tol,nwin,wlmda,swin,wsel,
     &                   woff,wsamp)
      deallocate (slmda)
c
c     perform dynamic allocation of some local arrays
c
      n = max(1,woff(nwin+1))
      allocate (hsamp(n))
      allocate (mapa(n))
      allocate (mapb(n))
      allocate (pa0(n))
      allocate (pa1(n))
      allocate (pva(n))
      allocate (pb0(n))
      allocate (pb1(n))
      allocate (pvb(n))
      allocate (pstat(npair))
      allocate (pna(npair))
      allocate (pnb(npair))
      allocate (paoff(npair))
      allocate (pboff(npair))
      allocate (pskip(npair))
      allocate (pfail(npair))
      allocate (pconv(npair))
      allocate (ptry(npair))
      allocate (plist(npair))
      allocate (pfep(4,npair))
      allocate (pbar(4,npair))
      allocate (psdu(2,npair))
      allocate (phs(3,npair))
      allocate (pcref(npair))
      allocate (psum(8,npair))
c
c     gather the frames of each pair of adjacent windows, where a
c     sample of window "iw" gives a state 0 frame if it has the energy
c     at window "iw+1", and a sample of window "iw+1" gives a state 1
c     frame if it has the energy at window "iw"; then find the free
c     energy values from all of the frames of each pair
c
      do m = 1, woff(nwin+1)
         i = sfirst(wsamp(m))
         hsamp(m) = rene(i) + pres*rvol(i)
      end do
      rt = gasconst * temp
      npboot = 0
      ntota = 0
      ntotb = 0
      do iw = 1, npair
         paoff(iw) = ntota
         pboff(iw) = ntotb
         na = 0
         nb = 0
         pskip(iw) = 0
         do m = 1, wsel(iw)
            i = wsamp(woff(iw)+m)
            j = 0
            do k = sfirst(i)+1, slast(i)
               if (j.eq.0 .and. abs(rtrl(k)-wlmda(iw+1)).lt.tol)  j = k
            end do
            if (j .ne. 0) then
               na = na + 1
               pa0(ntota+na) = rene(sfirst(i))
               pa1(ntota+na) = rene(j)
               pva(ntota+na) = 0.0d0
               if (usevol)  pva(ntota+na) = rvol(sfirst(i))
            else
               pskip(iw) = pskip(iw) + 1
            end if
            mapa(woff(iw)+m) = na
         end do
         do m = 1, wsel(iw+1)
            i = wsamp(woff(iw+1)+m)
            j = 0
            do k = sfirst(i)+1, slast(i)
               if (j.eq.0 .and. abs(rtrl(k)-wlmda(iw)).lt.tol)  j = k
            end do
            if (j .ne. 0) then
               nb = nb + 1
               pb1(ntotb+nb) = rene(sfirst(i))
               pb0(ntotb+nb) = rene(j)
               pvb(ntotb+nb) = 0.0d0
               if (usevol)  pvb(ntotb+nb) = rvol(sfirst(i))
            else
               pskip(iw) = pskip(iw) + 1
            end if
            mapb(woff(iw+1)+m) = nb
         end do
         ntota = ntota + na
         ntotb = ntotb + nb
         pna(iw) = na
         pnb(iw) = nb
         if (na.eq.0 .or. nb.eq.0) then
            pstat(iw) = -1
         else
            k = paoff(iw) + 1
            j = pboff(iw) + 1
            call barpair (na,nb,pa0(k),pa1(k),pb0(j),pb1(j),pva(k),
     &                    pvb(j),temp,temp,patm,0,.false.,dgfep,dgbar,
     &                    nboot,sdu,uave,hbar,istat)
            pstat(iw) = istat
            pfep(1,iw) = dgfep(1)
            pfep(3,iw) = dgfep(3)
            pbar(1,iw) = dgbar(1)
            pbar(2,iw) = dgbar(2)
            psdu(1,iw) = sdu(1)
            psdu(2,iw) = sdu(2)
            phs(1,iw) = hbar(1)
            phs(3,iw) = hbar(3)
            pcref(iw) = 0.0d0
            if (istat .eq. 0) then
               pcref(iw) = dgbar(1)
               npboot = npboot + 1
            end if
         end if
      end do
c
c     set the number of bootstrap trials, shared by all of the pairs,
c     with no trials if no pair has a BAR free energy
c
      nbst = nbstin
      if (nbst .eq. 0)  nbst = defbst
      if (npboot .eq. 0)  nbst = 0
c
c     apply the estimators of every pair to the bootstrap trials
c
      call fepboot (nbst,nblkin,nwin,wsel,woff,hsamp,mapa,mapb,pstat,
     &              paoff,pboff,pna,pnb,pa0,pa1,pb0,pb1,pva,pvb,pcref,
     &              pbar,rt,pres,psum,ptry,pconv,tsum,tsum2,ntf,ntc)
c
c     find the bootstrap errors of each pair
c
      do iw = 1, npair
         pfail(iw) = 0
         if (pstat(iw) .eq. 0) then
            pfail(iw) = nbst - pconv(iw)
            pfep(2,iw) = barsd (ptry(iw),psum(1,iw),psum(2,iw))
            pfep(4,iw) = barsd (ptry(iw),psum(3,iw),psum(4,iw))
            pbar(3,iw) = 0.0d0
            if (pconv(iw) .ge. 1) then
               pbar(3,iw) = psum(5,iw) / dble(pconv(iw))
            end if
            pbar(4,iw) = barsd (pconv(iw),psum(5,iw),psum(6,iw))
            phs(2,iw) = barsd (pconv(iw),psum(7,iw),psum(8,iw))
         end if
      end do
c
c     open the output file for the free energy values
c
      call lmdaopen ('freeenergy',ifree,freefile)
c
c     print information about the file and the samples used
c
      write (ifree,240)
  240 format (/,' Free Energy from Tinker FEP File :',/)
      write (ifree,250)  fepfile(1:trimtext(fepfile))
  250 format (' FEP File Name :',12x,a)
      write (ifree,260)  nwin
  260 format (' Lambda Windows Found :',7x,i8)
      if (nwhead.gt.0 .and. nwhead.ne.nwin) then
         write (ifree,270)  nwhead
  270    format (' Lambda Windows in Header :',3x,i8,
     &              '  (Mismatch)')
      end if
      write (ifree,290)  temp
  290 format (' Simulation Temperature :',4x,f9.2,' K')
      if (usevol) then
         write (ifree,300)  patm
  300    format (' Simulation Pressure :',7x,f9.2,' Atm')
      end if
      call winprint (ifree,nwin,wsel,nblkin,nbst)
      if (norphan .gt. 0) then
         write (ifree,350)  norphan
  350    format (' Records without Native Energy :',i6,
     &              '  (Ignored)')
      end if
c
c     print the free energy for each pair of adjacent windows
c
      write (ifree,360)
  360 format (/,' Free Energy by Window Pair :',
     &        //,'  Pair  Lambda A  Lambda B    BAR Iter     +/-',
     &           '    BAR Boot     +/-    Cumul dG',/)
      cumul = 0.0d0
      found = .true.
      do iw = 1, npair
         line = ' '
         write (line(1:26),370)  iw,wlmda(iw),wlmda(iw+1)
  370    format (i6,2f10.4)
         if (pstat(iw) .lt. 0) then
            k = iw
            if (wsel(iw) .ne. 0)  k = iw + 1
            if (wsel(k) .eq. 0) then
               write (line(27:80),380)  k
  380          format (3x,'Not Computed, Window',i4,' has no Samples')
            else
               write (line(27:80),390)
  390          format (3x,'Not Computed, No Neighbor Energies')
            end if
            found = .false.
         else if (pstat(iw) .eq. 1) then
            write (line(27:80),400)
  400       format (3x,'BAR Iteration not Converged')
            found = .false.
         else if (pstat(iw) .eq. 2) then
            write (line(27:80),410)
  410       format (3x,'BAR Failed, No Overlap')
            found = .false.
         else
            write (line(27:46),420)  pbar(1,iw),pbar(2,iw)
  420       format (f12.4,f8.4)
            if (pconv(iw) .ge. 2) then
               write (line(47:66),430)  pbar(3,iw),pbar(4,iw)
  430          format (f12.4,f8.4)
            else
               write (line(47:66),440)
  440          format (9x,'n/a')
            end if
            if (found) then
               cumul = cumul + pbar(1,iw)
               write (line(67:78),450)  cumul
  450          format (f12.4)
            end if
         end if
         write (ifree,460)  line(1:trimtext(line))
  460    format (a)
      end do
c
c     note any samples skipped or bootstrap trials that failed
c
      n = 0
      do iw = 1, npair
         if (pskip(iw).gt.0 .or. pfail(iw).gt.0)  n = n + 1
      end do
      if (n .gt. 0)  write (ifree,470)
  470 format ()
      do iw = 1, npair
         if (pskip(iw) .gt. 0) then
            write (ifree,480)  iw,pskip(iw)
  480       format (' Pair',i4,' :',i8,' Samples Skipped, Missing',
     &                 ' a Neighbor Energy')
         end if
         if (pfail(iw) .gt. 0) then
            write (ifree,490)  iw,pfail(iw),nbst
  490       format (' Pair',i4,' :',i8,' of',i8,' Bootstrap Trials',
     &                 ' did not Converge')
         end if
      end do
c
c     print sampling diagnostics for each pair of windows
c
      write (ifree,500)
  500 format (/,' Sampling Diagnostics by Window Pair :',
     &        //,'  Pair    nA    nB    FEP Fwd    FEP Bwd    Fwd-Bwd',
     &           '  SD dU Fwd  SD dU Bwd',/)
      do iw = 1, npair
         line = ' '
         write (line(1:18),510)  iw,pna(iw),pnb(iw)
  510    format (3i6)
         if (pstat(iw) .lt. 0) then
            write (line(19:80),520)
  520       format (3x,'Not Computed')
         else if (pstat(iw) .eq. 1) then
            write (line(19:80),530)
  530       format (3x,'BAR Iteration not Converged')
         else if (pstat(iw) .eq. 2) then
            write (line(19:80),540)
  540       format (3x,'BAR Failed, No Overlap')
         else
            write (line(19:73),550)  pfep(1,iw),pfep(3,iw),
     &                               pfep(1,iw)-pfep(3,iw),
     &                               psdu(1,iw),psdu(2,iw)
  550       format (5f11.4)
         end if
         write (ifree,560)  line(1:trimtext(line))
  560    format (a)
      end do
c
c     totals need every pair and the expected number of windows
c
      totals = .true.
      if (nwhead.gt.0 .and. nwhead.ne.nwin)  totals = .false.
      nlist = 0
      do iw = 1, npair
         if (pstat(iw) .ne. 0) then
            totals = .false.
            nlist = nlist + 1
            plist(nlist) = iw
         end if
      end do
      if (.not. totals) then
         if (nlist .gt. 0) then
            write (ifree,570)
  570       format (/,' Totals not Computed; Missing or Failed Pairs :')
            write (ifree,580)  (plist(k),k=1,nlist)
  580       format (5x,15i5)
         else
            write (ifree,590)
  590       format (/,' Totals not Computed; Lambda Windows Differ',
     &                 ' from the File Header')
         end if
      end if
c
c     sum the free energies over pairs, with errors from the joint
c     bootstrap trials over all of the windows
c
      if (totals) then
         do k = 1, 4
            sum(k) = 0.0d0
         end do
         do iw = 1, npair
            sum(1) = sum(1) + pfep(1,iw)
            sum(2) = sum(2) + pfep(3,iw)
            sum(3) = sum(3) + pbar(1,iw)
            sum(4) = sum(4) + phs(1,iw)
         end do
         write (ifree,600)
  600    format (/,' Free Energy Totals :',/)
         write (ifree,610)  sum(1),barsd(ntf,tsum(1),tsum2(1))
  610    format (' Free Energy via Forward FEP',9x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         write (ifree,620)  sum(2),barsd(ntf,tsum(2),tsum2(2))
  620    format (' Free Energy via Backward FEP',8x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         if (ntc .ge. 2) then
            write (ifree,630)  sum(3),barsd(ntc,tsum(3),tsum2(3))
  630       format (' Free Energy via BAR Iteration',7x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
            write (ifree,640)  tsum(3)/dble(ntc),
     &                        barsd(ntc,tsum(3),tsum2(3))
  640       format (' Free Energy via BAR Bootstrap',7x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         else
            write (ifree,650)  sum(3)
  650       format (' Free Energy via BAR Iteration',7x,f12.4,
     &                 ' kcal/mol, Error not Available')
            write (ifree,660)
  660       format (' Free Energy via BAR Bootstrap',13x,
     &                 'not Available')
         end if
c
c     find the error of the BAR total from the scatter of the slopes
c     of adjacent pairs of windows
c
         allocate (pmid(npair))
         allocate (pslope(npair))
         allocate (pwid(npair))
         do iw = 1, npair
            pmid(iw) = 0.5d0 * (wlmda(iw)+wlmda(iw+1))
            pwid(iw) = wlmda(iw+1) - wlmda(iw)
            pslope(iw) = pbar(1,iw) / pwid(iw)
         end do
         call winscatter (npair,pmid,pslope,pwid,.true.,avail,scat)
         deallocate (pmid)
         deallocate (pslope)
         deallocate (pwid)
         call scatprint (ifree,avail,scat)
c
c     find the enthalpy directly from the end window energies,
c     and sum the BAR enthalpy and entropy over the pairs
c
         u0 = 0.0d0
         do m = 1, wsel(1)
            u0 = u0 + hsamp(woff(1)+m)
         end do
         u1 = 0.0d0
         do m = 1, wsel(nwin)
            u1 = u1 + hsamp(woff(nwin)+m)
         end do
         hdir = u1/dble(wsel(nwin)) - u0/dble(wsel(1))
         write (ifree,670)
  670    format (/,' Enthalpy and Entropy Totals :',/)
         write (ifree,680)  hdir,barsd(nbst,tsum(5),tsum2(5))
  680    format (' Enthalpy via Direct Estimate',8x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         if (ntc .ge. 2) then
            write (ifree,690)  sum(4),barsd(ntc,tsum(4),tsum2(4))
  690       format (' Enthalpy via BAR Estimate',11x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         else
            write (ifree,700)  sum(4)
  700       format (' Enthalpy via BAR Estimate',11x,f12.4,
     &                 ' kcal/mol, Error not Available')
         end if
         tds = 0.0d0
         do iw = 1, npair
            tds = tds + phs(3,iw)
         end do
         write (ifree,710)  tds
  710    format (' BAR Estimate -T*dS Value',12x,f12.4,' kcal/mol')
      end if
c
c     close the output file and report its name
c
      close (unit=ifree)
      write (iout,720)  freefile(1:trimtext(freefile))
  720 format (/,' Free Energy Written To :  ',a)
c
c     perform deallocation of some local arrays
c
      deallocate (rstep)
      deallocate (rsim)
      deallocate (rtrl)
      deallocate (rene)
      deallocate (rvol)
      deallocate (sfirst)
      deallocate (slast)
      deallocate (swin)
      deallocate (wlmda)
      deallocate (wsel)
      deallocate (woff)
      deallocate (wsamp)
      deallocate (hsamp)
      deallocate (mapa)
      deallocate (mapb)
      deallocate (pa0)
      deallocate (pa1)
      deallocate (pva)
      deallocate (pb0)
      deallocate (pb1)
      deallocate (pvb)
      deallocate (pstat)
      deallocate (pna)
      deallocate (pnb)
      deallocate (paoff)
      deallocate (pboff)
      deallocate (pskip)
      deallocate (pfail)
      deallocate (pconv)
      deallocate (ptry)
      deallocate (plist)
      deallocate (pfep)
      deallocate (pbar)
      deallocate (psdu)
      deallocate (phs)
      deallocate (pcref)
      deallocate (psum)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine fepboot  --  bootstrap trials of FEP windows  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "fepboot" applies the FEP, BAR and enthalpy estimators of every
c     window pair to bootstrap trials that resample the samples of
c     each window once, so that the totals over the pairs include the
c     correlation between pairs sharing a window; contiguous blocks
c     of samples are drawn until there are as many samples as in the
c     window, with the last block cut short if needed; each BAR trial
c     starts from the BAR value of its pair
c
c     note a trial uses the sums over each block as found once by
c     "boottab", unless the blocks are so small that this saves no
c     time or "bootbar" cannot use the sums, where the estimators are
c     applied to a list of the frames in the trial
c
c     variables and parameters:
c
c     nbst     number of bootstrap trials
c     nblkin   number of blocks in each window
c     nwin     number of lambda windows
c     wsel     number of samples in each window
c     woff     samples of window k follow element woff(k) of arrays
c     hsamp    enthalpy of each sample in its own window
c     mapa     state 0 frames among the samples of a window so far
c     mapb     state 1 frames among the samples of a window so far
c     pstat    zero for each pair with a BAR free energy
c     paoff    state 0 frames of pair k follow element paoff(k)
c     pboff    state 1 frames of pair k follow element pboff(k)
c     pna      number of state 0 frames of each pair
c     pnb      number of state 1 frames of each pair
c     pa0      energies of state 0 frames under state 0
c     pa1      energies of state 0 frames under state 1
c     pb0      energies of state 1 frames under state 0
c     pb1      energies of state 1 frames under state 1
c     pva      volumes of state 0 frames, or zero if not used
c     pvb      volumes of state 1 frames, or zero if not used
c     pcref    reference free energy of each pair
c     pbar     BAR free energy of each pair, as its first element
c     rt       gas constant times the temperature
c     pres     pressure in kcal/mol/Ang**3
c     psum     sums over the trials of each pair of the value and its
c                square for forward FEP, backward FEP, BAR and the
c                BAR enthalpy
c     ptry     number of trials with frames in both states of a pair
c     pconv    number of converged BAR trials of each pair
c     tsum     sums over the trials of the total forward FEP, backward
c                FEP, BAR, BAR enthalpy and direct enthalpy
c     tsum2    sums over the trials of the squares of these totals
c     ntf      number of trials in the FEP totals
c     ntc      number of trials in the BAR totals
c
c
      subroutine fepboot (nbst,nblkin,nwin,wsel,woff,hsamp,mapa,mapb,
     &                    pstat,paoff,pboff,pna,pnb,pa0,pa1,pb0,pb1,
     &                    pva,pvb,pcref,pbar,rt,pres,psum,ptry,pconv,
     &                    tsum,tsum2,ntf,ntc)
      implicit none
      integer nnode,maxtab,maxiter
      parameter (nnode=16)
      parameter (maxtab=1000)
      parameter (maxiter=100)
      integer i,j,k,m,n
      integer iw,jw,kt
      integer nbst,nblkin,nblk
      integer nwin,npair
      integer na,nb,ntab
      integer ia1,ia2,ib1,ib2
      integer lo,hi
      integer ntf,ntc
      integer bootdraw
      integer wsel(*)
      integer woff(*)
      integer mapa(*)
      integer mapb(*)
      integer pstat(*)
      integer paoff(*)
      integer pboff(*)
      integer pna(*)
      integer pnb(*)
      integer ptry(*)
      integer pconv(*)
      integer, allocatable :: ia(:)
      integer, allocatable :: ib(:)
      integer, allocatable :: nblkw(:)
      integer, allocatable :: ndraw(:)
      integer, allocatable :: icut(:)
      integer, allocatable :: ncut(:)
      integer, allocatable :: boffa(:,:)
      integer, allocatable :: boffb(:,:)
      real*8 rt,pres
      real*8 s0,hend
      real*8 adda,addb
      real*8 cfore,cback
      real*8 hfore,hback
      real*8 ctrial,htrial
      real*8 uave,vave
      real*8 val(5)
      real*8 suma(2),sumb(2)
      real*8 node(nnode)
      real*8 wnode(nnode)
      real*8 taba(nnode,4)
      real*8 tabb(nnode,4)
      real*8 hsamp(*)
      real*8 pa0(*),pa1(*)
      real*8 pb0(*),pb1(*)
      real*8 pva(*),pvb(*)
      real*8 pcref(*)
      real*8 pbar(4,*)
      real*8 psum(8,*)
      real*8 tsum(5),tsum2(5)
      real*8, allocatable :: pxa(:)
      real*8, allocatable :: pxb(:)
      real*8, allocatable :: wa(:)
      real*8, allocatable :: hwa(:)
      real*8, allocatable :: ea(:)
      real*8, allocatable :: wb(:)
      real*8, allocatable :: hwb(:)
      real*8, allocatable :: eb(:)
      real*8, allocatable :: hblk(:)
      real*8, allocatable :: bsuma(:,:,:)
      real*8, allocatable :: bsumb(:,:,:)
      real*8, allocatable :: btaba(:,:,:,:)
      real*8, allocatable :: btabb(:,:,:,:)
      logical allf,allc
      logical conv,ok
      logical, allocatable :: usetab(:)
c
c
c     zero out the sums over the trials
c
      npair = nwin - 1
      do iw = 1, npair
         do k = 1, 8
            psum(k,iw) = 0.0d0
         end do
         ptry(iw) = 0
         pconv(iw) = 0
      end do
      do k = 1, 5
         tsum(k) = 0.0d0
         tsum2(k) = 0.0d0
      end do
      ntf = 0
      ntc = 0
      if (nbst .eq. 0)  return
c
c     find the number of blocks in each window, the pairs with enough
c     samples in each block to use sums over the blocks, and the
c     largest number of blocks those pairs have
c
      allocate (nblkw(nwin))
      allocate (usetab(npair))
      do iw = 1, nwin
         nblkw(iw) = min(nblkin,wsel(iw))
      end do
      ntab = 0
      do iw = 1, npair
         n = max(nblkw(iw),nblkw(iw+1))
         usetab(iw) = (pstat(iw).eq.0 .and. n.le.maxtab .and.
     &                    nnode*n.le.min(wsel(iw),wsel(iw+1)))
         if (usetab(iw))  ntab = max(ntab,n)
      end do
c
c     perform dynamic allocation of some local arrays
c
      n = 1
      do iw = 1, nwin
         n = max(n,wsel(iw))
      end do
      allocate (ia(n))
      allocate (ib(n))
      allocate (icut(nwin))
      allocate (ncut(nwin))
      n = max(1,woff(nwin+1))
      allocate (ndraw(n))
      allocate (hblk(n))
      allocate (wa(n))
      allocate (hwa(n))
      allocate (ea(n))
      allocate (wb(n))
      allocate (hwb(n))
      allocate (eb(n))
      allocate (pxa(npair))
      allocate (pxb(npair))
      allocate (boffa(ntab+1,npair))
      allocate (boffb(ntab+1,npair))
      allocate (bsuma(2,ntab,npair))
      allocate (bsumb(2,ntab,npair))
      allocate (btaba(nnode,4,ntab,npair))
      allocate (btabb(nnode,4,ntab,npair))
c
c     find the terms of each frame, then sum them over each block
c
      call bootcheb (nnode,node,wnode)
      do iw = 1, npair
         i = paoff(iw) + 1
         j = pboff(iw) + 1
         if (pstat(iw) .eq. 0) then
            call bootprep (pna(iw),pnb(iw),pa0(i),pa1(i),pb0(j),pb1(j),
     &                     pva(i),pvb(j),rt,rt,pres,pcref(iw),pxa(iw),
     &                     pxb(iw),wa(i),hwa(i),wb(j),hwb(j),ea(i),
     &                     eb(j))
         end if
         if (usetab(iw)) then
            s0 = log(dble(pnb(iw))/dble(pna(iw)))
            nblk = nblkw(iw)
            call bootoff (wsel(iw),nblk,mapa(woff(iw)+1),boffa(1,iw))
            call boottab (nnode,node,-1.0d0,s0,nblk,boffa(1,iw),pa0(i),
     &                    pa1(i),pva(i),wa(i),ea(i),pres,
     &                    bsuma(1,1,iw),btaba(1,1,1,iw))
            nblk = nblkw(iw+1)
            call bootoff (wsel(iw+1),nblk,mapb(woff(iw+1)+1),
     &                    boffb(1,iw))
            call boottab (nnode,node,1.0d0,s0,nblk,boffb(1,iw),pb1(j),
     &                    pb0(j),pvb(j),wb(j),eb(j),pres,
     &                    bsumb(1,1,iw),btabb(1,1,1,iw))
         end if
      end do
c
c     sum the enthalpy of each block of the two end windows
c
      do iw = 1, nwin, nwin-1
         nblk = nblkw(iw)
         do k = 1, nblk
            call bootblock (wsel(iw),nblk,k,lo,hi)
            hblk(woff(iw)+k) = 0.0d0
            do i = woff(iw)+lo, woff(iw)+hi
               hblk(woff(iw)+k) = hblk(woff(iw)+k) + hsamp(i)
            end do
         end do
      end do
c
c     draw the blocks of every window for the next trial, and count
c     how many times each is used whole; "ncut" samples are used of
c     a last block that is cut short
c
      do kt = 1, nbst
         do iw = 1, nwin
            nblk = nblkw(iw)
            do k = woff(iw)+1, woff(iw)+nblk
               ndraw(k) = 0
            end do
            icut(iw) = 0
            ncut(iw) = 0
            m = wsel(iw)
            do while (m .gt. 0)
               k = bootdraw (nblk)
               call bootblock (wsel(iw),nblk,k,lo,hi)
               n = hi - lo + 1
               if (n .le. m) then
                  ndraw(woff(iw)+k) = ndraw(woff(iw)+k) + 1
               else
                  icut(iw) = k
                  ncut(iw) = m
               end if
               m = m - n
            end do
         end do
         allf = .true.
         allc = .true.
         do k = 1, 5
            val(k) = 0.0d0
         end do
         do iw = 1, npair
            if (pstat(iw) .ne. 0)  goto 10
            jw = iw + 1
            i = paoff(iw) + 1
            j = pboff(iw) + 1
c
c     apply the estimators to the sums over the blocks drawn
c
            ok = usetab(iw)
            if (ok) then
               call bootncut (wsel(iw),nblkw(iw),icut(iw),ncut(iw),
     &                        mapa(woff(iw)+1),n)
               call bootpick (nnode,nblkw(iw),boffa(1,iw),
     &                        ndraw(woff(iw)+1),icut(iw),n,pa0(i),
     &                        pva(i),wa(i),pres,bsuma(1,1,iw),
     &                        btaba(1,1,1,iw),na,ia1,ia2,adda,suma,
     &                        taba,ok)
            end if
            if (ok) then
               call bootncut (wsel(jw),nblkw(jw),icut(jw),ncut(jw),
     &                        mapb(woff(jw)+1),n)
               call bootpick (nnode,nblkw(jw),boffb(1,iw),
     &                        ndraw(woff(jw)+1),icut(jw),n,pb1(j),
     &                        pvb(j),wb(j),pres,bsumb(1,1,iw),
     &                        btabb(1,1,1,iw),nb,ib1,ib2,addb,sumb,
     &                        tabb,ok)
            end if
            if (ok) then
               cfore = -rt * (pxa(iw)+log(suma(1)/dble(na)))
               cback = rt * (pxb(iw)+log(sumb(1)/dble(nb)))
               s0 = log(dble(pnb(iw))/dble(pna(iw)))
               call bootbar (nnode,node,wnode,s0,na,nb,ia1,ia2,ib1,ib2,
     &                       adda,addb,pa0(i),pa1(i),pb0(j),pb1(j),
     &                       pva(i),pvb(j),ea(i),eb(j),suma(2),sumb(2),
     &                       taba,tabb,pcref(iw),rt,pres,pbar(1,iw),
     &                       maxiter,ctrial,htrial,conv,ok)
            end if
c
c     or apply them to a list of the frames in the trial
c
            if (.not. ok) then
               call bootlist (wsel(iw),nblkw(iw),ndraw(woff(iw)+1),
     &                        icut(iw),ncut(iw),mapa(woff(iw)+1),
     &                        na,ia)
               call bootlist (wsel(jw),nblkw(jw),ndraw(woff(jw)+1),
     &                        icut(jw),ncut(jw),mapb(woff(jw)+1),
     &                        nb,ib)
               if (na.eq.0 .or. nb.eq.0) then
                  allf = .false.
                  allc = .false.
                  goto 10
               end if
               call bootfep (na,ia,pa0(i),pa1(i),pva(i),wa(i),hwa(i),
     &                       pxa(iw),rt,pres,cfore,hfore,uave,vave)
               call bootfep (nb,ib,pb1(j),pb0(j),pvb(j),wb(j),hwb(j),
     &                       pxb(iw),rt,pres,cback,hback,uave,vave)
               cback = -cback
               call bootiter (na,ia,nb,ib,ea(i),eb(j),pcref(iw),rt,rt,
     &                        pbar(1,iw),maxiter,ctrial,conv)
               if (conv) then
                  call boothbar (na,ia,nb,ib,pa0(i),pa1(i),pb0(j),
     &                           pb1(j),pva(i),pvb(j),ea(i),eb(j),
     &                           pcref(iw),rt,rt,pres,ctrial,htrial)
               end if
            end if
c
c     add the values of the pair to the sums over the trials
c
            ptry(iw) = ptry(iw) + 1
            psum(1,iw) = psum(1,iw) + cfore
            psum(2,iw) = psum(2,iw) + cfore*cfore
            psum(3,iw) = psum(3,iw) + cback
            psum(4,iw) = psum(4,iw) + cback*cback
            val(1) = val(1) + cfore
            val(2) = val(2) + cback
            if (conv) then
               pconv(iw) = pconv(iw) + 1
               psum(5,iw) = psum(5,iw) + ctrial
               psum(6,iw) = psum(6,iw) + ctrial*ctrial
               psum(7,iw) = psum(7,iw) + htrial
               psum(8,iw) = psum(8,iw) + htrial*htrial
               val(3) = val(3) + ctrial
               val(4) = val(4) + htrial
            else
               allc = .false.
            end if
   10       continue
         end do
c
c     the direct enthalpy uses the same samples of the end windows;
c     the second pass subtracts the value set by the first, which
c     leaves the last window minus the first
c
         if (wsel(1).gt.0 .and. wsel(nwin).gt.0) then
            do iw = 1, nwin, nwin-1
               nblk = nblkw(iw)
               hend = 0.0d0
               do k = woff(iw)+1, woff(iw)+nblk
                  hend = hend + dble(ndraw(k))*hblk(k)
               end do
               if (icut(iw) .ne. 0) then
                  call bootblock (wsel(iw),nblk,icut(iw),lo,hi)
                  do i = woff(iw)+lo, woff(iw)+lo+ncut(iw)-1
                     hend = hend + hsamp(i)
                  end do
               end if
               val(5) = hend/dble(wsel(iw)) - val(5)
            end do
            tsum(5) = tsum(5) + val(5)
            tsum2(5) = tsum2(5) + val(5)*val(5)
         end if
         if (allf) then
            ntf = ntf + 1
            do k = 1, 2
               tsum(k) = tsum(k) + val(k)
               tsum2(k) = tsum2(k) + val(k)*val(k)
            end do
         end if
         if (allc) then
            ntc = ntc + 1
            do k = 3, 4
               tsum(k) = tsum(k) + val(k)
               tsum2(k) = tsum2(k) + val(k)*val(k)
            end do
         end if
      end do
c
c     perform deallocation of some local arrays
c
      deallocate (nblkw)
      deallocate (usetab)
      deallocate (ia)
      deallocate (ib)
      deallocate (icut)
      deallocate (ncut)
      deallocate (ndraw)
      deallocate (hblk)
      deallocate (wa)
      deallocate (hwa)
      deallocate (ea)
      deallocate (wb)
      deallocate (hwb)
      deallocate (eb)
      deallocate (pxa)
      deallocate (pxb)
      deallocate (boffa)
      deallocate (boffb)
      deallocate (bsuma)
      deallocate (bsumb)
      deallocate (btaba)
      deallocate (btabb)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine ticalc  --  free energy from Tinker TI file  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "ticalc" reads the block averaged lambda derivatives of a Tinker
c     TI file written by dynamics over a schedule of lambda windows,
c     integrates the mean derivative of each window over lambda by
c     the trapezoid rule, and writes the free energy of each window
c     and the totals to a file
c
c     note the windows are found from the lambda values of the block
c     averages and put in order of increasing lambda for either
c     direction of the simulation, so the values are for lambda
c     0 --> 1; the error of each window mean is the standard error of
c     its block averages, which are taken to be independent, and the
c     error of the full sample total follows from the trapezoid
c     weights; the bootstrap trials resample contiguous blocks of the
c     block averages of every window at once, so their error includes
c     the correlation in time, and the window scatter error also
c     includes motions too slow to show within a window, as
c     "winscatter" describes
c
c
      subroutine ticalc (tifile)
      use iounit
      implicit none
      integer i,j,k,m,n
      integer iti,ifree
      integer nrow,nwin,nwhead
      integer nstepavg,nsingle
      integer nbst,nbstin,ibst
      integer nblk,nblkin
      integer ntot,ioff,lo,hi
      integer barnbst
      integer bootdraw
      integer freeunit
      integer trimtext
      integer, allocatable :: rwin(:)
      integer, allocatable :: wcnt(:)
      integer, allocatable :: woff(:)
      integer, allocatable :: wrow(:)
      integer, allocatable :: bcnt(:)
      integer iend(4)
      integer ival(1)
      real*8 rval(2)
      real*8 tol
      real*8 cumul
      real*8 dg,dgvar,dgse
      real*8 bsum,bsum2
      real*8 barsd,stdev
      real*8 val,wsum,wsum2
      real*8 scat
      real*8, allocatable :: bval(:)
      real*8, allocatable :: rlmda(:)
      real*8, allocatable :: rdedl(:)
      real*8, allocatable :: wlmda(:)
      real*8, allocatable :: wmean(:)
      real*8, allocatable :: wse(:)
      real*8, allocatable :: wgt(:)
      logical header,avail
      logical span,totals
      logical ok
      character*240 record
      character*240 freefile
      character*(*) tifile
      data iend  / 9, 23, 43, 63 /
c
c
c     get any requested number of bootstrap trials and blocks
c
      call bootargs (nbstin,nblkin)
c
c     read the header values and count the block averages
c
      iti = freeunit ()
      open (unit=iti,file=tifile,status='old')
      rewind (unit=iti)
      nwhead = 0
      nstepavg = 0
      nrow = 0
      header = .true.
   20 continue
      read (iti,30,err=40,end=40)  record
   30 format (a240)
      if (header) then
         k = index(record,'Number of Lambda Windows')
         if (k .ne. 0)  read (record(k+24:240),*,err=20,end=20)  nwhead
         k = index(record,'Steps per Block Average')
         if (k .ne. 0)
     &      read (record(k+23:240),*,err=20,end=20)  nstepavg
         if (index(record,'dE/dL') .ne. 0)  header = .false.
      else if (record .ne. ' ') then
         nrow = nrow + 1
      end if
      goto 20
   40 continue
      if (header .or. nrow.eq.0) then
         close (unit=iti)
         write (iout,50)
   50    format (/,' TICALC  --  No Block Averages Found in the',
     &              ' TI File')
         call fatal
      end if
c
c     perform dynamic allocation of some local arrays
c
      allocate (rlmda(nrow))
      allocate (rdedl(nrow))
      allocate (rwin(nrow))
      allocate (wrow(nrow))
      allocate (wlmda(nrow))
c
c     read the block averages, ignoring a final record that was cut
c     short; a whole record holds 63 columns as written by "saveti"
c
      rewind (unit=iti)
   60 continue
      read (iti,70,err=100,end=100)  record
   70 format (a240)
      if (index(record,'dE/dL') .eq. 0)  goto 60
      m = 0
      n = 0
   80 continue
      read (iti,90,err=100,end=100)  record
   90 format (a240)
      if (record .eq. ' ')  goto 80
      m = m + 1
      if (trimtext(record) .lt. 63) then
         if (m .eq. nrow)  goto 100
         goto 110
      end if
      call rdrow (record,4,iend,'(i9,f14.0,e20.0)',1,2,ival,rval,ok)
      if (.not. ok)  goto 110
      n = n + 1
      rlmda(n) = rval(1)
      rdedl(n) = rval(2)
      if (m .lt. nrow)  goto 80
      goto 100
  110 continue
      close (unit=iti)
      write (iout,120)  record(1:trimtext(record))
  120 format (/,' TICALC  --  Unreadable Record in the TI File :',
     &        //,' ',a)
      call fatal
  100 continue
      close (unit=iti)
      nrow = n
c
c     find the windows from the lambda values of the block averages
c
      tol = 1.0d-6
      nwin = 0
      do i = 1, nrow
         call addlmdawin (rlmda(i),tol,nwin,wlmda)
      end do
      if (nwin .lt. 2) then
         write (iout,130)
  130    format (/,' TICALC  --  Fewer than Two Lambda Windows',
     &              ' have Block Averages')
         deallocate (rlmda)
         deallocate (rdedl)
         deallocate (rwin)
         deallocate (wrow)
         deallocate (wlmda)
         return
      end if
c
c     sort the windows into order of increasing lambda
c
      call sortlmdawin (nwin,wlmda)
c
c     perform dynamic allocation of some local arrays
c
      allocate (wcnt(nwin))
      allocate (woff(nwin+1))
      allocate (wmean(nwin))
      allocate (wse(nwin))
      allocate (wgt(nwin))
c
c     assign each block average to its window, count those of each
c     and list the block averages of each window in file order
c
      call grouplmdawin (nrow,rlmda,tol,nwin,wlmda,rwin,wcnt,
     &                   woff,wrow)
c
c     find the mean derivative of each window and its standard error
c
      nsingle = 0
      do j = 1, nwin
         n = wcnt(j)
         wsum = 0.0d0
         wsum2 = 0.0d0
         do k = 1, n
            val = rdedl(wrow(woff(j)+k))
            wsum = wsum + val
            wsum2 = wsum2 + val*val
         end do
         wmean(j) = wsum / dble(n)
         stdev = barsd (n,wsum,wsum2)
         wse(j) = stdev / sqrt(dble(n))
         if (n .eq. 1)  nsingle = nsingle + 1
      end do
c
c     set the trapezoid weight of each window over lambda
c
      do j = 1, nwin
         wgt(j) = 0.0d0
         if (j .gt. 1)  wgt(j) = wgt(j) + 0.5d0*(wlmda(j)-wlmda(j-1))
         if (j .lt. nwin)  wgt(j) = wgt(j) + 0.5d0*(wlmda(j+1)-wlmda(j))
      end do
c
c     totals need windows from lambda 0 to 1 and the expected number
c
      span = (abs(wlmda(1)).lt.tol .and. abs(wlmda(nwin)-1.0d0).lt.tol)
      totals = span
      if (nwhead.gt.0 .and. nwhead.ne.nwin)  totals = .false.
c
c     find the full sample free energy and its error
c
      dg = 0.0d0
      dgvar = 0.0d0
      do j = 1, nwin
         dg = dg + wgt(j)*wmean(j)
         dgvar = dgvar + (wgt(j)*wse(j))**2
      end do
      dgse = sqrt(dgvar)
c
c     apply the trapezoid rule to bootstrap trials that resample
c     contiguous blocks of the block averages of each window, whose
c     sums are found once and stored window by window; also find the
c     error from the scatter of the windows
c
      nbst = 0
      bsum = 0.0d0
      bsum2 = 0.0d0
      if (totals) then
         call winscatter (nwin,wlmda,wmean,wgt,.false.,avail,scat)
         ntot = 0
         do j = 1, nwin
            ntot = ntot + min(nblkin,wcnt(j))
         end do
         allocate (bcnt(ntot))
         allocate (bval(ntot))
         ioff = 0
         do j = 1, nwin
            nblk = min(nblkin,wcnt(j))
            do i = 1, nblk
               call bootblock (wcnt(j),nblk,i,lo,hi)
               bcnt(ioff+i) = hi - lo + 1
               bval(ioff+i) = 0.0d0
               do k = lo, hi
                  bval(ioff+i) = bval(ioff+i) + rdedl(wrow(woff(j)+k))
               end do
            end do
            ioff = ioff + nblk
         end do
         nbst = nbstin
         if (nbst .eq. 0)  nbst = barnbst (ntot)
         do ibst = 1, nbst
            cumul = 0.0d0
            ioff = 0
            do j = 1, nwin
               nblk = min(nblkin,wcnt(j))
               n = 0
               wsum = 0.0d0
               do k = 1, nblk
                  m = bootdraw (nblk)
                  n = n + bcnt(ioff+m)
                  wsum = wsum + bval(ioff+m)
               end do
               cumul = cumul + wgt(j)*wsum/dble(n)
               ioff = ioff + nblk
            end do
            bsum = bsum + cumul
            bsum2 = bsum2 + cumul*cumul
         end do
         deallocate (bcnt)
         deallocate (bval)
      end if
c
c     open the output file for the free energy values
c
      call lmdaopen ('freeenergy',ifree,freefile)
c
c     write information about the file and the block averages used
c
      write (ifree,150)
  150 format (/,' Free Energy from Tinker TI File :',/)
      write (ifree,160)  tifile(1:trimtext(tifile))
  160 format (' TI File Name :',13x,a)
      write (ifree,170)  nwin
  170 format (' Lambda Windows Found :',7x,i8)
      if (nwhead.gt.0 .and. nwhead.ne.nwin) then
         write (ifree,180)  nwhead
  180    format (' Lambda Windows in Header :',3x,i8,
     &              '  (Mismatch)')
      end if
      if (nstepavg .gt. 0) then
         write (ifree,190)  nstepavg
  190    format (' Steps per Block Average :',4x,i8)
      end if
      write (ifree,200)  nrow
  200 format (' Block Averages Used :',8x,i8)
      if (nbst .gt. 0)  call winprint (ifree,nwin,wcnt,nblkin,nbst)
c
c     write the mean derivative and free energy for each window
c
      write (ifree,220)
  220 format (/,' Free Energy by Lambda Window :',
     &        //,2x,'Window',4x,'Lambda',4x,'Blocks',4x,'dU/dL Mean',
     &           7x,'+/-',4x,'Cumul dG',/)
      cumul = 0.0d0
      do j = 1, nwin
         if (j .gt. 1)  cumul = cumul + 0.5d0*(wlmda(j)-wlmda(j-1))
     &                                  *(wmean(j)+wmean(j-1))
         if (wcnt(j) .ge. 2) then
            write (ifree,230)  j,wlmda(j),wcnt(j),wmean(j),wse(j),cumul
  230       format (i8,f10.4,i10,f14.4,f10.4,f12.4)
         else
            write (ifree,240)  j,wlmda(j),wcnt(j),wmean(j),cumul
  240       format (i8,f10.4,i10,f14.4,7x,'n/a',f12.4)
         end if
      end do
      if (nsingle .gt. 0) then
         write (ifree,250)  nsingle
  250    format (/,' Windows with a Single Block Average and no',
     &              ' Error :',i5)
      end if
c
c     write the totals, or the reason they were not computed
c
      if (.not. totals) then
         if (.not. span) then
            write (ifree,260)
  260       format (/,' Totals not Computed; Lambda Windows do not',
     &                 ' Span 0 to 1')
         else
            write (ifree,270)
  270       format (/,' Totals not Computed; Lambda Windows Differ',
     &                 ' from the File Header')
         end if
      else
         write (ifree,280)
  280    format (/,' Free Energy Totals :',/)
         write (ifree,290)  dg,dgse
  290    format (' Free Energy via TI Full Sample',6x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         if (nbst .ge. 2) then
            write (ifree,300)  bsum/dble(nbst),barsd(nbst,bsum,bsum2)
  300       format (' Free Energy via TI Bootstrap',8x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         end if
         call scatprint (ifree,avail,scat)
      end if
c
c     close the output file and report its name
c
      close (unit=ifree)
      write (iout,310)  freefile(1:trimtext(freefile))
  310 format (/,' Free Energy Written To :  ',a)
c
c     perform deallocation of some local arrays
c
      deallocate (rlmda)
      deallocate (rdedl)
      deallocate (rwin)
      deallocate (wrow)
      deallocate (wlmda)
      deallocate (wcnt)
      deallocate (woff)
      deallocate (wmean)
      deallocate (wse)
      deallocate (wgt)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine tbiascalc  --  torsional bias correction  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "tbiascalc" reads the torsional bias energies sampled by
c     dynamics, or found from an archive by "tbiasarc", and writes to
c     a file the free energy correction that removes the bias,
c     c = -kT ln <exp(bias/kT)>, with its effective sample size and
c     a block bootstrap error, for each lambda window of the file,
c     or for each lambda bin when lambda moves during the run
c
c     note the samples of an orthogonal space tempering run are
c     weighted by exp(vost/kT) with vost the g kernel bias, which
c     removes the part of the lambda bias that depends on the
c     coordinates; a metadynamics or adaptive biasing force bias
c     depends on lambda alone, and like the free energy term of
c     orthogonal space tempering it cancels within a narrow bin
c
c     note the effective sample size is the Kish value of the sample
c     weights exp((bias+vost)/kT), which ignores time correlation;
c     the error comes from bootstrap trials that resample contiguous
c     blocks of the samples of a window, so it does account for
c     correlation shorter than a block
c
c     the running correction after each sample is written to a time
c     series file by "tbiasseries"
c
c
      subroutine tbiascalc (histfile)
      use iounit
      use units
      implicit none
      integer i,j,k,m,n
      integer ibias,ifree,iser
      integer nrow,nwin,nall
      integer nblk,nbst,ibst
      integer maxblk,lo,hi
      integer nbin,ib
      integer intv,nrec,nbad
      integer barnbst
      integer bootdraw
      integer tbiasbin
      integer freeunit
      integer trimtext
      integer, allocatable :: kstep(:)
      integer, allocatable :: rwin(:)
      integer, allocatable :: wcnt(:)
      integer, allocatable :: woff(:)
      integer, allocatable :: wrow(:)
      integer, allocatable :: wblk(:)
      real*8 temp,kt,skip
      real*8 dt,ratio,tol
      real*8 cb,bsum,bsum2
      real*8 s(5)
      real*8 tbiascw
      real*8 dc,dcse
      real*8 barsd
      real*8, allocatable :: rtime(:)
      real*8, allocatable :: rlmda(:)
      real*8, allocatable :: rwl(:)
      real*8, allocatable :: rener(:)
      real*8, allocatable :: rvost(:)
      real*8, allocatable :: vals(:)
      real*8, allocatable :: vwgt(:)
      real*8, allocatable :: wlmda(:)
      real*8, allocatable :: wc(:)
      real*8, allocatable :: wess(:)
      real*8, allocatable :: wse(:)
      real*8, allocatable :: ksum(:,:)
      logical exist,found,lastbad
      logical isbias,binned
      character*4 smode
      character*6 wname
      character*240 record
      character*240 string
      character*240 badrec
      character*240 biasfile
      character*240 freefile
      character*240 serfile
      character*(*) histfile
c
c
c     find whether the file holds bias energies or is an archive
c     whose bias energies must first be found
c
      isbias = .false.
      ibias = freeunit ()
      open (unit=ibias,file=histfile,status='old')
      rewind (unit=ibias)
      do i = 1, 40
         read (ibias,10,err=20,end=20)  record
   10    format (a240)
         if (index(record,'Torsion Bias Sampling Parameters') .ne. 0)
     &      isbias = .true.
      end do
   20 continue
      close (unit=ibias)
      biasfile = histfile
      if (.not. isbias)  call tbiasarc (histfile,biasfile)
c
c     get the length of the initial simulation time to skip
c
      skip = 0.0d0
      call nextarg (string,exist)
      if (exist)  read (string,*,err=30,end=30)  skip
   30 continue
      skip = max(0.0d0,skip)
c
c     read the header settings and count the records that follow
c
      call tbiashdr (biasfile,temp,intv,dt,smode,ratio,nrec,found)
      if (.not.found .or. nrec.eq.0) then
         write (iout,40)
   40    format (/,' TBIASCALC  --  No Bias Energy Samples Found',
     &              ' in the Bias File')
         call fatal
      end if
c
c     the correction needs a temperature
c
      if (temp .le. 0.0d0) then
         write (iout,80)
   80    format (/,' TBIASCALC  --  No Bias Correction without a',
     &              ' Simulation Temperature')
         call fatal
      end if
      kt = gasconst * temp
c
c     a lambda that moves during the run is split into bins, as
c     many as TORSION-BIAS-NBIN gives unless the command line does
c
      binned = (smode.eq.'OST ' .or. smode.eq.'META'
     &             .or. smode.eq.'ABF ')
      call tbiasnbin (nbin)
      if (binned) then
         call nextarg (string,exist)
         if (exist)  read (string,*,err=90,end=90)  nbin
   90    continue
         nbin = max(1,nbin)
      end if
c
c     perform dynamic allocation of some local arrays
c
      allocate (kstep(nrec))
      allocate (rtime(nrec))
      allocate (rlmda(nrec))
      allocate (rwl(nrec))
      allocate (rener(nrec))
      allocate (rvost(nrec))
      allocate (rwin(nrec))
      allocate (wrow(nrec))
      allocate (wlmda(nrec))
      allocate (vals(nrec))
      allocate (vwgt(nrec))
c
c     read the whole samples, where only a final record cut short
c     by a stopped run may be left out
c
      call tbiasrows (biasfile,nall,kstep,rtime,rlmda,rener,rvost,
     &                   nbad,lastbad,badrec)
      if (nbad.gt.1 .or. (nbad.eq.1 .and. .not.lastbad)) then
         write (iout,100)  badrec(1:trimtext(badrec))
  100    format (/,' TBIASCALC  --  Unreadable Record in the Bias',
     &              ' File :',
     &           //,' ',a)
         call fatal
      end if
      if (nall .eq. 0) then
         write (iout,40)
         call fatal
      end if
c
c     keep the samples after the skipped time
c
      nrow = 0
      do i = 1, nall
         if (rtime(i) .gt. skip) then
            nrow = nrow + 1
            kstep(nrow) = kstep(i)
            rtime(nrow) = rtime(i)
            rlmda(nrow) = rlmda(i)
            rener(nrow) = rener(i)
            rvost(nrow) = rvost(i)
         end if
      end do
      if (nrow .eq. 0) then
         write (iout,110)
  110    format (/,' TBIASCALC  --  No Bias Energy Samples after',
     &              ' the Skipped Time')
         call fatal
      end if
c
c     the window of each sample is its lambda, or the center of its
c     bin when lambda moves
c
      do i = 1, nrow
         rwl(i) = rlmda(i)
         if (binned) then
            ib = tbiasbin (rlmda(i),nbin)
            rwl(i) = (dble(ib)-0.5d0) / dble(nbin)
         end if
      end do
c
c     find the windows from the lambda values of the samples
c
      tol = 1.0d-6
      nwin = 0
      do i = 1, nrow
         call addlmdawin (rwl(i),tol,nwin,wlmda)
      end do
      call sortlmdawin (nwin,wlmda)
c
c     perform dynamic allocation of some local arrays
c
      maxblk = 20
      allocate (wcnt(nwin))
      allocate (woff(nwin+1))
      allocate (wc(nwin))
      allocate (wess(nwin))
      allocate (wse(nwin))
      allocate (wblk(nwin))
      allocate (ksum(5,maxblk))
c
c     assign each sample to its window, count those of each and
c     list the samples of each window in file order
c
      call grouplmdawin (nrow,rwl,tol,nwin,wlmda,rwin,wcnt,
     &                   woff,wrow)
c
c     find the correction and effective sample size of each window,
c     and a bootstrap error from resampled blocks of its samples
c
      nbst = barnbst (maxblk)
      do j = 1, nwin
         n = wcnt(j)
         do k = 1, n
            vals(k) = rener(wrow(woff(j)+k))
            vwgt(k) = rvost(wrow(woff(j)+k))
         end do
         call tbiassum (n,vals,vwgt,kt,s)
         wc(j) = tbiascw (s,kt)
         wess(j) = s(2)**2 / s(3)
         nblk = min(maxblk,n)
         wblk(j) = nblk
         wse(j) = 0.0d0
         if (nblk .ge. 2) then
c
c     sum each contiguous block of the samples
c
            do i = 1, nblk
               call bootblock (n,nblk,i,lo,hi)
               call tbiassum (hi-lo+1,vals(lo),vwgt(lo),kt,ksum(1,i))
            end do
            bsum = 0.0d0
            bsum2 = 0.0d0
            do ibst = 1, nbst
               do i = 1, nblk
                  m = bootdraw (nblk)
                  if (i .eq. 1) then
                     s = ksum(:,m)
                  else
                     call tbiasmerge (s,ksum(1,m),kt)
                  end if
               end do
               cb = tbiascw (s,kt)
               bsum = bsum + cb
               bsum2 = bsum2 + cb*cb
            end do
            wse(j) = barsd (nbst,bsum,bsum2)
         end if
      end do
c
c     open the output file for the bias correction values
c
      call lmdaopen ('biasenergy',ifree,freefile)
c
c     write information about the file and the samples used
c
      write (ifree,170)
  170 format (/,' Torsion Bias Correction from Tinker Bias File :',/)
      write (ifree,180)  biasfile(1:trimtext(biasfile))
  180 format (' Bias File Name :',12x,a)
      write (ifree,190)  temp
  190 format (' Temperature (Kelvin) :',5x,f12.3)
      write (ifree,200)  smode
  200 format (' Lambda Sampling Method :',11x,a4)
      write (ifree,210)  skip
  210 format (' Time Skipped (ps) :',8x,f12.3)
      write (ifree,220)  nall,nrow
  220 format (' Bias Samples Read :',8x,i12,
     &        /,' Bias Samples Used :',8x,i12)
      if (binned) then
         write (ifree,225)  nbin,1.0d0/dble(nbin)
  225    format (' Lambda Bins :',14x,i12,
     &           /,' Lambda Bin Width :',9x,f12.4)
      end if
      nblk = 0
      do j = 1, nwin
         nblk = max(nblk,wblk(j))
      end do
      if (nblk .ge. 2) then
         write (ifree,230)  nblk,nbst
  230    format (' Bootstrap Blocks :',9x,i12,
     &           /,' Bootstrap Trials :',9x,i12)
      end if
c
c     write the correction for a single fixed lambda value
c
      if (nwin.eq.1 .and. .not.binned) then
         write (ifree,240)
  240    format (/,' Torsion Bias Correction :',/)
         write (ifree,250)  wlmda(1)
  250    format (' Lambda Value',24x,f12.4)
         if (wblk(1) .ge. 2) then
            write (ifree,260)  wc(1),wse(1)
  260       format (' Bias Correction',21x,f12.4,' +/-',f9.4,
     &                 ' kcal/mol')
         else
            write (ifree,270)  wc(1)
  270       format (' Bias Correction',21x,f12.4,' kcal/mol')
         end if
         write (ifree,280)  wess(1),wcnt(1)
  280    format (' Effective Samples',19x,f12.1,' of',i10)
c
c     write the correction for each lambda window or bin, where a
c     bin is listed by its center and only if it holds samples
c
      else
         wname = 'Window'
         if (binned)  wname = '   Bin'
         write (ifree,290)  trim(adjustl(wname))//' :',wname
  290    format (/,' Torsion Bias Correction by Lambda ',a,
     &           //,2x,a6,4x,'Lambda',3x,'Samples',3x,
     &              'Effective',4x,'Correction',7x,'+/-',/)
         do j = 1, nwin
            k = j
            if (binned)  k = tbiasbin (wlmda(j),nbin)
            if (wblk(j) .ge. 2) then
               write (ifree,300)  k,wlmda(j),wcnt(j),wess(j),wc(j),
     &                            wse(j)
  300          format (i8,f10.4,i10,f12.1,f14.4,f10.4)
            else
               write (ifree,310)  k,wlmda(j),wcnt(j),wess(j),wc(j)
  310          format (i8,f10.4,i10,f12.1,f14.4,7x,'n/a')
            end if
         end do
c
c     the change in correction from the lowest to highest sampled
c     lambda, which added to a free energy change found under the
c     bias over the same range gives that of the unbiased force
c     field; the lowest and highest lambda show the range covered
c
         if (nwin .ge. 2) then
            write (ifree,320)  wlmda(1),wlmda(nwin)
  320       format (/,' Lowest Lambda',23x,f12.4,
     &              /,' Highest Lambda',22x,f12.4)
            dc = wc(nwin) - wc(1)
            if (wblk(1).ge.2 .and. wblk(nwin).ge.2) then
               dcse = sqrt(wse(1)**2+wse(nwin)**2)
               write (ifree,330)  dc,dcse
  330          format (' Correction Change',19x,f12.4,' +/-',f9.4,
     &                    ' kcal/mol')
            else
               write (ifree,340)  dc
  340          format (' Correction Change',19x,f12.4,' kcal/mol')
            end if
         end if
      end if
c
c     close the output file and report its name
c
      close (unit=ifree)
c
c     write the running correction after each sample
c
      call lmdaopen ('series',iser,serfile)
      call tbiasseries (iser,temp,smode,binned,nbin,nrow,kstep,rtime,
     &                  rlmda,rener,rvost,rwin,nwin,wlmda)
      close (unit=iser)
      write (iout,350)  freefile(1:trimtext(freefile))
  350 format (/,' Bias Correction Written To :  ',a)
      write (iout,360)  serfile(1:trimtext(serfile))
  360 format (' Time Series Written To :  ',a)
c
c     perform deallocation of some local arrays
c
      deallocate (kstep)
      deallocate (rtime)
      deallocate (rlmda)
      deallocate (rwl)
      deallocate (rener)
      deallocate (rvost)
      deallocate (rwin)
      deallocate (wrow)
      deallocate (wlmda)
      deallocate (vals)
      deallocate (vwgt)
      deallocate (wcnt)
      deallocate (woff)
      deallocate (wc)
      deallocate (wess)
      deallocate (wse)
      deallocate (wblk)
      deallocate (ksum)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine tbiasseries  --  bias correction time series  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "tbiasseries" writes the "nrow" bias samples used by
c     "tbiascalc", in file order, each followed by the running
c     correction and effective sample size of its lambda window or
c     bin over the samples so far; the lambda is listed unless it
c     is fixed, the g kernel bias only for orthogonal space
c     tempering, and the window or bin number when there is more
c     than one or lambda moves, along with the running change in
c     correction from the lowest to the highest lambda sampled so
c     far when there is more than one window, shown as n/a until a
c     second window has samples
c
c     note "rwin" gives the window of each sample among the "nwin"
c     windows or bin centers of "wl", in order of increasing lambda,
c     so the last value for each window is its final correction
c
c
      subroutine tbiasseries (iunit,temp,smode,binned,nbin,nrow,
     &                        kstep,time,lmda,ener,vost,rwin,nwin,wl)
      use units
      implicit none
      integer i,j,k,p
      integer klo,khi
      integer iunit,nbin
      integer tbiasbin
      integer nrow,nwin
      integer kstep(*)
      integer rwin(*)
      integer, allocatable :: wcnt(:)
      real*8 temp,kt,dc
      real*8 tbiascw
      real*8 time(*)
      real*8 lmda(*)
      real*8 ener(*)
      real*8 vost(*)
      real*8 wl(*)
      real*8, allocatable :: wsum(:,:)
      logical binned
      logical lcol,ocol
      logical wcol,ccol
      character*4 smode
      character*240 line
c
c
c     choose the columns written for this kind of run
c
      lcol = (smode .ne. 'NONE')
      ocol = (smode .eq. 'OST ')
      wcol = (nwin.gt.1 .or. binned)
      ccol = (nwin .ge. 2)
c
c     write the temperature and the column labels
c
      kt = gasconst * temp
      write (iunit,10)  temp
   10 format (/,' Torsion Bias Time Series :',
     &        //,3x,'Temperature Used',6x,1p,d20.10,' K')
      if (binned) then
         write (iunit,20)  nbin
   20    format (3x,'Lambda Bins',11x,i20)
      end if
      line = '    Sample        Step     Time (ps)'
      p = 36
      if (lcol) then
         line(p+1:p+12) = '      Lambda'
         p = p + 12
      end if
      line(p+1:p+20) = '         Bias Energy'
      p = p + 20
      if (ocol) then
         line(p+1:p+20) = '            OST Bias'
         p = p + 20
      end if
      if (wcol) then
         line(p+1:p+8) = '  Window'
         if (binned)  line(p+1:p+8) = '     Bin'
         p = p + 8
      end if
      line(p+1:p+32) = '          Correction   Effective'
      p = p + 32
      if (ccol) then
         line(p+1:p+20) = '   Correction Change'
         p = p + 20
      end if
      write (iunit,30)  line(1:p)
   30 format (/,a,/)
c
c     perform dynamic allocation of some local arrays
c
      allocate (wcnt(nwin))
      allocate (wsum(5,nwin))
      do j = 1, nwin
         wcnt(j) = 0
      end do
c
c     add each sample to its window and write the running values,
c     where the windows are in order of lambda, so the lowest and
c     highest sampled so far follow from the window of each sample
c
      klo = nwin + 1
      khi = 0
      do i = 1, nrow
         j = rwin(i)
         call tbiasacc (ener(i),vost(i),kt,wcnt(j),wsum(1,j))
         klo = min(klo,j)
         khi = max(khi,j)
         line = ' '
         write (line(1:36),40)  i,kstep(i),time(i)
   40    format (i10,i12,f14.4)
         p = 36
         if (lcol) then
            write (line(p+1:p+12),50)  lmda(i)
   50       format (f12.6)
            p = p + 12
         end if
         write (line(p+1:p+20),60)  ener(i)
   60    format (1p,d20.10)
         p = p + 20
         if (ocol) then
            write (line(p+1:p+20),60)  vost(i)
            p = p + 20
         end if
         if (wcol) then
            k = j
            if (binned)  k = tbiasbin (wl(j),nbin)
            write (line(p+1:p+8),70)  k
   70       format (i8)
            p = p + 8
         end if
         write (line(p+1:p+20),60)  tbiascw(wsum(1,j),kt)
         p = p + 20
         write (line(p+1:p+12),80)  wsum(2,j)**2/wsum(3,j)
   80    format (f12.1)
         p = p + 12
         if (ccol) then
            if (khi .gt. klo) then
               dc = tbiascw(wsum(1,khi),kt) - tbiascw(wsum(1,klo),kt)
               write (line(p+1:p+20),60)  dc
            else
               line(p+1:p+20) = '                 n/a'
            end if
            p = p + 20
         end if
         write (iunit,90)  line(1:p)
   90    format (a)
      end do
c
c     perform deallocation of some local arrays
c
      deallocate (wcnt)
      deallocate (wsum)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine tbiasarc  --  bias energies from an archive  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "tbiasarc" finds the torsional bias energy of each frame of a
c     Tinker archive under the keyfile, which gives the bias and a
c     fixed lambda, and writes the energies to a new bias file along
c     with the temperature and frame interval given by the user
c
c
      subroutine tbiasarc (arcfile,biasfile)
      use dlmda
      use energi
      use files
      use inform
      use iounit
      use mutant
      use output
      use potent
      use tbias
      implicit none
      integer i,nb,nframe
      integer iarc,ibias
      integer freeunit
      integer trimtext
      real*8 temp,dtfr
      real*8, allocatable :: bfr(:)
      real*8, allocatable :: btmp(:)
      logical exist,first
      character*1 letter
      character*240 string
      character*240 biasfile
      character*(*) arcfile
c
c
c     open the archive, which must be in Tinker format
c
      iarc = freeunit ()
      open (unit=iarc,file=arcfile,status='old')
      rewind (unit=iarc)
      read (iarc,10,err=20,end=20)  letter
   10 format (a1)
   20 continue
      if (letter.ne.' ' .and. (letter.lt.'0'.or.letter.gt.'9')) then
         close (unit=iarc)
         write (iout,30)  arcfile(1:trimtext(arcfile))
   30    format (/,' TBIASARC  --  Not a Bias File or a Tinker',
     &              ' Archive :  ',a)
         call fatal
      end if
c
c     read the first frame and set up the bias from the keyfile
c
      coordtype = 'CARTESIAN'
      archive = .true.
      binary = .false.
      rewind (unit=iarc)
      call readxyz (iarc)
      call mechanic
      if (.not. use_tbias) then
         close (unit=iarc)
         write (iout,40)
   40    format (/,' TBIASARC  --  The Keyfile Gives no Torsion Bias',
     &              ' for the Archive')
         call fatal
      end if
      if (lmdasampmode .ne. 'NONE') then
         close (unit=iarc)
         write (iout,50)
   50    format (/,' TBIASARC  --  An Archive Needs a Keyfile with',
     &              ' a Fixed Lambda')
         call fatal
      end if
c
c     get the temperature and the time between archive frames
c
      temp = -1.0d0
      call nextarg (string,exist)
      if (exist)  read (string,*,err=60,end=60)  temp
   60 continue
      do while (temp .le. 0.0d0)
         write (iout,70)
   70    format (/,' Enter the Simulation Temperature in Degrees',
     &              ' K [298] :  ',$)
         read (input,80,err=90)  string
   80    format (a240)
         temp = 298.0d0
         if (string .ne. ' ')  read (string,*,err=90,end=90)  temp
   90    continue
      end do
      dtfr = -1.0d0
      call nextarg (string,exist)
      if (exist)  read (string,*,err=100,end=100)  dtfr
  100 continue
      do while (dtfr .le. 0.0d0)
         write (iout,110)
  110    format (/,' Enter the Time between Archive Frames in',
     &              ' Picoseconds [1.0] :  ',$)
         read (input,120,err=130)  string
  120    format (a240)
         dtfr = 1.0d0
         if (string .ne. ' ')  read (string,*,err=130,end=130)  dtfr
  130    continue
      end do
c
c     find the bias energy of each frame of the archive
c
      nb = 1000
      allocate (bfr(nb))
      nframe = 0
      first = .false.
      do while (.not. abort)
         call etbias
         nframe = nframe + 1
         if (nframe .gt. nb) then
            allocate (btmp(2*nb))
            btmp(1:nb) = bfr(1:nb)
            call move_alloc (btmp,bfr)
            nb = 2 * nb
         end if
         bfr(nframe) = etb
         call readcart (iarc,first)
      end do
      abort = .false.
      close (unit=iarc)
c
c     write the bias energies to a new bias file
c
      biasfile = filename(1:leng)//'.bias'
      call version (biasfile,'new')
      ibias = freeunit ()
      open (unit=ibias,file=biasfile,status='new')
      call tbiashead (ibias,temp,1,dtfr,lmdasampmode,0.0d0)
      do i = 1, nframe
         call tbiasrow (ibias,i,dble(i)*dtfr,lambda,bfr(i),0.0d0)
      end do
      close (unit=ibias)
      deallocate (bfr)
      write (iout,140)  nframe,biasfile(1:trimtext(biasfile))
  140 format (/,' TBIASARC  --  Bias Energies of',i9,' Frames',
     &           ' Written To  ',a)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine addlmdawin  --  add a new lambda window  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "addlmdawin" appends the lambda value "lmda" to the list of
c     windows unless it lies within "tol" of a window already listed;
c     the newest windows are checked first, as the values come from a
c     simulation that moves through the windows in order
c
c
      subroutine addlmdawin (lmda,tol,nwin,wl)
      implicit none
      integer k,nwin
      real*8 lmda,tol
      real*8 wl(*)
c
c
      do k = nwin, 1, -1
         if (abs(wl(k)-lmda) .lt. tol)  return
      end do
      nwin = nwin + 1
      wl(nwin) = lmda
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine sortlmdawin  --  sort the lambda windows  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "sortlmdawin" puts the lambda windows into order of increasing
c     lambda by an insertion sort
c
c
      subroutine sortlmdawin (nwin,wl)
      implicit none
      integer i,j,nwin
      real*8 lmda
      real*8 wl(*)
c
c
      do i = 2, nwin
         lmda = wl(i)
         j = i - 1
         do while (j .ge. 1)
            if (wl(j) .le. lmda)  goto 10
            wl(j+1) = wl(j)
            j = j - 1
         end do
   10    continue
         wl(j+1) = lmda
      end do
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine grouplmdawin  --  group values by window  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "grouplmdawin" assigns each of "n" lambda values to the window
c     within "tol" of it, counts the values of each window, and lists
c     the values of window k in file order as list(off(k)+1) through
c     list(off(k+1))
c
c
      subroutine grouplmdawin (n,vals,tol,nwin,wl,win,cnt,off,list)
      implicit none
      integer i,k,n,nwin
      integer win(*)
      integer cnt(*)
      integer off(*)
      integer list(*)
      real*8 tol
      real*8 vals(*)
      real*8 wl(*)
c
c
c     assign each value to its window and count those of each, where
c     a value equal to the one before it is in the same window
c
      do k = 1, nwin
         cnt(k) = 0
      end do
      do i = 1, n
         if (i .gt. 1) then
            if (vals(i) .eq. vals(i-1)) then
               win(i) = win(i-1)
               goto 10
            end if
         end if
         do k = 1, nwin
            if (abs(wl(k)-vals(i)) .lt. tol)  win(i) = k
         end do
   10    continue
         cnt(win(i)) = cnt(win(i)) + 1
      end do
c
c     list the values of each window in file order
c
      off(1) = 0
      do k = 1, nwin
         off(k+1) = off(k) + cnt(k)
         cnt(k) = 0
      end do
      do i = 1, n
         k = win(i)
         cnt(k) = cnt(k) + 1
         list(off(k)+cnt(k)) = i
      end do
      return
      end
