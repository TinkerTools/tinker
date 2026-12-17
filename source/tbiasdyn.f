c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine prttbiashead  --  start the bias energy file  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "prttbiashead" sets up the sampling of the torsional bias energy
c     during dynamics and opens the external file that collects the
c     samples; a run that continues the history of an adaptive lambda
c     bias also continues its latest bias file, while any other run
c     creates a new file with a header that describes the run; the
c     samples themselves are appended later by "savetbias"
c
c
      subroutine prttbiashead (dt)
      use bath
      use dlmda
      use files
      use iounit
      use potent
      use tbias
      use units
      implicit none
      integer i,ibias
      integer freeunit
      integer trimtext
      real*8 dt
      logical exist,cont
c
c
c     nothing is sampled unless the torsional bias is in use
c
      tbiasrun = .false.
      if (.not. use_tbias)  return
      tbiasrun = .true.
c
c     set the time step, the thermal energy and the sample counts
c
      tbdt = dt
      tbkt = gasconst * max(0.0d0,kelvin)
      ntbsamp = 0
      ntbbuf = 0
      tbstep0 = 0
      tbtime0 = 0.0d0
c
c     perform dynamic allocation of some global arrays
c
      if (allocated(tbstep))  deallocate (tbstep)
      if (allocated(tblmda))  deallocate (tblmda)
      if (allocated(tbener))  deallocate (tbener)
      if (allocated(tbvost))  deallocate (tbvost)
      allocate (tbstep(64))
      allocate (tblmda(64))
      allocate (tbener(64))
      allocate (tbvost(64))
c
c     set up the running corrections of the lambda windows, or of
c     the lambda bins set by "ktbias" when lambda moves during the run
c
      tbbinned = (use_ostdyn .or. use_metadyn .or. use_abfdyn)
      ntbwin = 0
      tbwlast = 0
      if (allocated(tbwcnt))  deallocate (tbwcnt)
      if (allocated(tbwlmda))  deallocate (tbwlmda)
      if (allocated(tbwsum))  deallocate (tbwsum)
      if (allocated(tbwslot))  deallocate (tbwslot)
      allocate (tbwcnt(tbnbin))
      allocate (tbwlmda(tbnbin))
      allocate (tbwsum(5,tbnbin))
      allocate (tbwslot(tbnbin))
      do i = 1, tbnbin
         tbwslot(i) = 0
      end do
c
c     continue the latest bias file when an adaptive lambda bias
c     history with earlier steps is being continued
c
      tbiasfile = filename(1:leng)//'.bias'
      exist = .false.
      cont = (use_ostdyn .or. use_metadyn .or. use_abfdyn)
      cont = (cont .and. lmdastep.gt.0)
      if (cont) then
         call version (tbiasfile,'old')
         inquire (file=tbiasfile,exist=exist)
      end if
      if (exist) then
         call tbiasold (dt)
         write (iout,10)  tbiasfile(1:trimtext(tbiasfile))
   10    format (/,' TBIAS  --  Torsion Bias Energies Continued In  ',a)
         return
      end if
c
c     otherwise open a new file, keeping any output of earlier runs,
c     with steps and times following those of a continued history
c
      if (cont) then
         tbstep0 = lmdastep
         tbtime0 = dble(lmdastep) * dt
      end if
      ibias = freeunit ()
      tbiasfile = filename(1:leng)//'.bias'
      call version (tbiasfile,'new')
      open (unit=ibias,file=tbiasfile,status='new')
      call tbiashead (ibias,max(0.0d0,kelvin),tbiasint,dt,
     &                lmdasampmode,lmdawinratio)
      close (unit=ibias)
      write (iout,20)  tbiasfile(1:trimtext(tbiasfile))
   20 format (/,' TBIAS  --  Torsion Bias Energies Written To  ',a)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine tbiasold  --  continue an earlier bias file  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "tbiasold" prepares the bias file of an earlier run for new
c     samples: the settings and bias terms in its header must match
c     the current run, and new samples follow the last whole sample
c     or the step count restored with the lambda bias history,
c     whichever is later; a final record cut short by an interrupted
c     save is dropped, and a missing final line end restored, by
c     rewriting the file, while any other unreadable record stops
c     the run
c
c
      subroutine tbiasold (dt)
      use bath
      use dlmda
      use iounit
      use tbias
      implicit none
      integer i,nrec,nrow
      integer nbad,nint0
      integer ibias
      integer freeunit
      integer trimtext
      integer*8 isize
      integer, allocatable :: kstep(:)
      real*8 dt,temp0,dt0,ratio0
      real*8 tnow,dtnow
      real*8, allocatable :: rtime(:)
      real*8, allocatable :: rlmda(:)
      real*8, allocatable :: rener(:)
      real*8, allocatable :: rvost(:)
      logical found,lastbad
      logical tbiasmatch,noend
      character*1 last
      character*4 mode0
      character*11 rname
      character*240 string
      character*240 badrec
c
c
c     read the header settings and the whole sample records
c
      call tbiashdr (tbiasfile,temp0,nint0,dt0,mode0,ratio0,nrec,found)
      if (.not. found) then
         write (iout,10)  tbiasfile(1:trimtext(tbiasfile))
   10    format (/,' TBIASOLD  --  No Torsion Bias Sample Header',
     &              ' in the File :  ',a)
         call fatal
      end if
      allocate (kstep(max(1,nrec)))
      allocate (rtime(max(1,nrec)))
      allocate (rlmda(max(1,nrec)))
      allocate (rener(max(1,nrec)))
      allocate (rvost(max(1,nrec)))
      call tbiasrows (tbiasfile,nrow,kstep,rtime,rlmda,rener,rvost,
     &                nbad,lastbad,badrec)
      if (nbad.gt.1 .or. (nbad.eq.1 .and. .not.lastbad)) then
         write (iout,20)  tbiasfile(1:trimtext(tbiasfile)),
     &                    badrec(1:trimtext(badrec))
   20    format (/,' TBIASOLD  --  Unreadable Record in the Bias',
     &              ' File :  ',a,
     &           //,' ',a)
         call fatal
      end if
      if (nrow .gt. 0) then
         tbstep0 = kstep(nrow)
         tbtime0 = rtime(nrow)
      end if
c
c     new steps follow the step count restored with the history when
c     it is past the last sample, as when the run ended between them
c
      if (lmdastep .gt. tbstep0) then
         tbtime0 = tbtime0 + dble(lmdastep-tbstep0)*dt
         tbstep0 = lmdastep
      end if
c
c     the settings of the file must match the current run, as the
c     header would write them
c
      rname = 'TBIASOLD'
      write (string,'(f10.3)')  max(0.0d0,kelvin)
      read (string,*)  tnow
      call chkbiasset (rname,'Temperature',tnow,temp0,tbiasfile)
      call chkbiasset (rname,'TORSION-BIAS-INTERVAL',dble(tbiasint),
     &                 dble(nint0),tbiasfile)
      write (string,'(f10.4)')  1000.0d0*dt
      read (string,*)  dtnow
      call chkbiasset (rname,'Time Step (fs)',dtnow,dt0,tbiasfile)
      if (mode0 .ne. lmdasampmode) then
         write (iout,30)  lmdasampmode,mode0,
     &                    tbiasfile(1:trimtext(tbiasfile))
   30    format (/,' TBIASOLD  --  Lambda Sampling Method ',a4,
     &              ' Differs from ',a4,' in the File :  ',a)
         call fatal
      end if
      if (.not. tbiasmatch(tbiasfile)) then
         write (iout,40)  tbiasfile(1:trimtext(tbiasfile))
   40    format (/,' TBIASOLD  --  Torsion and Tortor Bias Terms',
     &              ' Differ from those in the File :  ',a)
         call fatal
      end if
c
c     the earlier samples of the file count toward the running
c     corrections, as they do in the analysis of the whole file
c
      do i = 1, nrow
         call tbiaspool (rlmda(i),rener(i),rvost(i))
      end do
c
c     a write appended after a record without a line end would
c     join that record, so the file must end with a line end
c
      inquire (file=tbiasfile,size=isize)
      last = char(10)
      if (isize .gt. 0) then
         ibias = freeunit ()
         open (unit=ibias,file=tbiasfile,status='old',
     &         access='stream',form='unformatted')
         read (ibias,pos=isize)  last
         close (unit=ibias)
      end if
      noend = (last .ne. char(10))
c
c     rewrite the file from its whole samples to drop a record cut
c     short or to end it with a line end
c
      if (nbad.gt.0 .or. noend) then
         ibias = freeunit ()
         open (unit=ibias,file=tbiasfile,status='replace')
         call tbiashead (ibias,temp0,nint0,0.001d0*dt0,mode0,ratio0)
         do i = 1, nrow
            call tbiasrow (ibias,kstep(i),rtime(i),rlmda(i),rener(i),
     &                     rvost(i))
         end do
         close (unit=ibias)
      end if
      if (nbad .gt. 0) then
         write (iout,50)  tbiasfile(1:trimtext(tbiasfile))
   50    format (/,' TBIASOLD  --  Incomplete Bias Sample Removed',
     &              ' from  ',a)
      end if
c
c     perform deallocation of some local arrays
c
      deallocate (kstep)
      deallocate (rtime)
      deallocate (rlmda)
      deallocate (rener)
      deallocate (rvost)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  function tbiasmatch  --  compare bias terms of a file  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "tbiasmatch" finds whether the torsional and torsion-torsion
c     bias terms listed in the header of a bias file are those in
c     use, in the same order
c
c
      function tbiasmatch (fname)
      use tbias
      implicit none
      integer k,ibias
      integer freeunit
      logical tbiasmatch
      character*240 record
      character*(*) fname
c
c
c     compare each term line of the header with the next term
c
      tbiasmatch = .false.
      k = 0
      ibias = freeunit ()
      open (unit=ibias,file=fname,status='old')
      rewind (unit=ibias)
   10 continue
      read (ibias,20,err=30,end=30)  record
   20 format (a240)
      if (index(record,'Time (ps)') .ne. 0)  goto 30
      if (index(record,'Torsion Bias Term').ne.0 .or.
     &    index(record,'Tortor Bias Term').ne.0) then
         k = k + 1
         if (k .gt. ntbterm)  goto 40
         if (record .ne. tbterm(k))  goto 40
      end if
      goto 10
   30 continue
      tbiasmatch = (k .eq. ntbterm)
   40 continue
      close (unit=ibias)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine tbiasdyn  --  sample the torsion bias energy  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "tbiasdyn" takes a sample of the torsional bias energy at a
c     dynamics step every "tbiasint" steps, counted from the start of
c     a continued history so a restart keeps the same sample steps,
c     and has "tbiasadd" keep it for the file and add it to the
c     running correction of its lambda window or bin; in a run over
c     lambda windows only production steps are used
c
c     in orthogonal space tempering the sample also keeps the g
c     kernel bias at the current lambda and dU/dlambda, the one part
c     of a lambda bias that depends on the coordinates at a fixed
c     lambda, so the analysis can weight it out of each lambda bin;
c     it is called before the history and lambda are advanced, so
c     this is the bias that drove the step; "tbiasadd" stores the
c     sample
c
c
      subroutine tbiasdyn (istep)
      use dlmda
      use energi
      use mutant
      use ost
      use tbias
      implicit none
      integer istep,iprod
      real*8 b,esave,vost
      real*8 dgdl,dgdfl
c
c
c     only take a sample at the requested interval
c
      if (.not. tbiasrun)  return
      if (mod(tbstep0+istep,tbiasint) .ne. 0)  return
c
c     nothing is sampled while a lambda window is equilibrating
c
      if (use_ti .or. use_fep) then
         call lmdawinphase (istep,iprod)
         if (iprod .eq. 0)  return
      end if
c
c     find the bias energy at the current coordinates, keeping the
c     value of the energy component from the last energy evaluation
c
      esave = etb
      call etbias
      b = etb
      etb = esave
c
c     find the ost g kernel bias that drove this step
c
      vost = 0.0d0
      if (use_ost) then
         if (ostinterpol) then
            call egkernelinterpolate (vost,dgdl,dgdfl)
         else
            call egkernel (vost,dgdl,dgdfl)
         end if
      end if
c
c     store the sample and add it to its running correction
c
      call tbiasadd (istep,lambda,b,vost)
      return
      end
c
c
c     ######################################################
c     ##                                                  ##
c     ##  subroutine tbiasadd  --  store one bias sample  ##
c     ##                                                  ##
c     ######################################################
c
c
c     "tbiasadd" stores one torsional bias sample, taken at step
c     "istep" of this run at lambda "lmda", with bias energy "b" and
c     OST g kernel bias "vost", until it is written to the file, and
c     adds it to the running correction of its lambda window or bin;
c     it is called by "tbiasdyn" and by Tinker9, which finds the
c     sample itself
c
c
      subroutine tbiasadd (istep,lmda,b,vost)
      use tbias
      implicit none
      integer istep,nb
      integer, allocatable :: itmp(:)
      real*8 lmda,b,vost,lfile
      character*12 lstr
      real*8, allocatable :: rtmp(:)
c
c
c     the sample buffers exist only once the bias file is set up
c
      if (.not. tbiasrun)  return
c
c     grow the sample buffer if it is full
c
      nb = size(tbener)
      if (ntbbuf .ge. nb) then
         allocate (itmp(2*nb))
         itmp(1:nb) = tbstep(1:nb)
         call move_alloc (itmp,tbstep)
         allocate (rtmp(2*nb))
         rtmp(1:nb) = tblmda(1:nb)
         call move_alloc (rtmp,tblmda)
         allocate (rtmp(2*nb))
         rtmp(1:nb) = tbener(1:nb)
         call move_alloc (rtmp,tbener)
         allocate (rtmp(2*nb))
         rtmp(1:nb) = tbvost(1:nb)
         call move_alloc (rtmp,tbvost)
      end if
c
c     store the sample until it is written to the file
c
      ntbbuf = ntbbuf + 1
      tbstep(ntbbuf) = tbstep0 + istep
      tblmda(ntbbuf) = lmda
      tbener(ntbbuf) = b
      tbvost(ntbbuf) = vost
c
c     add the sample to the running correction of its window, at
c     the lambda as the file records it, so a lambda at the edge of a
c     bin falls in the same bin as in the analysis of the file or in
c     a run that continues it
c
      ntbsamp = ntbsamp + 1
      write (lstr,10)  lmda
   10 format (f12.6)
      read (lstr,*)  lfile
      call tbiaspool (lfile,b,vost)
      return
      end
c
c
c     #########################################################
c     ##                                                     ##
c     ##  subroutine tbiasnbin  --  bins of a moving lambda  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "tbiasnbin" returns the number of equal lambda bins over which
c     the running torsional bias correction of a moving lambda is
c     found, from the TORSION-BIAS-NBIN keyword, or 20 by default;
c     values below one are reset to one
c
c
      subroutine tbiasnbin (nbin)
      use keys
      implicit none
      integer i,nbin,next
      character*20 keyword
      character*240 record
      character*240 string
c
c
      nbin = 20
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:18) .eq. 'TORSION-BIAS-NBIN ') then
            read (string,*,err=10,end=10)  nbin
   10       continue
            nbin = max(1,nbin)
         end if
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine tbiaspool  --  add to a running correction  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "tbiaspool" adds a bias sample at lambda "lmda" with bias energy
c     "b" and OST g kernel bias "vost" to the running correction of
c     its lambda window, or of its lambda bin when lambda moves,
c     adding the window or bin when it has no samples yet; a bin is
c     found directly from the slot of its number, and a window by
c     its lambda value
c
c
      subroutine tbiaspool (lmda,b,vost)
      use tbias
      implicit none
      integer k,nb,ib
      integer tbiasbin
      integer, allocatable :: itmp(:)
      real*8 lmda,b,vost,wl
      real*8, allocatable :: rtmp(:)
      real*8, allocatable :: stmp(:,:)
c
c
c     the correction needs a temperature
c
      if (.not. tbiasrun)  return
      if (tbkt .le. 0.0d0)  return
c
c     find the window or bin of the sample
c
      if (tbbinned) then
         ib = tbiasbin (lmda,tbnbin)
         wl = (dble(ib)-0.5d0) / dble(tbnbin)
         k = tbwslot(ib)
      else
         wl = lmda
         call tbiaswin (wl,ntbwin,tbwlmda,k)
      end if
c
c     add a new window or bin, growing the arrays if they are full
c
      if (k .eq. 0) then
         nb = size(tbwcnt)
         if (ntbwin .ge. nb) then
            allocate (itmp(2*nb))
            itmp(1:nb) = tbwcnt(1:nb)
            call move_alloc (itmp,tbwcnt)
            allocate (rtmp(2*nb))
            rtmp(1:nb) = tbwlmda(1:nb)
            call move_alloc (rtmp,tbwlmda)
            allocate (stmp(5,2*nb))
            stmp(:,1:nb) = tbwsum(:,1:nb)
            call move_alloc (stmp,tbwsum)
         end if
         ntbwin = ntbwin + 1
         k = ntbwin
         tbwlmda(k) = wl
         tbwcnt(k) = 0
         if (tbbinned)  tbwslot(ib) = k
      end if
c
c     add the sample to the sums of its window or bin
c
      call tbiasacc (b,vost,tbkt,tbwcnt(k),tbwsum(1,k))
      tbwlast = k
      return
      end
c
c
c     ####################################################
c     ##                                                ##
c     ##  function tbiasbin  --  lambda bin of a value  ##
c     ##                                                ##
c     ####################################################
c
c
c     "tbiasbin" returns the number of the bin, out of "nbin" equal
c     bins over lambda 0 to 1, that holds the lambda "lmda", where
c     a lambda outside 0 to 1 falls in the end bin it lies beyond;
c     a bin center gives the number of its bin
c
c
      function tbiasbin (lmda,nbin)
      implicit none
      integer nbin
      integer tbiasbin
      real*8 lmda,l
c
c
      l = min(1.0d0,max(0.0d0,lmda))
      tbiasbin = min(nbin,int(l*dble(nbin))+1)
      return
      end
c
c
c     #####################################################
c     ##                                                 ##
c     ##  subroutine tbiaswin  --  find a listed window  ##
c     ##                                                 ##
c     #####################################################
c
c
c     "tbiaswin" returns in "k" the window of the "nwin" listed in
c     "wl" that lies within 1.0d-6 of the lambda "wkey", or zero if
c     none does, the same tolerance "addlmdawin" uses
c
c
      subroutine tbiaswin (wkey,nwin,wl,k)
      implicit none
      integer i,k,nwin
      real*8 wkey
      real*8 wl(*)
c
c
      k = 0
      do i = 1, nwin
         if (abs(wl(i)-wkey) .lt. 1.0d-6) then
            k = i
            return
         end if
      end do
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine tbiasacc  --  add one sample to bias sums  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "tbiasacc" adds a sample with bias energy "b" and weight
c     exp(v/kT) to the "n" samples summed in "s", in the layout of
c     "tbiassum"
c
c
      subroutine tbiasacc (b,v,kt,n,s)
      implicit none
      integer n
      real*8 b,v,kt
      real*8 s(5),t(5)
c
c
c     a single sample is its own largest term
c
      t(1) = b + v
      t(2) = 1.0d0
      t(3) = 1.0d0
      t(4) = v
      t(5) = 1.0d0
      n = n + 1
      if (n .eq. 1) then
         s = t
      else
         call tbiasmerge (s,t,kt)
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine tbiasmerge  --  add two sets of bias sums  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "tbiasmerge" adds the bias sums "t" to the sums "s", both in
c     the layout of "tbiassum", rescaling to the larger of their
c     largest terms
c
c
      subroutine tbiasmerge (s,t,kt)
      implicit none
      real*8 kt,e
      real*8 s(5),t(5)
c
c
c     add the weighted sums and the sums of their squares
c
      if (t(1) .gt. s(1)) then
         e = exp((s(1)-t(1))/kt)
         s(2) = s(2)*e + t(2)
         s(3) = s(3)*e*e + t(3)
         s(1) = t(1)
      else
         e = exp((t(1)-s(1))/kt)
         s(2) = s(2) + t(2)*e
         s(3) = s(3) + t(3)*e*e
      end if
c
c     add the sums of the weights alone
c
      call tbiaslse (s(4),s(5),t(4),t(5),kt)
      return
      end
c
c
c     #######################################################
c     ##                                                   ##
c     ##  function tbiascw  --  correction from bias sums  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "tbiascw" returns the correction -kT ln [sum exp((b+v)/kT) /
c     sum exp(v/kT)] from the sums "s" of "tbiassum", "tbiasacc" or
c     "tbiasmerge"
c
c
      function tbiascw (s,kt)
      implicit none
      real*8 kt
      real*8 tbiascw
      real*8 s(5)
c
c
      tbiascw = -s(1) - kt*log(s(2)) + s(4) + kt*log(s(5))
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine tbiaschange  --  running correction change  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "tbiaschange" finds the running change in correction from the
c     lowest to the highest lambda window or bin sampled so far,
c     which "found" reports once two of them hold samples
c
c
      subroutine tbiaschange (dc,found)
      use tbias
      implicit none
      integer i,klo,khi
      real*8 dc
      real*8 tbiascw
      logical found
      logical tbiashaschg
c
c
c     find the sampled windows or bins at the lowest and highest
c     lambda
c
      dc = 0.0d0
      found = .false.
      if (.not. tbiashaschg())  return
      if (ntbwin .lt. 2)  return
      klo = 1
      khi = 1
      do i = 2, ntbwin
         if (tbwlmda(i) .lt. tbwlmda(klo))  klo = i
         if (tbwlmda(i) .gt. tbwlmda(khi))  khi = i
      end do
c
c     the change in correction across lambda
c
      dc = tbiascw(tbwsum(1,khi),tbkt) - tbiascw(tbwsum(1,klo),tbkt)
      found = .true.
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  function tbiashaschg  --  run has a correction change  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "tbiashaschg" returns whether the run has a change in
c     correction across lambda, as a moving lambda over at least two
c     bins or a schedule of at least two lambda windows does, while
c     a fixed lambda or a single bin does not
c
c
      function tbiashaschg ()
      use dlmda
      use tbias
      implicit none
      logical tbiashaschg
c
c
      tbiashaschg = (tbbinned .and. tbnbin.ge.2)
      if (.not.tbbinned .and. lmdasampmode.ne.'NONE') then
         if (allocated(lmdawinlist))
     &      tbiashaschg = (nlmdawin .ge. 2)
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine prttbiaslog  --  print the running correction  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "prttbiaslog" prints with the values of a saved frame the
c     running correction of the lambda window or bin of the latest
c     bias sample, and for a moving lambda or a window schedule the
c     change in correction from the lowest to the highest lambda
c     sampled so far, shown as n/a until "tbiaschange" finds it
c
c
      subroutine prttbiaslog
      use inform
      use iounit
      use tbias
      implicit none
      real*8 c,dc
      real*8 tbiascw
      logical found,chg
      logical tbiashaschg
c
c
c     the correction needs a temperature and a sample
c
      if (.not. tbiasrun)  return
      if (tbkt .le. 0.0d0)  return
      if (tbwlast .eq. 0)  return
      c = tbiascw (tbwsum(1,tbwlast),tbkt)
      chg = tbiashaschg ()
      call tbiaschange (dc,found)
c
c     print the values to the precision of the other values, with
c     n/a in place of a change not yet found
c
      if (digits .ge. 8) then
         write (iout,10)  c
   10    format (' Bias Correction',5x,f19.8,' kcal/mol')
         if (found) then
            write (iout,20)  dc
   20       format (' Correction Change',3x,f19.8,' kcal/mol')
         else if (chg) then
            write (iout,30)
   30       format (' Correction Change',3x,16x,'n/a')
         end if
      else if (digits .ge. 6) then
         write (iout,40)  c
   40    format (' Bias Correction',5x,f17.6,' kcal/mol')
         if (found) then
            write (iout,50)  dc
   50       format (' Correction Change',3x,f17.6,' kcal/mol')
         else if (chg) then
            write (iout,60)
   60       format (' Correction Change',3x,14x,'n/a')
         end if
      else
         write (iout,70)  c
   70    format (' Bias Correction',5x,f15.4,' kcal/mol')
         if (found) then
            write (iout,80)  dc
   80       format (' Correction Change',3x,f15.4,' kcal/mol')
         else if (chg) then
            write (iout,90)
   90       format (' Correction Change',3x,12x,'n/a')
         end if
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine savetbias  --  append new bias energy samples  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "savetbias" appends to the external file the torsional bias
c     energy samples taken since the previous call, with the time of
c     each found from its step
c
c
      subroutine savetbias
      use tbias
      implicit none
      integer i
      integer ibias
      integer freeunit
      real*8 time
c
c
c     skip the file entirely when no sample was taken since the
c     last time the samples were written out
c
      if (.not. tbiasrun)  return
      if (ntbbuf .eq. 0)  return
c
c     append the samples taken since the previous call
c
      ibias = freeunit ()
      open (unit=ibias,file=tbiasfile,status='old',position='append')
      do i = 1, ntbbuf
         time = tbtime0 + dble(tbstep(i)-tbstep0)*tbdt
         call tbiasrow (ibias,tbstep(i),time,tblmda(i),tbener(i),
     &                  tbvost(i))
      end do
      ntbbuf = 0
      close (unit=ibias)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine tbiascorr  --  print the bias free energy term  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "tbiascorr" prints the free energy correction that removes the
c     torsional bias from the samples of a fixed lambda run, as
c     c = -kT ln <exp(bias/kT)> over every sample of this run, which
c     is found by "tbiascval" and is added to a free energy found
c     under the bias; for lambda windows, or for the lambda bins of
c     a moving lambda, it prints the running correction of each,
c     including the samples of a continued file, and the change in
c     correction from the lowest to highest lambda
c
c
      subroutine tbiascorr
      use dlmda
      use iounit
      use tbias
      implicit none
      integer i,k,m
      integer tbiasbin
      integer, allocatable :: list(:)
      real*8 dc
      real*8, allocatable :: wl(:)
      real*8 tbiascval
      real*8 tbiascw
      logical found
      logical tbiashaschg
      character*6 wname
c
c
c     the correction needs a temperature
c
      if (.not. tbiasrun)  return
      if (tbkt .le. 0.0d0)  return
c
c     print the correction of a fixed lambda over this run
c
      if (lmdasampmode .eq. 'NONE') then
         if (ntbsamp .eq. 0)  return
         write (iout,10)  tbiascval ()
   10    format (/,' Bias Correction :',f17.4,' kcal/mol')
         return
      end if
c
c     list the windows or bins with samples in order of lambda,
c     leaving the running sums in place
c
      if (ntbwin .eq. 0)  return
      allocate (list(ntbwin))
      allocate (wl(ntbwin))
      do i = 1, ntbwin
         wl(i) = tbwlmda(i)
      end do
      call sort2 (ntbwin,wl,list)
c
c     print the correction of each window or bin, where a bin is
c     listed by its number and center
c
      wname = 'Window'
      if (tbbinned)  wname = '   Bin'
      write (iout,30)  trim(adjustl(wname))//' :',wname
   30 format (/,' Bias Correction by Lambda ',a,
     &        //,2x,a6,4x,'Lambda',3x,'Samples',4x,'Correction',/)
      do i = 1, ntbwin
         m = list(i)
         k = i
         if (tbbinned)  k = tbiasbin (tbwlmda(m),tbnbin)
         write (iout,40)  k,tbwlmda(m),tbwcnt(m),
     &                    tbiascw(tbwsum(1,m),tbkt)
   40    format (i8,f10.4,i10,f14.4)
      end do
      deallocate (list)
      deallocate (wl)
c
c     print the change in correction across lambda
c
      call tbiaschange (dc,found)
      if (found) then
         write (iout,50)  dc
   50    format (/,' Bias Correction Change :',f10.4,' kcal/mol')
      else if (tbiashaschg()) then
         write (iout,60)
   60    format (/,' Bias Correction Change Needs Samples at Two',
     &              ' Lambda Values')
      end if
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  function tbiascval  --  bias correction of this run  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "tbiascval" returns the running correction of the lambda window
c     or bin of the latest sample, which at a fixed lambda is
c     -kT ln <exp(bias/kT)> over every sample of this run; it is
c     zero before any sample is taken or without a temperature
c
c
      function tbiascval ()
      use tbias
      implicit none
      real*8 tbiascval
      real*8 tbiascw
c
c
      tbiascval = 0.0d0
      if (tbwlast.gt.0 .and. tbkt.gt.0.0d0) then
         tbiascval = tbiascw (tbwsum(1,tbwlast),tbkt)
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine tbiashead  --  header of a bias energy file  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "tbiashead" writes the banner and the header of a torsional
c     bias energy file to an open unit, ending with the labels of
c     the columns written by "tbiasrow"
c
c
      subroutine tbiashead (ibias,temp,intv,dt,mode,ratio)
      use tbias
      implicit none
      integer i,ibias
      integer intv
      integer trimtext
      real*8 temp,dt,ratio
      character*4 mode
c
c
c     start the file with the standard Tinker banner message
c
      call promo (ibias)
c
c     write a header describing the sampling of the bias energy
c
      write (ibias,10)
   10 format (/,' Torsion Bias Sampling Parameters :')
      write (ibias,20)  temp,intv,1000.0d0*dt,mode,ratio
   20 format (/,' Simulation Temperature (Kelvin)',3x,f10.3,
     &        /,' Steps per Bias Sample',13x,i10,
     &        /,' Time Step (fs)',20x,f10.4,
     &        /,' Lambda Sampling Method',18x,a4,
     &        /,' Equilibration Ratio Value',11x,f8.3)
c
c     list the classes, amplitudes and phases of the bias terms
c
      if (ntbterm .gt. 0) then
         write (ibias,30)
   30    format ()
         do i = 1, ntbterm
            write (ibias,40)  tbterm(i)(1:trimtext(tbterm(i)))
   40       format (a)
         end do
      end if
c
c     label the columns of the samples
c
      write (ibias,50)
   50 format (/,' Torsion Bias Energy Samples :')
      write (ibias,60)
   60 format (/,8x,'Step',5x,'Time (ps)',6x,'Lambda',7x,'Bias Energy',
     &           10x,'OST Bias',/)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine tbiasrow  --  one sample of the bias energy  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "tbiasrow" writes one torsional bias energy sample to an open
c     unit as the step, the time in ps, the lambda value, the bias
c     energy and the ost g kernel bias, which is zero for any other
c     lambda method, in a record of exactly 74 columns
c
c
      subroutine tbiasrow (ibias,istep,time,lmda,ebias,vost)
      implicit none
      integer ibias,istep
      real*8 time,lmda,ebias,vost
c
c
      write (ibias,10)  istep,time,lmda,ebias,vost
   10 format (i12,f14.4,f12.6,2f18.8)
      return
      end
c
c
c     ########################################################
c     ##                                                    ##
c     ##  subroutine tbiashdr  --  read a bias file header  ##
c     ##                                                    ##
c     ########################################################
c
c
c     "tbiashdr" reads the settings in the header of a torsional bias
c     energy file and counts the records that follow the column
c     labels; "found" is false if the file has no column labels
c
c
      subroutine tbiashdr (fname,temp,intv,dt,mode,ratio,nrec,found)
      implicit none
      integer k,intv,nrec
      integer ibias
      integer freeunit
      real*8 temp,dt,ratio
      logical found
      character*4 mode
      character*240 record
      character*240 string
      character*(*) fname
c
c
c     set the values for settings missing from the header
c
      temp = 0.0d0
      intv = 0
      dt = 0.0d0
      ratio = 0.0d0
      mode = ' '
      nrec = 0
      found = .false.
c
c     read the header settings, then count the later records
c
      ibias = freeunit ()
      open (unit=ibias,file=fname,status='old')
      rewind (unit=ibias)
   10 continue
      read (ibias,20,err=30,end=30)  record
   20 format (a240)
      if (.not. found) then
         k = index(record,'Simulation Temperature (Kelvin)')
         if (k .ne. 0)  read (record(k+31:240),*,err=10,end=10)  temp
         k = index(record,'Steps per Bias Sample')
         if (k .ne. 0)  read (record(k+21:240),*,err=10,end=10)  intv
         k = index(record,'Time Step (fs)')
         if (k .ne. 0)  read (record(k+14:240),*,err=10,end=10)  dt
         k = index(record,'Lambda Sampling Method')
         if (k .ne. 0) then
            string = adjustl(record(k+22:240))
            mode = string(1:4)
         end if
         k = index(record,'Equilibration Ratio Value')
         if (k .ne. 0)  read (record(k+25:240),*,err=10,end=10)  ratio
         if (index(record,'Time (ps)') .ne. 0)  found = .true.
      else if (record .ne. ' ') then
         nrec = nrec + 1
      end if
      goto 10
   30 continue
      close (unit=ibias)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine tbiasrows  --  samples of a bias energy file  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "tbiasrows" reads the whole samples of a torsional bias energy
c     file, which are records of exactly 74 columns as written by
c     "tbiasrow", into arrays sized for every record counted by
c     "tbiashdr"; other records are counted in "nbad", the first of
c     them is returned in "badrec", and "lastbad" is set when the
c     final record is one of them
c
c
      subroutine tbiasrows (fname,nrow,kstep,time,lmda,ener,vost,
     &                      nbad,lastbad,badrec)
      implicit none
      integer k,nrow,nbad
      integer ibias
      integer freeunit
      integer trimtext
      integer kstep(*)
      real*8 t,l,b,v
      real*8 time(*)
      real*8 lmda(*)
      real*8 ener(*)
      real*8 vost(*)
      logical lastbad
      character*240 record
      character*240 badrec
      character*(*) fname
c
c
c     skip the header through the column labels
c
      nrow = 0
      nbad = 0
      lastbad = .false.
      badrec = ' '
      ibias = freeunit ()
      open (unit=ibias,file=fname,status='old')
      rewind (unit=ibias)
   10 continue
      read (ibias,20,err=60,end=60)  record
   20 format (a240)
      if (index(record,'Time (ps)') .eq. 0)  goto 10
c
c     keep each whole sample and count every other record
c
   30 continue
      read (ibias,40,err=60,end=60)  record
   40 format (a240)
      if (record .eq. ' ')  goto 30
      if (trimtext(record) .ne. 74)  goto 50
      read (record,*,err=50,end=50)  k,t,l,b,v
      nrow = nrow + 1
      kstep(nrow) = k
      time(nrow) = t
      lmda(nrow) = l
      ener(nrow) = b
      vost(nrow) = v
      lastbad = .false.
      goto 30
   50 continue
      nbad = nbad + 1
      if (nbad .eq. 1)  badrec = record
      lastbad = .true.
      goto 30
   60 continue
      close (unit=ibias)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine tbiassum  --  shifted sums of bias weights  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "tbiassum" finds, for "n" bias energies "b" whose samples carry
c     weights exp(v/kT), the sums "s" from which "tbiascw" gives
c     -kT ln [sum exp((b+v)/kT) / sum exp(v/kT)] without overflow:
c     s(1) the largest b+v, s(2) and s(3) the sums of
c     exp((b+v-s(1))/kT) and of its square, s(4) the largest v and
c     s(5) the sum of exp((v-s(4))/kT); the effective sample size is
c     s(2)**2/s(3)
c
c
      subroutine tbiassum (n,b,v,kt,s)
      implicit none
      integer i,n
      real*8 kt,e
      real*8 b(*)
      real*8 v(*)
      real*8 s(5)
c
c
c     find the largest terms of both sums
c
      s(1) = b(1) + v(1)
      s(4) = v(1)
      do i = 2, n
         s(1) = max(s(1),b(i)+v(i))
         s(4) = max(s(4),v(i))
      end do
c
c     sum the weights relative to the largest terms
c
      s(2) = 0.0d0
      s(3) = 0.0d0
      s(5) = 0.0d0
      do i = 1, n
         e = exp((b(i)+v(i)-s(1))/kt)
         s(2) = s(2) + e
         s(3) = s(3) + e*e
         s(5) = s(5) + exp((v(i)-s(4))/kt)
      end do
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine tbiaslse  --  add to a shifted exponential sum  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "tbiaslse" adds a sum of exponentials kept as its largest
c     exponent "ymax" and the sum "ysum" relative to that exponent
c     to another sum kept the same way as "xmax" and "xsum"
c
c
      subroutine tbiaslse (xmax,xsum,ymax,ysum,kt)
      implicit none
      real*8 xmax,xsum
      real*8 ymax,ysum,kt
c
c
      if (ymax .gt. xmax) then
         xsum = xsum*exp((xmax-ymax)/kt) + ysum
         xmax = ymax
      else
         xsum = xsum + ysum*exp((ymax-xmax)/kt)
      end if
      return
      end
