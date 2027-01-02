c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine barpair  --  FEP and BAR for a pair of states  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "barpair" computes the free energy, enthalpy and entropy change
c     from state 0 to state 1 via the FEP and BAR methods, given the
c     potential energies of frames sampled in each state evaluated
c     under both states, with bootstrap estimates of the error
c
c     variables and parameters:
c
c     nfrma    number of frames sampled in state 0
c     nfrmb    number of frames sampled in state 1
c     ua0      energies of state 0 frames under state 0
c     ua1      energies of state 0 frames under state 1
c     ub0      energies of state 1 frames under state 0
c     ub1      energies of state 1 frames under state 1
c     vola     volume of state 0 frames for the PV enthalpy term,
c                or zero if not used
c     volb     volume of state 1 frames for the PV enthalpy term,
c                or zero if not used
c     tempa    temperature of the state 0 simulation
c     tempb    temperature of the state 1 simulation
c     patm     pressure in atmospheres for the PV enthalpy term
c     nbst     number of bootstrap trials, or zero to find only the
c                values from all of the frames, with zero errors
c     verbose  logical flag to print the results as they are found
c     dgfep    forward FEP value and error, backward value and error
c     dgbar    BAR iteration value and error, bootstrap value and error
c     nboot    number of BAR bootstrap trials converged and failed
c     sdu      standard deviation of the forward and backward energy
c                differences over the frames
c     uave     average state 0 energy and error, state 1 energy
c                and error
c     hbar     BAR enthalpy and error, BAR -T*dS value
c     istat    0 if all values are found, 1 if the BAR iteration
c                fails to converge, 2 if the states have no overlap,
c                so that the Fermi terms of one state all vanish
c
c     each value is computed once from all of the frames, and the BAR
c     enthalpy and entropy use the BAR iteration free energy; the BAR
c     iteration error is the analytical estimate of Bennett, the other
c     errors are standard deviations over bootstrap trials that apply
c     the same estimators to frames resampled with replacement; the
c     BAR bootstrap value is the mean over converged trials only, and
c     the BAR bootstrap and BAR enthalpy errors are found only if at
c     least two trials converge, as given by "nboot", else are zero
c
c
      subroutine barpair (nfrma,nfrmb,ua0,ua1,ub0,ub1,vola,volb,
     &                    tempa,tempb,patm,nbst,verbose,dgfep,dgbar,
     &                    nboot,sdu,uave,hbar,istat)
      use iounit
      use units
      implicit none
      integer i,k,m
      integer nfrma,nfrmb
      integer nfrm,nbst
      integer niter,maxiter
      integer nconv,istat
      integer nboot(2)
      integer, allocatable :: ia(:)
      integer, allocatable :: ib(:)
      real*8 rta,rtb
      real*8 frma,frmb
      real*8 tempa,tempb
      real*8 patm,pres
      real*8 barsd
      real*8 random,dave
      real*8 sum2,rconv
      real*8 cfore,cback
      real*8 cinit,cbar
      real*8 stdev,ctrial
      real*8 htrial,cref
      real*8 xmaxa,xmaxb
      real*8 vtrla,vtrlb
      real*8 csum,csum2
      real*8 hsum,hsum2
      real*8 uave0,uave1
      real*8 vavea,vaveb
      real*8 hfore,hback
      real*8 sfore,sback
      real*8 epv,hdir
      real*8 hbr,stdhbr
      real*8 sbar,tsbar
      real*8 val(8),sd(8)
      real*8 vsum(8),vsum2(8)
      real*8 ua0(*),ua1(*)
      real*8 ub0(*),ub1(*)
      real*8 vola(*),volb(*)
      real*8 dgfep(4),dgbar(4)
      real*8 sdu(2),uave(4)
      real*8 hbar(3)
      real*8, allocatable :: hist(:)
      real*8, allocatable :: wa(:)
      real*8, allocatable :: hwa(:)
      real*8, allocatable :: ea(:)
      real*8, allocatable :: wb(:)
      real*8, allocatable :: hwb(:)
      real*8, allocatable :: eb(:)
      logical verbose
      logical conv,tconv
      external random
c
c
c     zero out the values returned to the calling routine
c
      istat = 0
      do i = 1, 4
         dgfep(i) = 0.0d0
         dgbar(i) = 0.0d0
         uave(i) = 0.0d0
      end do
      do i = 1, 3
         hbar(i) = 0.0d0
      end do
      do i = 1, 2
         nboot(i) = 0
         sdu(i) = 0.0d0
      end do
c
c     set the frame counts, Boltzmann factors and pressure
c
      frma = dble(nfrma)
      frmb = dble(nfrmb)
      rta = gasconst * tempa
      rtb = gasconst * tempb
      pres = patm / prescon
      nfrm = max(nfrma,nfrmb)
      maxiter = 100
c
c     perform dynamic allocation of some local arrays
c
      allocate (ia(nfrm))
      allocate (ib(nfrm))
      allocate (hist(0:maxiter))
      if (nbst .gt. 0) then
         allocate (wa(nfrma))
         allocate (hwa(nfrma))
         allocate (ea(nfrma))
         allocate (wb(nfrmb))
         allocate (hwb(nfrmb))
         allocate (eb(nfrmb))
      end if
c
c     find the spread of the energy differences over the frames
c
      if (nfrma .gt. 1) then
         dave = 0.0d0
         do i = 1, nfrma
            dave = dave + ua1(i) - ua0(i)
         end do
         dave = dave / frma
         sum2 = 0.0d0
         do i = 1, nfrma
            sum2 = sum2 + (ua1(i)-ua0(i)-dave)**2
         end do
         sdu(1) = sqrt(sum2/(frma-1.0d0))
      end if
      if (nfrmb .gt. 1) then
         dave = 0.0d0
         do i = 1, nfrmb
            dave = dave + ub0(i) - ub1(i)
         end do
         dave = dave / frmb
         sum2 = 0.0d0
         do i = 1, nfrmb
            sum2 = sum2 + (ub0(i)-ub1(i)-dave)**2
         end do
         sdu(2) = sqrt(sum2/(frmb-1.0d0))
      end if
c
c     find the FEP free energies, enthalpies and averages from all
c     of the frames, where the enthalpies include the PV term
c
      do i = 1, nfrma
         ia(i) = i
      end do
      do i = 1, nfrmb
         ib(i) = i
      end do
      call barfep (nfrma,ia,ua0,ua1,vola,rta,pres,cfore,hfore,
     &             uave0,vavea)
      call barfep (nfrmb,ib,ub1,ub0,volb,rtb,pres,cback,hback,
     &             uave1,vaveb)
      cback = -cback
      hback = -hback
      epv = pres * (vaveb-vavea)
      hdir = uave1 - uave0 + epv
c
c     find the BAR free energy from all of the frames, starting from
c     the mean of the FEP values, then the BAR enthalpy at that value
c
      cinit = 0.5d0 * (cfore+cback)
      if (.not. (abs(cinit) .lt. 1.0d100))  cinit = 0.0d0
      call bariter (nfrma,ia,nfrmb,ib,ua0,ua1,ub0,ub1,rta,rtb,cinit,
     &              maxiter,cbar,stdev,niter,hist,conv)
      hbr = 0.0d0
      if (conv) then
         call barhbar (nfrma,ia,nfrmb,ib,ua0,ua1,ub0,ub1,vola,volb,
     &                 rta,rtb,pres,cbar,hbr)
      end if
c
c     apply the same estimators to bootstrap resamples of the frames,
c     with each BAR trial started from the converged BAR value and
c     dropped if it fails to converge; the exponentials of each frame
c     are found once, with the Fermi terms taken at the BAR value
c
      cref = 0.0d0
      if (conv)  cref = cbar
      if (nbst .gt. 0) then
         call bootprep (nfrma,nfrmb,ua0,ua1,ub0,ub1,vola,volb,rta,rtb,
     &                  pres,cref,xmaxa,xmaxb,wa,hwa,wb,hwb,ea,eb)
      end if
      do m = 1, 8
         vsum(m) = 0.0d0
         vsum2(m) = 0.0d0
      end do
      nconv = 0
      csum = 0.0d0
      csum2 = 0.0d0
      hsum = 0.0d0
      hsum2 = 0.0d0
      do k = 1, nbst
         do i = 1, nfrma
            ia(i) = int(frma*random()) + 1
         end do
         do i = 1, nfrmb
            ib(i) = int(frmb*random()) + 1
         end do
         call bootfep (nfrma,ia,ua0,ua1,vola,wa,hwa,xmaxa,rta,pres,
     &                 val(1),val(7),val(3),vtrla)
         call bootfep (nfrmb,ib,ub1,ub0,volb,wb,hwb,xmaxb,rtb,pres,
     &                 val(2),val(8),val(4),vtrlb)
         val(2) = -val(2)
         val(8) = -val(8)
         val(5) = pres * (vtrlb-vtrla)
         val(6) = val(4) - val(3) + val(5)
         do m = 1, 8
            vsum(m) = vsum(m) + val(m)
            vsum2(m) = vsum2(m) + val(m)*val(m)
         end do
         if (conv) then
            call bootiter (nfrma,ia,nfrmb,ib,ea,eb,cref,rta,rtb,cbar,
     &                     maxiter,ctrial,tconv)
            if (tconv) then
               nconv = nconv + 1
               csum = csum + ctrial
               csum2 = csum2 + ctrial*ctrial
               call boothbar (nfrma,ia,nfrmb,ib,ua0,ua1,ub0,ub1,vola,
     &                        volb,ea,eb,cref,rta,rtb,pres,ctrial,
     &                        htrial)
               hsum = hsum + htrial
               hsum2 = hsum2 + htrial*htrial
            end if
         end if
      end do
      do m = 1, 8
         sd(m) = barsd (nbst,vsum(m),vsum2(m))
      end do
c
c     report the free energy change via thermodynamic perturbation
c
      dgfep(1) = cfore
      dgfep(2) = sd(1)
      dgfep(3) = cback
      dgfep(4) = sd(2)
      if (verbose) then
         write (iout,10)
   10    format (/,' Free Energy Difference via FEP Method :',/)
         write (iout,20)  cfore,sd(1)
   20    format (' Free Energy via Forward FEP',9x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         write (iout,30)  cback,sd(2)
   30    format (' Free Energy via Backward FEP',8x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
      end if
c
c     report the free energy change via the BAR iteration
c
      if (verbose) then
         write (iout,40)
   40    format (/,' Free Energy Difference via BAR Method :',/)
         do i = 0, niter
            if (abs(hist(i)) .lt. 1.0d100) then
               write (iout,50)  i,hist(i)
   50          format (' BAR Iteration',i4,19x,f12.4,' kcal/mol')
            end if
         end do
         if (conv .and. niter.eq.0) then
            write (iout,60)  cbar,stdev
   60       format (' BAR Free Energy Estimate',8x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         else if (conv) then
            write (iout,70)  cbar,stdev
   70       format (/,' Free Energy via BAR Estimate',8x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         end if
      end if
c
c     report failure of the BAR iteration to the calling routine
c
      if (.not. conv) then
         istat = 1
         if (.not. (abs(cbar) .lt. 1.0d100))  istat = 2
         if (verbose .and. istat.eq.1) then
            write (iout,80)  niter
   80       format (/,' BAR Free Energy Estimate not Converged',
     &                 ' after',i4,' Iterations')
         else if (verbose) then
            write (iout,85)
   85       format (/,' BAR Free Energy not Found; the States have',
     &                 ' no Overlap')
         end if
         deallocate (ia)
         deallocate (ib)
         deallocate (hist)
         if (nbst .gt. 0) then
            deallocate (wa)
            deallocate (hwa)
            deallocate (ea)
            deallocate (wb)
            deallocate (hwb)
            deallocate (eb)
         end if
         return
      end if
      dgbar(1) = cbar
      dgbar(2) = stdev
c
c     report the mean and spread of the BAR bootstrap trials
c
      nboot(1) = nconv
      nboot(2) = nbst - nconv
      rconv = dble(nconv)
      stdhbr = 0.0d0
      if (nconv .ge. 1) then
         dgbar(3) = csum / rconv
      end if
      if (nconv .ge. 2) then
         dgbar(4) = sqrt(max(0.0d0,(rconv/(rconv-1.0d0))
     &                       *(csum2/rconv-dgbar(3)*dgbar(3))))
         stdhbr = hsum / rconv
         stdhbr = sqrt(max(0.0d0,(rconv/(rconv-1.0d0))
     &                       *(hsum2/rconv-stdhbr*stdhbr)))
         if (verbose) then
            write (iout,90)  dgbar(3),dgbar(4)
   90       format (' Free Energy via BAR Bootstrap',7x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         end if
      else if (verbose) then
         write (iout,100)
  100    format (' Free Energy via BAR Bootstrap',13x,
     &              'not Available')
      end if
      if (verbose .and. nconv.lt.nbst) then
         write (iout,110)  nbst-nconv,nbst
  110    format (' BAR Bootstrap :',i8,' of',i8,
     &              ' Trials did not Converge')
      end if
c
c     report the enthalpy directly via average potential energy
c
      uave(1) = uave0
      uave(2) = sd(3)
      uave(3) = uave1
      uave(4) = sd(4)
      if (verbose) then
         write (iout,120)
  120    format (/,' Enthalpy from Potential Energy Averages :',/)
         write (iout,130)  uave0,sd(3)
  130    format (' Average Energy for State 0',10x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         write (iout,140)  uave1,sd(4)
  140    format (' Average Energy for State 1',10x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         if (epv .ne. 0.0d0) then
            write (iout,150)  patm,epv,sd(5)
  150       format (' PdV Work Term at',f9.2,' Atm',7x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         end if
         write (iout,160)  hdir,sd(6)
  160    format (' Enthalpy via Direct Estimate',8x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
      end if
c
c     report the enthalpy and entropy via thermodynamic perturbation
c
      sfore = (hfore-cfore) / tempa
      sback = (hback-cback) / tempb
      if (verbose) then
         write (iout,170)
  170    format (/,' Enthalpy and Entropy via FEP Method :',/)
         write (iout,180)  hfore,sd(7)
  180    format (' Enthalpy via Forward FEP',12x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         write (iout,190)  sfore
  190    format (' Entropy via Forward FEP',13x,f12.6,' kcal/mol/K')
         write (iout,200)  -tempa*sfore
  200    format (' Forward FEP -T*dS Value',13x,f12.4,' kcal/mol')
         write (iout,210)  hback,sd(8)
  210    format (/,' Enthalpy via Backward FEP',11x,f12.4,
     &              ' +/-',f9.4,' kcal/mol')
         write (iout,220)  sback
  220    format (' Entropy via Backward FEP',12x,f12.6,' kcal/mol/K')
         write (iout,230)  -tempb*sback
  230    format (' Backward FEP -T*dS Value',12x,f12.4,' kcal/mol')
      end if
c
c     report the enthalpy and entropy via the BAR method, where the
c     enthalpy error needs at least two converged bootstrap trials
c
      tsbar = hbr - cbar
      sbar = tsbar / (0.5d0*(tempa+tempb))
      hbar(1) = hbr
      hbar(2) = stdhbr
      hbar(3) = -tsbar
      if (verbose) then
         write (iout,240)
  240    format (/,' Enthalpy and Entropy via BAR Method :',/)
         if (nconv .ge. 2) then
            write (iout,250)  hbr,stdhbr
  250       format (' Enthalpy via BAR Estimate',11x,f12.4,
     &                 ' +/-',f9.4,' kcal/mol')
         else
            write (iout,260)  hbr
  260       format (' Enthalpy via BAR Estimate',11x,f12.4,
     &                 ' kcal/mol, Error not Available')
         end if
         write (iout,270)  sbar
  270    format (' Entropy via BAR Estimate',12x,f12.6,' kcal/mol/K')
         write (iout,280)  -tsbar
  280    format (' BAR Estimate -T*dS Value',12x,f12.4,' kcal/mol')
      end if
c
c     perform deallocation of some local arrays
c
      deallocate (ia)
      deallocate (ib)
      deallocate (hist)
      if (nbst .gt. 0) then
         deallocate (wa)
         deallocate (hwa)
         deallocate (ea)
         deallocate (wb)
         deallocate (hwb)
         deallocate (eb)
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine barfep  --  one-direction FEP over a sample  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "barfep" finds the free energy and enthalpy change from the
c     sampled state to the other state via thermodynamic perturbation
c     over a list of frames, which may repeat, along with the average
c     energy and volume of those frames; the exponentials are shifted
c     by their largest exponent so the sum cannot overflow, and the
c     enthalpy includes the PV term
c
c     variables and parameters:
c
c     n      number of frames in the list
c     idx    frame indices to use
c     uo     energies of the frames under the sampled state
c     ut     energies of the frames under the other state
c     vol    volumes of the frames, or zero if not used
c     rt     gas constant times the sampling temperature
c     pres   pressure in kcal/mol/Ang**3
c     dg     free energy change from sampled to other state
c     dh     enthalpy change from sampled to other state
c     uave   average energy of the frames under the sampled state
c     vave   average volume of the frames
c
c
      subroutine barfep (n,idx,uo,ut,vol,rt,pres,dg,dh,uave,vave)
      implicit none
      integer i,j,n
      integer idx(*)
      real*8 rt,pres
      real*8 dg,dh
      real*8 uave,vave
      real*8 x,xmax,w
      real*8 wsum,hwsum
      real*8 usum,vsum
      real*8 uo(*),ut(*)
      real*8 vol(*)
c
c
c     find the largest exponent over the frames
c
      xmax = 0.0d0
      do i = 1, n
         j = idx(i)
         x = (uo(j)-ut(j)) / rt
         if (i.eq.1 .or. x.gt.xmax)  xmax = x
      end do
c
c     accumulate the shifted weights and weighted enthalpies
c
      wsum = 0.0d0
      hwsum = 0.0d0
      usum = 0.0d0
      vsum = 0.0d0
      do i = 1, n
         j = idx(i)
         w = exp((uo(j)-ut(j))/rt-xmax)
         wsum = wsum + w
         hwsum = hwsum + (ut(j)+pres*vol(j))*w
         usum = usum + uo(j)
         vsum = vsum + vol(j)
      end do
      uave = usum / dble(n)
      vave = vsum / dble(n)
      dg = -rt * (xmax+log(wsum/dble(n)))
      dh = hwsum/wsum - (uave+pres*vave)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine bariter  --  BAR free energy by iteration  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "bariter" solves the Bennett acceptance ratio equation for the
c     free energy change from state 0 to state 1 by iteration over
c     lists of frames sampled in each state, starting from an initial
c     value; also finds the analytical error of Bennett
c
c     the Fermi functions include the optimal shift of Bennett,
c     ln(nb/na), which gives the lowest variance when the numbers of
c     frames differ, and the equation then balances the sums of the
c     Fermi functions over the frames of each state
c
c     variables and parameters:
c
c     na       number of state 0 frames in the list
c     ia       state 0 frame indices to use
c     nb       number of state 1 frames in the list
c     ib       state 1 frame indices to use
c     ua0      energies of state 0 frames under state 0
c     ua1      energies of state 0 frames under state 1
c     ub0      energies of state 1 frames under state 0
c     ub1      energies of state 1 frames under state 1
c     rta      gas constant times the state 0 temperature
c     rtb      gas constant times the state 1 temperature
c     cinit    initial value of the free energy change
c     maxiter  maximum number of iterations
c     cnew     final value of the free energy change
c     stdev    analytical error of the final value
c     niter    number of the last iteration, counting from zero
c     hist     value of the free energy change at each iteration
c     conv     logical flag set if the iteration converged
c
c
      subroutine bariter (na,ia,nb,ib,ua0,ua1,ub0,ub1,rta,rtb,cinit,
     &                    maxiter,cnew,stdev,niter,hist,conv)
      implicit none
      integer i,j
      integer na,nb
      integer niter,maxiter
      integer ia(*),ib(*)
      real*8 rta,rtb,rt
      real*8 cinit,cold,cnew
      real*8 stdev,eps
      real*8 frma,frmb,lnr
      real*8 top,top2
      real*8 bot,bot2
      real*8 fterm
      real*8 ua0(*),ua1(*)
      real*8 ub0(*),ub1(*)
      real*8 hist(0:*)
      logical conv,fail
c
c
c     set the convergence criterion and the shift of Bennett
c
      eps = 0.0001d0
      rt = 0.5d0 * (rta+rtb)
      frma = dble(na)
      frmb = dble(nb)
      lnr = log(frmb/frma)
c
c     iterate the BAR equation until the value stops changing
c
      cnew = cinit
      stdev = 0.0d0
      niter = -1
      conv = .false.
      fail = .false.
      do while (.not.conv .and. .not.fail)
         niter = niter + 1
         cold = cnew
         top = 0.0d0
         top2 = 0.0d0
         do i = 1, nb
            j = ib(i)
            fterm = 1.0d0 / (1.0d0+exp((ub0(j)-ub1(j)+cold)/rtb+lnr))
            top = top + fterm
            top2 = top2 + fterm*fterm
         end do
         bot = 0.0d0
         bot2 = 0.0d0
         do i = 1, na
            j = ia(i)
            fterm = 1.0d0 / (1.0d0+exp((ua1(j)-ua0(j)-cold)/rta-lnr))
            bot = bot + fterm
            bot2 = bot2 + fterm*fterm
         end do
         cnew = rt*log(top/bot) + cold
         stdev = rt * sqrt(max(0.0d0,(bot2-bot*bot/frma)/(bot*bot)
     &                        +(top2-top*top/frmb)/(top*top)))
         hist(niter) = cnew
         if (abs(cnew-cold) .lt. eps) then
            conv = .true.
         else if (niter .ge. maxiter) then
            fail = .true.
         else if (.not. (abs(cnew) .lt. 1.0d100)) then
            fail = .true.
         end if
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine barhbar  --  BAR enthalpy at a free energy  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "barhbar" finds the enthalpy change from state 0 to state 1 via
c     the BAR estimator of Wyczalkowski et al. over lists of frames
c     sampled in each state, given the BAR free energy change for the
c     same frames; the state energies include the PV term, which
c     cancels in the energy differences, and the Fermi functions
c     include the shift of Bennett used by "bariter", so the terms
c     are sums over the frames of both states
c
c     variables and parameters:
c
c     na       number of state 0 frames in the list
c     ia       state 0 frame indices to use
c     nb       number of state 1 frames in the list
c     ib       state 1 frame indices to use
c     ua0      energies of state 0 frames under state 0
c     ua1      energies of state 0 frames under state 1
c     ub0      energies of state 1 frames under state 0
c     ub1      energies of state 1 frames under state 1
c     vola     volume of state 0 frames, or zero if not used
c     volb     volume of state 1 frames, or zero if not used
c     rta      gas constant times the state 0 temperature
c     rtb      gas constant times the state 1 temperature
c     pres     pressure in kcal/mol/Ang**3
c     cbar     BAR free energy change for these frames
c     hbr      BAR enthalpy change
c
c
      subroutine barhbar (na,ia,nb,ib,ua0,ua1,ub0,ub1,vola,volb,
     &                    rta,rtb,pres,cbar,hbr)
      implicit none
      integer i,j
      integer na,nb
      integer ia(*),ib(*)
      real*8 rta,rtb,lnr
      real*8 pres,cbar,hbr
      real*8 fore,back,h
      real*8 fsum,bsum
      real*8 fvsum,bvsum
      real*8 fbvsum,vsum
      real*8 fbsum0,fbsum1
      real*8 alpha0,alpha1
      real*8 ua0(*),ua1(*)
      real*8 ub0(*),ub1(*)
      real*8 vola(*),volb(*)
c
c
c     find the terms from the state 0 frames
c
      lnr = log(dble(nb)/dble(na))
      fsum = 0.0d0
      fvsum = 0.0d0
      fbvsum = 0.0d0
      vsum = 0.0d0
      fbsum0 = 0.0d0
      do i = 1, na
         j = ia(i)
         fore = 1.0d0/(1.0d0+exp((ua1(j)-ua0(j)-cbar)/rta-lnr))
         back = 1.0d0/(1.0d0+exp((ua0(j)-ua1(j)+cbar)/rta+lnr))
         h = ua0(j) + pres*vola(j)
         fsum = fsum + fore
         fvsum = fvsum + fore*h
         fbvsum = fbvsum + fore*back*(ua1(j)-ua0(j))
         vsum = vsum + h
         fbsum0 = fbsum0 + fore*back
      end do
      alpha0 = fvsum - fsum*(vsum/dble(na)) + fbvsum
c
c     find the terms from the state 1 frames
c
      bsum = 0.0d0
      bvsum = 0.0d0
      fbvsum = 0.0d0
      vsum = 0.0d0
      fbsum1 = 0.0d0
      do i = 1, nb
         j = ib(i)
         fore = 1.0d0/(1.0d0+exp((ub1(j)-ub0(j)-cbar)/rtb-lnr))
         back = 1.0d0/(1.0d0+exp((ub0(j)-ub1(j)+cbar)/rtb+lnr))
         h = ub1(j) + pres*volb(j)
         bsum = bsum + back
         bvsum = bvsum + back*h
         fbvsum = fbvsum + fore*back*(ub1(j)-ub0(j))
         vsum = vsum + h
         fbsum1 = fbsum1 + fore*back
      end do
      alpha1 = bvsum - bsum*(vsum/dble(nb)) - fbvsum
      hbr = (alpha0-alpha1) / (fbsum0+fbsum1)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine bootprep  --  per-frame terms for bootstraps  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "bootprep" finds the exponentials of each frame used by the
c     bootstrap versions of the FEP, BAR and BAR enthalpy estimators,
c     so that a bootstrap trial needs no exponentials per frame; the
c     FEP weights are shifted by their largest exponent over all of the
c     frames, and the Fermi exponentials are taken at a reference free
c     energy near the values found in the trials, without the shift
c     of Bennett, which depends on the numbers of frames in a trial
c
c     variables and parameters:
c
c     na       number of frames sampled in state 0
c     nb       number of frames sampled in state 1
c     ua0      energies of state 0 frames under state 0
c     ua1      energies of state 0 frames under state 1
c     ub0      energies of state 1 frames under state 0
c     ub1      energies of state 1 frames under state 1
c     vola     volume of state 0 frames, or zero if not used
c     volb     volume of state 1 frames, or zero if not used
c     rta      gas constant times the state 0 temperature
c     rtb      gas constant times the state 1 temperature
c     pres     pressure in kcal/mol/Ang**3
c     cref     reference free energy change for the Fermi terms
c     xmaxa    largest forward FEP exponent over the state 0 frames
c     xmaxb    largest backward FEP exponent over the state 1 frames
c     wa       shifted forward FEP weight of each state 0 frame
c     hwa      state 1 enthalpy times the weight of each state 0 frame
c     wb       shifted backward FEP weight of each state 1 frame
c     hwb      state 0 enthalpy times the weight of each state 1 frame
c     ea       exponential of the state 0 Fermi function argument
c     eb       exponential of the state 1 Fermi function argument
c
c
      subroutine bootprep (na,nb,ua0,ua1,ub0,ub1,vola,volb,rta,rtb,
     &                     pres,cref,xmaxa,xmaxb,wa,hwa,wb,hwb,ea,eb)
      implicit none
      integer i,na,nb
      real*8 rta,rtb,pres
      real*8 cref
      real*8 xmaxa,xmaxb
      real*8 ua0(*),ua1(*)
      real*8 ub0(*),ub1(*)
      real*8 vola(*),volb(*)
      real*8 wa(*),hwa(*)
      real*8 wb(*),hwb(*)
      real*8 ea(*),eb(*)
c
c
c     find the shifted FEP weights for the frames of each state
c
      xmaxa = (ua0(1)-ua1(1)) / rta
      do i = 2, na
         xmaxa = max(xmaxa,(ua0(i)-ua1(i))/rta)
      end do
      do i = 1, na
         wa(i) = exp((ua0(i)-ua1(i))/rta-xmaxa)
         hwa(i) = (ua1(i)+pres*vola(i)) * wa(i)
      end do
      xmaxb = (ub1(1)-ub0(1)) / rtb
      do i = 2, nb
         xmaxb = max(xmaxb,(ub1(i)-ub0(i))/rtb)
      end do
      do i = 1, nb
         wb(i) = exp((ub1(i)-ub0(i))/rtb-xmaxb)
         hwb(i) = (ub0(i)+pres*volb(i)) * wb(i)
      end do
c
c     find the Fermi exponentials at the reference free energy
c
      do i = 1, na
         ea(i) = exp((ua1(i)-ua0(i)-cref)/rta)
      end do
      do i = 1, nb
         eb(i) = exp((ub0(i)-ub1(i)+cref)/rtb)
      end do
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine bootfep  --  FEP over a bootstrap selection  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "bootfep" gives the same values as "barfep" from the weights
c     found by "bootprep", and calls "barfep" if every weight of the
c     selected frames underflows
c
c     variables and parameters:
c
c     n      number of frames in the list
c     idx    frame indices to use
c     uo     energies of the frames under the sampled state
c     ut     energies of the frames under the other state
c     vol    volumes of the frames, or zero if not used
c     w      shifted FEP weights of the frames
c     hw     other state enthalpy times the weight of the frames
c     xmax   shift of the FEP weights
c     rt     gas constant times the sampling temperature
c     pres   pressure in kcal/mol/Ang**3
c     dg     free energy change from sampled to other state
c     dh     enthalpy change from sampled to other state
c     uave   average energy of the frames under the sampled state
c     vave   average volume of the frames
c
c
      subroutine bootfep (n,idx,uo,ut,vol,w,hw,xmax,rt,pres,dg,dh,
     &                    uave,vave)
      implicit none
      integer i,j,n
      integer idx(*)
      real*8 xmax,rt,pres
      real*8 dg,dh
      real*8 uave,vave
      real*8 wsum,hwsum
      real*8 usum,vsum
      real*8 uo(*),ut(*)
      real*8 vol(*)
      real*8 w(*),hw(*)
c
c
c     sum the precomputed weights over the selected frames
c
      wsum = 0.0d0
      hwsum = 0.0d0
      usum = 0.0d0
      vsum = 0.0d0
      do i = 1, n
         j = idx(i)
         wsum = wsum + w(j)
         hwsum = hwsum + hw(j)
         usum = usum + uo(j)
         vsum = vsum + vol(j)
      end do
      if (wsum .eq. 0.0d0) then
         call barfep (n,idx,uo,ut,vol,rt,pres,dg,dh,uave,vave)
         return
      end if
      uave = usum / dble(n)
      vave = vsum / dble(n)
      dg = -rt * (xmax+log(wsum/dble(n)))
      dh = hwsum/wsum - (uave+pres*vave)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine bootiter  --  BAR over a bootstrap selection  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "bootiter" solves the same equation as "bariter" from the Fermi
c     exponentials found by "bootprep", without the analytical error
c
c     variables and parameters:
c
c     na       number of state 0 frames in the list
c     ia       state 0 frame indices to use
c     nb       number of state 1 frames in the list
c     ib       state 1 frame indices to use
c     ea       exponential of the state 0 Fermi function argument
c     eb       exponential of the state 1 Fermi function argument
c     cref     reference free energy change of the exponentials
c     rta      gas constant times the state 0 temperature
c     rtb      gas constant times the state 1 temperature
c     cinit    initial value of the free energy change
c     maxiter  maximum number of iterations
c     cnew     final value of the free energy change
c     conv     logical flag set if the iteration converged
c
c
      subroutine bootiter (na,ia,nb,ib,ea,eb,cref,rta,rtb,cinit,
     &                     maxiter,cnew,conv)
      implicit none
      integer i,na,nb
      integer niter,maxiter
      integer ia(*),ib(*)
      real*8 rta,rtb,rt
      real*8 cref,cinit
      real*8 cold,cnew
      real*8 eps,ka,kb,lnr
      real*8 top,bot
      real*8 ea(*),eb(*)
      logical conv,fail
c
c
c     iterate the BAR equation until the value stops changing
c
      eps = 0.0001d0
      rt = 0.5d0 * (rta+rtb)
      lnr = log(dble(nb)/dble(na))
      cnew = cinit
      niter = -1
      conv = .false.
      fail = .false.
      do while (.not.conv .and. .not.fail)
         niter = niter + 1
         cold = cnew
         ka = exp(-(cold-cref)/rta-lnr)
         kb = exp((cold-cref)/rtb+lnr)
         top = 0.0d0
         do i = 1, nb
            top = top + 1.0d0/(1.0d0+eb(ib(i))*kb)
         end do
         bot = 0.0d0
         do i = 1, na
            bot = bot + 1.0d0/(1.0d0+ea(ia(i))*ka)
         end do
         cnew = rt*log(top/bot) + cold
         if (abs(cnew-cold) .lt. eps) then
            conv = .true.
         else if (niter .ge. maxiter) then
            fail = .true.
         else if (.not. (abs(cnew) .lt. 1.0d100)) then
            fail = .true.
         end if
      end do
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine boothbar  --  BAR enthalpy, bootstrap selection  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "boothbar" gives the same value as "barhbar" from the Fermi
c     exponentials found by "bootprep"; each Fermi function and its
c     complement come from one exponential, and stay finite when it
c     is zero or infinite
c
c     variables and parameters:
c
c     na       number of state 0 frames in the list
c     ia       state 0 frame indices to use
c     nb       number of state 1 frames in the list
c     ib       state 1 frame indices to use
c     ua0      energies of state 0 frames under state 0
c     ua1      energies of state 0 frames under state 1
c     ub0      energies of state 1 frames under state 0
c     ub1      energies of state 1 frames under state 1
c     vola     volume of state 0 frames, or zero if not used
c     volb     volume of state 1 frames, or zero if not used
c     ea       exponential of the state 0 Fermi function argument
c     eb       exponential of the state 1 Fermi function argument
c     cref     reference free energy change of the exponentials
c     rta      gas constant times the state 0 temperature
c     rtb      gas constant times the state 1 temperature
c     pres     pressure in kcal/mol/Ang**3
c     cbar     BAR free energy change for these frames
c     hbr      BAR enthalpy change
c
c
      subroutine boothbar (na,ia,nb,ib,ua0,ua1,ub0,ub1,vola,volb,
     &                     ea,eb,cref,rta,rtb,pres,cbar,hbr)
      implicit none
      integer i,j
      integer na,nb
      integer ia(*),ib(*)
      real*8 rta,rtb,pres
      real*8 cref,cbar,hbr
      real*8 ka,kb,x,lnr
      real*8 fore,back,h
      real*8 fsum,bsum
      real*8 fvsum,bvsum
      real*8 fbvsum,vsum
      real*8 fbsum0,fbsum1
      real*8 alpha0,alpha1
      real*8 ua0(*),ua1(*)
      real*8 ub0(*),ub1(*)
      real*8 vola(*),volb(*)
      real*8 ea(*),eb(*)
c
c
c     find the terms from the state 0 frames
c
      lnr = log(dble(nb)/dble(na))
      ka = exp(-(cbar-cref)/rta-lnr)
      kb = exp((cbar-cref)/rtb+lnr)
      fsum = 0.0d0
      fvsum = 0.0d0
      fbvsum = 0.0d0
      vsum = 0.0d0
      fbsum0 = 0.0d0
      do i = 1, na
         j = ia(i)
         x = ea(j) * ka
         fore = 1.0d0 / (1.0d0+x)
         back = 1.0d0 / (1.0d0+1.0d0/x)
         h = ua0(j) + pres*vola(j)
         fsum = fsum + fore
         fvsum = fvsum + fore*h
         fbvsum = fbvsum + fore*back*(ua1(j)-ua0(j))
         vsum = vsum + h
         fbsum0 = fbsum0 + fore*back
      end do
      alpha0 = fvsum - fsum*(vsum/dble(na)) + fbvsum
c
c     find the terms from the state 1 frames
c
      bsum = 0.0d0
      bvsum = 0.0d0
      fbvsum = 0.0d0
      vsum = 0.0d0
      fbsum1 = 0.0d0
      do i = 1, nb
         j = ib(i)
         x = eb(j) * kb
         back = 1.0d0 / (1.0d0+x)
         fore = 1.0d0 / (1.0d0+1.0d0/x)
         h = ub1(j) + pres*volb(j)
         bsum = bsum + back
         bvsum = bvsum + back*h
         fbvsum = fbvsum + fore*back*(ub1(j)-ub0(j))
         vsum = vsum + h
         fbsum1 = fbsum1 + fore*back
      end do
      alpha1 = bvsum - bsum*(vsum/dble(nb)) - fbvsum
      hbr = (alpha0-alpha1) / (fbsum0+fbsum1)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine bootcheb  --  nodes of the bootstrap table  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "bootcheb" finds the "nnode" Chebyshev nodes on -1 to 1 and the
c     weights of the barycentric interpolation between them
c
c
      subroutine bootcheb (nnode,node,wnode)
      use math
      implicit none
      integer k,nnode
      real*8 angle
      real*8 node(*)
      real*8 wnode(*)
c
c
      do k = 1, nnode
         angle = dble(2*k-1) * pi / dble(2*nnode)
         node(k) = cos(angle)
         wnode(k) = sin(angle)
         if (mod(k,2) .eq. 0)  wnode(k) = -wnode(k)
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine bootcoef  --  bootstrap table coefficients  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "bootcoef" finds the coefficients "coef" that interpolate values
c     at the nodes of "bootcheb" to a point "x" between -1 and 1
c
c
      subroutine bootcoef (nnode,node,wnode,x,coef)
      implicit none
      integer k,nnode
      real*8 x,total
      real*8 node(*)
      real*8 wnode(*)
      real*8 coef(*)
c
c
      total = 0.0d0
      do k = 1, nnode
         if (x .eq. node(k))  goto 10
         coef(k) = wnode(k) / (x-node(k))
         total = total + coef(k)
      end do
      do k = 1, nnode
         coef(k) = coef(k) / total
      end do
      return
c
c     the value at a node is that of the node itself
c
   10 continue
      do k = 1, nnode
         coef(k) = 0.0d0
         if (x .eq. node(k))  coef(k) = 1.0d0
      end do
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine boottab  --  bootstrap sums of one block  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "boottab" sums the terms of the FEP, BAR and BAR enthalpy
c     estimators over each block of the frames sampled in one state,
c     so that a trial that resamples whole blocks needs no sums over
c     frames; the Fermi function of a frame is 1/(1+e*exp(sgn*s)) with
c     s the trial free energy over RT, relative to the reference of
c     "bootprep" and with the shift of Bennett, and its sums, which
c     are smooth in s, are stored at Chebyshev nodes around "s0"
c
c     variables and parameters:
c
c     nnode    number of nodes in the table
c     node     nodes from "bootcheb"
c     sgn      sign of s for this state, -1 for state 0, 1 for state 1
c     s0       value of s at the center of the table
c     nblk     number of blocks
c     boff     block k holds frames boff(k)+1 through boff(k+1)
c     uo       energies of the frames under the sampled state
c     ut       energies of the frames under the other state
c     vol      volumes of the frames, or zero if not used
c     w        shifted FEP weights of the frames
c     e        exponentials of the Fermi function arguments
c     pres     pressure in kcal/mol/Ang**3
c     bsum     sums of the FEP weight and the enthalpy of each block
c     btab     sums at each node of the Fermi function f, f times the
c                enthalpy, f*(1-f) times the energy difference between
c                the states, and f*(1-f), for each block
c
c
      subroutine boottab (nnode,node,sgn,s0,nblk,boff,uo,ut,vol,w,e,
     &                    pres,bsum,btab)
      implicit none
      integer i,j,k
      integer nnode,nblk
      integer boff(*)
      real*8 sgn,s0,pres
      real*8 x,f,ff,h,du
      real*8 node(*)
      real*8 uo(*),ut(*)
      real*8 vol(*),w(*),e(*)
      real*8 bsum(2,*)
      real*8 btab(nnode,4,*)
      real*8 es(nnode)
c
c
      do k = 1, nnode
         es(k) = exp(sgn*(s0+node(k)))
      end do
      do j = 1, nblk
         bsum(1,j) = 0.0d0
         bsum(2,j) = 0.0d0
         do i = 1, 4
            do k = 1, nnode
               btab(k,i,j) = 0.0d0
            end do
         end do
         do i = boff(j)+1, boff(j+1)
            h = uo(i) + pres*vol(i)
            du = ut(i) - uo(i)
            bsum(1,j) = bsum(1,j) + w(i)
            bsum(2,j) = bsum(2,j) + h
            do k = 1, nnode
               x = e(i) * es(k)
               f = 1.0d0 / (1.0d0+x)
               ff = f / (1.0d0+1.0d0/x)
               btab(k,1,j) = btab(k,1,j) + f
               btab(k,2,j) = btab(k,2,j) + f*h
               btab(k,3,j) = btab(k,3,j) + ff*du
               btab(k,4,j) = btab(k,4,j) + ff
            end do
         end do
      end do
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine bootpick  --  sums over the blocks of a trial  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "bootpick" adds up the block sums of "boottab" for the blocks
c     drawn in a bootstrap trial; of a last block that is cut short,
c     either the frames used are added by "bootfermi", or the whole
c     block is counted here and the frames not used are taken off,
c     whichever are fewer
c
c     variables and parameters:
c
c     nnode    number of nodes in the table
c     nblk     number of blocks
c     boff     block k holds frames boff(k)+1 through boff(k+1)
c     ndraw    number of times each block was drawn whole
c     icut     block drawn but cut short, or zero if none
c     ncut     number of frames used from the start of block "icut"
c     uo       energies of the frames under the sampled state
c     vol      volumes of the frames, or zero if not used
c     w        shifted FEP weights of the frames
c     pres     pressure in kcal/mol/Ang**3
c     bsum     block sums from "boottab"
c     btab     block tables from "boottab"
c     n        number of frames in the trial
c     i1       first frame left to add or take off
c     i2       last frame left to add or take off
c     add      1 to add these frames, -1 to take them off
c     tsum     sums of the FEP weight and the enthalpy of the trial
c     ttab     table of the trial, without frames "i1" through "i2"
c     ok       false if the FEP weights cannot be summed this way
c
c
      subroutine bootpick (nnode,nblk,boff,ndraw,icut,ncut,uo,vol,w,
     &                     pres,bsum,btab,n,i1,i2,add,tsum,ttab,ok)
      implicit none
      integer i,j,k
      integer nnode,nblk
      integer icut,ncut
      integer n,i1,i2
      integer boff(*)
      integer ndraw(*)
      real*8 pres,add,c,whole
      real*8 uo(*),vol(*),w(*)
      real*8 bsum(2,*)
      real*8 btab(4*nnode,*)
      real*8 tsum(2)
      real*8 ttab(4*nnode)
      logical ok
c
c
c     choose how to treat the block that is cut short
c
      i1 = 1
      i2 = 0
      add = 1.0d0
      if (icut .ne. 0) then
         i1 = boff(icut) + 1
         i2 = boff(icut) + ncut
         if (2*ncut .gt. boff(icut+1)-boff(icut)) then
            i1 = i2 + 1
            i2 = boff(icut+1)
            add = -1.0d0
         end if
      end if
c
c     add the sums of the whole blocks
c
      n = nint(add) * (i2-i1+1)
      tsum(1) = 0.0d0
      tsum(2) = 0.0d0
      do k = 1, 4*nnode
         ttab(k) = 0.0d0
      end do
      do j = 1, nblk
         i = ndraw(j)
         if (j.eq.icut .and. add.lt.0.0d0)  i = i + 1
         if (i .ne. 0) then
            n = n + i*(boff(j+1)-boff(j))
            c = dble(i)
            tsum(1) = tsum(1) + c*bsum(1,j)
            tsum(2) = tsum(2) + c*bsum(2,j)
            do k = 1, 4*nnode
               ttab(k) = ttab(k) + c*btab(k,j)
            end do
         end if
      end do
c
c     correct the plain sums for the remaining frames, where a sum
c     mostly taken off again would lose its precision
c
      whole = tsum(1)
      do i = i1, i2
         tsum(1) = tsum(1) + add*w(i)
         tsum(2) = tsum(2) + add*(uo(i)+pres*vol(i))
      end do
      ok = (n.gt.0 .and. tsum(1).gt.1.0d-3*whole)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine bootfermi  --  Fermi sums of a bootstrap trial  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "bootfermi" finds the first "nsum" of the four Fermi function
c     sums of "boottab" for the frames of a bootstrap trial, from the
c     table of "bootpick" and the frames it leaves out
c
c     variables and parameters:
c
c     nnode    number of nodes in the table
c     coef     interpolation coefficients from "bootcoef"
c     es       exponential of the free energy term, exp(sgn*s)
c     ttab     table of the trial from "bootpick"
c     i1       first frame left to add or take off
c     i2       last frame left to add or take off
c     add      1 to add these frames, -1 to take them off
c     uo       energies of the frames under the sampled state
c     ut       energies of the frames under the other state
c     vol      volumes of the frames, or zero if not used
c     e        exponentials of the Fermi function arguments
c     pres     pressure in kcal/mol/Ang**3
c     nsum     number of sums to find, 1 or 4
c     fs       values of the sums
c     ok       set to false if the sums cannot be found this way
c
c
      subroutine bootfermi (nnode,coef,es,ttab,i1,i2,add,uo,ut,vol,e,
     &                      pres,nsum,fs,ok)
      implicit none
      integer i,k
      integer nnode,nsum
      integer i1,i2
      real*8 es,add,pres
      real*8 x,f,ff
      real*8 whole(4)
      real*8 coef(*)
      real*8 ttab(nnode,4)
      real*8 uo(*),ut(*)
      real*8 vol(*),e(*)
      real*8 fs(4)
      logical ok
c
c
c     interpolate the sums over whole blocks
c
      do i = 1, nsum
         fs(i) = 0.0d0
         do k = 1, nnode
            fs(i) = fs(i) + coef(k)*ttab(k,i)
         end do
         whole(i) = fs(i)
      end do
c
c     add or take off the remaining frames
c
      do i = i1, i2
         x = e(i) * es
         f = add / (1.0d0+x)
         fs(1) = fs(1) + f
         if (nsum .eq. 4) then
            ff = f / (1.0d0+1.0d0/x)
            fs(2) = fs(2) + f*(uo(i)+pres*vol(i))
            fs(3) = fs(3) + ff*(ut(i)-uo(i))
            fs(4) = fs(4) + ff
         end if
      end do
c
c     a sum mostly taken off again would lose its precision, and a
c     sum of zero or not a number has no use in a trial
c
      if (.not. (fs(1).gt.1.0d-3*whole(1)))  ok = .false.
      if (nsum .eq. 4) then
         if (.not. (fs(4).gt.1.0d-3*whole(4)))  ok = .false.
      end if
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine bootbar  --  BAR over a trial of blocks  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "bootbar" gives the same BAR free energy and enthalpy as
c     "bootiter" and "boothbar" from the sums of "bootpick" in place
c     of a list of frames, when both states have one temperature
c
c     variables and parameters:
c
c     nnode    number of nodes in the tables
c     node     nodes from "bootcheb"
c     wnode    interpolation weights from "bootcheb"
c     s0       center of the tables as given to "boottab"
c     na       number of state 0 frames in the trial
c     nb       number of state 1 frames in the trial
c     ia1,ia2  state 0 frames left to add or take off
c     ib1,ib2  state 1 frames left to add or take off
c     adda     1 to add the state 0 frames, -1 to take them off
c     addb     1 to add the state 1 frames, -1 to take them off
c     ua0      energies of state 0 frames under state 0
c     ua1      energies of state 0 frames under state 1
c     ub0      energies of state 1 frames under state 0
c     ub1      energies of state 1 frames under state 1
c     vola     volume of state 0 frames, or zero if not used
c     volb     volume of state 1 frames, or zero if not used
c     ea       exponential of the state 0 Fermi function argument
c     eb       exponential of the state 1 Fermi function argument
c     hsuma    enthalpy sum of the state 0 frames
c     hsumb    enthalpy sum of the state 1 frames
c     taba     table of the state 0 frames
c     tabb     table of the state 1 frames
c     cref     reference free energy change of the exponentials
c     rt       gas constant times the temperature
c     pres     pressure in kcal/mol/Ang**3
c     cinit    initial value of the free energy change
c     maxiter  maximum number of iterations
c     cnew     final value of the free energy change
c     hbr      BAR enthalpy change, if the iteration converged
c     conv     logical flag set if the iteration converged
c     ok       set to false if the trial needs a list of frames, as
c                its free energy is outside of the tables or a sum
c                cannot be found with enough precision
c
c
      subroutine bootbar (nnode,node,wnode,s0,na,nb,ia1,ia2,ib1,ib2,
     &                    adda,addb,ua0,ua1,ub0,ub1,vola,volb,ea,eb,
     &                    hsuma,hsumb,taba,tabb,cref,rt,pres,cinit,
     &                    maxiter,cnew,hbr,conv,ok)
      implicit none
      integer nnode,na,nb
      integer ia1,ia2,ib1,ib2
      integer niter,maxiter
      integer nsum
      real*8 s,s0,lnr,es
      real*8 adda,addb
      real*8 hsuma,hsumb
      real*8 cref,rt,pres
      real*8 cinit,cold,cnew
      real*8 hbr,eps
      real*8 alpha0,alpha1
      real*8 node(*),wnode(*)
      real*8 ua0(*),ua1(*)
      real*8 ub0(*),ub1(*)
      real*8 vola(*),volb(*)
      real*8 ea(*),eb(*)
      real*8 taba(*),tabb(*)
      real*8 coef(nnode)
      real*8 fa(4),fb(4)
      logical conv,ok
c
c
c     iterate the BAR equation until the value stops changing, then
c     find the sums for the enthalpy at the final value
c
      eps = 0.0001d0
      lnr = log(dble(nb)/dble(na))
      cnew = cinit
      hbr = 0.0d0
      niter = -1
      nsum = 1
      conv = .false.
      do while (nsum .eq. 1)
         if (conv)  nsum = 4
         s = (cnew-cref)/rt + lnr
         ok = (ok .and. abs(s-s0).le.1.0d0)
         if (.not. ok)  return
         call bootcoef (nnode,node,wnode,s-s0,coef)
         es = exp(s)
         call bootfermi (nnode,coef,1.0d0/es,taba,ia1,ia2,adda,ua0,ua1,
     &                   vola,ea,pres,nsum,fa,ok)
         call bootfermi (nnode,coef,es,tabb,ib1,ib2,addb,ub1,ub0,
     &                   volb,eb,pres,nsum,fb,ok)
         if (.not. ok)  return
         if (.not. conv) then
            niter = niter + 1
            cold = cnew
            cnew = rt*log(fb(1)/fa(1)) + cold
            conv = (abs(cnew-cold) .lt. eps)
            if (.not.conv .and. niter.ge.maxiter)  return
         end if
      end do
c
c     find the enthalpy from the sums of both states
c
      alpha0 = fa(2) - fa(1)*(hsuma/dble(na)) + fa(3)
      alpha1 = fb(2) - fb(1)*(hsumb/dble(nb)) + fb(3)
      hbr = (alpha0-alpha1) / (fa(4)+fb(4))
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine bootblock  --  find one block of samples  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "bootblock" finds the first and last sample "lo" and "hi" of
c     block "i" when "n" samples are split into "nblk" contiguous
c     blocks of nearly equal size, where "nblk" is at most "n"
c
c     note block i ends at sample i*n/nblk, which is found in a form
c     that cannot overflow for any number of samples and blocks
c
c
      subroutine bootblock (n,nblk,i,lo,hi)
      implicit none
      integer n,nblk,i
      integer lo,hi
      integer nq
      integer*8 nr
c
c
      nq = n / nblk
      nr = mod(n,nblk)
      lo = (i-1)*nq + int((i-1)*nr/nblk) + 1
      hi = i*nq + int(i*nr/nblk)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine bootspan  --  frames within a run of samples  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "bootspan" finds the first and last frame "i1" and "i2" given by
c     samples "lo" through "hi" of a window, where "map" holds the
c     number of frames among the samples up to each one
c
c
      subroutine bootspan (lo,hi,map,i1,i2)
      implicit none
      integer lo,hi
      integer i1,i2
      integer map(*)
c
c
      i1 = 1
      if (lo .gt. 1)  i1 = map(lo-1) + 1
      i2 = i1 - 1
      if (hi .ge. lo)  i2 = map(hi)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine bootlist  --  list the frames of a trial  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "bootlist" lists the "nlist" frames of a bootstrap trial for a
c     window of "n" samples in "nblk" blocks, from the number of times
c     "ndraw" that each block was drawn whole and the first "ncut"
c     samples of block "icut"
c
c
      subroutine bootlist (n,nblk,ndraw,icut,ncut,map,nlist,list)
      implicit none
      integer i,j,k
      integer n,nblk
      integer icut,ncut
      integer lo,hi,i1,i2
      integer nlist
      integer ndraw(*)
      integer map(*)
      integer list(*)
c
c
      nlist = 0
      do k = 1, nblk
         call bootblock (n,nblk,k,lo,hi)
         call bootspan (lo,hi,map,i1,i2)
         do j = 1, ndraw(k)
            do i = i1, i2
               nlist = nlist + 1
               list(nlist) = i
            end do
         end do
         if (k .eq. icut) then
            call bootspan (lo,lo+ncut-1,map,i1,i2)
            do i = i1, i2
               nlist = nlist + 1
               list(nlist) = i
            end do
         end if
      end do
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine bootoff  --  frames in each block of samples  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "bootoff" finds the frames given by each of the "nblk" blocks of
c     the "n" samples of a window, where the frames of block k are
c     boff(k)+1 through boff(k+1)
c
c
      subroutine bootoff (n,nblk,map,boff)
      implicit none
      integer k,n,nblk
      integer lo,hi,i1,i2
      integer map(*)
      integer boff(*)
c
c
      boff(1) = 0
      do k = 1, nblk
         call bootblock (n,nblk,k,lo,hi)
         call bootspan (lo,hi,map,i1,i2)
         boff(k+1) = i2
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine bootncut  --  frames used of the cut block  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "bootncut" finds the number of frames "nfrm" given by the first
c     "ncut" samples of block "icut", or zero if no block is cut short
c
c
      subroutine bootncut (n,nblk,icut,ncut,map,nfrm)
      implicit none
      integer n,nblk
      integer icut,ncut
      integer lo,hi,i1,i2
      integer nfrm
      integer map(*)
c
c
      nfrm = 0
      if (icut .ne. 0) then
         call bootblock (n,nblk,icut,lo,hi)
         call bootspan (lo,lo+ncut-1,map,i1,i2)
         nfrm = i2 - i1 + 1
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  function barnbst  --  default number of bootstrap trials  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "barnbst" gives the default number of bootstrap trials for
c     "n" frame evaluations per trial, about 1.0d8 evaluations in
c     all, between 2000 trials, which find errors to about 1.5 percent,
c     and 10000 trials
c
c
      function barnbst (n)
      implicit none
      integer n,barnbst
c
c
      barnbst = max(2000,min(10000,nint(1.0d8/dble(max(1,n)))))
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  function barsd  --  standard deviation from running sums  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "barsd" gives the standard deviation of "n" values from their
c     sum and sum of squares, or zero for fewer than two values
c
c
      function barsd (n,s,s2)
      implicit none
      integer n
      real*8 barsd
      real*8 s,s2
      real*8 rn,ave
c
c
      barsd = 0.0d0
      if (n .ge. 2) then
         rn = dble(n)
         ave = s / rn
         barsd = sqrt(max(0.0d0,(rn/(rn-1.0d0))*(s2/rn-ave*ave)))
      end if
      return
      end
