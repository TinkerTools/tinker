c
c
c     ##############################################################
c     ##  COPYRIGHT (C) 2009 by Chuanjie Wu & Jay William Ponder  ##
c     ##  COPYRIGHT (C) 2026 by Moses Chung & Jay William Ponder  ##
c     ##                   All Rights Reserved                    ##
c     ##############################################################
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine mutate  --  set parameters for hybrid system  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "mutate" constructs the hybrid hamiltonian for a specified
c     initial state, final state and mutation parameter "lambda"
c
c     note torsional and most electrostatics terms apply "lambda"
c     by directly scaling parameters, while vdw and repulsion energy
c     terms use soft core functions from the references cited below
c
c     literature references:
c
c     T. Steinbrecher, D. L. Mobley and D. A. Case, "Nonlinear Scaling
c     Schemes for Lennard-Jones Interactions in Free Energy
c     Calculations", Journal of Chemical Physics, 127, 214108 (2007)
c
c     D. Jiao, P. A. Golubkov, T. A. Darden and P. Ren, "Calculation
c     of Protein-Ligand Binding Free Energy by Using a Polarizable
c     Potential", PNAS, 105, 6290-6295 (2008)
c
c
      subroutine mutate
      use atoms
      use bndstr
      use dlmda
      use inform
      use iounit
      use katoms
      use keys
      use mutant
      use potent
      implicit none
      integer i,j,k,ihyb
      integer it0,it1
      integer igrp
      integer next,size
      integer ntbnd
      integer, allocatable :: list(:)
      integer, allocatable :: itbnd(:,:)
      integer nleg
      integer legs(5)
      logical cvfound
      character*6 relstgname(5)
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     get the names of the staged relative legs
c
      call relstgtab (relstgname)
c
c     perform dynamic allocation of some global arrays
c
      if (allocated(imut))  deallocate (imut)
      if (allocated(type0))  deallocate (type0)
      if (allocated(class0))  deallocate (class0)
      if (allocated(type1))  deallocate (type1)
      if (allocated(class1))  deallocate (class1)
      if (allocated(mutg))  deallocate (mutg)
      if (allocated(fluxsc))  deallocate (fluxsc)
      if (allocated(pdltflx))  deallocate (pdltflx)
      allocate (imut(n))
      allocate (type0(n))
      allocate (class0(n))
      allocate (type1(n))
      allocate (class1(n))
      allocate (mutg(n))
      allocate (fluxsc(n))
      allocate (pdltflx(n))
c
c     perform dynamic allocation of some local arrays
c
      size = 40
      allocate (list(size))
      allocate (itbnd(2,nbond))
c
c     set defaults for lambda perturbation scaling values
c
      lambda = 1.0d0
      cvlambda = 1.0d0
      elambda = 1.0d0
      nnlambda = 1.0d0
      vlambda = 1.0d0
      tlambda = 1.0d0
      use_mainlmda = .false.
c
c     set defaults for lambda scaling for lambda derivatives
c
      setelambda = .false.
      setplambda = .false.
      setvlambda = .false.
      setcvlambda = .false.
      setnnlambda = .false.
      cvfound = .false.
      plambda = 1.0d0
c
c     set defaults for vdw coupling type and soft core vdw
c
      vcouple = 0
      scexp = 5.0d0
      scalphav = 0.7d0
      scexpm = 0.0d0
      scexpp = 2.0d0
c
c     set defaults for soft core Pauli repulsion
c
      scalphar = 1.0d0
      scexpr = 5.0d0
      scexprm = 3.0d0
      scexprp = 1.0d0
c
c     set defaults for soft core damped dispersion
c
      scrdsp = 2.0d0
      scexpd = 4.0d0
      scexpdq = 1.0d0
c
c     set defaults for soft core Lennard-Jones
c
      scalphalj = 0.5d0
      scexplj = 1.0d0
      scexpljm = 0.0d0
      scexpljp = 1.0d0
c
c     zero out number of hybrid atoms and mutated torsions
c
      nmut = 0
      nmutb = 0
      use_rel = .false.
      do i = 1, n
         mutg(i) = 0
         fluxsc(i) = 1.0d0
         pdltflx(i) = 0.0d0
      end do
      ntbnd = 0
      do i = 1, nbond
         itbnd(1,i) = 0
         itbnd(2,i) = 0
      end do
c
c     search keywords for free energy perturbation options
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:7) .eq. 'LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  lambda
            use_mainlmda = .true.
         else if (keyword(1:10) .eq. 'CV-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  cvlambda
            setcvlambda = .true.
         else if (keyword(1:10) .eq. 'LAMBDA-CV ') then
            cvfound = .true.
         else if (keyword(1:12) .eq. 'RESTRAIN-CV ') then
            cvfound = .true.
         else if (keyword(1:11) .eq. 'ELE-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  elambda
            setelambda = .true.
         else if (keyword(1:11) .eq. 'POL-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  plambda
            setplambda = .true.
         else if (keyword(1:11) .eq. 'VDW-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  vlambda
            setvlambda = .true.
         else if (keyword(1:10) .eq. 'NN-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  nnlambda
            setnnlambda = .true.
         else if (keyword(1:13) .eq. 'VDW-SOFTCORE ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  scalphav,scexp,
     &                                     scexpm,scexpp
         else if (keyword(1:15) .eq. 'REPEL-SOFTCORE ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  scalphar,scexpr,
     &                                     scexprm,scexprp
         else if (keyword(1:14) .eq. 'DISP-SOFTCORE ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  scrdsp,scexpd,scexpdq
         else if (keyword(1:12) .eq. 'LJ-SOFTCORE ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  scalphalj,scexplj,
     &                                     scexpljm,scexpljp
         else if (keyword(1:12) .eq. 'TORS-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  tlambda
         else if (keyword(1:15) .eq. 'VDW-ANNIHILATE ') then
            vcouple = 1
         else if (keyword(1:7) .eq. 'MUTATE ') then
            string = record(next:240)
            read (string,*,err=30,end=30)  ihyb,it0,it1
            nmut = nmut + 1
            imut(nmut) = ihyb
            mutg(ihyb) = 1
            type0(nmut) = it0
            type1(nmut) = it1
            class0(nmut) = atmcls(it0)
            class1(nmut) = atmcls(it1)
         else if (keyword(1:7).eq.'LIGAND ' .or.
     &            keyword(1:8).eq.'LIGAND1 ' .or.
     &            keyword(1:8).eq.'LIGAND2 ') then
            if (keyword(1:8) .eq. 'LIGAND2 ') then
               igrp = 2
            else
               igrp = 1
            end if
            do k = 1, size
               list(k) = 0
            end do
            string = record(next:240)
            read (string,*,err=10,end=10)  (list(k),k=1,size)
   10       continue
            k = 1
            do while (list(k) .ne. 0)
               if (list(k).gt.0 .and. list(k).le.n) then
                  j = list(k)
                  call setligand (j,igrp)
                  k = k + 1
               else
                  do j = max(1,abs(list(k))), min(n,abs(list(k+1)))
                     call setligand (j,igrp)
                  end do
                  k = k + 2
               end if
            end do
         else if (keyword(1:15) .eq. 'ROTATABLE-BOND ') then
            do k = 1, size
               list(k) = 0
            end do
            string = record(next:240)
            read (string,*,err=20,end=20)  (list(k),k=1,size)
   20       continue
            k = 1
            do while (list(k) .ne. 0)
               ntbnd = ntbnd + 1
               itbnd(1,ntbnd) = list(k)
               itbnd(2,ntbnd) = list(k+1)
               k = k + 2
            end do
         end if
   30    continue
      end do
c
c     set the class of the van der Waals type pairs between groups
c
      call grppcls
c
c     keep the main lambda and the sublambdas within the physical
c     lambda range
c
      lambda = min(1.0d0,max(0.0d0,lambda))
      elambda = min(1.0d0,max(0.0d0,elambda))
      plambda = min(1.0d0,max(0.0d0,plambda))
      vlambda = min(1.0d0,max(0.0d0,vlambda))
      cvlambda = min(1.0d0,max(0.0d0,cvlambda))
      nnlambda = min(1.0d0,max(0.0d0,nnlambda))
c
c     set plambda to elambda if no values given
c
      if (.not. setplambda)  plambda = elambda
c
c     turn off hybrid potentials if no sites are mutated
c
      use_mutate = .true.
      if (nmut .eq. 0)  use_mutate = .false.
c
c     turn off the collective variable restraint if no RESTRAIN-CV
c     line, or its deprecated alias LAMBDA-CV, restrains a collective
c     variable; only Tinker9 evaluates the restraint, so the flag is
c     set here for it
c
      if (.not. cvfound)  use_colvar = .false.
c
c     set the options for each flavor of the lambda calculation
c
      call mutate_dlmda
      call mutate_ost
      call mutate_abf
      call mutate_meta
      call mutate_window
      call mutate_ti
      call mutate_fep
      call mutate_check
c
c     map the active main lambda and install its dependent parameters
c
      call refreshsublmda
c
c     scale electrostatic parameter values based on lambda
c
      if (.not.use_rel .and.
     &    elambda.ge.0.0d0 .and. elambda.lt.1.0d0) then
         call altelec
      end if
c
c     scale torsional parameter values based on lambda
c
      if (.not.use_rel .and.
     &    tlambda.ge.0.0d0 .and. tlambda.lt.1.0d0) then
         if (ntbnd .ne. 0)  call alttors (ntbnd,itbnd)
      end if
c
c     scale implicit solvation parameter values based on lambda
c
      if (.not.use_rel .and.
     &    elambda.ge.0.0d0 .and. elambda.lt.1.0d0) then
         call altsolv
      end if
c
c     write status of current hybrid potential lambda values
c
      if (use_mutate .and. .not.silent) then
         write (iout,40)
   40    format (/,' Free Energy Perturbation Parameters :')
         write (iout,50)  nmut,vlambda,elambda,plambda,tlambda
   50    format (/,' Number of FEP Hybrid Atoms',9x,i8,
     &           /,' van der Waals Lambda Value',9x,f8.3,
     &           /,' Electrostatics Lambda Value',8x,f8.3,
     &           /,' Polarization Lambda Value',10x,f8.3,
     &           /,' Torsion Angle Lambda Value',9x,f8.3)
c
c     the neural network lambda is reported only for a system that
c     names neural network terms, which only Tinker9 evaluates
c
         if (use_nn) then
            write (iout,55)  nnlambda
   55       format (' Neural Network Lambda Value',8x,f8.3)
         end if
c
c     report the mode chosen along each axis of the calculation
c
         if (use_rel) then
            write (iout,60)
   60       format (/,' Free Energy Mode',12x,'Staged Relative')
c
c     list the declared legs by their lower bound, a charge leg first
c     where a neural network leg starts with it
c
            nleg = 0
            do j = 1, 5
               if (use_relstg(j)) then
                  nleg = nleg + 1
                  legs(nleg) = j
                  do k = nleg, 2, -1
                     i = legs(k)
                     if (relstglo(i) .lt. relstglo(legs(k-1))) then
                        legs(k) = legs(k-1)
                        legs(k-1) = i
                     end if
                  end do
               end if
            end do
            do j = 1, nleg
               i = legs(j)
               if (i .le. 3) then
                  write (iout,70)  relstgname(i)(1:4),relstglo(i),
     &                             relstghi(i)
   70             format (' Staged Leg ',a4,' Range',6x,2f8.3)
               else
                  write (iout,75)  relstgname(i),relstglo(i),relstghi(i)
   75             format (' Staged Leg ',a6,' Range',4x,2f8.3)
               end if
            end do
         else
            write (iout,80)
   80       format (/,' Free Energy Mode',19x,'Absolute')
         end if
         if (use_ost) then
            write (iout,90)
   90       format (' Sampling Mode',27x,'OST')
         else if (use_meta) then
            write (iout,100)
  100       format (' Sampling Mode',18x,'Metadynamics')
         else if (use_ti) then
            write (iout,110)
  110       format (' Sampling Mode',28x,'TI')
         else if (use_abf) then
            write (iout,115)
  115       format (' Sampling Mode',27x,'ABF')
         else if (use_fep) then
            write (iout,117)
  117       format (' Sampling Mode',27x,'FEP')
         else
            write (iout,120)
  120       format (' Sampling Mode',18x,'Fixed Lambda')
         end if
         if ((use_ost .or. use_abf) .and. .not.use_lmdahold) then
            write (iout,140)
  140       format (' Lambda Sampling',22x,'Moving')
         end if
         if (use_ost .or. use_abf) then
            if (use_lmdalast) then
               write (iout,142)
  142          format (' Interval Record',24x,'Last')
            else
               write (iout,144)
  144          format (' Interval Record',21x,'Average')
            end if
         end if
         if (use_epdt) then
            write (iout,150)
  150       format (' Polarization Topology',18x,'Dual')
         else
            write (iout,160)
  160       format (' Polarization Topology',16x,'Single')
         end if
         if (use_mainlmda) then
            write (iout,190)  lambda
  190       format (' Main Lambda Value',18x,f8.3)
         end if
         if (use_rel) then
            write (iout,200)  nmut-nmutb,nmutb
  200       format (/,' Relative Dual Topology Active :',
     &              /,' Number of Ligand1 Atoms',12x,i8,
     &              /,' Number of Ligand2 Atoms',12x,i8)
         end if
      end if
c
c     perform deallocation of some local arrays
c
      deallocate (list)
      deallocate (itbnd)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine mutate_dlmda  --  lambda derivative settings  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "mutate_dlmda" sets the options governing the lambda derivative,
c     which method drives the main lambda, the dual topology end state
c     treatment and the mapping from the main lambda to the individual
c     electrostatic, polarization and van der Waals sublambdas
c
c
      subroutine mutate_dlmda
      use atoms
      use bndstr
      use charge
      use chgpen
      use dipole
      use dlmda
      use expol
      use iounit
      use keys
      use mplpot
      use mpole
      use mutant
      use polar
      use polpot
      use potent
      implicit none
      integer i,j,k
      integer next
      integer lmdanbin
      integer keepn
      integer trimtext
      real*8 temp
      real*8 fillr
      real*8 dropf
      real*8 lo,hi
      logical setintv
      character*6 relstgname(5)
      character*8 legword
      character*8 propword
      character*8 recword
      character*8 sampword
      character*8 fillword
      character*20 dropword
      character*20 keepword
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     get the names of the staged relative legs
c
      call relstgtab (relstgname)
c
c     flag for use of lambda derivative
c
      use_abf = .false.
      use_abfdyn = .false.
      use_cvlmdamap = .false.
      use_d2lmda = .false.
      use_dlmda = .false.
      use_elmdamap = .false.
      use_epdt = .false.
      use_fep = .false.
      use_lmdadrop = .false.
      use_lmdafill = .true.
      use_lmdahold = .false.
      use_lmdakeep = .false.
      use_lmdalast = .true.
      use_lmdamc = .false.
      use_meta = .false.
      use_metadyn = .false.
      use_nnlmdamap = .false.
      use_ost = .false.
      use_ostdyn = .false.
      use_prst = .false.
      use_plmdamap = .false.
      use_ti = .false.
      use_vlmdamap = .false.
c
c     set defaults describing the flavor of the lambda calculation
c
      lmdasampmode = 'NONE'
c
c     set defaults for dual topology
c
      epdtexp = 1
c
c     set defaults for the staged relative free energy schedule
c
      relstage = 'VDWM'
      do i = 1, 5
         use_relstg(i) = .false.
         relstglo(i) = 0.0d0
         relstghi(i) = 1.0d0
      end do
c
c     set default mapping from main lambda to sublambda
c
      qntcvlmda1 = 1.0d0
      qntcvlmda0 = 0.0d0
      qntelmda1 = 1.0d0
      qntelmda0 = 0.0d0
      qntnnlmda1 = 1.0d0
      qntnnlmda0 = 0.0d0
      qntplmda1 = 1.0d0
      qntplmda0 = 0.0d0
      qntvlmda1 = 1.0d0
      qntvlmda0 = 0.0d0
      cvlmdamap = 'QNT'
      elmdamap = 'QNT'
      nnlmdamap = 'QNT'
      plmdamap = 'QNT'
      vlmdamap = 'QNT'
      cvlmdaexp = 1
      elmdaexp = 1
      nnlmdaexp = 1
      plmdaexp = 1
      vlmdaexp = 1
      cvlmdainvn = 4
      elmdainvn = 4
      nnlmdainvn = 4
      plmdainvn = 4
      vlmdainvn = 4
      cvlmdainveps = 0.3d0
      elmdainveps = 0.3d0
      nnlmdainveps = 0.3d0
      plmdainveps = 0.3d0
      vlmdainveps = 0.3d0
      cvlmdaapmn = 12
      elmdaapmn = 12
      nnlmdaapmn = 12
      plmdaapmn = 12
      vlmdaapmn = 12
      cvlmdaapmrho = 4.0d0
      elmdaapmrho = 4.0d0
      nnlmdaapmrho = 4.0d0
      plmdaapmrho = 4.0d0
      vlmdaapmrho = 4.0d0
c
c     a sublambda not driven by the main lambda has an identity chain
c
      dcvldlmda = 1.0d0
      deldlmda = 1.0d0
      dnnldlmda = 1.0d0
      dpldlmda = 1.0d0
      dvldlmda = 1.0d0
      d2cvldlmda2 = 0.0d0
      d2eldlmda2 = 0.0d0
      d2nnldlmda2 = 0.0d0
      d2pldlmda2 = 0.0d0
      d2vldlmda2 = 0.0d0
c
c     the lambda derivative is undefined until a gradient is taken
c
      dedl = 0.0d0
      d2edl2 = 0.0d0
c
c     set default lambda sample interval and its phase ratios
c
      setintv = .false.
      lmdastep = 0
      lmdaintv = 10
      lmdaparatio = 0.3d0
      lmdapbratio = 0.3d0
      nlmdasave = 0
c
c     set defaults for the lambda particle propagation
c
      lmdaavg = 0.0d0
      lmdastd = 0.0d0
      dedlavg = 0.0d0
      dedlstd = 0.0d0
      deffdl = 0.0d0
      lmdavtheta = 0.0d0
      lmdamass = 0.06d0
      lmdafric = 1000.0d0
      lmdadt = 0.002d0
      lmdakelvin = 0.0d0
c
c     set defaults for the Monte Carlo lambda trial moves
c
      lmdamctrial = 10
      lmdamcmove = 0.02d0
      nlmdamctry = 0
      nlmdamcacc = 0
c
c     set default lambda bins and lambda bias free energy
c
      nlmda = 201
      lmdaddgdl = 0.0d0
      lmdadeltag = 0.0d0
c
c     fill unsampled bins of the bias within a lambda reach of 0.1
c
      lmdafillr = 0.1d0
c
c     keep every sample in the bias, where LAMBDA-BIASDROP without a
c     fraction drops the first half of the run, and LAMBDA-BIASKEEPN
c     without a count keeps the last 50000 samples
c
      lmdadropf = 0.5d0
      lmdakeepn = 50000
c
c     set default convergence gate for accepting interval samples
c
      use_lmdacv = .false.
      lmdacvstd = 50.0d0
      lmdacvrat = 0.5d0
c
c     search keywords for lambda derivative options
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:13) .eq. 'LAMBDA-DERIV ') then
            use_dlmda = .true.
         else if (keyword(1:14) .eq. 'LAMBDA-DERIV2 ') then
            use_dlmda = .true.
            use_d2lmda = .true.
         else if (keyword(1:12) .eq. 'LAMBDA-MODE ') then
            call getword (record,lmdasampmode,next)
            call upcase (lmdasampmode)
         else if (keyword(1:16) .eq. 'LAMBDA-INTERVAL ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdaintv
            setintv = .true.
         else if (keyword(1:15) .eq. 'LAMBDA-EQRATIO ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdaparatio,lmdapbratio
         else if (keyword(1:10) .eq. 'LAMBDA-DT ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdadt
         else if (keyword(1:12) .eq. 'LAMBDA-MASS ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdamass
         else if (keyword(1:16) .eq. 'LAMBDA-FRICTION ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdafric
         else if (keyword(1:19) .eq. 'LAMBDA-TEMPERATURE ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdakelvin
         else if (keyword(1:17) .eq. 'LAMBDA-PROPAGATE ') then
            call getword (record,propword,next)
            call upcase (propword)
            if (propword .eq. 'MC') then
               use_lmdamc = .true.
            else if (propword .eq. 'LANGEVIN') then
               use_lmdamc = .false.
            else
               write (iout,3)
    3          format (/,' MUTATE_DLMDA  --  LAMBDA-PROPAGATE takes',
     &                    ' either LANGEVIN or MC')
               call fatal
            end if
         else if (keyword(1:14) .eq. 'LAMBDA-SAMPLE ') then
            call getword (record,sampword,next)
            call upcase (sampword)
            if (sampword .eq. 'HELD') then
               use_lmdahold = .true.
            else if (sampword .eq. 'MOVING') then
               use_lmdahold = .false.
            else
               write (iout,4)
    4          format (/,' MUTATE_DLMDA  --  LAMBDA-SAMPLE takes',
     &                    ' either HELD or MOVING')
               call fatal
            end if
         else if (keyword(1:14) .eq. 'LAMBDA-RECORD ') then
            call getword (record,recword,next)
            call upcase (recword)
            if (recword .eq. 'LAST') then
               use_lmdalast = .true.
            else if (recword .eq. 'AVERAGE') then
               use_lmdalast = .false.
            else
               write (iout,6)
    6          format (/,' MUTATE_DLMDA  --  LAMBDA-RECORD takes',
     &                    ' either LAST or AVERAGE')
               call fatal
            end if
         else if (keyword(1:16) .eq. 'LAMBDA-BIASFILL ') then
            use_lmdafill = .true.
            lmdafillr = 0.1d0
            string = record(next:240)
            read (string,*,err=8,end=8)  fillr
            lmdafillr = fillr
            goto 9
    8       continue
            call getword (record,fillword,next)
            call upcase (fillword)
            if (fillword .eq. 'NONE')  use_lmdafill = .false.
    9       continue
         else if (keyword(1:16) .eq. 'LAMBDA-BIASDROP ') then
            use_lmdadrop = .true.
            lmdadropf = 0.5d0
            string = record(next:240)
            read (string,*,err=15,end=15)  dropf
            lmdadropf = dropf
            goto 16
   15       continue
            call gettext (record,dropword,next)
            call upcase (dropword)
            if (dropword .eq. 'NONE') then
               use_lmdadrop = .false.
            else if (dropword .ne. ' ') then
               write (iout,18)  dropword(1:trimtext(dropword))
   18          format (/,' MUTATE_DLMDA  --  Unknown LAMBDA-BIASDROP',
     &                    ' Modifier ',a)
               call fatal
            end if
   16       continue
         else if (keyword(1:17) .eq. 'LAMBDA-BIASKEEPN ') then
            use_lmdakeep = .true.
            lmdakeepn = 50000
            string = record(next:240)
            read (string,*,err=21,end=21)  keepn
            lmdakeepn = keepn
            goto 22
   21       continue
            call gettext (record,keepword,next)
            call upcase (keepword)
            if (keepword .eq. 'NONE') then
               use_lmdakeep = .false.
            else if (keepword .ne. ' ') then
               write (iout,23)  keepword(1:trimtext(keepword))
   23          format (/,' MUTATE_DLMDA  --  Unknown LAMBDA-BIASKEEPN',
     &                    ' Modifier ',a)
               call fatal
            end if
   22       continue
         else if (keyword(1:16) .eq. 'LAMBDA-MC-TRIAL ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdamctrial
         else if (keyword(1:15) .eq. 'LAMBDA-MC-MOVE ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdamcmove
         else if (keyword(1:12) .eq. 'LAMBDA-NBIN ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  nlmda
         else if (keyword(1:15) .eq. 'LAMBDA-CONVCRI ') then
            use_lmdacv = .true.
            string = record(next:240)
            read (string,*,err=10,end=10)  lmdacvstd,lmdacvrat
         else if (keyword(1:13) .eq. 'POL-DUALTOPO ') then
            use_epdt = .true.
         else if (keyword(1:17) .eq. 'POL-DUALTOPO-EXP ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  epdtexp
         else if (keyword(1:14) .eq. 'CV-LMDA-RANGE ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  qntcvlmda0, qntcvlmda1
         else if (keyword(1:12) .eq. 'CV-LMDA-MAP ') then
            use_cvlmdamap = .true.
            call getword (record,cvlmdamap,next)
            call upcase (cvlmdamap)
         else if (keyword(1:12) .eq. 'CV-LMDA-EXP ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  cvlmdaexp
         else if (keyword(1:14) .eq. 'CV-LMDA-INV-N ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  cvlmdainvn
         else if (keyword(1:16) .eq. 'CV-LMDA-INV-EPS ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  cvlmdainveps
         else if (keyword(1:15) .eq. 'ELE-LMDA-RANGE ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  qntelmda0, qntelmda1
         else if (keyword(1:15) .eq. 'POL-LMDA-RANGE ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  qntplmda0, qntplmda1
         else if (keyword(1:15) .eq. 'VDW-LMDA-RANGE ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  qntvlmda0, qntvlmda1
         else if (keyword(1:13) .eq. 'ELE-LMDA-MAP ') then
            use_elmdamap = .true.
            call getword (record,elmdamap,next)
            call upcase (elmdamap)
         else if (keyword(1:13) .eq. 'POL-LMDA-MAP ') then
            use_plmdamap = .true.
            call getword (record,plmdamap,next)
            call upcase (plmdamap)
         else if (keyword(1:13) .eq. 'VDW-LMDA-MAP ') then
            use_vlmdamap = .true.
            call getword (record,vlmdamap,next)
            call upcase (vlmdamap)
         else if (keyword(1:13) .eq. 'ELE-LMDA-EXP ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  elmdaexp
         else if (keyword(1:13) .eq. 'POL-LMDA-EXP ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  plmdaexp
         else if (keyword(1:13) .eq. 'VDW-LMDA-EXP ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  vlmdaexp
         else if (keyword(1:15) .eq. 'ELE-LMDA-INV-N ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  elmdainvn
         else if (keyword(1:15) .eq. 'POL-LMDA-INV-N ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  plmdainvn
         else if (keyword(1:15) .eq. 'VDW-LMDA-INV-N ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  vlmdainvn
         else if (keyword(1:17) .eq. 'ELE-LMDA-INV-EPS ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  elmdainveps
         else if (keyword(1:17) .eq. 'POL-LMDA-INV-EPS ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  plmdainveps
         else if (keyword(1:17) .eq. 'VDW-LMDA-INV-EPS ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  vlmdainveps
         else if (keyword(1:14) .eq. 'NN-LMDA-RANGE ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  qntnnlmda0, qntnnlmda1
         else if (keyword(1:12) .eq. 'NN-LMDA-MAP ') then
            use_nnlmdamap = .true.
            call getword (record,nnlmdamap,next)
            call upcase (nnlmdamap)
         else if (keyword(1:12) .eq. 'NN-LMDA-EXP ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  nnlmdaexp
         else if (keyword(1:14) .eq. 'NN-LMDA-INV-N ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  nnlmdainvn
         else if (keyword(1:16) .eq. 'NN-LMDA-INV-EPS ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  nnlmdainveps
         else if (keyword(1:10) .eq. 'REL-STAGE ') then
            use_rel = .true.
            use_mainlmda = .true.
            call getword (record,legword,next)
            call upcase (legword)
            k = 0
            do j = 1, 5
               if (legword .eq. relstgname(j))  k = j
            end do
            if (k .eq. 0) then
               write (iout,2)
    2          format (/,' MUTATE_DLMDA  --  REL-STAGE requires the',
     &                    ' leg to be named; use LIG2 to discharge',
     &                    ' ligand 2, VDWM to morph van der Waals,',
     &                    ' LIG1 to charge ligand 1, or LIGNN2 and',
     &                    ' LIGNN1 to remove and restore the neural',
     &                    ' network coupling of ligand 2 and ligand 1')
               call fatal
            end if
c
c     a leg spans the whole main lambda unless it names both bounds
c
            use_relstg(k) = .true.
            relstglo(k) = 0.0d0
            relstghi(k) = 1.0d0
            string = record(next:240)
            read (string,*,err=5,end=5)  lo,hi
            relstglo(k) = lo
            relstghi(k) = hi
            goto 10
    5       continue
            read (string,*,err=10,end=10)  lo
            write (iout,7)
    7       format (/,' MUTATE_DLMDA  --  REL-STAGE takes both bounds',
     &                 ' of the main lambda range of a leg, or neither')
            call fatal
         end if
   10    continue
      end do
c
c     a held lambda needs a longer default interval, so that it has
c     time to equilibrate before the average is taken
c
      if (use_lmdahold .and. .not.setintv)  lmdaintv = 100
c
c     keep an odd lambda grid and define the lambda bin width
c
      nlmda = lmdanbin(nlmda)
      wlmda = 1.0d0 / dble(nlmda-1)
      wlmda2 = 0.5d0 * wlmda
c
c     keep the convergence tolerances nonnegative
c
      lmdacvstd = abs(lmdacvstd)
      lmdacvrat = abs(lmdacvrat)
c
c     keep the reach of the bias fill nonnegative
c
      lmdafillr = abs(lmdafillr)
c
c     keep the dropped fraction of the run nonnegative, where zero
c     keeps every sample, and a whole run, which would leave no data,
c     or a fraction that is not a number stops the calculation
c
      lmdadropf = abs(lmdadropf)
      if (lmdadropf .eq. 0.0d0)  use_lmdadrop = .false.
      if (use_lmdadrop .and. .not.(lmdadropf.lt.1.0d0)) then
         write (iout,17)  lmdadropf
   17    format (/,' MUTATE_DLMDA  --  LAMBDA-BIASDROP Fraction',f8.3,
     &              ' Must be Less Than One')
         call fatal
      end if
c
c     the most recent samples kept in the bias must include at least
c     the newest one
c
      if (use_lmdakeep .and. lmdakeepn.lt.1) then
         write (iout,24)  lmdakeepn
   24    format (/,' MUTATE_DLMDA  --  LAMBDA-BIASKEEPN Count',i12,
     &              ' Must be at Least One')
         call fatal
      end if
c
c     keep the lambda particle temperature nonnegative, where zero
c     leaves it to follow the bath temperature once that is known
c
      lmdakelvin = abs(lmdakelvin)
c
c     keep the sample interval and its phase ratios in range; the
c     interval is split into phases once the sampling mode is known
c
      if (lmdaintv .lt. 1)  lmdaintv = 1
      if (lmdaparatio .lt. 0.0d0)  lmdaparatio = 0.0d0
      if (lmdapbratio .lt. 0.0d0)  lmdapbratio = 0.0d0
c
c     keep the Monte Carlo lambda move within a single reflection
c
      if (lmdamctrial .lt. 1)  lmdamctrial = 1
      lmdamcmove = min(1.0d0,abs(lmdamcmove))
c
c     get and validate the theta map of the lambda particle
c
      call lmdathkey
c
c     start the lambda particle from the current main lambda
c
      call lmdathetainv (lambda,lmdatheta)
c
c     the lambda sampling mode sets its method flag, and every
c     sampling method moves a main lambda by its derivative
c
      if (lmdasampmode .eq. 'OST')  use_ost = .true.
      if (lmdasampmode .eq. 'META')  use_meta = .true.
      if (lmdasampmode .eq. 'TI')  use_ti = .true.
      if (lmdasampmode .eq. 'ABF')  use_abf = .true.
      if (lmdasampmode .eq. 'FEP')  use_fep = .true.
      if (use_ost .or. use_meta .or. use_ti .or. use_abf) then
         use_dlmda = .true.
         use_mainlmda = .true.
      end if
c
c     a held ost and abf sample interval must keep a propagation
c     phase, an equilibration phase and samples to average at the
c     fixed lambda, so equilibration ratios that leave too few samples
c     or an interval too short for all three phases are reset to
c     defaults; a moving interval only needs one step, and averages
c     every step of it; this is settled before the ost and abf setup
c     sizes the interval sample arrays
c
      if ((use_ost .or. use_abf) .and. use_lmdahold) then
         if (lmdaparatio+lmdapbratio .ge. 0.9d0) then
            write (iout,12)  lmdaparatio,lmdapbratio
   12       format (/,' MUTATE_DLMDA  --  Warning, LAMBDA-EQRATIO',
     &                 2f8.3,' Leaves Too Few Samples;',
     &              /,' Reset to the Defaults of 0.3 and 0.3')
            lmdaparatio = 0.3d0
            lmdapbratio = 0.3d0
         end if
         if (lmdaintv .lt. 3) then
            write (iout,13)  lmdaintv
   13       format (/,' MUTATE_DLMDA  --  Warning, LAMBDA-INTERVAL',
     &                 i6,' is Too Short for LAMBDA-SAMPLE HELD;',
     &              /,' Reset to the Default of 100 Steps')
            lmdaintv = 100
         end if
      end if
      if ((use_ost .or. use_abf) .and. .not.use_lmdahold) then
         if (use_lmdacv .and. lmdaintv.lt.2) then
            write (iout,14)
   14       format (/,' MUTATE_DLMDA  --  Warning, LAMBDA-CONVCRI',
     &                 ' Accepts Every Sample of a One-Step',
     &              /,' LAMBDA-INTERVAL, Whose Deviation is Zero')
         end if
      end if
c
c     split the sample interval into its propagation, equilibration
c     and averaging phases
c
      call setlmdaphase
c
c     free energy perturbation moves a main lambda from window to
c     window, but makes no use of the lambda derivative
c
      if (use_fep)  use_mainlmda = .true.
c
c     only orthogonal space tempering consumes the second, force and
c     virial lambda derivatives, which LAMBDA-DERIV2 also asks for
c
      if (use_ost)  use_d2lmda = .true.
c
c     a main lambda drives sublambdas that name a map
c
      if (use_mainlmda .and. use_rel) then
c
c     the staged relative schedule maps every sublambda itself,
c     but for the collective variable one, which follows its own map
c     or is held; van der Waals is always set by the schedule, while
c     the electrostatic and neural network couplings are set by it
c     when the run has the morph or a leg of the term, and are held at
c     their own values otherwise, with polarization following the
c     electrostatic coupling; the morph sets the neural network
c     coupling only for a system with neural network terms coupled to
c     lambda, as for the default map
c
         use_elmdamap = (use_relstg(1) .or. use_relstg(2) .or.
     &                   use_relstg(3))
         use_plmdamap = use_elmdamap
         use_vlmdamap = .true.
         use_nnlmdamap = (use_relstg(4) .or. use_relstg(5) .or.
     &                    (use_relstg(2) .and. use_nn))
         if (.not. use_elmdamap)  deldlmda = 0.0d0
         if (.not. use_plmdamap)  dpldlmda = 0.0d0
         if (.not. use_vlmdamap)  dvldlmda = 0.0d0
         if (.not. use_cvlmdamap)  dcvldlmda = 0.0d0
         if (.not. use_nnlmdamap)  dnnldlmda = 0.0d0
      else if (use_mainlmda) then
         if (.not. (use_elmdamap .or. use_plmdamap .or.
     &              use_vlmdamap .or. use_cvlmdamap .or.
     &              use_nnlmdamap)) then
            if (use_dlmda) then
               write (iout,20)
   20          format (/,' MUTATE_DLMDA  --  A Lambda Derivative',
     &                    ' requires an explicit map for each driven',
     &                    ' sublambda; add the ELE-LMDA-MAP,',
     &                    ' POL-LMDA-MAP, VDW-LMDA-MAP, CV-LMDA-MAP or',
     &                    ' NN-LMDA-MAP keywords')
               call fatal
            end if
            if (use_fep) then
               write (iout,25)
   25          format (/,' MUTATE_DLMDA  --  Free Energy Perturbation',
     &                    ' requires an explicit map for each driven',
     &                    ' sublambda; add the ELE-LMDA-MAP,',
     &                    ' POL-LMDA-MAP, VDW-LMDA-MAP, CV-LMDA-MAP or',
     &                    ' NN-LMDA-MAP keywords')
               call fatal
            end if
            use_elmdamap = .true.
            use_plmdamap = .true.
            use_vlmdamap = .true.
            use_cvlmdamap = .true.
            use_nnlmdamap = use_nn
            elmdamap = 'EXP'
            plmdamap = 'EXP'
            vlmdamap = 'EXP'
            cvlmdamap = 'EXP'
            if (use_nn)  nnlmdamap = 'EXP'
         end if
c
c     a sublambda the main lambda does not drive is held at its value
c     and leaves the chain rule
c
         if (.not. use_elmdamap)  deldlmda = 0.0d0
         if (.not. use_plmdamap)  dpldlmda = 0.0d0
         if (.not. use_vlmdamap)  dvldlmda = 0.0d0
         if (.not. use_cvlmdamap)  dcvldlmda = 0.0d0
         if (.not. use_nnlmdamap)  dnnldlmda = 0.0d0
      end if
c
c     set the terms that carry a lambda derivative
c
      call setdlmdaterms
c
c     second, force and virial lambda derivatives of polarization
c     need the dual topology path; the first alone uses one state
c
      if (use_d2lmda .and. use_pdlmda)  use_epdt = .true.
c
c     validate mapping schemes from main lambda to sublambdas
c
      if (elmdamap.ne.'QNT' .and. elmdamap.ne.'EXP'
     &       .and. elmdamap.ne.'INV'
     &       .and. elmdamap.ne.'APM') then
         elmdamap = 'QNT'
      end if
      if (plmdamap.ne.'QNT' .and. plmdamap.ne.'EXP'
     &       .and. plmdamap.ne.'INV'
     &       .and. plmdamap.ne.'APM') then
         plmdamap = 'QNT'
      end if
      if (vlmdamap.ne.'QNT' .and. vlmdamap.ne.'EXP'
     &       .and. vlmdamap.ne.'INV'
     &       .and. vlmdamap.ne.'APM') then
         vlmdamap = 'QNT'
      end if
      if (cvlmdamap.ne.'QNT' .and. cvlmdamap.ne.'EXP'
     &       .and. cvlmdamap.ne.'INV'
     &       .and. cvlmdamap.ne.'APM') then
         cvlmdamap = 'QNT'
      end if
      if (nnlmdamap.ne.'QNT' .and. nnlmdamap.ne.'EXP'
     &       .and. nnlmdamap.ne.'INV'
     &       .and. nnlmdamap.ne.'APM') then
         nnlmdamap = 'QNT'
      end if
      if (epdtexp .lt. 1)  epdtexp = 1
      if (elmdaexp .lt. 1)  elmdaexp = 1
      if (plmdaexp .lt. 1)  plmdaexp = 1
      if (vlmdaexp .lt. 1)  vlmdaexp = 1
      if (cvlmdaexp .lt. 1)  cvlmdaexp = 1
      if (nnlmdaexp .lt. 1)  nnlmdaexp = 1
      if (elmdainvn .lt. 1)  elmdainvn = 1
      if (plmdainvn .lt. 1)  plmdainvn = 1
      if (vlmdainvn .lt. 1)  vlmdainvn = 1
      if (cvlmdainvn .lt. 1)  cvlmdainvn = 1
      if (nnlmdainvn .lt. 1)  nnlmdainvn = 1
      if (elmdainveps .lt. 0.0d0)  elmdainveps = -elmdainveps
      if (plmdainveps .lt. 0.0d0)  plmdainveps = -plmdainveps
      if (vlmdainveps .lt. 0.0d0)  vlmdainveps = -vlmdainveps
      if (cvlmdainveps .lt. 0.0d0)  cvlmdainveps = -cvlmdainveps
      if (nnlmdainveps .lt. 0.0d0)  nnlmdainveps = -nnlmdainveps
      if (elmdaapmn .lt. 2)  elmdaapmn = 2
      if (plmdaapmn .lt. 2)  plmdaapmn = 2
      if (vlmdaapmn .lt. 2)  vlmdaapmn = 2
      if (cvlmdaapmn .lt. 2)  cvlmdaapmn = 2
      if (nnlmdaapmn .lt. 2)  nnlmdaapmn = 2
      if (elmdaapmrho .lt. 1.0d0)  elmdaapmrho = 1.0d0
      if (plmdaapmrho .lt. 1.0d0)  plmdaapmrho = 1.0d0
      if (vlmdaapmrho .lt. 1.0d0)  vlmdaapmrho = 1.0d0
      if (cvlmdaapmrho .lt. 1.0d0)  cvlmdaapmrho = 1.0d0
      if (nnlmdaapmrho .lt. 1.0d0)  nnlmdaapmrho = 1.0d0
      elmdaapmrho = min(elmdaapmrho,dble(elmdaapmn)-0.001d0)
      plmdaapmrho = min(plmdaapmrho,dble(plmdaapmn)-0.001d0)
      vlmdaapmrho = min(vlmdaapmrho,dble(vlmdaapmn)-0.001d0)
      cvlmdaapmrho = min(cvlmdaapmrho,dble(cvlmdaapmn)-0.001d0)
      nnlmdaapmrho = min(nnlmdaapmrho,dble(nnlmdaapmn)-0.001d0)
c
c     check sublambda intervals are in [0,1] and ordered
c
      if (qntelmda0 .lt. 0.0d0)  qntelmda0 = 0.0d0
      if (qntelmda1 .lt. 0.0d0)  qntelmda1 = 0.0d0
      if (qntplmda0 .lt. 0.0d0)  qntplmda0 = 0.0d0
      if (qntplmda1 .lt. 0.0d0)  qntplmda1 = 0.0d0
      if (qntvlmda0 .lt. 0.0d0)  qntvlmda0 = 0.0d0
      if (qntvlmda1 .lt. 0.0d0)  qntvlmda1 = 0.0d0
      if (qntcvlmda0 .lt. 0.0d0)  qntcvlmda0 = 0.0d0
      if (qntcvlmda1 .lt. 0.0d0)  qntcvlmda1 = 0.0d0
      if (qntnnlmda0 .lt. 0.0d0)  qntnnlmda0 = 0.0d0
      if (qntnnlmda1 .lt. 0.0d0)  qntnnlmda1 = 0.0d0
      if (qntelmda0 .gt. 1.0d0)  qntelmda0 = 1.0d0
      if (qntelmda1 .gt. 1.0d0)  qntelmda1 = 1.0d0
      if (qntplmda0 .gt. 1.0d0)  qntplmda0 = 1.0d0
      if (qntplmda1 .gt. 1.0d0)  qntplmda1 = 1.0d0
      if (qntvlmda0 .gt. 1.0d0)  qntvlmda0 = 1.0d0
      if (qntvlmda1 .gt. 1.0d0)  qntvlmda1 = 1.0d0
      if (qntcvlmda0 .gt. 1.0d0)  qntcvlmda0 = 1.0d0
      if (qntcvlmda1 .gt. 1.0d0)  qntcvlmda1 = 1.0d0
      if (qntnnlmda0 .gt. 1.0d0)  qntnnlmda0 = 1.0d0
      if (qntnnlmda1 .gt. 1.0d0)  qntnnlmda1 = 1.0d0
      if (qntelmda1 .lt. qntelmda0) then
         temp = qntelmda0
         qntelmda0 = qntelmda1
         qntelmda1 = temp
      end if
      if (qntplmda1 .lt. qntplmda0) then
         temp = qntplmda0
         qntplmda0 = qntplmda1
         qntplmda1 = temp
      end if
      if (qntvlmda1 .lt. qntvlmda0) then
         temp = qntvlmda0
         qntvlmda0 = qntvlmda1
         qntvlmda1 = temp
      end if
      if (qntcvlmda1 .lt. qntcvlmda0) then
         temp = qntcvlmda0
         qntcvlmda0 = qntcvlmda1
         qntcvlmda1 = temp
      end if
      if (qntnnlmda1 .lt. qntnnlmda0) then
         temp = qntnnlmda0
         qntnnlmda0 = qntnnlmda1
         qntnnlmda1 = temp
      end if
c
c     single topology evaluates polarization from one parameter state
c     at plambda, independently of the electrostatic lambda state
c
      use_prst = (use_mutate .and. .not.use_epdt .and. use_polar)
c
c     perform dynamic allocation of some global arrays
c
      if (allocated(pchgorig))  deallocate (pchgorig)
      if (allocated(bdplorig))  deallocate (bdplorig)
      if (allocated(poleorig))  deallocate (poleorig)
      if (allocated(pcoreorig))  deallocate (pcoreorig)
      if (allocated(pvalorig))  deallocate (pvalorig)
      if (allocated(polarityorig))  deallocate (polarityorig)
      if (allocated(douindorig))  deallocate (douindorig)
      if (allocated(prepeporig))  deallocate (prepeporig)
      if (allocated(dpscdl))  deallocate (dpscdl)
      allocate (pchgorig(n))
      allocate (bdplorig(nbond))
      allocate (poleorig(maxpole,n))
      allocate (pcoreorig(n))
      allocate (pvalorig(n))
      allocate (polarityorig(n))
      allocate (douindorig(n))
      allocate (prepeporig(n))
      allocate (dpscdl(3,3,n))
c
c     copy original parameters for lambda derivative calculations
c
      if (use_charge) then
         do i = 1, nion
            k = iion(i)
            pchgorig(k) = pchg(k)
         end do
      end if
      if (use_dipole) then
         do i = 1, ndipole
            bdplorig(i) = bdpl(i)
         end do
      end if
      if (use_mpole .or. use_polar) then
         do i = 1, npole
            k = ipole(i)
            do j = 1, 13
               poleorig(j,k) = pole(j,k)
            end do
            if (use_chgpen) then
               pcoreorig(k) = pcore(k)
               pvalorig(k) = pval(k)
            end if
         end do
      end if
      if (use_polar) then
         do i = 1, npole
            k = ipole(i)
            polarityorig(k) = polarity(k)
            douindorig(k) = douind(k)
            if (use_expol)  prepeporig(k) = prepep(k)
         end do
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine setdlmdaterms  --  terms with a lambda deriv  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "setdlmdaterms" decides which terms carry a lambda derivative; for
c     the electrostatic, polarization and van der Waals terms this picks
c     the "empole4" flavored energy routine over the plain gradient one,
c     while the collective variable restraint has one where its own map
c     drives it, as do the neural network terms of the mutated atoms,
c     which only Tinker9 evaluates
c
c     a term qualifies when the main lambda drives its sublambda through
c     a map, except on a staged relative schedule, where a term that no
c     declared leg drives has its sublambda pinned to a constant; a
c     pinned sublambda has a flat chain rule, so its term has nothing
c     for the lambda derivative to sample and the plain routine gives
c     the same answer for less work
c
c     "gradient" zeroes every lambda derivative accumulator before it
c     dispatches, so a term left out here reports exact zeros
c
c
      subroutine setdlmdaterms
      use dlmda
      use mutant
      use potent
      implicit none
c
c
      use_edlmda = use_dlmda .and. use_elmdamap .and. use_mutate
      use_pdlmda = use_dlmda .and. use_plmdamap .and. use_mutate
      use_vdlmda = use_dlmda .and. use_vlmdamap .and. use_mutate
      use_cvdlmda = use_dlmda .and. use_cvlmdamap .and. use_colvar
      use_nndlmda = use_dlmda .and. use_nnlmdamap .and. use_mutate
     &                 .and. use_nn
      if (use_rel) then
         if (.not. (use_relstg(1) .or. use_relstg(3))) then
            use_edlmda = .false.
            use_pdlmda = .false.
         end if
         if (.not. use_relstg(2))  use_vdlmda = .false.
         if (.not. (use_relstg(4) .or. use_relstg(5)))
     &      use_nndlmda = .false.
      end if
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine mutate_ost  --  orthogonal space tempering set  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "mutate_ost" sets the flambda grid and the gaussian widths,
c     heights and tempering used by orthogonal space tempering, then
c     allocates the histogram and the bias kernels when the method is
c     active; the lambda grid, sample interval, convergence gate and
c     lambda particle parameters are set by "mutate_dlmda"
c
c
      subroutine mutate_ost
      use dlmda
      use iounit
      use keys
      use ost
      implicit none
      integer i,k
      integer next
      character*20 word
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     set default ost bias derivative
c
      ostdgdl = 0.0d0
c
c     set defaults for tempering of the deposited gaussian heights
c
      use_ostgtemp = .true.
      use_ostltemp = .true.
      ostgthresh = 5.0d0
      ostgtempgamma = 1.0d0
      ostlthresh = 2.5d0
      ostltempgamma = 1.0d0
c
c     set default ost flambda bin values
c
      nflmda = 1001
      wflmda = 1.0d0
      wlhist = 0.01d0
      wfhist = 5.0d0
      fli0 = (nflmda + 1) / 2 + (nflmda - 1) / 4
      hbias = 0.00025d0
      oststdev = 4.0d0
      fastkernel = .true.
      ostinterpol = .true.
      ostoffset = .true.
      ostsampmean = .true.
c
c     search keywords for orthogonal space tempering options
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:14) .eq. 'FLAMBDA-WIDTH ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  wflmda
         else if (keyword(1:7) .eq. 'WLHIST ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  wlhist
         else if (keyword(1:7) .eq. 'WFHIST ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  wfhist
         else if (keyword(1:11) .eq. 'OST-STDDEV ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  oststdev
         else if (keyword(1:16) .eq. 'OST-INTERPOLATE ' .or.
     &            keyword(1:14) .eq. 'OST-MEANFORCE ' .or.
     &            keyword(1:11) .eq. 'OST-OFFSET ') then
            call ostkeys (keyword,record,next)
         else if (keyword(1:6) .eq. 'HBIAS ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  hbias
         else if (keyword(1:18) .eq. 'OST-TEMPER-GLOBAL ') then
            string = record(next:240)
            call getword (record,word,next)
            call upcase (word)
            use_ostgtemp = (word .ne. 'NONE')
            read (string,*,err=10,end=10)  ostgthresh,ostgtempgamma
         else if (keyword(1:17) .eq. 'OST-TEMPER-LOCAL ') then
            string = record(next:240)
            call getword (record,word,next)
            call upcase (word)
            use_ostltemp = (word .ne. 'NONE')
            read (string,*,err=10,end=10)  ostlthresh,ostltempgamma
         end if
   10    continue
      end do
c
c     define flambda width and range
c
      wflmda2 = 0.5d0 * wflmda
      fli0 = (nflmda + 1) / 2 + (nflmda - 1) / 4
      if (wlhist .lt. 0.0d0) then
         wlhist = -wlhist
      else if (wlhist .eq. 0.0d0) then
         wlhist = 0.01d0
      end if
      if (wfhist .lt. 0.0d0) then
         wfhist = -wfhist
      else if (wfhist .eq. 0.0d0) then
         wfhist = 5.0d0
      end if
      if (hbias .lt. 0.0d0)  hbias = -hbias
      if (ostgthresh .lt. 0.0d0) then
         ostgthresh = -ostgthresh
      else if (ostgthresh .eq. 0.0d0) then
         ostgthresh = 5.0d0
      end if
      if (ostgtempgamma .lt. 0.0d0) then
         ostgtempgamma = -ostgtempgamma
      else if (ostgtempgamma .eq. 0.0d0) then
         ostgtempgamma = 1.0d0
      end if
      if (ostlthresh .lt. 0.0d0) then
         ostlthresh = -ostlthresh
      else if (ostlthresh .eq. 0.0d0) then
         ostlthresh = 2.5d0
      end if
      if (ostltempgamma .lt. 0.0d0) then
         ostltempgamma = -ostltempgamma
      else if (ostltempgamma .eq. 0.0d0) then
         ostltempgamma = 1.0d0
      end if
      maxwlhist = wlhist
      maxwfhist = wfhist
c
c     the samples LAMBDA-BIASDROP or LAMBDA-BIASKEEPN leaves out can
c     only be taken from the sample mean force, as the g kernel holds
c     every gaussian
c
      if (use_ost .and. use_lmdadrop .and. .not.ostsampmean) then
         write (iout,20)
   20    format (/,' MUTATE_OST  --  LAMBDA-BIASDROP Requires',
     &              ' OST-MEANFORCE SAMPLE')
         call fatal
      end if
      if (use_ost .and. use_lmdakeep .and. .not.ostsampmean) then
         write (iout,30)
   30    format (/,' MUTATE_OST  --  LAMBDA-BIASKEEPN Requires',
     &              ' OST-MEANFORCE SAMPLE')
         call fatal
      end if
c
c     free the histogram and kernel arrays of any earlier setup,
c     so that only the arrays of the chosen method remain
c
      if (allocated(ostghist))  deallocate (ostghist)
      if (allocated(osthhist))  deallocate (osthhist)
      if (allocated(osthist))  deallocate (osthist)
      if (allocated(lmdaihist))  deallocate (lmdaihist)
      if (allocated(osthead))  deallocate (osthead)
      if (allocated(ostnext))  deallocate (ostnext)
      if (allocated(lmdallist))  deallocate (lmdallist)
      if (allocated(lmdaflist))  deallocate (lmdaflist)
      if (allocated(lmdalhist))  deallocate (lmdalhist)
      if (allocated(lmdafhist))  deallocate (lmdafhist)
      if (allocated(ostwlhist))  deallocate (ostwlhist)
      if (allocated(ostwfhist))  deallocate (ostwfhist)
      if (allocated(lmdafmean))  deallocate (lmdafmean)
      if (allocated(lmdafsum))  deallocate (lmdafsum)
      if (allocated(gfkernel))  deallocate (gfkernel)
      if (allocated(gkernel))  deallocate (gkernel)
      if (allocated(glfkernel))  deallocate (glfkernel)
      if (allocated(glkernel))  deallocate (glkernel)
      if (allocated(lmdafwt))  deallocate (lmdafwt)
      if (allocated(fkernelmean))  deallocate (fkernelmean)
      if (allocated(fkernelsum))  deallocate (fkernelsum)
      if (allocated(fkernelwt))  deallocate (fkernelwt)
      if (allocated(fsamplemean))  deallocate (fsamplemean)
      if (allocated(fsamplesum))  deallocate (fsamplesum)
      if (allocated(fsamplewt))  deallocate (fsamplewt)
      if (allocated(gkernelmax))  deallocate (gkernelmax)
      if (allocated(gsamplemax))  deallocate (gsamplemax)
c
c     allocate ost histogram and kernels
c
      if (use_ost) then
         sizelmdahist = 10000
         nlmdahist = 0
         allocate (ostghist(sizelmdahist))
         allocate (osthhist(sizelmdahist))
         allocate (osthist(sizelmdahist))
         allocate (lmdaihist(sizelmdahist))
         allocate (osthead(nlmda,nflmda))
         allocate (ostnext(sizelmdahist))
         allocate (lmdallist(lmdaintv))
         allocate (lmdaflist(lmdaintv))
         allocate (lmdalhist(sizelmdahist))
         allocate (lmdafhist(sizelmdahist))
         allocate (ostwlhist(sizelmdahist))
         allocate (ostwfhist(sizelmdahist))
         allocate (gfkernel(nlmda,nflmda))
         allocate (gkernel(nlmda,nflmda))
         allocate (glfkernel(nlmda,nflmda))
         allocate (glkernel(nlmda,nflmda))
         call allocostmean
c
c     initialize ost histogram and kernels
c
         call clearkernels
         do i = 1, nlmda
            do k = 1, nflmda
               osthead(i,k) = 0
            end do
         end do
         do i = 1, lmdaintv
            lmdallist(i) = 0.0d0
            lmdaflist(i) = 0.0d0
         end do
         do i = 1, sizelmdahist
            osthist(i) = 0
            lmdaihist(i) = 0
            ostnext(i) = 0
            lmdalhist(i) = 0.0d0
            lmdafhist(i) = 0.0d0
            ostghist(i) = 0.0d0
            osthhist(i) = 0.0d0
            ostwlhist(i) = 0.0d0
            ostwfhist(i) = 0.0d0
         end do
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine ostkeys  --  ost bias evaluation keywords  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "ostkeys" applies the OST-INTERPOLATE, OST-MEANFORCE or
c     OST-OFFSET keyword "keyword" found in keyfile line "record",
c     whose modifier starts at position "next"; it serves both dynamics
c     and the analysis of a history, which never runs the dynamics setup
c
c
      subroutine ostkeys (keyword,record,next)
      use iounit
      use ost
      implicit none
      integer next
      integer trimtext
      character*20 word
      character*(*) keyword
      character*(*) record
c
c
c     interpolate the bias unless the modifier is NONE
c
      word = ' '
      call getword (record,word,next)
      call upcase (word)
      if (keyword(1:16) .eq. 'OST-INTERPOLATE ') then
         ostinterpol = (word .ne. 'NONE')
c
c     take the sample or the kernel mean force, and stop on any
c     other modifier
c
      else if (keyword(1:14) .eq. 'OST-MEANFORCE ') then
         if (word .eq. 'KERNEL') then
            ostsampmean = .false.
         else if (word .eq. 'SAMPLE') then
            ostsampmean = .true.
         else
            write (iout,10)  word(1:max(1,trimtext(word)))
   10       format (/,' OSTKEYS  --  Unknown OST-MEANFORCE Modifier ',
     &                 a,'; Use KERNEL or SAMPLE')
            call fatal
         end if
c
c     take the level of the lambda bin off the bias that weights each
c     sample or leave it in, and stop on any other modifier
c
      else if (keyword(1:11) .eq. 'OST-OFFSET ') then
         if (word .eq. 'NONE') then
            ostoffset = .false.
         else if (word .eq. 'ROWSUM') then
            ostoffset = .true.
         else
            write (iout,20)  word(1:max(1,trimtext(word)))
   20       format (/,' OSTKEYS  --  Unknown OST-OFFSET Modifier ',
     &                 a,'; Use NONE or ROWSUM')
            call fatal
         end if
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine mutate_abf  --  adaptive biasing force arrays  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "mutate_abf" allocates the interval samples, the interval lists
c     and the lambda bins, the only histogram arrays that the adaptive
c     biasing force method uses
c
c
      subroutine mutate_abf
      use dlmda
      implicit none
      integer i
c
c
c     allocate and zero the abf samples, interval lists and bins
c
      if (use_abf) then
         if (allocated(lmdaihist))  deallocate (lmdaihist)
         if (allocated(lmdalhist))  deallocate (lmdalhist)
         if (allocated(lmdafhist))  deallocate (lmdafhist)
         if (allocated(lmdallist))  deallocate (lmdallist)
         if (allocated(lmdaflist))  deallocate (lmdaflist)
         if (allocated(lmdafmean))  deallocate (lmdafmean)
         if (allocated(lmdafsum))  deallocate (lmdafsum)
         if (allocated(lmdafwt))  deallocate (lmdafwt)
         sizelmdahist = 10000
         nlmdahist = 0
         allocate (lmdaihist(sizelmdahist))
         allocate (lmdalhist(sizelmdahist))
         allocate (lmdafhist(sizelmdahist))
         allocate (lmdallist(lmdaintv))
         allocate (lmdaflist(lmdaintv))
         allocate (lmdafmean(nlmda))
         allocate (lmdafsum(nlmda))
         allocate (lmdafwt(nlmda))
         do i = 1, sizelmdahist
            lmdaihist(i) = 0
            lmdalhist(i) = 0.0d0
            lmdafhist(i) = 0.0d0
         end do
         do i = 1, lmdaintv
            lmdallist(i) = 0.0d0
            lmdaflist(i) = 0.0d0
         end do
         do i = 1, nlmda
            lmdafmean(i) = 0.0d0
            lmdafsum(i) = 0.0d0
            lmdafwt(i) = 0.0d0
         end do
         call clearlmdabias
      end if
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine mutate_meta  --  metadynamics parameters  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "mutate_meta" allocates the history of gaussians deposited along
c     the main lambda coordinate, their lookup by lambda bin and the
c     grid holding the accumulated metadynamics bias
c
c
      subroutine mutate_meta
      use dlmda
      use ost
      implicit none
      integer i
c
c
c     zero out the count of deposited metadynamics gaussians
c
      nmetahist = 0
      nmethistsave = 0
c
c     allocate metadynamics gaussian history
c
      if (use_meta) then
         if (allocated(metalhist))  deallocate (metalhist)
         if (allocated(metahhist))  deallocate (metahhist)
         if (allocated(metawhist))  deallocate (metawhist)
         if (allocated(metaihist))  deallocate (metaihist)
         if (allocated(metanext))  deallocate (metanext)
         if (allocated(metahead))  deallocate (metahead)
         if (allocated(lmdallist))  deallocate (lmdallist)
         if (allocated(vmetagrid))  deallocate (vmetagrid)
         if (allocated(dvmetagrid))  deallocate (dvmetagrid)
         sizemetahist = 10000
         allocate (metalhist(sizemetahist))
         allocate (metahhist(sizemetahist))
         allocate (metawhist(sizemetahist))
         allocate (metaihist(sizemetahist))
         allocate (metanext(sizemetahist))
         allocate (metahead(nlmda))
         allocate (lmdallist(lmdaintv))
         allocate (vmetagrid(nlmda))
         allocate (dvmetagrid(nlmda))
         do i = 1, sizemetahist
            metalhist(i) = 0.0d0
            metahhist(i) = 0.0d0
            metawhist(i) = 0.0d0
            metaihist(i) = 0
            metanext(i) = 0
         end do
         do i = 1, lmdaintv
            lmdallist(i) = 0.0d0
         end do
         do i = 1, nlmda
            metahead(i) = 0
            vmetagrid(i) = 0.0d0
            dvmetagrid(i) = 0.0d0
         end do
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine mutate_window  --  lambda window schedule  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "mutate_window" sets the schedule of lambda windows visited in
c     turn by a sequential lambda method, either from explicit
c     "LAMBDA-WINDOW" values or from the "LAMBDA-NWINDOW" count of
c     evenly spaced windows; the first "LAMBDA-EQRATIO" value is the
c     fraction of each window discarded as equilibration
c
c     note "LAMBDA" gives the starting lambda, so evenly spaced windows
c     climb from zero when it is zero and otherwise descend from one,
c     while explicit windows start at the first value listed
c
c
      subroutine mutate_window
      use dlmda
      use inform
      use iounit
      use keys
      use mutant
      implicit none
      integer i
      integer next
      integer nwin
      real*8 frac
      real*8 lmda0,eps
      logical nwinset
      logical setlmda
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     set defaults for the sequential lambda windows
c
      lmdawin = 0
      lmdawineq = 0
      lmdawinlen = 0
      nlmdawin = 101
      lmdawinratio = 0.5d0
c
c     keep the starting lambda before the schedule replaces it
c
      lmda0 = lambda
      eps = 1.0d-8
      setlmda = .false.
c
c     only a sequential lambda method visits the lambda windows
c
      if (allocated(lmdawinlist))  deallocate (lmdawinlist)
      if (allocated(lmdawinfrac))  deallocate (lmdawinfrac)
      if (.not.use_ti .and. .not.use_fep)  return
c
c     size the lambda window schedule to the worst case
c
      allocate (lmdawinlist(max(1,nkey)))
      allocate (lmdawinfrac(max(1,nkey)))
      do i = 1, max(1,nkey)
         lmdawinlist(i) = 0.0d0
         lmdawinfrac(i) = -1.0d0
      end do
      nwin = 0
      nwinset = .false.
c
c     search keywords for lambda window options; a window value
c     that cannot be read is left invalid and is rejected below, while
c     an equilibration ratio that cannot be read keeps its default
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:15) .eq. 'LAMBDA-NWINDOW ') then
            nlmdawin = 0
            nwinset = .true.
            read (string,*,err=10,end=10)  nlmdawin
         else if (keyword(1:14) .eq. 'LAMBDA-WINDOW ') then
            nwin = nwin + 1
            lmdawinlist(nwin) = -1.0d0
            read (string,*,err=10,end=10)  lmdawinlist(nwin)
            read (string,*,err=10,end=10)  lmdawinlist(nwin),frac
            if (.not. (frac .gt. 0.0d0))  frac = 0.0d0
            lmdawinfrac(nwin) = frac
         else if (keyword(1:15) .eq. 'LAMBDA-EQRATIO ') then
            read (string,*,err=10,end=10)  lmdawinratio
         else if (keyword(1:7) .eq. 'LAMBDA ') then
            setlmda = .true.
         end if
   10    continue
      end do
c
c     some of each window must be left after the equilibration, so
c     an equilibration ratio outside [0,1) is reset to its default
c
      if (.not. (lmdawinratio.ge.0.0d0 .and.
     &           lmdawinratio.lt.1.0d0))  lmdawinratio = 0.5d0
c
c     evenly spaced windows can only start from an end point
c
      if (nwin.eq.0 .and. setlmda .and. lmda0.gt.eps .and.
     &    lmda0.lt.1.0d0-eps) then
         write (iout,20)  lmda0
   20    format (/,' MUTATE_WINDOW  --  Evenly spaced lambda windows',
     &              ' start at LAMBDA 0 or 1, not',f10.6,
     &           /,'                   use LAMBDA-WINDOW values to',
     &              ' start anywhere else')
         call fatal
      end if
c
c     build the schedule of lambda windows from the values found
c
      call setlmdasched (nwin,nwinset)
c
c     reverse evenly spaced windows to climb from a zero lambda; the
c     reversal gives the same lambda values as the descending order
c
      if (nwin.eq.0 .and. setlmda .and. lmda0.le.eps) then
         lmdawinlist = lmdawinlist(nlmdawin:1:-1)
         lambda = lmdawinlist(1)
c
c     explicit windows start at their first value whatever LAMBDA is
c
      else if (nwin.gt.0 .and. setlmda .and.
     &         abs(lmda0-lmdawinlist(1)).gt.eps) then
         if (.not. silent) then
            write (iout,25)  lmdawinlist(1),lmda0
   25       format (/,' Lambda Windows Start at',f10.6,
     &                 '; LAMBDA Value',f10.6,' is Ignored')
         end if
      end if
c
c     free energy perturbation needs a neighbor for each window
c
      if (use_fep .and. nlmdawin.lt.2) then
         write (iout,30)
   30    format (/,' MUTATE_WINDOW  --  Free Energy Perturbation',
     &              ' needs at least two lambda windows')
         call fatal
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine mutate_ti  --  dU/dlambda block averaging  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "mutate_ti" sets the block size used to average dU/dlambda
c     over the lambda windows of a thermodynamic integration
c
c
      subroutine mutate_ti
      use dlmda
      use keys
      use thrmint
      implicit none
      integer i
      integer next
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     set defaults for thermodynamic integration averaging
c
      tinbcount = 0
      tinbsave = 0
      tinbtot = 0
      tinstepavg = 10
c
c     search keywords for thermodynamic integration options; a
c     value that cannot be read keeps its default
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:12) .eq. 'TI-NSTEPAVG ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  tinstepavg
         end if
   10    continue
      end do
c
c     each block average must hold at least one dynamics step, so
c     a smaller block is reset to its default
c
      if (use_ti) then
         if (tinstepavg .lt. 1)  tinstepavg = 10
c
c     allocate the dU/dlambda block buffer
c
         if (allocated(tidedllist))  deallocate (tidedllist)
         allocate (tidedllist(tinstepavg))
         do i = 1, tinstepavg
            tidedllist(i) = 0.0d0
         end do
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine mutate_fep  --  trial energy sample interval  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "mutate_fep" sets the number of dynamics steps between the
c     samples of the trial lambda energies found during free energy
c     perturbation over lambda windows, which is taken from the last
c     "LAMBDA-INTERVAL" value given
c
c
      subroutine mutate_fep
      use dlmda
      use fep
      use keys
      implicit none
      integer i
      integer next
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     set defaults for free energy perturbation sampling
c
      nfep = 0
      nfepsave = 0
      nfeptot = 0
      fepintv = 10
c
c     search keywords for free energy perturbation options; a
c     value that cannot be read keeps its default
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:16) .eq. 'LAMBDA-INTERVAL ') then
            string = record(next:240)
            read (string,*,err=10,end=10)  fepintv
         end if
   10    continue
      end do
c
c     the samples must be at least one dynamics step apart, so a
c     smaller interval is reset to its default
c
      if (fepintv .lt. 1)  fepintv = 10
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine mutate_check  --  hybrid system consistency  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "mutate_check" tests the free energy options that span more than
c     one of the setup routines, with each routine having already
c     validated the keywords that it owns
c
c
      subroutine mutate_check
      use dlmda
      use dsppot
      use iounit
      use keys
      use limits
      use mplpot
      use mutant
      use polpot
      use potent
      use vdwpot
      use warp
      implicit none
      integer i,k,next
      integer nstg
      real*8 eps,temp
      real*8 dspcut,pmin
      logical polsave,qntstep
      character*20 keyword
      character*240 record
c
c
c     reset any soft core buffered 14-7 parameter outside its allowed
c     range to the default value; the buffering constants keep the
c     pair energy bounded as the shift vanishes, so the lambda exponent
c     need not outrun the shift exponent
c
      call softchk (scalphav,scexp,scexpm,scexpp,
     &              0.7d0,5.0d0,0.0d0,2.0d0,0.0d0)
c
c     reset any soft core Pauli repulsion parameter outside its allowed
c     range to the default value, where the lambda exponent must also
c     outrun the vanishing shift so the pair energy stays bounded as
c     lambda goes to zero
c
      call softchk (scalphar,scexpr,scexprm,scexprp,
     &              1.0d0,5.0d0,3.0d0,1.0d0,0.5d0)
c
c     reset any soft core Lennard-Jones parameter outside its allowed
c     range to the default value, where the lambda exponent must also
c     outrun twice the shift exponent so the pair energy stays bounded
c     as lambda goes to zero
c
      call softchk (scalphalj,scexplj,scexpljm,scexpljp,
     &              0.5d0,1.0d0,0.0d0,1.0d0,2.0d0)
c
c     a shift with a nonzero lambda exponent is gone at zero lambda, and
c     an unshifted Lennard-Jones pair has no useful bound, so there the
c     lambda exponent must exceed one, or two with second derivatives,
c     for every lambda derivative to vanish along with the shift
c
      pmin = 1.0d0
      if (use_d2lmda)  pmin = 2.0d0
      if (scexplj .le. pmin)  scexpljm = 0.0d0
c
c     reset any soft core damped dispersion parameter outside its
c     allowed range to the default value, where the switch radius must
c     lie inside the dispersion cutoff, or inside the start of its
c     taper when the long range correction fills the taper window, so
c     that reciprocal space and the long range correction see only the
c     plain lambda power, and the second lambda derivative diverges at
c     zero lambda unless the exponent is one or at least two and the
c     sum of the exponents is at least two
c
      dspcut = dispcut
      if (use_dcorr)  dspcut = min(disptaper,dispcut)
      if (use_dewald)  dspcut = dewaldcut
      call dspsoftchk (scrdsp,scexpd,scexpdq,dspcut)
c
c     an Ewald dispersion tail mapped from the buffered 14-7 vdw
c     follows the lambda power of the hal pairs, as the long range
c     correction it replaces does, and needs no soft core since the
c     tail is absent inside the vdw switch, so any dispersion soft
c     core is turned off
c
      if (use_dhal) then
         scrdsp = 0.0d0
         scexpd = scexp
      end if
c
c     the implicit solvation parameters are scaled once at setup and
c     carry no lambda derivative, so they cannot follow a lambda that
c     moves by its derivative or by Monte Carlo
c
      if (use_solv .and. (use_dlmda.or.use_lmdamc)) then
         write (iout,20)
   20    format (/,' MUTATE_CHECK  --  Lambda Dynamics, Lambda',
     &              ' Derivatives and Lambda Monte Carlo are not',
     &              ' Available with Implicit Solvation')
         call fatal
      end if
c
c     single topology currently supports the scalar derivative for
c     mutual polarization with Thole damping, as in AMOEBA and AMOEBA+,
c     or charge penetration damping, as in HIPPO, with or without
c     exchange polarization, in direct and Ewald modes
c
      if (use_pdlmda .and. use_prst) then
         if (poltyp.ne.'MUTUAL' .or.
     &       .not.(use_thole.or.use_chgpen)) then
            write (iout,30)
   30       format (/,' MUTATE_CHECK  --  Single Topology',
     &                 ' Polarization dU/dLambda supports MUTUAL',
     &                 ' polarization with Thole or charge penetration',
     &                 ' damping only, in either direct or Ewald',
     &                 ' mode; use POLARIZATION MUTUAL, or add',
     &                 ' LAMBDA-DERIV2 or POL-DUALTOPO')
            call fatal
         end if
      end if
c
c     every sublambda is mapped from the main lambda, so a lambda
c     derivative has nothing to differentiate without one
c
      if (use_dlmda .and. .not.use_mainlmda) then
         write (iout,50)
   50    format (/,' MUTATE_CHECK  --  A Lambda Derivative requires',
     &              ' a main lambda; add the LAMBDA keyword and a map',
     &              ' for each driven sublambda')
         call fatal
      end if
c
c     a quintic taper over an empty window is a step in the sublambda,
c     whose lambda derivative is undefined at the step
c
      if (use_dlmda .and. use_mainlmda .and. .not.use_rel) then
         qntstep = .false.
         if (use_elmdamap .and. qntelmda1-qntelmda0.lt.1.0d-8 .and.
     &       elmdamap.ne.'EXP' .and. elmdamap.ne.'INV' .and.
     &       elmdamap.ne.'APM')  qntstep = .true.
         if (use_plmdamap .and. qntplmda1-qntplmda0.lt.1.0d-8 .and.
     &       plmdamap.ne.'EXP' .and. plmdamap.ne.'INV' .and.
     &       plmdamap.ne.'APM')  qntstep = .true.
         if (use_vlmdamap .and. qntvlmda1-qntvlmda0.lt.1.0d-8 .and.
     &       vlmdamap.ne.'EXP' .and. vlmdamap.ne.'INV' .and.
     &       vlmdamap.ne.'APM')  qntstep = .true.
         if (use_cvlmdamap .and. qntcvlmda1-qntcvlmda0.lt.1.0d-8 .and.
     &       cvlmdamap.ne.'EXP' .and. cvlmdamap.ne.'INV' .and.
     &       cvlmdamap.ne.'APM')  qntstep = .true.
         if (use_nnlmdamap .and. qntnnlmda1-qntnnlmda0.lt.1.0d-8 .and.
     &       nnlmdamap.ne.'EXP' .and. nnlmdamap.ne.'INV' .and.
     &       nnlmdamap.ne.'APM')  qntstep = .true.
         if (qntstep) then
            write (iout,55)
   55       format (/,' MUTATE_CHECK  --  A Lambda Derivative requires',
     &                 ' a sublambda range of nonzero width for each',
     &                 ' QNT map')
            call fatal
         end if
      end if
c
c     a main lambda maps each sublambda that names a map, so one set by
c     its own keyword would be overwritten; a sublambda the main lambda
c     does not drive is free to be pinned by its own keyword, which is
c     how a leg holds a term at a fixed coupling state while the main
c     lambda morphs another term; the staged relative schedule checks
c     its own sublambdas after its legs
c
      if (use_mainlmda .and. .not.use_rel .and.
     &    use_elmdamap .and. setelambda) then
         write (iout,70)
   70    format (/,' MUTATE_CHECK  --  LAMBDA drives elambda through',
     &              ' a lambda map; remove the ELE-LAMBDA keyword, or',
     &              ' name a map only for the sublambdas LAMBDA drives')
         call fatal
      end if
      if (use_mainlmda .and. .not.use_rel .and.
     &    use_plmdamap .and. setplambda) then
         write (iout,80)
   80    format (/,' MUTATE_CHECK  --  LAMBDA drives plambda through',
     &              ' a lambda map; remove the POL-LAMBDA keyword, or',
     &              ' name a map only for the sublambdas LAMBDA drives')
         call fatal
      end if
      if (use_mainlmda .and. .not.use_rel .and.
     &    use_vlmdamap .and. setvlambda) then
         write (iout,90)
   90    format (/,' MUTATE_CHECK  --  LAMBDA drives vlambda through',
     &              ' a lambda map; remove the VDW-LAMBDA keyword, or',
     &              ' name a map only for the sublambdas LAMBDA drives')
         call fatal
      end if
      if (use_mainlmda .and. use_cvlmdamap .and. setcvlambda) then
         write (iout,95)
   95    format (/,' MUTATE_CHECK  --  LAMBDA drives cvlambda through',
     &              ' a lambda map; remove the CV-LAMBDA keyword, or',
     &              ' name a map only for the sublambdas LAMBDA drives')
         call fatal
      end if
      if (use_mainlmda .and. .not.use_rel .and.
     &    use_nnlmdamap .and. setnnlambda) then
         write (iout,96)
   96    format (/,' MUTATE_CHECK  --  LAMBDA drives nnlambda through',
     &              ' a lambda map; remove the NN-LAMBDA keyword, or',
     &              ' name a map only for the sublambdas LAMBDA drives')
         call fatal
      end if
c
c     the staged relative schedule morphs one ligand into another
c
      if (use_rel .and. nmutb.eq.0) then
         write (iout,100)
  100    format (/,' MUTATE_CHECK  --  REL-STAGE requires a second',
     &              ' ligand group; add the LIGAND2 keyword')
         call fatal
      end if
c
c     the ligand legs must follow one another without overlap in the
c     order LIG2, VDWM and LIG1 of rising main lambda; bounds given in
c     reverse are swapped, and two legs that meet share one bound
c
      eps = 1.0d-8
      nstg = 0
      k = 0
      do i = 1, 3
         if (use_relstg(i)) then
            nstg = nstg + 1
            relstglo(i) = min(1.0d0,max(0.0d0,relstglo(i)))
            relstghi(i) = min(1.0d0,max(0.0d0,relstghi(i)))
            if (relstghi(i) .lt. relstglo(i)) then
               temp = relstglo(i)
               relstglo(i) = relstghi(i)
               relstghi(i) = temp
            end if
            if (k .ne. 0) then
               if (relstglo(i) .lt. relstghi(k)-eps) then
                  write (iout,101)
  101             format (/,' MUTATE_CHECK  --  REL-STAGE ranges must',
     &                       ' not overlap and must follow the order',
     &                       ' LIG2, VDWM, LIG1 as the main lambda',
     &                       ' rises')
                  call fatal
               end if
               if (relstglo(i) .lt. relstghi(k)+eps) then
                  relstglo(i) = relstghi(k)
               end if
            end if
            if (relstghi(i) .le. relstglo(i)) then
               write (iout,102)
  102          format (/,' MUTATE_CHECK  --  REL-STAGE range must span',
     &                    ' a nonzero width of the main lambda')
               call fatal
            end if
            k = i
         end if
      end do
c
c     the neural network legs are kept in range like the ligand legs,
c     and may sit before, after or across the ligand leg of their side
c
      do i = 4, 5
         if (use_relstg(i)) then
            nstg = nstg + 1
            relstglo(i) = min(1.0d0,max(0.0d0,relstglo(i)))
            relstghi(i) = min(1.0d0,max(0.0d0,relstghi(i)))
            if (relstghi(i) .lt. relstglo(i)) then
               temp = relstglo(i)
               relstglo(i) = relstghi(i)
               relstghi(i) = temp
            end if
            if (relstghi(i) .le. relstglo(i)) then
               write (iout,102)
               call fatal
            end if
         end if
      end do
c
c     the neural network coupling changes only outside the van der
c     Waals morph, so the LIGNN2 leg ends before any leg of ligand 1
c     begins, and the LIGNN1 leg begins after any leg of ligand 2 ends
c
      if (use_relstg(4)) then
         do i = 2, 5
            if (i.ne.4 .and. use_relstg(i)) then
               if (relstghi(4) .gt. relstglo(i)+eps) then
                  write (iout,112)
  112             format (/,' MUTATE_CHECK  --  REL-STAGE LIGNN2 must',
     &                       ' end before VDWM, LIG1 and LIGNN1 begin,',
     &                       ' and LIGNN1 must begin after LIGNN2,',
     &                       ' LIG2 and VDWM end')
                  call fatal
               end if
            end if
         end do
      end if
      if (use_relstg(5)) then
         do i = 1, 4
            if (i.ne.3 .and. use_relstg(i)) then
               if (relstglo(5) .lt. relstghi(i)-eps) then
                  write (iout,112)
                  call fatal
               end if
            end if
         end do
      end if
c
c     van der Waals has to morph between the legs of the two ligands
c
      if ((use_relstg(1) .or. use_relstg(4)) .and.
     &    (use_relstg(3) .or. use_relstg(5)) .and.
     &    .not.use_relstg(2)) then
         write (iout,103)
  103    format (/,' MUTATE_CHECK  --  REL-STAGE with legs of both',
     &              ' ligands requires the VDWM leg between them')
         call fatal
      end if
c
c     a neural network leg needs neural network terms coupled to lambda
c
      if ((use_relstg(4) .or. use_relstg(5)) .and. .not.use_nn) then
         write (iout,110)
  110    format (/,' MUTATE_CHECK  --  REL-STAGE LIGNN2 and LIGNN1',
     &              ' require neural network terms coupled to lambda;',
     &              ' add NNTERM METAL or remove the leg')
         call fatal
      end if
c
c     the staged relative schedule sets each sublambda from its legs,
c     so one set by its own keyword would be overwritten; a coupling
c     term without the morph or a leg of its own in the run is held at
c     its own value, an end state of the ligand that must be given as
c     zero or one, since it depends on whether the leg of the term
c     comes before or after the run
c
      if (use_rel .and. (setplambda .or. setvlambda .or.
     &                   (setelambda .and. use_elmdamap) .or.
     &                   (setnnlambda .and. use_nnlmdamap))) then
         write (iout,60)
   60    format (/,' MUTATE_CHECK  --  REL-STAGE sets each sublambda',
     &              ' from its legs; remove POL-LAMBDA and VDW-LAMBDA,',
     &              ' and keep ELE-LAMBDA or NN-LAMBDA only in a run',
     &              ' without the VDWM leg or a leg of that coupling')
         call fatal
      end if
      if (use_rel .and. .not.use_elmdamap .and.
     &    (.not.setelambda .or.
     &     (elambda.ne.0.0d0 .and. elambda.ne.1.0d0))) then
         write (iout,65)  'ELE-LAMBDA'
         call fatal
      end if
      if (use_rel .and. use_nn .and. .not.use_nnlmdamap .and.
     &    (.not.setnnlambda .or.
     &     (nnlambda.ne.0.0d0 .and. nnlambda.ne.1.0d0))) then
         write (iout,65)  'NN-LAMBDA'
         call fatal
      end if
   65 format (/,' MUTATE_CHECK  --  REL-STAGE run without the VDWM',
     &           ' leg or a leg of a coupling holds that coupling of',
     &           ' its ligand; give ',a,' as 1 if it is on during the',
     &           ' run or 0 if it is off')
c
c     legs that share a main lambda meet with a flat slope only on
c     the quintic map
c
      if (nstg.gt.1 .and.
     &    (elmdamap.ne.'QNT' .or. vlmdamap.ne.'QNT' .or.
     &     (use_nnlmdamap .and. nnlmdamap.ne.'QNT'))) then
         write (iout,104)
  104    format (/,' MUTATE_CHECK  --  REL-STAGE with more than one',
     &              ' leg requires the QNT lambda map; remove the',
     &              ' ELE-LMDA-MAP, VDW-LMDA-MAP and NN-LMDA-MAP',
     &              ' keywords')
         call fatal
      end if
c
c     a second ligand group makes the free energy a relative one,
c     which is only computed by the staged relative schedule
c
      if (nmutb.gt.0 .and. .not.use_rel) then
         write (iout,105)
  105    format (/,' MUTATE_CHECK  --  Relative Free Energy Requires',
     &              ' the Staged Schedule; add the REL-STAGE Keyword')
         call fatal
      end if
c
c     only the buffered 14-7 and Lennard-Jones van der Waals forms
c     scale a mutated pair with lambda
c
      if (use_mutate .and. use_vdw .and. vdwtyp.ne.'BUFFERED-14-7'
     &       .and. vdwtyp.ne.'LENNARD-JONES') then
         write (iout,109)
  109    format (/,' MUTATE_CHECK  --  Mutated Atoms are only',
     &              ' Available for the Buffered 14-7 and',
     &              ' Lennard-Jones van der Waals Potentials')
         call fatal
      end if
c
c     bond dipole electrostatics carry no lambda derivative, nor do
c     partial charges moved by charge flux, while the van der Waals
c     forms above, the atomic multipoles and fixed partial charges do
c
      if (use_edlmda .and. (use_dipole .or. use_chgdpl
     &       .or. (use_charge.and.use_chgflx))) then
         write (iout,107)
  107    format (/,' MUTATE_CHECK  --  Lambda Derivatives are not',
     &              ' Available for Bond Dipole Electrostatics or',
     &              ' Partial Charges with Charge Flux')
         call fatal
      end if
c
c     potential smoothing transforms the Lennard-Jones and partial
c     charge pairs with no soft core or lambda scaling
c
      if ((use_smooth.or.use_stophat) .and. use_mutate
     &       .and. (use_vdw.or.use_charge)) then
         write (iout,108)
  108    format (/,' MUTATE_CHECK  --  Mutated Atoms are not',
     &              ' Available with Potential Smoothing')
         call fatal
      end if
c
c     bond dipole electrostatics have no relative free energy
c     treatment
c
      if (use_rel .and. use_dipole) then
         write (iout,111)
  111    format (/,' MUTATE_CHECK  --  Relative Free Energy is not',
     &              ' Available for Bond Dipole Electrostatics')
         call fatal
      end if
c
c     implicit solvation parameters are not scaled per ligand group
c
      if (use_rel .and. use_solv) then
         write (iout,113)
  113    format (/,' MUTATE_CHECK  --  Relative Free Energy is not',
     &              ' Available with Implicit Solvation')
         call fatal
      end if
c
c     dual topology leaves the induced dipoles of the last end state
c     computed, not of the current lambda, so saving them or anything
c     built from them is refused; the save keywords are read here as
c     "mdinit" and "optinit" parse them only after this check
c
      if (use_epdt .and. use_polar) then
         polsave = .false.
         do i = 1, nkey
            next = 1
            record = keyline(i)
            call gettext (record,keyword,next)
            call upcase (keyword)
            if (keyword(1:13).eq.'SAVE-UINDUCE ' .or.
     &          keyword(1:13).eq.'SAVE-UDIRECT ' .or.
     &          keyword(1:13).eq.'SAVE-USYSTEM ' .or.
     &          keyword(1:13).eq.'SAVE-TEFIELD ' .or.
     &          keyword(1:13).eq.'SAVE-DEFIELD ')  polsave = .true.
         end do
         if (polsave) then
            write (iout,140)
  140       format (/,' MUTATE_CHECK  --  Induced Dipoles cannot be',
     &                 ' Saved with Dual Topology Polarization; remove',
     &                 ' the SAVE-UINDUCE, SAVE-UDIRECT, SAVE-USYSTEM,',
     &                 ' SAVE-TEFIELD and SAVE-DEFIELD keywords')
            call fatal
         end if
      end if
c
c     the implicit solvation parameters are scaled once at setup,
c     and so do not follow the main lambda to its trial values
c
      if (use_fep .and. use_solv) then
         write (iout,150)
  150    format (/,' MUTATE_CHECK  --  Free Energy Perturbation is',
     &              ' not Available with Implicit Solvation')
         call fatal
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine softchk  --  soft core parameter range check  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "softchk" resets any parameter of a soft core with scale
c     lambda^n and shift alpha*lambda^m*(1-lambda)^p outside its
c     allowed range to the given default, where "pw" is n, "alpha" is
c     alpha, "pm" is m and "pp" is p, and the defaults carry a zero
c     suffix; n and p must be at least one, or, when second lambda
c     derivatives are used, one or at least two, and m must not be
c     negative
c
c     with second lambda derivatives and n of one, m between zero and
c     one is also reset; a positive "ratio" requires n to exceed ratio
c     times m for a nonzero shift, so the pair energy stays bounded as
c     lambda goes to zero, and resets both exponents otherwise
c
c
      subroutine softchk (alpha,pw,pm,pp,alpha0,pw0,pm0,pp0,ratio)
      use dlmda
      implicit none
      real*8 alpha,pw,pm,pp
      real*8 alpha0,pw0,pm0,pp0
      real*8 ratio,pmin
c
c
c     set the smallest exponent other than one that is allowed
c
      pmin = 1.0d0
      if (use_d2lmda)  pmin = 2.0d0
c
c     reset each parameter outside its allowed range
c
      if (alpha .lt. 0.0d0)  alpha = alpha0
      if (pw.ne.1.0d0 .and. pw.lt.pmin)  pw = pw0
      if (pm .lt. 0.0d0)  pm = pm0
      if (pp.ne.1.0d0 .and. pp.lt.pmin)  pp = pp0
c
c     a linear scale leaves the second derivative of the scale times
c     the shift as lambda^(m-1), which diverges for m below one
c
      if (use_d2lmda .and. pw.eq.1.0d0 .and. pm.gt.0.0d0
     &       .and. pm.lt.1.0d0)  pm = pm0
c
c     keep the lambda exponent ahead of the shift exponent
c
      if (ratio.gt.0.0d0 .and. alpha.gt.0.0d0 .and.
     &       pw.le.ratio*pm) then
         pw = pw0
         pm = pm0
      end if
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine dspsoftchk  --  dispersion soft core check  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "dspsoftchk" resets any parameter of the damped dispersion soft
c     core outside its allowed range to its default, where "rs" is the
c     switch radius, which must lie inside "cut", "pw" the lambda
c     exponent n and "pq" the added exponent q; the second lambda
c     derivative diverges at zero lambda unless n is one or at least
c     two and n+q is at least two
c
c
      subroutine dspsoftchk (rs,pw,pq,cut)
      use dlmda
      implicit none
      real*8 rs,pw,pq,cut
c
c
c     reset each parameter outside its allowed range
c
      if (rs.lt.0.0d0 .or. rs.ge.cut)  rs = 2.0d0
      if (pw .lt. 1.0d0)  pw = 4.0d0
      if (pq .le. 0.0d0)  pq = 1.0d0
      if (use_d2lmda .and. pw.ne.1.0d0 .and. pw.lt.2.0d0)  pw = 4.0d0
      if (use_d2lmda .and. pw+pq.lt.2.0d0)  pq = 1.0d0
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine setligand  --  register a ligand hybrid atom  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "setligand" appends atom "j" to the list of mutated hybrid atoms
c     as a member of alchemical group "igrp" (1 for the first ligand,
c     2 for the second ligand of a relative dual topology calculation)
c
c
      subroutine setligand (j,igrp)
      use atomid
      use atoms
      use mutant
      implicit none
      integer j,igrp
c
c
      nmut = nmut + 1
      imut(nmut) = j
      mutg(j) = igrp
      if (igrp .eq. 2) then
         type0(nmut) = type(j)
         type1(nmut) = 0
         class0(nmut) = class(j)
         class1(nmut) = 0
         nmutb = nmutb + 1
      else
         type0(nmut) = 0
         type1(nmut) = type(j)
         class0(nmut) = 0
         class1(nmut) = class(j)
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine altelec  --  mutated electrostatic parameters  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "altelec" constructs the electrostatic parameters of every site
c     from their original values and the scale that "grpscale" gives
c     the site's group, so the charging ligand carries "elambda", the
c     other ligand of a staged relative leg is annihilated, and the
c     environment keeps its unscaled values
c
c     the charge flux parameters stay unscaled, and "alterchg" scales
c     the flux change in charge of each site by the same scale, so
c     every charge is linear in the scale of its own group
c
c     the exchange polarization size "prepep" is scaled linearly with
c     the polarizability, so each pairwise overlap carries the product
c     of the two group scales and vanishes for an annihilated site
c
c     note charge transfer electrostatics is not treated by parameter
c     scaling due to the functional form used; instead the potential
c     routines scale each pair by the product of the "grpscale" scales
c     of its two groups at the polarization lambda, as the multipoles
c     are, as given by "ctlmdasc", whatever the polarization topology;
c     the staged relative legs follow from the group scales, and the
c     lambda derivative is added to that of the polarization term;
c     pairs within the ligand are always annihilated, whatever the
c     van der Waals coupling
c
c
      subroutine altelec
      use charge
      use dipole
      use dlmda
      use mutant
      use potent
      implicit none
      integer i,k
      integer k1,k2
      real*8 emsc(0:2)
      real*8 demsc(0:2)
c
c
c     get the electrostatic scale of the environment and each ligand
c
      call grpscale (elambda,emsc,demsc)
c
c     set scaled parameters for partial charge models
c
      if (use_charge) then
         do i = 1, nion
            k = iion(i)
            pchg(k) = pchgorig(k) * emsc(mutg(k))
            pchg0(k) = pchg(k)
         end do
      end if
c
c     set scaled parameters for bond dipole models
c
      if (use_dipole) then
         do i = 1, ndipole
            k1 = idpl(1,i)
            k2 = idpl(2,i)
            bdpl(i) = bdplorig(i) * emsc(max(mutg(k1),mutg(k2)))
         end do
      end if
c
c     set scaled multipole, polarizability and charge flux parameters
c
      call altgrpsc (emsc,use_mpole.or.use_polar)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine altemdt  --  dual topology end state reset  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "altemdt" switches the electrostatic parameters to the state
c     given by the lambda value "elmda", as needed by the multipole
c     dual topology energy routines
c
c     the charge flux monopoles are recomputed, and the multipoles
c     are checked for chirality inversion and rotated into the global
c     frame, so that the global frame multipoles are left consistent
c     with the requested state for any later energy term
c
c
      subroutine altemdt (elmda)
      use mutant
      use potent
      implicit none
      real*8 elmda
c
c
c     set electrostatic parameters for the requested lambda state
c
      elambda = elmda
      call altelec
      if (use_chgflx)  call alterchg
c
c     get global frame multipoles for the requested lambda state
c
      call chkpole
      call rotpole ('MPOLE')
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine altpolr  --  mutated polarization parameters  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "altpolr" constructs the polarization parameters of every site
c     from their original values and the scale that "grpscale" gives
c     the site's group at "plambda", so the charging ligand carries
c     "plambda" and the other ligand of a staged relative leg is
c     annihilated; charge flux and the exchange polarization size are
c     scaled as in "altelec"
c
c
      subroutine altpolr
      use mutant
      use potent
      implicit none
      real*8 sc(0:2)
      real*8 dsc(0:2)
c
c
c     get the polarization scale of the environment and each ligand
c
      call grpscale (plambda,sc,dsc)
c
c     set scaled multipole, polarizability and charge flux parameters
c
      call altgrpsc (sc,use_polar)
c
c     update monopoles for charge flux at the requested lambda state
c
      if (use_chgflx)  call alterchg
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine altgrpsc  --  install group scaled parameters  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "altgrpsc" constructs the multipole, charge penetration,
c     polarizability, exchange polarization size and charge flux
c     scale of every site from their original values and the scale
c     "sc" of the site's group, where the multipoles are only set if
c     "dopole" is true
c
c
      subroutine altgrpsc (sc,dopole)
      use atoms
      use chgpen
      use dlmda
      use expol
      use mplpot
      use mpole
      use mutant
      use polar
      use polpot
      use potent
      use pyramid
      implicit none
      integer i,j,k
      real*8 psc
      real*8 sc(0:2)
      logical dopole
c
c
c     set scaled parameters for atomic multipole models
c
      if (dopole) then
         do i = 1, npole
            k = ipole(i)
            psc = sc(mutg(k))
            do j = 1, 13
               pole(j,k) = poleorig(j,k) * psc
            end do
            if (use_pyramid)  pyrsc(k) = psc
            mono0(k) = pole(1,k)
            if (use_chgpen) then
               pcore(k) = pcoreorig(k) * psc
               pval(k) = pvalorig(k) * psc
               pval0(k) = pval(k)
            end if
         end do
      end if
c
c     set scaled parameters for atomic polarizability models
c
      if (use_polar) then
         do i = 1, npole
            k = ipole(i)
            psc = sc(mutg(k))
            polarity(k) = polarityorig(k) * psc
            douind(k) = douindorig(k)
            if (psc .eq. 0.0d0)  douind(k) = .false.
            if (use_expol)  prepep(k) = prepeporig(k) * psc
         end do
      end if
c
c     set the scale "alterchg" applies to each charge flux change
c
      if (use_chgflx) then
         do i = 1, n
            fluxsc(i) = sc(mutg(i))
         end do
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine altepdt  --  polarization lambda state reset  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "altepdt" switches the electrostatic parameters to the state
c     given by the polarization lambda value "plmda", as needed by
c     the dual topology polarization energy routines
c
c     the multipoles are checked for chirality inversion and rotated
c     into the global frame, since the polarization routines do not
c     rotate when the multipole term is in use
c
c
      subroutine altepdt (plmda)
      use mutant
      implicit none
      real*8 plmda
c
c     set polarization parameters for the requested lambda state
c
      plambda = plmda
      call altpolr
c
c     get global frame multipoles for the requested lambda state
c
      call chkpole
      call rotpole ('MPOLE')
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine altepset  --  polarization lambda state setup  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "altepset" readies the electrostatic parameters for polarization
c     at "plambda"; when it matches "elambda", the state installed by
c     "altelec" already holds them, so only the charge flux monopoles
c     and the global frame multipoles are refreshed and "same" tells
c     the caller that no restore is needed afterward
c
c
      subroutine altepset (same)
      use mutant
      use potent
      implicit none
      logical same
c
c
c     reinstall the parameters only when the two lambdas differ
c
      same = (abs(plambda-elambda) .le. 1.0d-12)
      if (same) then
         if (use_chgflx)  call alterchg
         call chkpole
         call rotpole ('MPOLE')
      else
         call altepdt (plambda)
      end if
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine alteprst  --  restore electrostatic lambda  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "alteprst" restores the electrostatic parameters to the state
c     installed by "altelec" for the current value of "elambda", so
c     that a rescale performed by "altepdt" leaves no trace for any
c     later energy term
c
c
      subroutine alteprst
      use mutant
      implicit none
      real*8 elmdaorig
c
c
c     reinstall the electrostatic lambda state, which also restores
c     every parameter that "altpolr" scaled
c
      elmdaorig = elambda
      call altemdt (elmdaorig)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine alttors  --  mutated torsional parameters  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "alttors" constructs mutated torsional parameters based
c     on the lambda mutation parameter "tlambda"
c
c
      subroutine alttors (ntbnd,itbnd)
      use mutant
      use potent
      use tors
      implicit none
      integer i,j
      integer ia,ib,ic,id
      integer kb,kc
      integer ntbnd
      integer itbnd(2,*)
c
c
c     set scaled parameters for specified rotatable bonds
c
      if (use_tors) then
         do i = 1, ntors
            ia = itors(1,i)
            ib = itors(2,i)
            ic = itors(3,i)
            id = itors(4,i)
            if (mutg(ia).ne.0 .and. mutg(ib).ne.0 .and.
     &          mutg(ic).ne.0 .and. mutg(id).ne.0) then
               do j = 1, ntbnd
                  kb = itbnd(1,j)
                  kc = itbnd(2,j)
                  if ((kb.eq.ib .and. kc.eq.ic) .or.
     &                (kb.eq.ic .and. kc.eq.ib)) then
                     tors1(1,i) = tors1(1,i) * tlambda
                     tors2(1,i) = tors2(1,i) * tlambda
                     tors3(1,i) = tors3(1,i) * tlambda
                     tors4(1,i) = tors4(1,i) * tlambda
                     tors5(1,i) = tors5(1,i) * tlambda
                     tors6(1,i) = tors6(1,i) * tlambda
                  end if
               end do
            end if
         end do
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine altsolv  --  mutated solvation parameters  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "altsolv" constructs mutated implicit solvation parameters
c     based on the lambda mutation parameter "elambda"
c
c
      subroutine altsolv
      use atoms
      use mutant
      use nonpol
      use potent
      use solute
      implicit none
      integer i
c
c
c     set scaled parameters for implicit solvation models
c
      if (use_solv) then
         do i = 1, n
            if (mutg(i) .ne. 0) then
               shct(i) = shct(i) * elambda
               radcav(i) = radcav(i) * elambda
               raddsp(i) = raddsp(i) * elambda
               epsdsp(i) = epsdsp(i) * elambda
               cdsp(i) = cdsp(i) * elambda
            end if
         end do
      end if
      return
      end
