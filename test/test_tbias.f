c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     #######################################################
c     ##                                                   ##
c     ##  subroutine test_tbias  --  torsional bias tests  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "test_tbias" checks the "torsion-bias" term, its sampling by
c     dynamics in the bias energy file, and the correction found
c     from that file by "analyzelmda"
c
c     the term is checked on the trpcage torsion fixture, where the
c     classes 3 1 2 3 match three torsions; a bias of X on the 2-fold
c     term at 180 degrees must equal raising the 2-fold amplitude of
c     the torsion parameter by X, and the bias must not follow a
c     lambda that scales the torsions about a rotatable bond
c
c
      subroutine test_tbias
      implicit none
      logical skiptest,skipgroup
      character*(*) tname
      parameter (tname='test_tbias')
c
c
      if (skipgroup(tname,'tbias'))  return
      if (.not. skiptest(tname//'_equiv','tbias',1))
     &   call test_tbias_equiv
      if (.not. skiptest(tname//'_atoms','tbias',1))
     &   call test_tbias_atoms
      if (.not. skiptest(tname//'_grad','tbias',1))
     &   call test_tbias_grad
      if (.not. skiptest(tname//'_lambda','tbias',1))
     &   call test_tbias_lambda
      if (.not. skiptest(tname//'_respa','tbias',1))
     &   call test_tbias_respa
      if (.not. skiptest(tname//'_sample','tbias',1))
     &   call test_tbias_sample
      if (.not. skiptest(tname//'_add','tbias',1))
     &   call test_tbias_add
      if (.not. skiptest(tname//'_append','tbias',1))
     &   call test_tbias_append
      if (.not. skiptest(tname//'_window','tbias',2))
     &   call test_tbias_window
      if (.not. skiptest(tname//'_refuse','tbias',3))
     &   call test_tbias_refuse
      if (.not. skiptest(tname//'_partition','tbias',3))
     &   call test_tbias_partition
      if (.not. skiptest(tname//'_dynamic','tbias',3))
     &   call test_tbias_dynamic
      if (.not. skiptest(tname//'_analyze','tbias lambda',3))
     &   call test_tbias_analyze
      if (.not. skiptest(tname//'_arc','tbias lambda',3))
     &   call test_tbias_arc
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_tbias_equiv  --  bias as a torsion term  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_tbias_equiv" checks that the bias energy, gradient and
c     virial equal the change made by the same terms added to the
c     torsion parameter, for a bias line given in either direction,
c     with three Fourier terms and with group weights, and that
c     analysis counts the biased torsions and partitions their
c     energy over the atoms
c
c
      subroutine test_tbias_equiv
      use action
      use analyz
      use atoms
      use energi
      use tbias
      use virial
      implicit none
      integer i,j
      real*8 e,energy,eps
      real*8 etot,ebias,asum
      real*8 vref(3,3)
      real*8, allocatable :: gref(:,:)
      real*8, allocatable :: derivs(:,:)
      character*80 add(8)
      character*(*) tname
      parameter (tname='test_tbias_equiv')
c
c
      eps = 1.0d-10
      call pushdir ('file/torsion')
c
c     torsion energy plus a 2-fold bias of 2.0 at 180 degrees
c
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
      allocate (gref(3,n))
      allocate (derivs(3,n))
      call assert_int (ntbias,3,tname//' count')
      e = energy ()
      etot = et + etb
      ebias = etb
      call assert_logical (abs(ebias).gt.1.0d-3,.true.,
     &                     tname//' bias is nonzero')
      call gradient (e,gref)
      do i = 1, 3
         do j = 1, 3
            vref(j,i) = vir(j,i)
         end do
      end do
c
c     analysis counts the biased torsions and partitions the bias
c
      call analysis (e)
      call assert_int (netb,3,tname//' analysis count')
      call assert_real (etb,ebias,eps,tname//' analysis energy')
      asum = 0.0d0
      do i = 1, n
         asum = asum + aetb(i)
      end do
      call assert_real (asum,ebias,eps,tname//' analysis partition')
c
c     the same change made to the torsion parameter itself
c
      add(1) = 'torsion 3 1 2 3 -3.805 0.0 1 3.646 180.0 2 '//
     &            '1.239 0.0 3'
      call tbias_load (1,add)
      e = energy ()
      call assert_real (et,etot,eps,tname//' energy')
      call gradient (e,derivs)
      call assert_grad (derivs,gref,n,eps,tname//' gradient')
      call assert_grad (vir,vref,3,eps,tname//' virial')
c
c     the bias line written in the reverse order of the classes
c
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 2 1 3 2.0 180.0 2'
      call tbias_load (2,add)
      call assert_int (ntbias,3,tname//' reverse count')
      e = energy ()
      call assert_real (etb,ebias,eps,tname//' reverse energy')
c
c     a bias with three Fourier terms
c
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 1 2 3 0.5 0.0 1 2.0 180.0 2 '//
     &            '-0.3 0.0 3'
      call tbias_load (2,add)
      e = energy ()
      etot = et + etb
      call gradient (e,gref)
      add(1) = 'torsion 3 1 2 3 -3.305 0.0 1 3.646 180.0 2 '//
     &            '0.939 0.0 3'
      call tbias_load (1,add)
      e = energy ()
      call assert_real (et,etot,eps,tname//' three-term energy')
      call gradient (e,derivs)
      call assert_grad (derivs,gref,n,eps,tname//' three-term gradient')
c
c     group weights scale the bias like the torsion it adds to
c
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      add(3) = 'group 1 -1 152'
      add(4) = 'group 2 -153 304'
      add(5) = 'group-select 1 1 0.5'
      add(6) = 'group-select 2 2 0.3'
      add(7) = 'group-select 1 2 0.25'
      call tbias_load (7,add)
      e = energy ()
      etot = et + etb
      call assert_logical (abs(etb-ebias).gt.1.0d-3,.true.,
     &                     tname//' group weight applied')
      ebias = etb
      call gradient (e,gref)
      call analysis (e)
      call assert_real (etb,ebias,eps,tname//' group analysis')
      add(2) = 'torsion 3 1 2 3 -3.805 0.0 1 3.646 180.0 2 '//
     &            '1.239 0.0 3'
      call tbias_load (7,add)
      e = energy ()
      call assert_real (et+etb,etot,eps,tname//' group energy')
      call gradient (e,derivs)
      call assert_grad (derivs,gref,n,eps,tname//' group gradient')
      deallocate (gref)
      deallocate (derivs)
      call popdir
      call final
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_tbias_atoms  --  bias on given atoms  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_tbias_atoms" checks that a bias line giving the atoms of
c     one torsional angle, in either order, equals the same change to
c     the torsion parameter of that angle alone, that it replaces the
c     bias from a line for its atom classes, that zero amplitudes
c     remove the bias from that angle, that the line is kept for the
c     bias file header with its atoms as negative numbers, and that a
c     line for the classes replaced on every angle it matches is left
c     out of the header
c
c
      subroutine test_tbias_atoms
      use atoms
      use energi
      use tbias
      implicit none
      integer i,k,m
      integer ia,ib,ic,id
      integer jt(4,3)
      real*8 e,energy,eps
      real*8 etot,ebias
      real*8 eatom,eatom2
      real*8, allocatable :: gref(:,:)
      real*8, allocatable :: derivs(:,:)
      logical found
      character*24 atm,rev
      character*80 add(5)
      character*240 term
      character*(*) tname
      parameter (tname='test_tbias_atoms')
c
c
      eps = 1.0d-10
      call pushdir ('file/torsion')
c
c     a bias for atom classes, and the atoms of one matching angle
c
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
      allocate (gref(3,n))
      allocate (derivs(3,n))
      call assert_int (ntbias,3,tname//' class count')
      e = energy ()
      ebias = etb
      do k = 1, 3
         do m = 1, 4
            jt(m,k) = itbias(m,k)
         end do
      end do
      ia = itbias(1,1)
      ib = itbias(2,1)
      ic = itbias(3,1)
      id = itbias(4,1)
      write (atm,'(4i6)')  -ia,-ib,-ic,-id
      write (rev,'(4i6)')  -id,-ic,-ib,-ia
c
c     the same bias given by the atoms of that angle alone
c
      add(2) = 'torsion-bias '//atm//' 2.0 180.0 2'
      call tbias_load (2,add)
      call assert_int (ntbias,1,tname//' atom count')
      e = energy ()
      eatom = etb
      etot = et + etb
      call assert_logical (abs(eatom).gt.1.0d-3,.true.,
     &                     tname//' atom bias is nonzero')
      call gradient (e,gref)
c
c     the same change made to the torsion parameter of that angle
c
      add(1) = 'torsion '//atm//' -3.805 0.0 1 3.646 180.0 2 '//
     &            '1.239 0.0 3'
      call tbias_load (1,add)
      e = energy ()
      call assert_real (et,etot,eps,tname//' atom energy')
      call gradient (e,derivs)
      call assert_grad (derivs,gref,n,eps,tname//' atom gradient')
c
c     the atoms given in the reverse order
c
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias '//rev//' 2.0 180.0 2'
      call tbias_load (2,add)
      call assert_int (ntbias,1,tname//' reverse count')
      e = energy ()
      call assert_real (etb,eatom,eps,tname//' reverse energy')
c
c     a line for the atoms replaces the line for their classes
c
      add(2) = 'torsion-bias '//atm//' 0.5 0.0 1'
      call tbias_load (2,add)
      e = energy ()
      eatom2 = etb
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      add(3) = 'torsion-bias '//atm//' 0.5 0.0 1'
      call tbias_load (3,add)
      call assert_int (ntbias,3,tname//' replaced count')
      e = energy ()
      call assert_real (etb,ebias-eatom+eatom2,eps,
     &                  tname//' replaced energy')
c
c     the atom line is kept for the bias file header
c
      if (ib .gt. ic) then
         i = ia
         ia = id
         id = i
         i = ib
         ib = ic
         ic = i
      end if
      write (term,'(a,4i7)')  ' Torsion Bias Term',-ia,-ib,-ic,-id
      call assert_int (ntbterm,2,tname//' header terms')
      found = .false.
      do i = 1, ntbterm
         if (index(tbterm(i),trim(term)) .eq. 1)  found = .true.
      end do
      call assert_logical (found,.true.,tname//' header atom term')
c
c     zero amplitudes remove the bias from that angle
c
      add(3) = 'torsion-bias '//atm//' 0.0 0.0 1'
      call tbias_load (3,add)
      call assert_int (ntbias,2,tname//' removed count')
      e = energy ()
      call assert_real (etb,ebias-eatom,eps,tname//' removed energy')
c
c     a line for the classes replaced on every angle it matches sets
c     no bias, and is left out of the bias file header
c
      do k = 1, 3
         write (atm,'(4i6)')  (-jt(m,k),m=1,4)
         add(2+k) = 'torsion-bias '//atm//' 0.5 0.0 1'
      end do
      call tbias_load (5,add)
      call assert_int (ntbias,3,tname//' all replaced count')
      call assert_int (ntbterm,3,tname//' all replaced header terms')
      found = .false.
      do i = 1, ntbterm
         if (index(tbterm(i),' Torsion Bias Term      3      1'//
     &                       '      2      3') .eq. 1)  found = .true.
      end do
      call assert_logical (found,.false.,
     &                     tname//' replaced class not in header')
      deallocate (gref)
      deallocate (derivs)
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_tbias_grad  --  finite difference check  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_tbias_grad" compares the bias gradient with central finite
c     differences of the bias energy for a bias whose phases are not
c     0 or 180 degrees, and the virial with the sum of coordinates
c     times gradient that holds for a term with no lattice dependence
c
c
      subroutine test_tbias_grad
      use atoms
      use deriv
      use energi
      use tbias
      use virial
      implicit none
      integer i,j,k,m
      real*8 e,energy,h,old
      real*8 eplus,eminus,fd,dmax
      real*8 vsum(3,3)
      real*8 pos(3)
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: g(:,:)
      character*80 add(4)
      character*(*) tname
      parameter (tname='test_tbias_grad')
c
c
      call pushdir ('file/torsion')
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 1.3 30.0 1 0.7 -45.0 3 '//
     &            '0.4 120.0 4'
      call tbias_load (2,add)
      allocate (derivs(3,n))
      allocate (g(3,n))
      e = energy ()
      call assert_real (esum,etb,1.0d-12,tname//' only the bias')
      call gradient (e,derivs)
      do i = 1, n
         do j = 1, 3
            g(j,i) = detb(j,i)
         end do
      end do
c
c     central differences over the atoms of every biased torsion
c
      h = 1.0d-5
      dmax = 0.0d0
      do k = 1, ntbias
         do m = 1, 4
            i = itbias(m,k)
            do j = 1, 3
               if (j .eq. 1)  old = x(i)
               if (j .eq. 2)  old = y(i)
               if (j .eq. 3)  old = z(i)
               if (j .eq. 1)  x(i) = old + h
               if (j .eq. 2)  y(i) = old + h
               if (j .eq. 3)  z(i) = old + h
               eplus = energy ()
               if (j .eq. 1)  x(i) = old - h
               if (j .eq. 2)  y(i) = old - h
               if (j .eq. 3)  z(i) = old - h
               eminus = energy ()
               if (j .eq. 1)  x(i) = old
               if (j .eq. 2)  y(i) = old
               if (j .eq. 3)  z(i) = old
               fd = (eplus-eminus) / (2.0d0*h)
               dmax = max(dmax,abs(fd-g(j,i)))
            end do
         end do
      end do
      call assert_real (dmax,0.0d0,1.0d-6,tname//' finite difference')
c
c     the virial of a term with no lattice dependence
c
      do i = 1, 3
         do j = 1, 3
            vsum(j,i) = 0.0d0
         end do
      end do
      do k = 1, n
         pos(1) = x(k)
         pos(2) = y(k)
         pos(3) = z(k)
         do i = 1, 3
            do j = 1, 3
               vsum(j,i) = vsum(j,i) + pos(j)*g(i,k)
            end do
         end do
      end do
      call assert_grad (vir,vsum,3,1.0d-10,tname//' virial')
      deallocate (derivs)
      deallocate (g)
      call popdir
      call final
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_tbias_lambda  --  bias ignores the lambda  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_tbias_lambda" scales the torsions about the central bond
c     of a biased torsion by a torsional lambda, and checks that the
c     torsion energy changes while the bias energy does not
c
c
      subroutine test_tbias_lambda
      use atoms
      use energi
      use tbias
      implicit none
      integer ib,ic
      real*8 e,energy
      real*8 et0,etb0
      character*80 add(5)
      character*(*) tname
      parameter (tname='test_tbias_lambda')
c
c
      call pushdir ('file/torsion')
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
      ib = itbias(2,1)
      ic = itbias(3,1)
      e = energy ()
      et0 = et
      etb0 = etb
c
c     mutate the whole peptide and scale one rotatable bond
c
      add(3) = 'ligand -1 304'
      add(4) = 'tors-lambda 0.3'
      write (add(5),10)  ib,ic
   10 format ('rotatable-bond',2i6)
      call tbias_load (5,add)
      e = energy ()
      call assert_logical (abs(et-et0).gt.1.0d-4,.true.,
     &                     tname//' torsions scaled')
      call assert_real (etb,etb0,1.0d-12,tname//' bias unscaled')
      call popdir
      call final
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_tbias_respa  --  bias is a fast term  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_tbias_respa" checks that the multiple time step split
c     puts the bias with the fast valence terms only, so it is not
c     counted twice
c
c
      subroutine test_tbias_respa
      use atoms
      use energi
      implicit none
      real*8 e,energy,ebias
      real*8, allocatable :: derivs(:,:)
      character*80 add(4)
      character*(*) tname
      parameter (tname='test_tbias_respa')
c
c
      call pushdir ('file/torsion')
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
      allocate (derivs(3,n))
      e = energy ()
      ebias = etb
      call gradslow (e,derivs)
      call assert_real (e,0.0d0,0.0d0,tname//' slow energy')
      call gradfast (e,derivs)
      call assert_real (e,ebias,1.0d-12,tname//' fast energy')
      deallocate (derivs)
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_tbias_sample  --  bias sample averaging  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_tbias_sample" moves one atom of a biased torsion between
c     steps, in an order that makes later samples both exceed and
c     fall below the largest one so far, and checks that dynamics
c     samples the bias every "torsion-bias-interval" steps, leaves
c     the bias energy component alone, keeps a running average that
c     matches the direct average of the samples, and writes the
c     samples to the bias file, with the g kernel bias of an OST
c     history in the last column of an OST sample and zero otherwise
c
c
      subroutine test_tbias_sample
      use atoms
      use bath
      use dlmda
      use energi
      use math
      use mutant
      use ost
      use tbias
      use units
      implicit none
      integer i,j,k,ia
      integer istep,nrow
      integer order(6)
      real*8 e,energy
      real*8 x0,kt
      real*8 eplus,dir
      real*8 corr,cref
      real*8 vref,dgdl,dgdfl
      real*8 bsave(10)
      real*8 tab(5,10)
      logical found
      character*80 add(4)
      character*(*) tname
      real*8 tbias_avgref
      real*8 tbiascval
      parameter (tname='test_tbias_sample')
      data order  / 1, 3, 2, 5, 4, 6 /
c
c
      call tbias_scratch ('tbias_sample')
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      add(3) = 'torsion-bias-interval 5'
      call tbias_load (3,add)
      call assert_int (tbiasint,5,tname//' interval')
c
c     move along x in the direction that raises the bias
c
      ia = itbias(1,1)
      x0 = x(ia)
      e = energy ()
      eplus = etb
      x(ia) = x0 + 0.01d0
      e = energy ()
      dir = 1.0d0
      if (etb .lt. eplus)  dir = -1.0d0
c
c     start the bias file and take samples over thirty steps
c
      kelvin = 300.0d0
      call prttbiashead (0.001d0)
      etb = 123.0d0
      j = 0
      do istep = 1, 30
         if (mod(istep,5) .eq. 1)  j = j + 1
         k = order(j)
         x(ia) = x0 + dir*0.05d0*dble(k)
         call tbiasdyn (istep)
         if (mod(istep,5) .eq. 0)  then
            e = energy ()
            bsave(istep/5) = etb
            etb = 123.0d0
         end if
      end do
      call assert_real (etb,123.0d0,0.0d0,tname//' component kept')
      call assert_int (ntbsamp,6,tname//' sample count')
      call assert_int (tbstep(1),5,tname//' first step')
      call assert_int (tbstep(6),30,tname//' last step')
      call assert_real (tbtime0+dble(tbstep(6)-tbstep0)*tbdt,0.030d0,
     &                  1.0d-12,tname//' time')
      do i = 1, 6
         call assert_real (tbener(i),bsave(i),1.0d-12,
     &                     tname//' sample energy')
      end do
c
c     the running sum must match the direct exponential average
c
      kt = gasconst * 300.0d0
      cref = tbias_avgref (6,bsave,kt)
      corr = tbiascval ()
      call assert_real (corr,cref,1.0d-12,tname//' running average')
      call assert_logical (bsave(2).gt.bsave(1),.true.,
     &                     tname//' sample above the largest')
      call assert_logical (bsave(3).lt.bsave(2),.true.,
     &                     tname//' sample below the largest')
c
c     the samples are written to the bias file
c
      call savetbias
      call assert_int (ntbbuf,0,tname//' buffer emptied')
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,6,tname//' file rows')
      call assert_real (tab(4,nrow),bsave(6),1.0d-8,
     &                  tname//' file energy')
      call assert_real (tab(2,nrow),0.030d0,1.0d-12,tname//' file time')
      call assert_real (tab(5,nrow),0.0d0,0.0d0,
     &                  tname//' file no OST bias')
c
c     an OST sample keeps the g kernel bias of one deposited gaussian
c     at the current lambda and dU/dlambda
c
      call resetost (5,5,3)
      nlmdahist = 1
      call sethist (1,0.5d0,0.0d0,2.0d0*pi*wlmda*wflmda,wlmda,wflmda)
      call buildostindex
      ostinterpol = .false.
      lambda = 0.45d0
      dedl = 0.5d0
      call egkernel (vref,dgdl,dgdfl)
      use_ost = .true.
      call tbiasdyn (35)
      use_ost = .false.
      call assert_logical (vref.gt.0.1d0,.true.,tname//' OST bias set')
      call assert_int (ntbbuf,1,tname//' OST sample taken')
      call assert_real (tbvost(1),vref,1.0d-12,tname//' OST bias kept')
      call savetbias
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,7,tname//' OST file rows')
      call assert_real (tab(3,nrow),0.45d0,1.0d-6,
     &                  tname//' OST file lambda')
      call assert_real (tab(5,nrow),vref,1.0d-8,tname//' OST file bias')
      tbiasrun = .false.
      x(ia) = x0
      call popdir
      call tnist_clean ('tbias_sample')
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_tbias_add  --  store given bias samples  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_tbias_add" stores more given samples than the first
c     allocation of the sample buffer holds, in a run continued from
c     an earlier one, and checks that every sample is kept across the
c     growth of the buffer with its step offset, that the bias energy
c     component is left alone, that the running average matches the
c     direct average of the samples, and that the bias file rows give
c     the step, time, lambda, bias energy and OST bias of each sample
c
c
      subroutine test_tbias_add
      use bath
      use energi
      use tbias
      use units
      implicit none
      integer nadd
      parameter (nadd=70)
      integer i,k,nrow
      integer krow(4)
      real*8 kt,corr,cref
      real*8 dstep,dlmda,dener,dvost
      real*8 tbias_avgref
      real*8 tbiascval
      real*8 b(nadd),tab(5,nadd)
      logical found
      character*80 add(4)
      character*(*) tname
      parameter (tname='test_tbias_add')
      data krow  / 1, 64, 65, 70 /
c
c
      call tbias_scratch ('tbias_add')
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
c
c     start the bias file, then continue from step 1000 at 1 ps
c
      kelvin = 300.0d0
      call prttbiashead (0.001d0)
      call assert_logical (size(tbener).lt.nadd,.true.,
     &                     tname//' buffer must grow')
      tbstep0 = 1000
      tbtime0 = 1.0d0
c
c     store samples that both exceed and fall below the largest
c
      etb = 123.0d0
      do i = 1, nadd
         b(i) = 0.5d0*sin(0.7d0*dble(i)) + 0.01d0*dble(i)
         call tbiasadd (5*i,0.01d0*dble(i),b(i),0.001d0*dble(i))
      end do
      call assert_real (etb,123.0d0,0.0d0,tname//' component kept')
      call assert_int (ntbbuf,nadd,tname//' buffered samples')
      call assert_int (ntbsamp,nadd,tname//' sample count')
c
c     every sample is kept across the growth of the buffer
c
      dstep = 0.0d0
      dlmda = 0.0d0
      dener = 0.0d0
      dvost = 0.0d0
      do i = 1, nadd
         dstep = max(dstep,abs(dble(tbstep(i)-1000-5*i)))
         dlmda = max(dlmda,abs(tblmda(i)-0.01d0*dble(i)))
         dener = max(dener,abs(tbener(i)-b(i)))
         dvost = max(dvost,abs(tbvost(i)-0.001d0*dble(i)))
      end do
      call assert_real (dstep,0.0d0,0.0d0,tname//' steps kept')
      call assert_real (dlmda,0.0d0,0.0d0,tname//' lambdas kept')
      call assert_real (dener,0.0d0,0.0d0,tname//' energies kept')
      call assert_real (dvost,0.0d0,0.0d0,tname//' OST biases kept')
c
c     the running sum must match the direct exponential average
c
      kt = gasconst * 300.0d0
      cref = tbias_avgref (nadd,b,kt)
      corr = tbiascval ()
      call assert_real (corr,cref,1.0d-12,tname//' running average')
c
c     the samples are written to the bias file
c
      call savetbias
      call assert_int (ntbbuf,0,tname//' buffer emptied')
      call tbias_table ('trpcage.bias',nadd,nrow,tab,found)
      call assert_logical (found,.true.,tname//' file found')
      call assert_int (nrow,nadd,tname//' file rows')
      do k = 1, 4
         i = krow(k)
         call assert_int (nint(tab(1,i)),1000+5*i,tname//' file step')
         call assert_real (tab(2,i),1.0d0+0.005d0*dble(i),1.0d-8,
     &                     tname//' file time')
         call assert_real (tab(3,i),0.01d0*dble(i),1.0d-8,
     &                     tname//' file lambda')
         call assert_real (tab(4,i),b(i),1.0d-8,tname//' file energy')
         call assert_real (tab(5,i),0.001d0*dble(i),1.0d-8,
     &                     tname//' file OST bias')
      end do
      tbiasrun = .false.
      call popdir
      call tnist_clean ('tbias_add')
      call final
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_tbias_append  --  continued bias file  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_tbias_append" checks that an adaptive lambda run whose
c     history has earlier steps continues the latest bias file after
c     its last step and time, or after the restored history step when
c     that is later, taking samples on the steps an uninterrupted run
c     would sample, that a record cut short without a line end is
c     removed before new samples are appended, that a history with no
c     earlier steps starts a new version of the file, that a history
c     with earlier steps but no bias file starts one after its steps,
c     and that the bias terms in the file header must match those in
c     use
c
c
      subroutine test_tbias_append
      use bath
      use dlmda
      use mutant
      use tbias
      implicit none
      integer istep,nrow,unit
      integer freeunit
      real*8 tab(5,10)
      logical found,exist
      logical tbiasmatch
      character*80 add(4)
      character*(*) tname
      parameter (tname='test_tbias_append')
c
c
      call tbias_scratch ('tbias_append')
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      add(3) = 'torsion-bias-interval 5'
      call tbias_load (3,add)
      kelvin = 300.0d0
      lambda = 0.5d0
      use_ostdyn = .true.
      lmdasampmode = 'OST'
c
c     a history with no earlier steps starts a new file
c
      lmdastep = 0
      call prttbiashead (0.001d0)
      call tbiasdyn (5)
      call tbiasdyn (10)
      call savetbias
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,2,tname//' first rows')
      call fephas ('trpcage.bias',' Torsion Bias Term      3'//
     &             '      1      2      3',found)
      call assert_logical (found,.true.,tname//' header term')
c
c     a continued history appends after the last step and time
c
      lmdastep = 10
      call prttbiashead (0.001d0)
      call assert_int (tbstep0,10,tname//' last step')
      call assert_real (tbtime0,0.010d0,1.0d-12,tname//' last time')
      call tbiasdyn (5)
      call savetbias
      inquire (file='trpcage.bias_2',exist=exist)
      call assert_logical (exist,.false.,tname//' same file')
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,3,tname//' appended rows')
      call assert_real (tab(1,nrow),15.0d0,0.0d0,
     &                  tname//' appended step')
      call assert_real (tab(2,nrow),0.015d0,1.0d-12,
     &                  tname//' appended time')
c
c     a record cut short without a line end is removed first
c
      unit = freeunit ()
      open (unit=unit,file='trpcage.bias',status='old',
     &      access='stream',form='unformatted',position='append')
      write (unit)  '          20        0.0200'
      close (unit=unit)
      lmdastep = 15
      call prttbiashead (0.001d0)
      call assert_int (tbstep0,15,tname//' cut last step')
      call tbiasdyn (5)
      call savetbias
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,4,tname//' cut rows')
      call assert_real (tab(1,nrow),20.0d0,0.0d0,tname//' cut step')
      call assert_real (tab(3,nrow),0.5d0,1.0d-12,tname//' cut lambda')
c
c     a history restored past the last sample, as after a run that
c     ended between samples, sets the step and time of new samples,
c     which stay on the steps of an uninterrupted run
c
      lmdastep = 23
      call prttbiashead (0.001d0)
      call assert_int (tbstep0,23,tname//' history step')
      call assert_real (tbtime0,0.023d0,1.0d-12,tname//' history time')
      do istep = 1, 5
         call tbiasdyn (istep)
      end do
      call savetbias
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,5,tname//' history rows')
      call assert_real (tab(1,nrow),25.0d0,0.0d0,
     &                  tname//' history sample step')
      call assert_real (tab(2,nrow),0.025d0,1.0d-12,
     &                  tname//' history sample time')
c
c     a history step before the last sample keeps the last sample
c
      lmdastep = 24
      call prttbiashead (0.001d0)
      call assert_int (tbstep0,25,tname//' earlier history step')
c
c     a history with no earlier steps starts a new version
c
      lmdastep = 0
      call prttbiashead (0.001d0)
      inquire (file='trpcage.bias_2',exist=exist)
      call assert_logical (exist,.true.,tname//' new version')
c
c     a history with earlier steps but no bias file starts a new
c     file whose steps and times follow those of the history
c
      call execute_command_line ('rm -f trpcage.bias trpcage.bias_*')
      lmdastep = 40
      call prttbiashead (0.001d0)
      call assert_int (tbstep0,40,tname//' new file history step')
      call assert_real (tbtime0,0.040d0,1.0d-12,
     &                  tname//' new file history time')
      call tbiasdyn (5)
      call savetbias
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,1,tname//' new file rows')
      call assert_real (tab(1,nrow),45.0d0,0.0d0,
     &                  tname//' new file sample step')
      call assert_real (tab(2,nrow),0.045d0,1.0d-12,
     &                  tname//' new file sample time')
c
c     a changed bias amplitude no longer matches the file header
c
      call assert_logical (tbiasmatch('trpcage.bias'),.true.,
     &                     tname//' terms match')
      call final
      add(2) = 'torsion-bias 3 1 2 3 3.0 180.0 2'
      call tbias_load (3,add)
      call assert_logical (tbiasmatch('trpcage.bias'),.false.,
     &                     tname//' terms differ')
      tbiasrun = .false.
      use_ostdyn = .false.
      lmdasampmode = 'NONE'
      call popdir
      call tnist_clean ('tbias_append')
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_tbias_window  --  production steps only  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_tbias_window" runs the bias sampling over a schedule of
c     five lambda windows of forty steps, twenty of them for
c     equilibration, and checks that only production steps are
c     sampled, each with the lambda of its window
c
c
      subroutine test_tbias_window
      use bath
      use energi
      use tbias
      implicit none
      integer i,w
      integer istep
      real*8 e,energy
      real*8 lref
      character*80 add(4)
      character*(*) tname
      parameter (tname='test_tbias_window')
c
c
      call tbias_scratch ('tbias_window')
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      add(3) = 'torsion-bias-interval 5'
      call tbias_load (3,add)
      e = energy ()
      kelvin = 300.0d0
      call resetti (5,10,40,20)
      call prttbiashead (0.001d0)
      do istep = 1, 200
         call tidynstep (istep)
      end do
c
c     four samples in the second half of each window
c
      call assert_int (ntbsamp,20,tname//' sample count')
      do i = 1, 20
         w = (i-1)/4 + 1
         call assert_int (tbstep(i),40*(w-1)+20+5*(mod(i-1,4)+1),
     &                    tname//' sample step')
         lref = 1.0d0 - dble(w-1)/4.0d0
         call assert_real (tblmda(i),lref,1.0d-12,
     &                     tname//' sample lambda')
      end do
      call clearti
      tbiasrun = .false.
      call popdir
      call tnist_clean ('tbias_window')
      call final
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_tbias_refuse  --  refused bias input  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_tbias_refuse" checks that two bias lines for the same
c     classes are refused, that a line matching no torsion is
c     reported but not a line for classes replaced by atom lines on
c     every angle it matches, and that the Hessian and potential
c     smoothing refuse the bias
c
c
      subroutine test_tbias_refuse
      use tbias
      implicit none
      integer k,m,ist
      character*24 atm
      character*80 add(2),line(3)
      logical found
      character*(*) tname
      parameter (tname='test_tbias_refuse')
c
c
      call tbias_scratch ('tbias_refuse')
c
c     a line for the classes replaced by atom lines on every angle
c     it matches still matched them, so it is not reported
c
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
      call assert_int (ntbias,3,tname//' replaced class count')
      do k = 1, 3
         write (atm,'(4i6)')  (-itbias(m,k),m=1,4)
         line(k) = 'torsion-bias '//atm//' 0.5 0.0 1'
      end do
      call final
      call tbias_newkey (add(1),add(2),line(1))
      call tnist_append ('trpcage.key',line(2))
      call tnist_append ('trpcage.key',line(3))
      call run_prog ('analyze','trpcage E','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call assert_int (ist,0,tname//' replaced class status')
      call fephas ('out.txt','Matches no Torsion',found)
      call assert_logical (found,.false.,
     &                     tname//' replaced class not reported')
c
c     two lines for the same classes in opposite orders
c
      call tbias_newkey ('tbiasterm','torsion-bias 3 1 2 3 2.0 180.0 2',
     &                   'torsion-bias 3 2 1 3 1.0 180.0 2')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call fephas ('out.txt','More than One TORSION-BIAS',found)
      call assert_logical (found,.true.,tname//' duplicate refused')
c
c     a line that matches no torsion leaves the term off
c
      call tbias_newkey ('tbiasterm','torsion-bias 99 98 97 96 1.0 '//
     &                   '0.0 1',' ')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call assert_int (ist,0,tname//' no match status')
      call fephas ('out.txt','Matches no Torsion',found)
      call assert_logical (found,.true.,tname//' no match warning')
      call fephas ('out.txt',' Torsion Bias  ',found)
      call assert_logical (found,.false.,tname//' no match term off')
c
c     a later term with a fold outside 1 to 6, or a fold used twice
c
      call tbias_newkey ('tbiasterm','torsion-bias 3 1 2 3 2.0 180.0 '//
     &                   '2 1.0 0.0 7',' ')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Different Folds from 1 to 6',found)
      call assert_logical (found,.true.,tname//' fold range refused')
      call tbias_newkey ('tbiasterm','torsion-bias 3 1 2 3 2.0 180.0 '//
     &                   '2 0.0 0.0 2',' ')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Different Folds from 1 to 6',found)
      call assert_logical (found,.true.,tname//' fold repeat refused')
c
c     atom numbers mixed with atom classes
c
      call tbias_newkey ('tbiasterm','torsion-bias -3 1 2 3 1.0 0.0 1',
     &                   ' ')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Four Negative Atom Numbers',found)
      call assert_logical (found,.true.,tname//' mixed signs refused')
c
c     atoms that are not a torsional angle
c
      call tbias_newkey ('tbiasterm','torsion-bias -1 -2 -3 -400 1.0 '//
     &                   '0.0 1',' ')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','TORSION-BIAS Atoms Match no Torsion',
     &             found)
      call assert_logical (found,.true.,tname//' atom no match refused')
c
c     two lines for the same atoms in opposite orders
c
      call tbias_newkey ('tbiasterm','torsion-bias -1 -2 -3 -4 1.0 '//
     &                   '0.0 1','torsion-bias -4 -3 -2 -1 1.0 0.0 1')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','More than One TORSION-BIAS',found)
      call assert_logical (found,.true.,
     &                     tname//' atom duplicate refused')
c
c     atoms given in the parameter file
c
      call tbias_newkey ('tbiasterm',' ',' ')
      call execute_command_line ('cp ../commit_6fe8e913/'//
     &        'amoebapro13.prm tbprm.prm ; sed -i '//
     &        '"s#^parameters.*#parameters tbprm#" trpcage.key')
      call tnist_append ('tbprm.prm','torsion-bias -1 -2 -3 -4 1.0 '//
     &                   '0.0 1')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Atom-Specific TORSION-BIAS Only in the'//
     &             ' Keyfile',found)
      call assert_logical (found,.true.,tname//' atom prm refused')
c
c     the analytical Hessian
c
      call tbias_newkey ('tbiasterm','torsion-bias 3 1 2 3 2.0 180.0 2',
     &                   ' ')
      call run_prog ('testhess','trpcage Y N','out.txt',ist)
      call fephas ('out.txt','Torsion Bias Is Not Available for the'//
     &             ' Hessian',found)
      call assert_logical (found,.true.,tname//' Hessian refused')
c
c     potential energy smoothing
c
      call tbias_newkey ('tbiasterm','torsion-bias 3 1 2 3 2.0 180.0 2',
     &                   'smoothing dem')
      call tnist_append ('trpcage.key','deform 0.0')
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Not Available with Potential Smoothing',
     &             found)
      call assert_logical (found,.true.,tname//' smoothing refused')
   10 continue
      call popdir
      call tnist_clean ('tbias_refuse')
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_tbias_partition  --  bias over atoms  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_tbias_partition" checks that the energy breakdown over
c     atoms from "analyze" lists the torsional bias only when the
c     bias is in use, so that other output keeps its layout
c
c
      subroutine test_tbias_partition
      implicit none
      integer ist
      logical found
      character*(*) tname
      parameter (tname='test_tbias_partition')
c
c
      call tbias_scratch ('tbias_partition')
      call tbias_newkey ('tbiasterm','torsion-bias 3 1 2 3 2.0 180.0 2',
     &                   ' ')
      call run_prog ('analyze','trpcage A 1','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call assert_int (ist,0,tname//' status')
      call fephas ('out.txt','ETB',found)
      call assert_logical (found,.true.,tname//' bias listed')
      call tbias_newkey (' ',' ',' ')
      call run_prog ('analyze','trpcage A 1','out.txt',ist)
      call fephas ('out.txt','Breakdown over Atoms',found)
      call assert_logical (found,.true.,tname//' breakdown written')
      call fephas ('out.txt','ETB',found)
      call assert_logical (found,.false.,tname//' no bias not listed')
   10 continue
      call popdir
      call tnist_clean ('tbias_partition')
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_tbias_dynamic  --  bias file and its log  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_tbias_dynamic" runs short dynamics with a bias and checks
c     the bias file header and samples, that the printed correction
c     matches the samples in the file, that a second run writes a new
c     version of the file, and that a run at constant energy writes
c     the samples but prints no correction
c
c
      subroutine test_tbias_dynamic
      use units
      implicit none
      integer ist,nrow
      real*8 value,err,temp
      real*8 kt,cref
      real*8 tbias_avgref
      real*8 tab(5,10)
      logical found,exist
      character*(*) tname
      parameter (tname='test_tbias_dynamic')
c
c
      call tbias_scratch ('tbias_dynamic')
      call tbias_newkey ('tbiasterm','torsion-bias 3 1 2 3 2.0 180.0 2',
     &                   'torsion-bias-interval 5')
      call run_prog ('dynamic','trpcage 20 1.0 0.01 2 300','out.txt',
     &               ist)
      if (ist .eq. -1)  goto 10
      call assert_int (ist,0,tname//' status')
c
c     the header gives the temperature, and four samples follow
c
      call barfind ('trpcage.bias','Simulation Temperature (Kelvin)',
     &              found,temp,err)
      call assert_real (temp,300.0d0,0.0d0,tname//' temperature')
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,4,tname//' sample count')
      call assert_real (tab(1,nrow),20.0d0,0.0d0,tname//' last step')
c
c     the printed correction is the average over the file samples
c
      kt = gasconst * 300.0d0
      cref = tbias_avgref (nrow,tab(4,1:nrow),kt)
      call barfind ('out.txt','Bias Correction :',found,value,err)
      call assert_logical (found,.true.,tname//' correction printed')
      call assert_real (value,cref,1.0d-4,tname//' correction value')
c
c     a second run keeps the first file and starts a new version
c
      call run_prog ('dynamic','trpcage 10 1.0 0.01 2 300','out.txt',
     &               ist)
      inquire (file='trpcage.bias_2',exist=exist)
      call assert_logical (exist,.true.,tname//' new version')
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,4,tname//' first file kept')
c
c     constant energy dynamics has no temperature for a correction
c
      call run_prog ('dynamic','trpcage 10 1.0 0.01 1','out.txt',ist)
      call assert_int (ist,0,tname//' constant energy status')
      call tbias_table ('trpcage.bias_3',10,nrow,tab,found)
      call assert_int (nrow,2,tname//' constant energy samples')
      call fephas ('out.txt','Bias Correction',found)
      call assert_logical (found,.false.,
     &                     tname//' constant energy no correction')
   10 continue
      call popdir
      call tnist_clean ('tbias_dynamic')
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_tbias_analyze  --  correction from file  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_tbias_analyze" runs "analyzelmda" on bias files with known
c     answers: two samples at 300 K whose correction and effective
c     sample size have closed forms, the same file with the first
c     sample skipped, two lambda windows of constant bias, lambda
c     bins of a moving lambda with and without OST weights, and a
c     file with no samples, which is refused
c
c     tb_two.bias holds biases 0 and 1 at times 0.1 and 0.2 ps, and
c     tb_win.bias holds biases 0 and 0 at lambda 0 and 2 and 2 at
c     lambda 1, written by a TI run; tb_ost.bias holds bias and OST
c     bias pairs (0,0) and (1,1) at lambda 0 and 0.01, (0,0) at 0.5,
c     and (2,0), (2,0.5) and (2,3) at 0.99, 0.99 and 1; tb_meta.bias
c     and tb_abf.bias hold biases 1 and 3 at lambda 0.02 and 0.98
c
c
      subroutine test_tbias_analyze
      use units
      implicit none
      integer i,ist,nwin
      real*8 kt,w,eps
      real*8 value,err
      real*8 cref,eref
      real*8 c1,c2
      real*8 wl(4),wc(4)
      real*8 we(4),ws(4)
      logical found
      character*4 mfile(2)
      data mfile  / 'meta', 'abf ' /
      character*(*) tname
      parameter (tname='test_tbias_analyze')
c
c
      eps = 1.0d-4
      call pushdir ('file/analyzelmda')
c
c     two samples, with the closed form correction and Kish size
c
      kt = gasconst * 300.0d0
      w = exp(1.0d0/kt)
      cref = -kt * log(0.5d0*(1.0d0+w))
      eref = (1.0d0+w)**2 / (1.0d0+w*w)
      call lmdawipe ('tb_two')
      call run_prog ('analyzelmda','6 tb_two','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call assert_int (ist,0,tname//' two status')
      call barfind ('tb_two.biasenergy',' Bias Correction   ',found,
     &              value,err)
      call assert_real (value,cref,eps,tname//' two correction')
      call barfind ('tb_two.biasenergy','Effective Samples',found,
     &              value,err)
      call assert_real (value,eref,0.06d0,tname//' two size')
      call barfind ('tb_two.biasenergy','Bias Samples Used :',found,
     &              value,err)
      call assert_real (value,2.0d0,0.0d0,tname//' two used')
c
c     the first sample skipped by time
c
      call lmdawipe ('tb_two')
      call run_prog ('analyzelmda','6 tb_two 0.15','out.txt',ist)
      call barfind ('tb_two.biasenergy',' Bias Correction   ',found,
     &              value,err)
      call assert_real (value,-1.0d0,eps,tname//' skip correction')
      call barfind ('tb_two.biasenergy','Bias Samples Used :',found,
     &              value,err)
      call assert_real (value,1.0d0,0.0d0,tname//' skip used')
      call lmdawipe ('tb_two')
c
c     one correction per lambda window, in order of lambda
c
      call lmdawipe ('tb_win')
      call run_prog ('analyzelmda','6 tb_win','out.txt',ist)
      call assert_int (ist,0,tname//' window status')
      call tbias_wins ('tb_win.biasenergy',nwin,wl,we,wc,ws)
      call assert_int (nwin,2,tname//' window count')
      call assert_real (wl(1),0.0d0,eps,tname//' window 1 lambda')
      call assert_real (wc(1),0.0d0,eps,tname//' window 1 correction')
      call assert_real (ws(1),0.0d0,eps,tname//' window 1 error')
      call assert_real (we(1),2.0d0,0.06d0,tname//' window 1 size')
      call assert_real (wl(2),1.0d0,eps,tname//' window 2 lambda')
      call assert_real (wc(2),-2.0d0,eps,tname//' window 2 correction')
      call barfind ('tb_win.biasenergy','Correction Change',found,
     &              value,err)
      call assert_real (value,-2.0d0,eps,tname//' window change')
      call barfind ('tb_win.biasenergy','Highest Lambda',found,
     &              value,err)
      call assert_real (value,1.0d0,eps,tname//' window highest')
      call lmdawipe ('tb_win')
c
c     OST samples in the default 20 bins, weighted by the OST bias
c
      c1 = -kt * log((1.0d0+exp(2.0d0/kt))/(1.0d0+exp(1.0d0/kt)))
      call lmdawipe ('tb_ost')
      call run_prog ('analyzelmda','6 tb_ost','out.txt',ist)
      call assert_int (ist,0,tname//' ost status')
      call tbias_wins ('tb_ost.biasenergy',nwin,wl,we,wc,ws)
      call assert_int (nwin,3,tname//' ost bin count')
      call assert_real (wl(1),0.025d0,eps,tname//' ost bin 1 lambda')
      call assert_real (wc(1),c1,eps,tname//' ost bin 1 correction')
      eref = (1.0d0+exp(2.0d0/kt))**2 / (1.0d0+exp(4.0d0/kt))
      call assert_real (we(1),eref,0.06d0,tname//' ost bin 1 size')
      call assert_real (wl(2),0.525d0,eps,tname//' ost bin 2 lambda')
      call assert_real (wc(2),0.0d0,eps,tname//' ost bin 2 correction')
      call assert_real (wl(3),0.975d0,eps,tname//' ost bin 3 lambda')
      call assert_real (wc(3),-2.0d0,eps,tname//' ost bin 3 correction')
      call assert_real (ws(3),0.0d0,eps,tname//' ost bin 3 error')
      call barfind ('tb_ost.biasenergy','Correction Change',found,
     &              value,err)
      call assert_real (value,-2.0d0-c1,eps,tname//' ost change')
      call fephas ('tb_ost.biasenergy','Needs Samples in the Bins',
     &             found)
      call assert_logical (found,.false.,tname//' ost end bins found')
      call lmdawipe ('tb_ost')
c
c     the same samples in two bins given on the command line
c
      c2 = -kt * log((1.0d0+exp(2.0d0/kt)+exp(2.5d0/kt)
     &                   +exp(5.0d0/kt))
     &               / (2.0d0+exp(0.5d0/kt)+exp(3.0d0/kt)))
      call run_prog ('analyzelmda','6 tb_ost 0 2','out.txt',ist)
      call barfind ('tb_ost.biasenergy','Lambda Bins :',found,
     &              value,err)
      call assert_real (value,2.0d0,0.0d0,tname//' ost two bins')
      call tbias_wins ('tb_ost.biasenergy',nwin,wl,we,wc,ws)
      call assert_int (nwin,2,tname//' ost two bin count')
      call assert_real (wl(2),0.75d0,eps,tname//' ost two bin lambda')
      call assert_real (wc(1),c1,eps,tname//' ost two bin 1')
      call assert_real (wc(2),c2,eps,tname//' ost two bin 2')
      call lmdawipe ('tb_ost')
c
c     no change in correction once the bin at lambda 0 is skipped
c
      call run_prog ('analyzelmda','6 tb_ost 0.25','out.txt',ist)
      call tbias_wins ('tb_ost.biasenergy',nwin,wl,we,wc,ws)
      call assert_int (nwin,2,tname//' ost skipped bin count')
      call fephas ('tb_ost.biasenergy','Needs Samples in the Bins',
     &             found)
      call assert_logical (found,.true.,tname//' ost end bin needed')
      call fephas ('tb_ost.biasenergy','Correction Change  ',found)
      call assert_logical (found,.false.,tname//' ost no change')
      call lmdawipe ('tb_ost')
c
c     metadynamics and adaptive biasing force bins, with no weights
c
      do i = 1, 2
         call lmdawipe ('tb_'//trim(mfile(i)))
         call run_prog ('analyzelmda','6 tb_'//trim(mfile(i)),
     &                  'out.txt',ist)
         call tbias_wins ('tb_'//trim(mfile(i))//'.biasenergy',nwin,
     &                    wl,we,wc,ws)
         call assert_int (nwin,2,tname//' '//trim(mfile(i))//' bins')
         call assert_real (wl(1),0.025d0,eps,
     &                     tname//' '//trim(mfile(i))//' bin lambda')
         call assert_real (wc(1),-1.0d0,eps,
     &                     tname//' '//trim(mfile(i))//' bin 1')
         call assert_real (wc(2),-3.0d0,eps,
     &                     tname//' '//trim(mfile(i))//' bin 2')
         call lmdawipe ('tb_'//trim(mfile(i)))
      end do
c
c     no correction for an empty file
c
      call lmdawipe ('tb_empty')
      call run_prog ('analyzelmda','6 tb_empty','out.txt',ist)
      call fephas ('out.txt','No Bias Energy Samples Found',found)
      call assert_logical (found,.true.,tname//' empty refused')
      call lmdawipe ('tb_empty')
c
c     a final sample cut short is left out, but a sample of the
c     wrong width before the last one stops the analysis
c
      call lmdawipe ('tb_cut')
      call run_prog ('analyzelmda','6 tb_cut','out.txt',ist)
      call barfind ('tb_cut.biasenergy','Bias Samples Read :',found,
     &              value,err)
      call assert_real (value,2.0d0,0.0d0,tname//' cut read')
      call barfind ('tb_cut.biasenergy',' Bias Correction   ',found,
     &              value,err)
      call assert_real (value,cref,eps,tname//' cut correction')
      call lmdawipe ('tb_cut')
      call lmdawipe ('tb_long')
      call run_prog ('analyzelmda','6 tb_long','out.txt',ist)
      call fephas ('out.txt','Unreadable Record',found)
      call assert_logical (found,.true.,tname//' long row refused')
      call lmdawipe ('tb_long')
   10 continue
      call execute_command_line ('rm -f out.txt')
      call popdir
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_tbias_arc  --  bias from an archive  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_tbias_arc" runs "analyzelmda" on an archive of two copies
c     of the trpcage fixture, which must write a bias file with the
c     bias energy of the fixture for each frame and a correction of
c     minus that energy from two equal samples
c
c
      subroutine test_tbias_arc
      use energi
      implicit none
      integer ist,nrow
      real*8 e,energy,eref
      real*8 value,err
      real*8 tab(5,10)
      logical found
      character*80 add(4)
      character*(*) tname
      parameter (tname='test_tbias_arc')
c
c
      call pushdir ('file/torsion')
      add(1) = 'tbiasterm'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
      e = energy ()
      eref = etb
      call popdir
      call final
c
c     bias energies from an archive of two equal frames
c
      call tbias_scratch ('tbias_arc')
      call tbias_newkey (add(1),add(2),' ')
      call execute_command_line ('cat trpcage.xyz trpcage.xyz > '//
     &                           'trpcage.arc')
      call run_prog ('analyzelmda','6 trpcage.arc 300 2.0',
     &               'out.txt',ist)
      if (ist .eq. -1)  goto 10
      call assert_int (ist,0,tname//' status')
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,2,tname//' frames')
      call assert_real (tab(2,nrow),4.0d0,1.0d-12,tname//' frame time')
      call assert_real (tab(4,nrow),eref,1.0d-8,tname//' frame energy')
      call barfind ('trpcage.biasenergy',' Bias Correction   ',found,
     &              value,err)
      call assert_real (value,-eref,1.0d-4,tname//' correction')
   10 continue
      call popdir
      call tnist_clean ('tbias_arc')
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine tbias_load  --  trpcage with added lines  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "tbias_load" sets up the trpcage fixture from its keyfile with
c     the given lines added, from the current directory
c
c
      subroutine tbias_load (nadd,add)
      implicit none
      integer i,nadd
      integer ikey,itmp
      integer freeunit
      character*(*) add(*)
      character*240 record
      character*240 tmpkey
c
c
      tmpkey = 'tinkertest-tbias.key'
      ikey = freeunit ()
      open (unit=ikey,file='trpcage.key',status='old')
      itmp = freeunit ()
      open (unit=itmp,file=tmpkey,status='replace')
   10 continue
      read (ikey,20,end=30)  record
   20 format (a240)
      write (itmp,40)  trim(record)
      goto 10
   30 continue
      do i = 1, nadd
         write (itmp,40)  trim(add(i))
      end do
   40 format (a)
      close (unit=ikey)
      close (unit=itmp)
      call loadfix ('trpcage',tmpkey)
      itmp = freeunit ()
      open (unit=itmp,file=tmpkey,status='old')
      close (unit=itmp,status='delete')
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine tbias_scratch  --  enter a scratch directory  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "tbias_scratch" makes a scratch directory beside the fixtures
c     holding the trpcage coordinates and keyfile, and enters it, so
c     files written by a case cannot collide with another test
c
c
      subroutine tbias_scratch (work)
      implicit none
      character*(*) work
      character*512 cmd
c
c
      call pushdir ('file')
      cmd = 'rm -rf '//trim(work)//' ; mkdir -p '//trim(work)//' ; '//
     &      'cp torsion/trpcage.xyz torsion/trpcage.key '//trim(work)
      call execute_command_line (cmd)
      call popdir
      call pushdir ('file/'//trim(work))
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine tbias_newkey  --  rewrite the trpcage key  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "tbias_newkey" rewrites "trpcage.key" in a scratch directory
c     as the fixture keyfile with up to three lines added
c
c
      subroutine tbias_newkey (add1,add2,add3)
      implicit none
      character*(*) add1,add2,add3
c
c
      call execute_command_line ('cp ../torsion/trpcage.key .')
      if (add1 .ne. ' ')  call tnist_append ('trpcage.key',add1)
      if (add2 .ne. ' ')  call tnist_append ('trpcage.key',add2)
      if (add3 .ne. ' ')  call tnist_append ('trpcage.key',add3)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine tbias_table  --  samples of a bias file  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "tbias_table" counts the samples of a bias file and returns the
c     step, time, lambda, bias energy and OST bias of each of the
c     first "maxrow" samples; "found" is false if there is no file
c
c
      subroutine tbias_table (fname,maxrow,nrow,tab,found)
      implicit none
      integer i,k,nrow,ios
      integer maxrow
      integer unit,freeunit
      real*8 tab(5,*)
      logical found,header
      character*(*) fname
      character*240 line
c
c
      nrow = 0
      found = .false.
      do i = 1, maxrow
         do k = 1, 5
            tab(k,i) = 0.0d0
         end do
      end do
      unit = freeunit ()
      open (unit=unit,file=fname,status='old',iostat=ios)
      if (ios .ne. 0)  return
      found = .true.
      header = .true.
   10 continue
      read (unit,'(a)',iostat=ios)  line
      if (ios .ne. 0)  goto 20
      if (header) then
         if (index(line,'Time (ps)') .ne. 0)  header = .false.
      else if (line .ne. ' ') then
         nrow = nrow + 1
         if (nrow .le. maxrow) then
            read (line,*,iostat=ios)  (tab(k,nrow),k=1,5)
         end if
      end if
      goto 10
   20 continue
      close (unit=unit)
      return
      end
c
c
c     #########################################################
c     ##                                                     ##
c     ##  function tbias_avgref  --  direct bias correction  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "tbias_avgref" finds the bias correction -kT ln <exp(b/kT)>
c     of "n" bias energy samples directly, relative to the largest
c     sample, as the reference for the running and printed values
c
c
      function tbias_avgref (n,b,kt)
      implicit none
      integer i,n
      real*8 tbias_avgref
      real*8 kt,bmax,s
      real*8 b(*)
c
c
      bmax = b(1)
      do i = 2, n
         bmax = max(bmax,b(i))
      end do
      s = 0.0d0
      do i = 1, n
         s = s + exp((b(i)-bmax)/kt)
      end do
      tbias_avgref = -bmax - kt*log(s/dble(n))
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine tbias_wins  --  window table of a correction  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "tbias_wins" reads the lambda, effective sample size, correction
c     and error of each window or bin from the table of a bias
c     correction file, with zero error for a window without one; the
c     table ends at the first blank line after its rows
c
c
      subroutine tbias_wins (fname,nwin,wl,we,wc,ws)
      implicit none
      integer j,ns,nwin,ios
      integer unit,freeunit
      real*8 wl(*),we(*)
      real*8 wc(*),ws(*)
      character*(*) fname
      character*240 line
c
c
      nwin = 0
      unit = freeunit ()
      open (unit=unit,file=fname,status='old',iostat=ios)
      if (ios .ne. 0)  return
   10 continue
      read (unit,'(a)',iostat=ios)  line
      if (ios .ne. 0)  goto 30
      if (index(line,'Samples') .eq. 0 .or.
     &    index(line,'Effective') .eq. 0)  goto 10
   20 continue
      read (unit,'(a)',iostat=ios)  line
      if (ios .ne. 0)  goto 30
      if (line .eq. ' ') then
         if (nwin .gt. 0)  goto 30
         goto 20
      end if
      nwin = nwin + 1
      ws(nwin) = 0.0d0
      read (line,*,iostat=ios)  j,wl(nwin),ns,we(nwin),wc(nwin),
     &                          ws(nwin)
      goto 20
   30 continue
      close (unit=unit)
      return
      end
