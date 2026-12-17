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
c     lambda that scales the torsions about a rotatable bond; the
c     "tortors-bias" grids of the same term are checked against the
c     same grids given as torsion-torsion parameters
c
c
      subroutine test_tbias
      implicit none
      logical skiptest,skipgroup
      character*(*) tname
      parameter (tname='test_tbias')
c
c
      if (skipgroup(tname,'tbias tortor'))  return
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
      if (.not. skiptest(tname//'_running','tbias',1))
     &   call test_tbias_running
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
      if (.not. skiptest(tname//'_ttread','tbias tortor',1))
     &   call test_tbias_ttread
      if (.not. skiptest(tname//'_ttequiv','tbias tortor',1))
     &   call test_tbias_ttequiv
      if (.not. skiptest(tname//'_ttatom','tbias tortor',1))
     &   call test_tbias_ttatom
      if (.not. skiptest(tname//'_ttgrad','tbias tortor',1))
     &   call test_tbias_ttgrad
      if (.not. skiptest(tname//'_ttheader','tbias tortor',2))
     &   call test_tbias_ttheader
      if (.not. skiptest(tname//'_ttrefuse','tbias tortor',3))
     &   call test_tbias_ttrefuse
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
c     component is left alone, that each lambda keeps its own running
c     correction across the growth of the window arrays, and that the
c     bias file rows give the step, time, lambda, bias energy and OST
c     bias of each sample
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
      real*8 corr
      real*8 dstep,dlmda,dener,dvost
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
c     each lambda has its own window, at the lambda as the file
c     records it, past the first allocation of the window arrays,
c     and the latest holds the last sample alone, whose OST weight
c     cancels
c
      call assert_logical (nadd.gt.tbnbin,.true.,
     &                     tname//' window arrays must grow')
      call assert_int (ntbwin,nadd,tname//' one window per lambda')
      call assert_real (tbwlmda(nadd),0.01d0*dble(nadd),1.0d-12,
     &                  tname//' last window lambda')
      corr = tbiascval ()
      call assert_real (corr,-b(nadd),1.0d-12,tname//' latest window')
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
c     that the samples already in a continued file count toward the
c     running correction and are printed at the end of a run before
c     any new sample, and that the bias terms in the file header must
c     match those in use
c
c
      subroutine test_tbias_append
      use bath
      use dlmda
      use mutant
      use tbias
      implicit none
      integer istep,nrow,unit
      integer k,n
      real*8 wl0,c0
      integer freeunit
      real*8 tab(5,10)
      real*8 tbiascw
      real*8 tbias_avgref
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
      call assert_int (ntbwin,1,tname//' file rows pooled bins')
      call assert_int (tbwcnt(1),2,tname//' file rows pooled')
      call assert_int (ntbsamp,0,tname//' file rows not run samples')
      call tbias_endrow (1,k,wl0,n,c0,found)
      call assert_logical (found,.true.,tname//' end table unsampled')
      call assert_int (n,2,tname//' end table file samples')
      call tbiasdyn (5)
      call savetbias
      inquire (file='trpcage.bias_2',exist=exist)
      call assert_logical (exist,.false.,tname//' same file')
      call tbias_table ('trpcage.bias',10,nrow,tab,found)
      call assert_int (nrow,3,tname//' appended rows')
c
c     the running correction covers the earlier and new samples
c
      call assert_int (tbwcnt(1),3,tname//' pooled with new sample')
      call assert_real (tbiascw(tbwsum(1,1),tbkt),
     &                  tbias_avgref(nrow,tab(4,1:nrow),tbkt),1.0d-6,
     &                  tname//' pooled correction')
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
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_tbias_running  --  running windows  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_tbias_running" stores given samples in an OST run, whose
c     samples fall in 20 lambda bins weighted by the g kernel bias,
c     and in a TI run over a schedule of three windows, and checks
c     the running correction and effective size of each bin or
c     window against direct sums over its samples, that the change
c     in correction runs between the lowest and highest lambda
c     sampled so far, printed as n/a until two bins or windows hold
c     samples, at each number of printed digits, that the end table
c     lists the windows in order of lambda, that a lambda just below
c     a bin edge falls in the bin of the lambda the file records,
c     that TORSION-BIAS-NBIN sets the bins, and that a single bin
c     has no change in correction
c
c     the OST samples are those of tb_ost.bias in test_tbias_analyze
c
c
      subroutine test_tbias_running
      use bath
      use dlmda
      use inform
      use tbias
      use units
      implicit none
      integer i,k,n
      integer idig,dsave
      integer ndig(3)
      real*8 kt,dc,c1,ess
      real*8 wl0,c0
      real*8 value,err,tol
      real*8 sl(6),sb(6),sv(6)
      real*8 tbiascw
      logical found
      character*80 add(4)
      character*(*) tname
      parameter (tname='test_tbias_running')
      data sl  / 0.0d0, 0.01d0, 0.5d0, 0.99d0, 0.99d0, 1.0d0 /
      data sb  / 0.0d0, 1.0d0, 0.0d0, 2.0d0, 2.0d0, 2.0d0 /
      data sv  / 0.0d0, 1.0d0, 0.0d0, 0.0d0, 0.5d0, 3.0d0 /
      data ndig  / 4, 6, 8 /
c
c
      call tbias_scratch ('tbias_running')
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 2.0 180.0 2'
      call tbias_load (2,add)
      kelvin = 300.0d0
      kt = gasconst * 300.0d0
c
c     an OST run splits the samples into lambda bins
c
      use_ostdyn = .true.
      lmdasampmode = 'OST'
      lmdastep = 0
      call prttbiashead (0.001d0)
      call assert_logical (tbbinned,.true.,tname//' OST binned')
      call assert_int (tbnbin,20,tname//' default bins')
      do i = 1, 2
         call tbiasadd (i,sl(i),sb(i),sv(i))
      end do
      call tbiaschange (dc,found)
      call assert_logical (found,.false.,tname//' one bin')
      dsave = digits
      do idig = 1, 3
         digits = ndig(idig)
         call tbias_logchg ('n/a',found)
         call assert_logical (found,.true.,tname//' OST log n/a')
      end do
c
c     a second bin gives the change between the sampled bins, which
c     is printed to the precision of the other values
c
      call tbiasadd (3,sl(3),sb(3),sv(3))
      call tbias_wref (2,sb(1),sv(1),kt,c1,ess)
      call tbiaschange (dc,found)
      call assert_logical (found,.true.,tname//' two bins')
      call assert_real (dc,-c1,1.0d-12,tname//' partial change')
      do idig = 1, 3
         digits = ndig(idig)
         tol = 0.6d0 * 10.0d0**(-ndig(idig))
         call tbias_capture ('log')
         call barfind ('tbias_capture.txt','Correction Change',found,
     &                 value,err)
         call assert_real (value,-c1,tol,tname//' OST log change')
         call barfind ('tbias_capture.txt',' Bias Correction  ',found,
     &                 value,err)
         call assert_real (value,0.0d0,tol,tname//' OST log value')
         call fephas ('tbias_capture.txt','kcal/mol',found)
         call assert_logical (found,.true.,tname//' OST log units')
      end do
      digits = dsave
      do i = 4, 6
         call tbiasadd (i,sl(i),sb(i),sv(i))
      end do
      call assert_int (ntbwin,3,tname//' OST bins')
      call assert_int (tbwlast,3,tname//' OST latest bin')
      call assert_real (tbwlmda(1),0.025d0,1.0d-12,
     &                  tname//' OST bin center')
      call assert_int (tbwcnt(1),2,tname//' OST bin 1 samples')
      call assert_int (tbwcnt(3),3,tname//' OST bin 20 samples')
c
c     each bin matches the direct sums over its samples
c
      call tbias_wref (2,sb(1),sv(1),kt,c1,ess)
      call assert_real (tbiascw(tbwsum(1,1),kt),c1,1.0d-12,
     &                  tname//' OST bin 1 correction')
      call assert_real (tbwsum(2,1)**2/tbwsum(3,1),ess,1.0d-12,
     &                  tname//' OST bin 1 size')
      call assert_real (c1,-kt*log((1.0d0+exp(2.0d0/kt))
     &                     /(1.0d0+exp(1.0d0/kt))),1.0d-12,
     &                  tname//' OST bin 1 closed form')
      call tbias_wref (3,sb(4),sv(4),kt,c0,ess)
      call assert_real (tbiascw(tbwsum(1,3),kt),c0,1.0d-12,
     &                  tname//' OST bin 20 correction')
      call assert_real (tbwsum(2,3)**2/tbwsum(3,3),ess,1.0d-12,
     &                  tname//' OST bin 20 size')
      call tbiaschange (dc,found)
      call assert_logical (found,.true.,tname//' OST change found')
      call assert_real (dc,-2.0d0-c1,1.0d-12,tname//' OST change')
c
c     a TI run keeps one window per lambda, listed as first sampled,
c     and finds the change once two windows hold samples
c
      tbiasrun = .false.
      use_ostdyn = .false.
      lmdasampmode = 'TI'
      if (allocated(lmdawinlist))  deallocate (lmdawinlist)
      allocate (lmdawinlist(3))
      nlmdawin = 3
      lmdawinlist(1) = 1.0d0
      lmdawinlist(2) = 0.5d0
      lmdawinlist(3) = 0.0d0
      call prttbiashead (0.001d0)
      call assert_logical (tbbinned,.false.,tname//' TI windows')
      call tbiasadd (1,1.0d0,2.0d0,0.0d0)
      call tbiaschange (dc,found)
      call assert_logical (found,.false.,tname//' one window')
      call tbias_logchg ('n/a',found)
      call assert_logical (found,.true.,tname//' TI log n/a')
      call tbiasadd (2,0.5d0,0.5d0,0.0d0)
      call tbiaschange (dc,found)
      call assert_logical (found,.true.,tname//' two windows')
      call assert_real (dc,-1.5d0,1.0d-12,tname//' TI partial change')
      call tbiasadd (3,0.0d0,0.0d0,0.0d0)
      call tbiasadd (4,0.0d0,1.0d0,0.0d0)
      call assert_int (ntbwin,3,tname//' TI window count')
      call tbiaschange (dc,found)
      call assert_logical (found,.true.,tname//' TI change found')
      c1 = -kt * log(0.5d0*(1.0d0+exp(1.0d0/kt)))
      call assert_real (dc,-2.0d0-c1,1.0d-12,tname//' TI change')
      call tbias_logchg ('kcal/mol',found)
      call assert_logical (found,.true.,tname//' TI log change')
c
c     the end table lists the windows in lambda order, leaving the
c     running sums in the order the windows were first sampled
c
      call assert_int (tbwlast,3,tname//' TI latest window')
      call tbias_endrow (1,k,wl0,n,c0,found)
      call assert_logical (found,.true.,tname//' end table')
      call assert_real (wl0,0.0d0,0.0d0,tname//' end first lambda')
      call assert_int (n,2,tname//' end first samples')
      call assert_real (c0,c1,1.0d-4,tname//' end first correction')
      call tbias_endrow (3,k,wl0,n,c0,found)
      call assert_real (wl0,1.0d0,0.0d0,tname//' end last lambda')
      call assert_int (tbwlast,3,tname//' end keeps latest window')
      call assert_real (tbwlmda(1),1.0d0,0.0d0,
     &                  tname//' end keeps window order')
c
c     a lambda just below a bin edge is written to the file as the
c     edge itself, which starts the next bin, so the running
c     correction puts it in that bin too
c
      tbiasrun = .false.
      lmdasampmode = 'OST'
      use_ostdyn = .true.
      call prttbiashead (0.001d0)
      call tbiasadd (1,0.04999996d0,1.0d0,0.0d0)
      call assert_int (ntbwin,1,tname//' edge bin count')
      call assert_real (tbwlmda(1),0.075d0,1.0d-12,
     &                  tname//' edge sample in next bin')
      use_ostdyn = .false.
c
c     the keyword sets two bins, which split the OST samples in half
c
      tbiasrun = .false.
      call final
      add(3) = 'torsion-bias-nbin 2'
      call tbias_load (3,add)
      call assert_int (tbnbin,2,tname//' keyword bins')
      kelvin = 300.0d0
      use_ostdyn = .true.
      lmdasampmode = 'OST'
      call prttbiashead (0.001d0)
      do i = 1, 6
         call tbiasadd (i,sl(i),sb(i),sv(i))
      end do
      call assert_int (ntbwin,2,tname//' keyword bin count')
      call assert_real (tbwlmda(2),0.75d0,1.0d-12,
     &                  tname//' keyword bin center')
      call tbias_wref (4,sb(3),sv(3),kt,c0,ess)
      call assert_real (tbiascw(tbwsum(1,2),kt),c0,1.0d-12,
     &                  tname//' keyword bin correction')
      tbiasrun = .false.
      use_ostdyn = .false.
      call final
      add(3) = 'torsion-bias-nbin 0'
      call tbias_load (3,add)
      call assert_int (tbnbin,1,tname//' keyword bins reset')
      kelvin = 300.0d0
      use_ostdyn = .true.
      lmdasampmode = 'OST'
      call prttbiashead (0.001d0)
      do i = 1, 6
         call tbiasadd (i,sl(i),sb(i),sv(i))
      end do
      call assert_int (ntbwin,1,tname//' single bin count')
      call tbiaschange (dc,found)
      call assert_logical (found,.false.,tname//' single bin change')
      call tbias_capture ('log')
      call fephas ('tbias_capture.txt','Correction Change',found)
      call assert_logical (found,.false.,tname//' single bin no line')
      call tbias_capture ('end')
      call fephas ('tbias_capture.txt','Needs Samples',found)
      call assert_logical (found,.false.,tname//' single bin no need')
      call fephas ('tbias_capture.txt','Correction Change',found)
      call assert_logical (found,.false.,tname//' single bin no end')
      tbiasrun = .false.
      use_ostdyn = .false.
      lmdasampmode = 'NONE'
      call popdir
      call tnist_clean ('tbias_running')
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
      call fephas ('out.txt','Torsion and Tortor Bias Are not'//
     &             ' Available for the Hessian',found)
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
c     matches the samples in the file, that each saved frame prints
c     the running correction of the samples so far, that a second
c     run writes a new version of the file, and that a run at
c     constant energy writes the samples but prints no correction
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
      real*8 vlog(10)
      integer nlog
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
c     the frames saved at steps 10 and 20 print the running value
c
      call tbias_logvals ('out.txt',' Bias Correction     ',10,nlog,
     &                    vlog)
      call assert_int (nlog,2,tname//' frame corrections')
      call assert_real (vlog(1),tbias_avgref(2,tab(4,1:2),kt),
     &                  1.0d-4,tname//' first frame correction')
      call assert_real (vlog(2),cref,1.0d-4,
     &                  tname//' last frame correction')
      call fephas ('out.txt','Correction Change',found)
      call assert_logical (found,.false.,tname//' fixed lambda change')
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
c     file with no samples, which is refused; the time series of
c     each holds the running values, ending at the final ones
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
      real*8 st(10,8)
      integer nsr,nsc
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
      call tbias_sertab ('tb_two.series',8,nsr,nsc,st)
      call assert_int (nsr,2,tname//' two series rows')
      call assert_int (nsc,6,tname//' two series columns')
      call assert_real (st(5,1),0.0d0,eps,tname//' two series first')
      call assert_real (st(5,2),cref,eps,tname//' two series last')
      call assert_real (st(6,2),eref,0.06d0,tname//' two series size')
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
      call tbias_sertab ('tb_two.series',8,nsr,nsc,st)
      call assert_int (nsr,1,tname//' skip series rows')
      call assert_real (st(2,1),200.0d0,0.0d0,tname//' skip step')
      call assert_real (st(5,1),-1.0d0,eps,tname//' skip series value')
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
      call tbias_sertab ('tb_win.series',8,nsr,nsc,st)
      call assert_int (nsr,4,tname//' window series rows')
      call assert_int (nsc,9,tname//' window series columns')
      call assert_real (st(4,3),1.0d0,eps,tname//' window lambda')
      call assert_real (st(6,3),2.0d0,0.0d0,tname//' window series id')
      call assert_real (st(9,2),1.0d99,0.0d0,
     &                  tname//' window series no change')
      call assert_real (st(7,4),-2.0d0,eps,tname//' window series last')
      call assert_real (st(9,4),-2.0d0,eps,
     &                  tname//' window series change')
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
c
c     the series lists the OST bias, the bin and the running change
c
      call tbias_sertab ('tb_ost.series',8,nsr,nsc,st)
      call assert_int (nsr,6,tname//' ost series rows')
      call assert_int (nsc,10,tname//' ost series columns')
      call assert_real (st(6,5),0.5d0,eps,tname//' ost series bias')
      call assert_real (st(7,4),20.0d0,0.0d0,tname//' ost series bin')
      call assert_real (st(8,2),c1,eps,tname//' ost series bin 1')
      call assert_real (st(8,6),-2.0d0,eps,tname//' ost series bin 20')
      call assert_real (st(10,2),1.0d99,0.0d0,
     &                  tname//' ost series no change')
      call assert_real (st(10,3),-c1,eps,
     &                  tname//' ost series partial change')
      call assert_real (st(10,4),-2.0d0-c1,eps,
     &                  tname//' ost series change')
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
c     with the bin at lambda 0 skipped, the change runs from the
c     lowest bin that holds samples
c
      call run_prog ('analyzelmda','6 tb_ost 0.25','out.txt',ist)
      call tbias_wins ('tb_ost.biasenergy',nwin,wl,we,wc,ws)
      call assert_int (nwin,2,tname//' ost skipped bin count')
      call barfind ('tb_ost.biasenergy','Lowest Lambda',found,
     &              value,err)
      call assert_real (value,0.525d0,eps,tname//' ost skipped lowest')
      call barfind ('tb_ost.biasenergy','Correction Change',found,
     &              value,err)
      call assert_real (value,-2.0d0,eps,tname//' ost skipped change')
      call tbias_sertab ('tb_ost.series',8,nsr,nsc,st)
      call assert_int (nsr,4,tname//' ost skipped series rows')
      call assert_int (nsc,10,tname//' ost skipped series columns')
      call assert_real (st(10,4),-2.0d0,eps,
     &                  tname//' ost skipped series change')
      call lmdawipe ('tb_ost')
c
c     the keyfile sets the default number of bins, and the command
c     line overrides it
c
      call execute_command_line ('cp tb_ost.bias tb_nbin.bias ; '//
     &   'echo "torsion-bias-nbin 2" > tb_nbin.key')
      call run_prog ('analyzelmda','6 tb_nbin','out.txt',ist)
      call barfind ('tb_nbin.biasenergy','Lambda Bins :',found,
     &              value,err)
      call assert_real (value,2.0d0,0.0d0,tname//' keyfile bins')
      call tbias_wins ('tb_nbin.biasenergy',nwin,wl,we,wc,ws)
      call assert_real (wc(2),c2,eps,tname//' keyfile bin 2')
      call run_prog ('analyzelmda','6 tb_nbin 0 4','out.txt',ist)
      call barfind ('tb_nbin.biasenergy_2','Lambda Bins :',found,
     &              value,err)
      call assert_real (value,4.0d0,0.0d0,tname//' command line bins')
      call lmdawipe ('tb_nbin')
      call execute_command_line ('rm -f tb_nbin.bias tb_nbin.key')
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
         call tbias_sertab ('tb_'//trim(mfile(i))//'.series',8,nsr,
     &                      nsc,st)
         call assert_int (nsc,9,
     &                    tname//' '//trim(mfile(i))//' series columns')
         call assert_real (st(9,2),-2.0d0,eps,
     &                     tname//' '//trim(mfile(i))//' series change')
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
c     ##  subroutine test_tbias_ttread  --  grid line reading  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_tbias_ttread" checks that grid points are read from up
c     to three triples per line without reading past the last point,
c     with the last line read returned, and that an unreadable line
c     or a list that ends first leaves the grid incomplete
c
c
      subroutine test_tbias_ttread
      implicit none
      integer k,last
      real*8 tx(6),ty(6),tf(6)
      logical done
      character*240 line(4)
      character*(*) tname
      parameter (tname='test_tbias_ttread')
c
c
      line(1) = 'tortors 1 2 3 4 5 2 2'
      line(2) = '1 2 3  4 5 6  7 8 9'
      line(3) = '10 11 12  13 14 15  16 17 18'
      line(4) = 'tbiasterm'
c
c     four points from lines holding three triples each
c
      do k = 1, 6
         tx(k) = -999.0d0
      end do
      call ttread (4,line,1,4,tx,ty,tf,last,done)
      call assert_logical (done,.true.,tname//' four points done')
      call assert_int (last,3,tname//' four points last line')
      call assert_real (tx(4),10.0d0,0.0d0,tname//' fourth point')
      call assert_real (tf(4),12.0d0,0.0d0,tname//' fourth value')
      call assert_real (tx(5),-999.0d0,0.0d0,tname//' no extra point')
c
c     three points from the first line alone
c
      call ttread (4,line,1,3,tx,ty,tf,last,done)
      call assert_logical (done,.true.,tname//' three points done')
      call assert_int (last,2,tname//' three points last line')
c
c     an unreadable line, and a list that ends before the grid
c
      call ttread (4,line,2,4,tx,ty,tf,last,done)
      call assert_logical (done,.false.,tname//' unreadable line')
      call ttread (3,line,1,9,tx,ty,tf,last,done)
      call assert_logical (done,.false.,tname//' list ends first')
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_tbias_ttequiv  --  grid bias as a tortor  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_tbias_ttequiv" checks that a "tortors-bias" grid for the
c     classes of a torsion-torsion parameter gives the energy,
c     gradient and virial of the same grid given as that parameter,
c     with and without group weights, that analysis counts the
c     biased bitorsions and partitions their energy, and that the
c     line written in reverse order with the grid transposed gives
c     the same energy where the chirality check flips with the order
c
c
      subroutine test_tbias_ttequiv
      use action
      use analyz
      use atoms
      use energi
      use potent
      use tbias
      use virial
      implicit none
      integer i,j,k,nadd,nref
      integer kind
      real*8 e,energy,eps
      real*8 eref,ebias,asum
      real*8 sf,sr,v1,v2
      real*8 vref(3,3)
      real*8, allocatable :: gref(:,:)
      real*8, allocatable :: derivs(:,:)
      logical flips,same
      character*30 cls,rcls
      character*80 add(400)
      character*(*) tname
      parameter (tname='test_tbias_ttequiv')
c
c
      eps = 1.0d-10
      call pushdir ('file/torsion')
      call tbias_ttcls (cls,rcls,nref)
c
c     the grid given as the torsion-torsion parameter
c
      nadd = 1
      add(1) = 'tortorterm only'
      call tbias_grid ('tortors '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      allocate (gref(3,n))
      allocate (derivs(3,n))
      e = energy ()
      eref = ett
      call gradient (e,gref)
      do i = 1, 3
         do j = 1, 3
            vref(j,i) = vir(j,i)
         end do
      end do
c
c     a parameter of zeros with the grid as a bias
c
      nadd = 2
      add(1) = 'tortorterm only'
      add(2) = 'tbiasterm'
      call tbias_grid ('tortors '//cls//' 13 13',0,nadd,add)
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntbias,0,tname//' no torsion bias')
      call assert_int (ntgbias,nref,tname//' count')
      e = energy ()
      ebias = etb
      call assert_logical (abs(etb).gt.1.0d-3,.true.,
     &                     tname//' bias is nonzero')
      call assert_real (ett+etb,eref,eps,tname//' energy')
      call gradient (e,derivs)
      call assert_grad (derivs,gref,n,eps,tname//' gradient')
      call assert_grad (vir,vref,3,eps,tname//' virial')
      call analysis (e)
      call assert_int (netb,nref,tname//' analysis count')
      call assert_real (etb,ebias,eps,tname//' analysis energy')
      asum = 0.0d0
      do i = 1, n
         asum = asum + aetb(i)
      end do
      call assert_real (asum,ebias,eps,tname//' analysis partition')
c
c     a grid of zeros as the bias turns the term off
c
      nadd = 1
      add(1) = 'tbiasterm only'
      call tbias_grid ('tortors-bias '//cls//' 13 13',0,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntgbias,0,tname//' zero grid count')
      call assert_logical (use_tbias,.false.,tname//' zero grid off')
c
c     the reverse line with the transposed grid; the chirality
c     check uses the other order of the central atoms, so the grid
c     is also inverted where the check flips with the order
c
      nadd = 1
      add(1) = 'tbiasterm only'
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      flips = .true.
      same = .true.
      do k = 1, ntgbias
         call chkttor (itgbias(2,k),itgbias(3,k),itgbias(4,k),
     &                 sf,v1,v2)
         call chkttor (itgbias(4,k),itgbias(3,k),itgbias(2,k),
     &                 sr,v1,v2)
         if (sf .eq. sr)  flips = .false.
         if (sf.ne.1.0d0 .or. sr.ne.1.0d0)  same = .false.
      end do
      call assert_logical (flips.or.same,.true.,
     &                     tname//' chirality is uniform')
      kind = 3
      if (flips)  kind = 4
      nadd = 1
      call tbias_grid ('tortors-bias '//rcls//' 13 13',kind,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntgbias,nref,tname//' reverse count')
      e = energy ()
      call assert_real (etb,ebias,eps,tname//' reverse energy')
c
c     group weights scale the bias like the parameter it adds to
c
      nadd = 6
      add(1) = 'tortorterm only'
      add(2) = 'group 1 -1 152'
      add(3) = 'group 2 -153 304'
      add(4) = 'group-select 1 1 0.5'
      add(5) = 'group-select 2 2 0.3'
      add(6) = 'group-select 1 2 0.25'
      call tbias_grid ('tortors '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      e = energy ()
      eref = ett
      call gradient (e,gref)
      nadd = 7
      add(7) = 'tbiasterm'
      call tbias_grid ('tortors '//cls//' 13 13',0,nadd,add)
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      e = energy ()
      call assert_logical (abs(etb-ebias).gt.1.0d-3,.true.,
     &                     tname//' group weight applied')
      call assert_real (ett+etb,eref,eps,tname//' group energy')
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
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_tbias_ttatom  --  grid on given atoms  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_tbias_ttatom" checks that a "tortors-bias" line giving
c     the atoms of one bitorsion replaces the class bias on it and
c     uses the angles as written, without the chirality check, in
c     either order of the atoms, that a grid of zeros removes the
c     bias from that bitorsion, and that the line is kept for the
c     bias file header with its atoms as negative numbers
c
c
      subroutine test_tbias_ttatom
      use atoms
      use energi
      use tbias
      implicit none
      integer i,k,m,nadd
      integer nref,nterm
      integer kind,rkind
      integer ia(5)
      real*8 e,energy,eps
      real*8 eclass,eatom
      real*8 sf,v1,v2
      real*8, allocatable :: gref(:,:)
      real*8, allocatable :: derivs(:,:)
      logical found
      character*30 cls,rcls
      character*30 atm,ratm
      character*80 add(400)
      character*240 term
      character*(*) tname
      parameter (tname='test_tbias_ttatom')
c
c
      eps = 1.0d-10
      call pushdir ('file/torsion')
      call tbias_ttcls (cls,rcls,nref)
c
c     the class bias, and the atoms of its first bitorsion
c
      nadd = 1
      add(1) = 'tbiasterm only'
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      allocate (gref(3,n))
      allocate (derivs(3,n))
      e = energy ()
      eclass = etb
      call gradient (e,gref)
      do m = 1, 5
         ia(m) = itgbias(m,1)
      end do
      write (atm,'(5i6)')  (-ia(m),m=1,5)
      write (ratm,'(5i6)')  (-ia(6-m),m=1,5)
c
c     the raw grid that equals the class grid on that bitorsion
c
      call chkttor (ia(2),ia(3),ia(4),sf,v1,v2)
      kind = 1
      rkind = 3
      if (sf .lt. 0.0d0) then
         kind = 2
         rkind = 4
      end if
c
c     the atom line replaces the class bias on its bitorsion
c
      nadd = 1
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors-bias '//atm//' 13 13',kind,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntgbias,nref,tname//' replace count')
      found = .false.
      do k = 1, ntgbias
         if (itgbias(1,k).eq.ia(1) .and. itgbias(5,k).eq.ia(5)) then
            found = (itgbias(7,k) .eq. 2)
         end if
      end do
      call assert_logical (found,.true.,tname//' atom grid is raw')
      e = energy ()
      call assert_real (etb,eclass,eps,tname//' replace energy')
      call gradient (e,derivs)
      call assert_grad (derivs,gref,n,eps,tname//' replace gradient')
c
c     both lines are kept for the header of a bias file
c
      write (term,'(a,5i7)')  ' Tortor Bias Term',(-ia(m),m=1,5)
      nterm = 0
      found = .false.
      do i = 1, ntbterm
         if (index(tbterm(i),' Tortor Bias Term') .eq. 1) then
            nterm = nterm + 1
            if (index(tbterm(i),trim(term)) .eq. 1)  found = .true.
         end if
      end do
      call assert_int (nterm,2,tname//' header lines')
      call assert_logical (found,.true.,tname//' header atoms')
c
c     the atoms in reverse order with the grid transposed
c
      nadd = 1
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors-bias '//ratm//' 13 13',rkind,nadd,
     &                 add)
      call tbias_load (nadd,add)
      e = energy ()
      call assert_real (etb,eclass,eps,tname//' reverse energy')
c
c     the atom line alone, then a grid of zeros on those atoms
c
      nadd = 1
      call tbias_grid ('tortors-bias '//atm//' 13 13',kind,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntgbias,1,tname//' atom count')
      e = energy ()
      eatom = etb
      nadd = 1
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors-bias '//atm//' 13 13',0,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntgbias,nref-1,tname//' zero count')
      e = energy ()
      call assert_real (etb,eclass-eatom,eps,tname//' zero energy')
      found = .false.
      do k = 1, ntgbias
         if (itgbias(1,k).eq.ia(1) .and. itgbias(5,k).eq.ia(5))
     &      found = .true.
      end do
      call assert_logical (found,.false.,tname//' zero removes it')
      deallocate (gref)
      deallocate (derivs)
      call popdir
      call final
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_tbias_ttgrad  --  grid finite difference  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_tbias_ttgrad" compares the gradient of class and atom
c     grid biases, along with a torsion bias, with central finite
c     differences of the bias energy, and the virial with the sum
c     of coordinates times gradient
c
c
      subroutine test_tbias_ttgrad
      use atoms
      use bitor
      use deriv
      use energi
      use tbias
      use virial
      implicit none
      integer i,j,k,m,nadd
      integer nref,ib
      real*8 e,energy,h,old
      real*8 eplus,eminus,fd,dmax
      real*8 vsum(3,3)
      real*8 pos(3)
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: g(:,:)
      logical used
      character*30 cls,rcls,atm
      character*80 add(400)
      character*(*) tname
      parameter (tname='test_tbias_ttgrad')
c
c
      call pushdir ('file/torsion')
      call tbias_ttcls (cls,rcls,nref)
c
c     find a bitorsion without the class of the grid
c
      nadd = 1
      add(1) = 'tbiasterm only'
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      ib = 0
      do i = 1, nbitor
         used = .false.
         do k = 1, ntgbias
            if (itgbias(3,k) .eq. ibitor(3,i))  used = .true.
         end do
         if (.not. used) then
            ib = i
            exit
         end if
      end do
      call assert_logical (ib.gt.0,.true.,tname//' free bitorsion')
      write (atm,'(5i6)')  (-ibitor(m,ib),m=1,5)
      nadd = 2
      add(1) = 'tbiasterm only'
      add(2) = 'torsion-bias 3 1 2 3 1.3 30.0 1 0.7 -45.0 3'
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors-bias '//atm//' 13 13',2,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntgbias,nref+1,tname//' count')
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
c     central differences over the atoms of every biased bitorsion
c
      h = 1.0d-5
      dmax = 0.0d0
      do k = 1, ntgbias
         do m = 1, 5
            i = itgbias(m,k)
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
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_tbias_ttheader  --  grid bias header  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_tbias_ttheader" checks that a bias file header written
c     with grid biases matches the same grids, and not a grid with
c     one changed value, with changes that keep the sum and the
c     index-weighted sum of its values, or a missing atom line
c
c
      subroutine test_tbias_ttheader
      use bitor
      use tbias
      implicit none
      integer m,nadd,nref,ibias
      integer freeunit
      logical tbiasmatch
      character*30 cls,rcls,atm
      character*80 add(400)
      character*(*) tname
      parameter (tname='test_tbias_ttheader')
c
c
      call tbias_scratch ('tbias_ttheader')
      call tbias_ttcls (cls,rcls,nref)
      write (atm,'(5i6)')  (-ibitor(m,1),m=1,5)
c
c     write the header of a bias file for a class and atom grid
c
      nadd = 1
      add(1) = 'tbiasterm only'
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors-bias '//atm//' 13 13',2,nadd,add)
      call tbias_load (nadd,add)
      ibias = freeunit ()
      open (unit=ibias,file='head.bias',status='replace')
      call tbiashead (ibias,298.0d0,100,0.002d0,'NONE',0.0d0)
      close (unit=ibias)
      call assert_logical (tbiasmatch('head.bias'),.true.,
     &                     tname//' same grids match')
c
c     one value inside the atom grid changed
c
      add(nadd-84) = add(nadd-84)(1:16)//'     0.250000000000'
      call tbias_load (nadd,add)
      call assert_logical (tbiasmatch('head.bias'),.false.,
     &                     tname//' changed value differs')
c
c     three interior values changed so that the sum of the values
c     and their sum weighted by grid index stay the same
c
      nadd = 1
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors-bias '//atm//' 13 13',2,nadd,add)
      call tbias_bump (add(nadd-169+83),0.01d0)
      call tbias_bump (add(nadd-169+85),-0.02d0)
      call tbias_bump (add(nadd-169+87),0.01d0)
      call tbias_load (nadd,add)
      call assert_logical (tbiasmatch('head.bias'),.false.,
     &                     tname//' balanced change differs')
c
c     the atom grid left out
c
      nadd = 1
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      call assert_logical (tbiasmatch('head.bias'),.false.,
     &                     tname//' missing grid differs')
      call popdir
      call tnist_clean ('tbias_ttheader')
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_tbias_ttrefuse  --  refused grid biases  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_tbias_ttrefuse" checks that grid bias lines for the same
c     classes or atoms are refused, that atoms which are not a
c     bitorsion, atom lines in the parameter file, for the bias or
c     for "tortors", incomplete grids, grids that are not regular or
c     not their stated size, and bias grids that do not cover all
c     angles are refused, and that a class line matching nothing is
c     reported and leaves the term off
c
c
      subroutine test_tbias_ttrefuse
      implicit none
      integer nadd,nref,ist
      logical found
      character*30 cls,rcls,atm
      character*80 add(400)
      character*(*) tname
      parameter (tname='test_tbias_ttrefuse')
c
c
      call tbias_scratch ('tbias_ttrefuse')
      call tbias_ttcls (cls,rcls,nref)
      call final
c
c     two lines for the same classes in opposite orders
c
      nadd = 1
      add(1) = 'tbiasterm'
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors-bias '//rcls//' 13 13',3,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call fephas ('out.txt','More than One TORTORS-BIAS',found)
      call assert_logical (found,.true.,tname//' duplicate refused')
c
c     two lines for the same atoms in opposite orders
c
      nadd = 1
      write (atm,'(5i6)')  -1,-2,-5,-7,-8
      call tbias_grid ('tortors-bias '//atm//' 13 13',1,nadd,add)
      write (atm,'(5i6)')  -8,-7,-5,-2,-1
      call tbias_grid ('tortors-bias '//atm//' 13 13',3,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','More than One TORTORS-BIAS',found)
      call assert_logical (found,.true.,
     &                     tname//' atom duplicate refused')
c
c     atoms that are not a bitorsion
c
      nadd = 1
      write (atm,'(5i6)')  -1,-2,-3,-4,-400
      call tbias_grid ('tortors-bias '//atm//' 13 13',1,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','TORTORS-BIAS Atoms Match no Bitorsion',
     &             found)
      call assert_logical (found,.true.,tname//' atom no match refused')
c
c     atom numbers mixed with atom classes
c
      nadd = 1
      call tbias_grid ('tortors-bias -1 2 5 7 8 13 13',1,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Five Negative Atom Numbers',found)
      call assert_logical (found,.true.,tname//' mixed signs refused')
c
c     a grid that ends before all of its points are given
c
      nadd = 1
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      call tbias_putkey (nadd-1,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Incomplete TORTORS-BIAS Grid',found)
      call assert_logical (found,.true.,tname//' incomplete refused')
c
c     a grid of the stated number of points in a single row
c
      nadd = 1
      call tbias_gridpts ('tortors-bias '//cls//' 13 13',169,1,
     &                    -180.0d0,2.0d0,0.0d0,0.0d0,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Grid Is not Regular or not the Stated'//
     &             ' Size',found)
      call assert_logical (found,.true.,tname//' one row refused')
c
c     a grid with one point given twice and another left out
c
      nadd = 1
      call tbias_grid ('tortors-bias '//cls//' 13 13',1,nadd,add)
      add(4) = add(3)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Grid Is not Regular or not the Stated'//
     &             ' Size',found)
      call assert_logical (found,.true.,
     &                     tname//' repeated point refused')
c
c     a grid that covers only -90 to 90 degrees
c
      nadd = 1
      call tbias_gridpts ('tortors-bias '//cls//' 7 7',7,7,-90.0d0,
     &                    30.0d0,-90.0d0,30.0d0,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Does not Span -180 to 180',found)
      call assert_logical (found,.true.,tname//' partial span refused')
c
c     a torsion-torsion parameter line without its grid size, and a
c     parameter grid with a point given twice
c
      nadd = 2
      add(1) = 'tortorterm'
      add(2) = 'tortors '//cls//' 13'
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','TORTORS Needs Five Atom Classes',found)
      call assert_logical (found,.true.,tname//' tortors size refused')
      nadd = 1
      add(1) = 'tortorterm'
      call tbias_grid ('tortors '//cls//' 13 13',1,nadd,add)
      add(4) = add(3)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','KTORTOR  --  Torsion-Torsion Grid Is'//
     &             ' not Regular',found)
      call assert_logical (found,.true.,
     &                     tname//' tortors repeated point refused')
      add(1) = 'tbiasterm'
c
c     a class line that matches no bitorsion leaves the term off
c
      nadd = 1
      call tbias_grid ('tortors-bias 99 98 97 96 95 13 13',1,nadd,
     &                 add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call assert_int (ist,0,tname//' no match status')
      call fephas ('out.txt','Matches no Bitorsion',found)
      call assert_logical (found,.true.,tname//' no match warning')
      call fephas ('out.txt',' Torsion Bias  ',found)
      call assert_logical (found,.false.,tname//' no match term off')
c
c     atoms given in the parameter file
c
      nadd = 1
      add(1) = 'tbiasterm'
      call tbias_putkey (nadd,add)
      call execute_command_line ('cp ../commit_6fe8e913/'//
     &        'amoebapro13.prm tbprm.prm ; sed -i '//
     &        '"s#^parameters.*#parameters tbprm#" trpcage.key')
      nadd = 0
      write (atm,'(5i6)')  -1,-2,-5,-7,-8
      call tbias_grid ('tortors-bias '//atm//' 13 13',1,nadd,add)
      call tbias_putprm ('tbprm.prm',nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Atom-Specific TORTORS-BIAS Only in'//
     &             ' the Keyfile',found)
      call assert_logical (found,.true.,tname//' atom prm refused')
c
c     an atom-specific torsion-torsion parameter in the parameter
c     file
c
      call execute_command_line ('cp ../commit_6fe8e913/'//
     &        'amoebapro13.prm tbprm.prm')
      nadd = 0
      call tbias_grid ('tortors '//atm//' 13 13',1,nadd,add)
      call tbias_putprm ('tbprm.prm',nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Atom-Specific TORTORS Only in the'//
     &             ' Keyfile',found)
      call assert_logical (found,.true.,tname//' tortors prm refused')
c
c     a parameter line mixing atom numbers with atom classes
c
      call execute_command_line ('cp ../commit_6fe8e913/'//
     &        'amoebapro13.prm tbprm.prm')
      nadd = 0
      call tbias_grid ('tortors 3 -1 2 3 1 13 13',1,nadd,add)
      call tbias_putprm ('tbprm.prm',nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','READPRM  --  TORTORS Needs Five Atom'//
     &             ' Classes',found)
      call assert_logical (found,.true.,tname//' mixed prm refused')
c
c     an atom bias line in the parameter file is refused as such,
c     before its incomplete grid is read
c
      call execute_command_line ('cp ../commit_6fe8e913/'//
     &        'amoebapro13.prm tbprm.prm')
      nadd = 0
      call tbias_grid ('tortors-bias '//atm//' 13 13',1,nadd,add)
      call tbias_putprm ('tbprm.prm',nadd-10,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Atom-Specific TORTORS-BIAS Only in'//
     &             ' the Keyfile',found)
      call assert_logical (found,.true.,
     &                     tname//' atom prm refused first')
   10 continue
      call popdir
      call tnist_clean ('tbias_ttrefuse')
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
c     #############################################################
c     ##                                                         ##
c     ##  subroutine tbias_capture  --  printed bias correction  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "tbias_capture" writes to the file tbias_capture.txt the
c     running correction a saved frame prints, for "kind" of 'log',
c     or that the end of a run prints, for "kind" of 'end'
c
c
      subroutine tbias_capture (kind)
      use iounit
      implicit none
      integer isave
      integer freeunit
      character*(*) kind
c
c
      isave = iout
      iout = freeunit ()
      open (unit=iout,file='tbias_capture.txt',status='replace')
      if (kind .eq. 'log')  call prttbiaslog
      if (kind .eq. 'end')  call tbiascorr
      close (unit=iout)
      iout = isave
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine tbias_logchg  --  printed change of a log  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "tbias_logchg" prints the running correction of the current
c     bias samples to a file and reports whether its correction
c     change line holds the given text
c
c
      subroutine tbias_logchg (text,found)
      implicit none
      integer ios
      integer unit,freeunit
      logical found
      character*(*) text
      character*240 line
c
c
      call tbias_capture ('log')
      found = .false.
      unit = freeunit ()
      open (unit=unit,file='tbias_capture.txt',status='old')
   10 continue
      read (unit,'(a)',iostat=ios)  line
      if (ios .ne. 0)  goto 20
      if (index(line,'Correction Change') .ne. 0)
     &   found = (index(line,text) .ne. 0)
      goto 10
   20 continue
      close (unit=unit,status='delete')
      return
      end
c
c
c     #########################################################
c     ##                                                     ##
c     ##  subroutine tbias_endrow  --  row of the end table  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "tbias_endrow" prints the end of run correction of the current
c     bias samples to a file and returns row "irow" of its table of
c     windows or bins: the number, lambda, sample count and running
c     correction, with "found" set if the row exists
c
c
      subroutine tbias_endrow (irow,k,wl,n,c,found)
      implicit none
      integer i,ios
      integer irow,k,n
      integer unit,freeunit
      real*8 wl,c
      logical found
      character*240 line
c
c
      call tbias_capture ('end')
      found = .false.
      k = 0
      n = 0
      wl = 0.0d0
      c = 0.0d0
      unit = freeunit ()
      open (unit=unit,file='tbias_capture.txt',status='old')
   10 continue
      read (unit,'(a)',iostat=ios)  line
      if (ios .ne. 0)  goto 20
      if (index(line,'Lambda   Samples') .eq. 0)  goto 10
      read (unit,'(a)',iostat=ios)  line
      do i = 1, irow
         read (unit,'(a)',iostat=ios)  line
         if (ios.ne.0 .or. line.eq.' ')  goto 20
      end do
      read (line,*,iostat=ios)  k,wl,n,c
      found = (ios .eq. 0)
   20 continue
      close (unit=unit,status='delete')
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine tbias_logvals  --  values of a log label  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "tbias_logvals" returns the first number after the label on
c     each line of a file containing the label, up to "maxv" values
c
c
      subroutine tbias_logvals (fname,label,maxv,nv,vals)
      implicit none
      integer k,ios
      integer maxv,nv
      integer unit,freeunit
      real*8 vals(*)
      character*(*) fname,label
      character*240 line
c
c
      nv = 0
      unit = freeunit ()
      open (unit=unit,file=fname,status='old',iostat=ios)
      if (ios .ne. 0)  return
   10 continue
      read (unit,'(a)',iostat=ios)  line
      if (ios .ne. 0)  goto 20
      k = index(line,label)
      if (k.eq.0 .or. nv.ge.maxv)  goto 10
      nv = nv + 1
      read (line(k+len(label):),*,iostat=ios)  vals(nv)
      goto 10
   20 continue
      close (unit=unit)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine tbias_sertab  --  rows of a bias series  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "tbias_sertab" reads up to "maxr" rows of a torsion bias time
c     series into "tab", one column per value, with "n/a" read as
c     1.0d99; the number of columns "ncol" follows from the labels
c
c
      subroutine tbias_sertab (fname,maxr,nrow,ncol,tab)
      implicit none
      integer i,k,ios
      integer maxr,nrow,ncol
      integer unit,freeunit
      real*8 tab(10,*)
      logical head
      character*(*) fname
      character*240 line
c
c
      nrow = 0
      ncol = 0
      head = .false.
      unit = freeunit ()
      open (unit=unit,file=fname,status='old',iostat=ios)
      if (ios .ne. 0)  return
   10 continue
      read (unit,'(a)',iostat=ios)  line
      if (ios .ne. 0)  goto 20
      if (.not. head) then
         if (index(line,'Sample ').ne.0 .and.
     &       index(line,'Time (ps)').ne.0) then
            head = .true.
            ncol = 6
            if (index(line,'Lambda') .ne. 0)  ncol = ncol + 1
            if (index(line,'OST Bias') .ne. 0)  ncol = ncol + 1
            if (index(line,'  Window') .ne. 0)  ncol = ncol + 1
            if (index(line,'     Bin') .ne. 0)  ncol = ncol + 1
            if (index(line,'Correction Change') .ne. 0)
     &         ncol = ncol + 1
         end if
         goto 10
      end if
      if (line.eq.' ' .or. nrow.ge.maxr)  goto 10
      k = index(line,'n/a')
      if (k .ne. 0)  line = line(1:k-1)//'1.0d99'//line(k+3:)
      nrow = nrow + 1
      read (line,*,iostat=ios)  (tab(i,nrow),i=1,ncol)
      goto 10
   20 continue
      close (unit=unit)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine tbias_wref  --  direct weighted correction  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "tbias_wref" finds directly, without shifted sums, the
c     correction -kT ln [sum exp((b+v)/kT) / sum exp(v/kT)] of "n"
c     bias energies "b" with weights exp(v/kT), and the Kish size
c     of the weights exp((b+v)/kT), as an independent reference for
c     the sums of the code; the values must be small enough for the
c     exponentials not to overflow
c
c
      subroutine tbias_wref (n,b,v,kt,c,ess)
      implicit none
      integer i,n
      real*8 kt,c,ess
      real*8 w,sw,sw2,sv
      real*8 b(*)
      real*8 v(*)
c
c
      sw = 0.0d0
      sw2 = 0.0d0
      sv = 0.0d0
      do i = 1, n
         w = exp((b(i)+v(i))/kt)
         sw = sw + w
         sw2 = sw2 + w*w
         sv = sv + exp(v(i)/kt)
      end do
      c = -kt * log(sw/sv)
      ess = sw * sw / sw2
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
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine tbias_ttcls  --  classes of the tortor fixture  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "tbias_ttcls" finds the atom classes of the first bitorsion
c     with a torsion-torsion parameter in the trpcage fixture, in
c     the order of that parameter and in reverse, and the number of
c     bitorsions with those classes
c
c
      subroutine tbias_ttcls (cls,rcls,nref)
      use atomid
      use bitor
      use tortor
      implicit none
      integer i,k,m,nref
      integer ic(5),jc(5)
      logical fwd,rev
      character*(*) cls,rcls
      character*80 add(1)
c
c
c     load the fixture with only the torsion-torsion term
c
      add(1) = 'tortorterm only'
      call tbias_load (1,add)
      i = itt(1,1)
      do m = 1, 5
         if (itt(3,1) .gt. 0) then
            ic(m) = class(ibitor(m,i))
         else
            ic(m) = class(ibitor(6-m,i))
         end if
      end do
      write (cls,'(5i5)')  (ic(m),m=1,5)
      write (rcls,'(5i5)')  (ic(6-m),m=1,5)
c
c     count the bitorsions with these classes in either order
c
      nref = 0
      do k = 1, nbitor
         do m = 1, 5
            jc(m) = class(ibitor(m,k))
         end do
         fwd = .true.
         rev = .true.
         do m = 1, 5
            if (jc(m) .ne. ic(m))  fwd = .false.
            if (jc(m) .ne. ic(6-m))  rev = .false.
         end do
         if (fwd .or. rev)  nref = nref + 1
      end do
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine tbias_grid  --  lines of a test bias grid  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "tbias_grid" adds a keyword line and the 13 by 13 grid of a
c     smooth periodic function at 30 degree spacing to a list of
c     lines; kind 0 is zero, 1 is f(x,y), 2 is f(-x,-y), 3 is the
c     transpose f(y,x) and 4 is f(-y,-x)
c
c
      subroutine tbias_grid (head,kind,nadd,add)
      implicit none
      integer i,j,kind,nadd
      real*8 xd,yd,tbias_ttfn
      character*(*) head
      character*(*) add(*)
c
c
c     add the keyword line, then the grid with x changing fastest
c
      nadd = nadd + 1
      add(nadd) = head
      do j = 1, 13
         do i = 1, 13
            xd = -180.0d0 + 30.0d0*dble(i-1)
            yd = -180.0d0 + 30.0d0*dble(j-1)
            nadd = nadd + 1
            write (add(nadd),10)  xd,yd,tbias_ttfn(kind,xd,yd)
   10       format (2f8.1,f19.12)
         end do
      end do
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  function tbias_ttfn  --  test grid function values  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "tbias_ttfn" gives the value of the test grid function of the
c     given kind at two angles in degrees, wrapped so that the edges
c     of a periodic grid hold equal values
c
c
      function tbias_ttfn (kind,xd,yd)
      use math
      implicit none
      integer kind
      real*8 tbias_ttfn
      real*8 xd,yd,u,v,a,b
c
c
c     choose the arguments for the kind, then wrap them
c
      tbias_ttfn = 0.0d0
      if (kind .eq. 0)  return
      u = xd
      v = yd
      if (kind .eq. 2) then
         u = -xd
         v = -yd
      else if (kind .eq. 3) then
         u = yd
         v = xd
      else if (kind .eq. 4) then
         u = -yd
         v = -xd
      end if
      if (u .ge. 180.0d0)  u = u - 360.0d0
      if (v .ge. 180.0d0)  v = v - 360.0d0
      a = u / radian
      b = v / radian
      tbias_ttfn = 1.5d0*cos(a)*cos(b) + 0.8d0*sin(a+b)
     &                + 0.4d0*cos(2.0d0*a-b) + 0.3d0*sin(a)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine tbias_putkey  --  trpcage key with lines  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "tbias_putkey" rewrites "trpcage.key" in a scratch directory
c     as the fixture keyfile with the given lines added
c
c
      subroutine tbias_putkey (nadd,add)
      implicit none
      integer nadd
      character*(*) add(*)
c
c
      call execute_command_line ('cp ../torsion/trpcage.key .')
      call tbias_putprm ('trpcage.key',nadd,add)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine tbias_putprm  --  append lines to a file  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "tbias_putprm" appends the given lines to an existing file
c
c
      subroutine tbias_putprm (fname,nadd,add)
      implicit none
      integer i,nadd
      integer unit,freeunit
      character*(*) fname
      character*(*) add(*)
c
c
      unit = freeunit ()
      open (unit=unit,file=fname,status='old',position='append')
      do i = 1, nadd
         write (unit,10)  trim(add(i))
   10    format (a)
      end do
      close (unit=unit)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine tbias_gridpts  --  lines of a chosen grid  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "tbias_gridpts" adds a keyword line and an "nx" by "ny" grid of
c     the kind 1 test function, starting at the given angles with
c     the given spacings, to a list of lines
c
c
      subroutine tbias_gridpts (head,nx,ny,x0,dx,y0,dy,nadd,add)
      implicit none
      integer i,j,nx,ny,nadd
      real*8 x0,dx,y0,dy
      real*8 xd,yd,tbias_ttfn
      character*(*) head
      character*(*) add(*)
c
c
c     add the keyword line, then the grid with x changing fastest
c
      nadd = nadd + 1
      add(nadd) = head
      do j = 1, ny
         do i = 1, nx
            xd = x0 + dx*dble(i-1)
            yd = y0 + dy*dble(j-1)
            nadd = nadd + 1
            write (add(nadd),10)  xd,yd,tbias_ttfn(1,xd,yd)
   10       format (2f8.1,f19.12)
         end do
      end do
      return
      end
c
c
c     ########################################################
c     ##                                                    ##
c     ##  subroutine tbias_bump  --  change one grid value  ##
c     ##                                                    ##
c     ########################################################
c
c
c     "tbias_bump" adds an amount to the value on a grid line
c
c
      subroutine tbias_bump (line,d)
      implicit none
      real*8 d,xd,yd,f
      character*(*) line
c
c
      read (line,*)  xd,yd,f
      write (line,10)  xd,yd,f+d
   10 format (2f8.1,f19.12)
      return
      end
