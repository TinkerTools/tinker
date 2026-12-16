c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     #########################################################
c     ##                                                     ##
c     ##  subroutine test_tortor  --  torsion-torsion tests  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "test_tortor" checks the torsion-torsion case exercised by
c     the tinker-gpu tortor.cpp test, atom-specific parameters and
c     the ordering of grid values
c
c
      subroutine test_tortor
      use action
      use atoms
      use energi
      use tortor
      use virial
      implicit none
      integer nat,refcnt
      real*8 energy,e,ref_e,ref_ei,refeng
      real*8 eps_e,eps_g,eps_v
      real*8, allocatable :: derivs(:,:)
      real*8 refv(3,3)
      real*8, allocatable :: refg(:,:)
      logical skiptest
      character*240 rpath
      character*(*) tname
      character*(*) tpre
      parameter (tname='tortor_trpcage')
      parameter (tpre='test_')
c
c
      if (.not. skiptest(tpre//'tortor_atom','tortor',1))
     &   call test_tortor_atom
      if (.not. skiptest(tpre//'tortor_grid','tortor',1))
     &   call test_tortor_grid
      if (skiptest(tpre//tname,'amoeba',1))  return
      call pushdir ('file/tortor')
      call loadfix ('trpcage','trpcage.key')
      allocate (derivs(3,n))
      allocate (refg(3,n))
      call refpath ('tortor','tortor.txt',rpath)
      call load_ref (rpath,n,ref_e,ref_ei,refv,refg,nat)
      call load_engcnt (rpath,'Torsion-Torsion',refeng,refcnt)
      eps_e = 1.0d-4
      eps_g = 1.0d-4
      eps_v = 1.0d-3
c
c     setup and level 0  --  total torsion-torsion energy
c
      call assert_int (ntortor,refcnt,tpre//tname//' count')
      e = energy ()
      call assert_real (esum,ref_e,eps_e,tpre//tname//' energy (v0)')
      call assert_real (ett,refeng,eps_e,tpre//tname//' tortor (v0)')
c
c     level 1  --  energy, Cartesian gradient and internal virial
c
      call gradient (e,derivs)
      call assert_real (esum,ref_e,eps_e,tpre//tname//' grad-e (v1)')
      call assert_grad (derivs,refg,n,eps_g,tpre//tname//' grad (v1)')
      call assert_grad (vir,refv,3,eps_v,tpre//tname//' virial (v1)')
c
c     level 3  --  energy and per-term analysis
c
      call analysis (e)
      call assert_real (esum,ref_e,eps_e,
     &                  tpre//tname//' analysis (v3)')
      call check_engcnt (rpath,'Torsion-Torsion',ett,nett,eps_e,
     &                   tpre//tname//' tortor (v3)')
      deallocate (derivs)
      deallocate (refg)
      call popdir
      call final
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_tortor_atom  --  atom-specific parameters  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_tortor_atom" checks that a keyfile "tortors" line giving
c     the atoms of one bitorsion replaces the class parameter on it
c     and uses the angles as written, in either order of the atoms,
c     that a line for a bitorsion without a parameter adds the same
c     energy as a "tortors-bias" grid on those atoms, and that atoms
c     which are not a bitorsion or given twice, and a grid that does
c     not cover all angles, are refused
c
c
      subroutine test_tortor_atom
      use atoms
      use bitor
      use energi
      use tortor
      implicit none
      integer i,k,m,nadd
      integer nref,n0,ib,ist
      integer kind,rkind
      integer ia(5)
      real*8 e,energy,eps
      real*8 eref,eatom
      real*8 sf,v1,v2
      real*8, allocatable :: gref(:,:)
      real*8, allocatable :: derivs(:,:)
      logical found,used
      character*30 cls,rcls
      character*30 atm,ratm
      character*30 fatm,rfatm
      character*80 add(400)
      character*(*) tname
      parameter (tname='test_tortor_atom')
c
c
      eps = 1.0d-10
      call pushdir ('file/torsion')
      call tbias_ttcls (cls,rcls,nref)
c
c     the class parameter, and the atoms of its first bitorsion in
c     the order of the parameter
c
      nadd = 1
      add(1) = 'tortorterm only'
      call tbias_grid ('tortors '//cls//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      allocate (gref(3,n))
      allocate (derivs(3,n))
      n0 = ntortor
      e = energy ()
      eref = ett
      call gradient (e,gref)
      i = itt(1,1)
      do m = 1, 5
         if (itt(3,1) .gt. 0) then
            ia(m) = ibitor(m,i)
         else
            ia(m) = ibitor(6-m,i)
         end if
      end do
      write (atm,'(5i6)')  (-ia(m),m=1,5)
      write (ratm,'(5i6)')  (-ia(6-m),m=1,5)
      call chkttor (ia(2),ia(3),ia(4),sf,v1,v2)
      kind = 1
      rkind = 3
      if (sf .lt. 0.0d0) then
         kind = 2
         rkind = 4
      end if
c
c     the atom line replaces the class parameter on its bitorsion
c
      nadd = 1
      call tbias_grid ('tortors '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors '//atm//' 13 13',kind,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntortor,n0,tname//' replace count')
      found = .false.
      do k = 1, ntortor
         if (itt(1,k) .eq. i)  found = (abs(itt(3,k)) .eq. 2)
      end do
      call assert_logical (found,.true.,tname//' atom grid is raw')
      e = energy ()
      call assert_real (ett,eref,eps,tname//' replace energy')
      call gradient (e,derivs)
      call assert_grad (derivs,gref,n,eps,tname//' replace gradient')
c
c     the atoms in reverse order with the grid transposed
c
      nadd = 1
      call tbias_grid ('tortors '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors '//ratm//' 13 13',rkind,nadd,add)
      call tbias_load (nadd,add)
      e = energy ()
      call assert_real (ett,eref,eps,tname//' reverse energy')
c
c     a line for a bitorsion without a parameter adds one, with the
c     energy of the same grid as a bias on those atoms
c
      ib = 0
      do k = 1, nbitor
         used = .false.
         do m = 1, ntortor
            if (ibitor(3,itt(1,m)) .eq. ibitor(3,k))  used = .true.
         end do
         if (.not. used) then
            ib = k
            exit
         end if
      end do
      call assert_logical (ib.gt.0,.true.,tname//' free bitorsion')
      write (fatm,'(5i6)')  (-ibitor(m,ib),m=1,5)
      write (rfatm,'(5i6)')  (-ibitor(6-m,ib),m=1,5)
      nadd = 1
      call tbias_grid ('tortors '//cls//' 13 13',1,nadd,add)
      call tbias_grid ('tortors '//fatm//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      call assert_int (ntortor,n0+1,tname//' add count')
      e = energy ()
      eatom = ett - eref
      call assert_logical (abs(eatom).gt.1.0d-3,.true.,
     &                     tname//' added grid is nonzero')
      nadd = 1
      add(1) = 'tbiasterm only'
      call tbias_grid ('tortors-bias '//fatm//' 13 13',1,nadd,add)
      call tbias_load (nadd,add)
      e = energy ()
      call assert_real (etb,eatom,eps,tname//' add energy')
      deallocate (gref)
      deallocate (derivs)
      call popdir
      call final
c
c     atoms that are not a bitorsion, and the same atoms twice
c
      call tbias_scratch ('tortor_atom')
      nadd = 1
      add(1) = 'tortorterm'
      write (atm,'(5i6)')  -1,-2,-3,-4,-400
      call tbias_grid ('tortors '//atm//' 13 13',1,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call fephas ('out.txt','TORTORS Atoms Match no Bitorsion',found)
      call assert_logical (found,.true.,tname//' no match refused')
      nadd = 1
      call tbias_grid ('tortors '//fatm//' 13 13',1,nadd,add)
      call tbias_grid ('tortors '//rfatm//' 13 13',3,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','More than One TORTORS Line',found)
      call assert_logical (found,.true.,tname//' duplicate refused')
c
c     an atom grid that covers only -90 to 90 degrees
c
      nadd = 1
      call tbias_gridpts ('tortors '//fatm//' 7 7',7,7,-90.0d0,
     &                    30.0d0,-90.0d0,30.0d0,nadd,add)
      call tbias_putkey (nadd,add)
      call run_prog ('analyze','trpcage E','out.txt',ist)
      call fephas ('out.txt','Does not Span -180 to 180',found)
      call assert_logical (found,.true.,tname//' partial span refused')
   10 continue
      call popdir
      call tnist_clean ('tortor_atom')
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_tortor_grid  --  grid value ordering  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_tortor_grid" checks that a grid whose first angle covers
c     -180 to 180 degrees with the second at one degree spacing, so
c     that 360 times the second angle plus the first gives the same
c     sort value for two points, is accepted with each value at the
c     grid position of its two angles
c
c
      subroutine test_tortor_grid
      use ktrtor
      use tortor
      implicit none
      integer i,k,m,nadd,nref
      real*8 eps,tbias_ttfn
      character*30 cls,rcls
      character*80 add(100)
      character*(*) tname
      parameter (tname='test_tortor_grid')
c
c
      eps = 1.0d-11
      call pushdir ('file/torsion')
      call tbias_ttcls (cls,rcls,nref)
c
c     a 25 by 3 parameter grid at 15 and 1 degree spacing
c
      nadd = 1
      add(1) = 'tortorterm only'
      call tbias_gridpts ('tortors '//cls//' 25 3',25,3,-180.0d0,
     &                    15.0d0,0.0d0,1.0d0,nadd,add)
      call tbias_load (nadd,add)
      k = 0
      m = 0
      do i = 1, ntortor
         if (tnx(itt(2,i)).eq.25 .and. tny(itt(2,i)).eq.3) then
            k = itt(2,i)
            m = m + 1
         end if
      end do
      call assert_int (m,nref,tname//' count')
      call assert_real (tbf(25,k),tbias_ttfn(1,180.0d0,0.0d0),eps,
     &                  tname//' value at 180 and 0')
      call assert_real (tbf(26,k),tbias_ttfn(1,-180.0d0,1.0d0),eps,
     &                  tname//' value at -180 and 1')
      call assert_real (tbf(50,k),tbias_ttfn(1,180.0d0,1.0d0),eps,
     &                  tname//' value at 180 and 1')
      call assert_real (tbf(51,k),tbias_ttfn(1,-180.0d0,2.0d0),eps,
     &                  tname//' value at -180 and 2')
      call popdir
      call final
      return
      end
