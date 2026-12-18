c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_geom  --  geometric restraint tests  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_geom" checks the geometric restraint cases exercised by
c     the tinker-gpu geom.cpp tests
c
c
      subroutine test_geom
      implicit none
c
c
      call test_geom_group
      call test_geom_distance
      call test_geom_angle
      call test_geom_torsion
      call test_geom_position
      call test_geom_multi
      call test_geom_latshift
      call test_geom_multi_grad
      call test_geom_multi_hess
      call test_geom_duplex ('cube')
      call test_geom_duplex ('oct')
      call test_geom_duplex_grad
      call test_geom_duplex_refuse
      call test_geom_duplex_hess
      call test_geom_boxlim
      call test_geom_massless
      call test_geom_empty_refuse
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_geom_group  --  group restraint test  ##
c     ##                                                        ##
c     ############################################################
c
c
      subroutine test_geom_group
      implicit none
c
c
      call test_geom_case ('group','geom.1.txt','group',
     &                     'geom_group',1.0d-4,1.0d-4,1.0d-3)
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_geom_distance  --  distance restraint test  ##
c     ##                                                              ##
c     ##################################################################
c
c
      subroutine test_geom_distance
      implicit none
c
c
      call test_geom_case ('distance','geom.2.txt','distance',
     &                     'geom_distance',1.0d-4,1.0d-4,1.0d-3)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_geom_angle  --  angle restraint test  ##
c     ##                                                        ##
c     ############################################################
c
c
      subroutine test_geom_angle
      implicit none
c
c
      call test_geom_case ('angle','geom.3.txt','angle',
     &                     'geom_angle',1.0d-4,1.0d-4,1.0d-3)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_geom_torsion  --  torsion restraint test  ##
c     ##                                                            ##
c     ################################################################
c
c
      subroutine test_geom_torsion
      implicit none
c
c
      call test_geom_case ('torsion','geom.4.txt','torsion',
     &                     'geom_torsion',1.0d-4,1.0d-4,1.0d-3)
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_geom_position  --  position restraint test  ##
c     ##                                                              ##
c     ##################################################################
c
c
      subroutine test_geom_position
      implicit none
c
c
      call test_geom_case ('position','geom.5.txt','position',
     &                     'geom_position',1.0d-4,1.0d-4,1.0d-3)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_geom_case  --  run one restraint case  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_geom_case" loads the shared local frame fixture with one
c     restraint key, evaluates the
c     geometric restraint term through energy, gradient and analysis
c     paths, and compares energy, count, virial and gradient to the
c     stored reference
c
c
      subroutine test_geom_case (key,reffile,kind,tname,
     &                           eps_e,eps_g,eps_v)
      use action
      use atoms
      use energi
      use restrn
      use virial
      implicit none
      integer nat,refcnt,cnt
      real*8 energy,e,ref_e,ref_ei,refeng
      real*8 eps_e,eps_g,eps_v
      real*8, allocatable :: derivs(:,:)
      real*8 refv(3,3)
      real*8, allocatable :: refg(:,:)
      logical skiptest
      character*(*) key,reffile,kind,tname
      character*240 rpath
      character*(*) tpre
      parameter (tpre='test_')
c
c
      if (skiptest(tpre//tname,'amoeba',1))  return
c
c     load the restraint-only fixture and reference values
c
      call pushdir ('file/geom')
      call loadfix ('test_local_frame2',key//'.key')
      allocate (derivs(3,n))
      allocate (refg(3,n))
      call refpath ('geom',reffile,rpath)
      call load_ref (rpath,n,ref_e,ref_ei,refv,refg,nat)
      call load_engcnt (rpath,'Geometric Restraints',refeng,refcnt)
c
c     setup and level 0  --  total geometric restraint energy
c
      cnt = 0
      if (kind .eq. 'group')  cnt = ngfix
      if (kind .eq. 'distance')  cnt = ndfix
      if (kind .eq. 'angle')  cnt = nafix
      if (kind .eq. 'torsion')  cnt = ntfix
      if (kind .eq. 'position')  cnt = npfix
      if (kind .eq. 'all')  cnt = npfix + ndfix + nafix + ntfix
     &                                + ngfix
      call assert_int (cnt,refcnt,tpre//tname//' count')
      e = energy ()
      call assert_real (esum,ref_e,eps_e,tpre//tname//' energy (v0)')
      call assert_real (eg,refeng,eps_e,tpre//tname//' geom (v0)')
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
      call check_engcnt (rpath,'Geometric Restraints',eg,neg,eps_e,
     &                   tpre//tname//' geom (v3)')
c
c     clean up
c
      deallocate (derivs)
      deallocate (refg)
      call popdir
      call final
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_geom_multi  --  several restraints  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_geom_multi" checks keys holding several distance, angle
c     and torsional restraints, and one of each kind together, with
c     values below, inside and above their windows, default targets
c     and atoms of different molecules across the box edge
c
c
      subroutine test_geom_multi
      implicit none
c
c
      call test_geom_case ('distance_multi','geom.6.txt','distance',
     &                     'geom_distance_multi',1.0d-4,1.0d-4,1.0d-3)
      call test_geom_case ('angle_multi','geom.7.txt','angle',
     &                     'geom_angle_multi',1.0d-4,1.0d-4,1.0d-3)
      call test_geom_case ('torsion_multi','geom.8.txt','torsion',
     &                     'geom_torsion_multi',1.0d-4,1.0d-4,1.0d-3)
      call test_geom_case ('restrain_all','geom.9.txt','all',
     &                     'geom_restrain_all',1.0d-4,1.0d-4,1.0d-3)
      return
      end
c
c
c     ########################################################
c     ##                                                    ##
c     ##  subroutine test_geom_latshift  --  lattice moves  ##
c     ##                                                    ##
c     ########################################################
c
c
c     "test_geom_latshift" moves each molecule of the local frame
c     fixture by a different lattice vector, which must leave the
c     energy, gradient, virial and analysis of every restraint key
c     unchanged; restraints with default targets must also have no
c     energy before and after the moves
c
c
      subroutine test_geom_latshift
      use atoms
      use energi
      use virial
      implicit none
      integer ikey,nkey
      parameter (nkey=5)
      real*8 energy,e,e0,ea0,eps
      real*8 vir0(3,3)
      real*8, allocatable :: g0(:,:)
      real*8, allocatable :: derivs(:,:)
      logical skiptest
      character*14 key(nkey)
      character*40 lab
      character*(*) tname
      parameter (tname='test_geom_latshift')
      data key  / 'distance_multi', 'angle_multi', 'torsion_multi',
     &            'restrain_all', 'default_multi' /
c
c
      if (skiptest(tname,'geom amoeba',2))  return
      call pushdir ('file/geom')
      eps = 1.0d-9
      do ikey = 1, nkey
         lab = tname//' '//trim(key(ikey))
         call loadfix ('test_local_frame2',trim(key(ikey))//'.key')
         allocate (g0(3,n))
         allocate (derivs(3,n))
c
c     values with the molecules as read
c
         call gradient (e0,g0)
         vir0 = vir
         call analysis (e)
         ea0 = eg
         if (key(ikey) .eq. 'default_multi') then
            call assert_real (e0,0.0d0,eps,trim(lab)//' zero')
         end if
c
c     values with each molecule moved by a lattice vector
c
         call geom_molshift
         e = energy ()
         call assert_real (e,e0,eps,trim(lab)//' (v0)')
         call gradient (e,derivs)
         call assert_real (e,e0,eps,trim(lab)//' grad-e (v1)')
         call assert_grad (derivs,g0,n,eps,trim(lab)//' grad (v1)')
         call assert_grad (vir,vir0,3,eps,trim(lab)//' virial (v1)')
         call analysis (e)
         call assert_real (eg,ea0,eps,trim(lab)//' (v3)')
         deallocate (g0)
         deallocate (derivs)
         call final
      end do
      call popdir
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_geom_multi_grad  --  combined gradient  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_geom_multi_grad" compares the analytical gradient and
c     diagonal virial of one restraint of each kind, with each
c     molecule moved by a lattice vector, against central
c     differences of the energy
c
c
      subroutine test_geom_multi_grad
      implicit none
      logical skiptest
      character*(*) tname
      parameter (tname='test_geom_multi_grad')
c
c
      if (skiptest(tname,'geom amoeba',3))  return
      call pushdir ('file/geom')
      call loadfix ('test_local_frame2','restrain_all.key')
      call geom_molshift
      call geom_fdgrad (tname)
      call popdir
      call final
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_geom_multi_hess  --  combined Hessian  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_geom_multi_hess" compares rows of the analytical Hessian
c     of one restraint of each kind, with each molecule moved by a
c     lattice vector, against central differences of the gradient;
c     the rows are those of atoms in restraints across the box edge
c
c
      subroutine test_geom_multi_hess
      implicit none
      integer nsel
      integer iatom(4)
      logical skiptest
      character*(*) tname
      parameter (tname='test_geom_multi_hess')
      parameter (nsel=4)
      data iatom  / 1, 2, 3, 6 /
c
c
      if (skiptest(tname,'geom amoeba',3))  return
      call pushdir ('file/geom')
      call loadfix ('test_local_frame2','restrain_all.key')
      call geom_molshift
      call geom_fdhess (nsel,iatom,tname)
      call popdir
      call final
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_geom_duplex  --  duplex group test  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_geom_duplex" checks group restraints on a B-DNA duplex
c     whose groups span both strands, in a box that holds the 40 Ang
c     duplex only once from its first atom; each turned and shifted
c     copy is wrapped by "bounds" and one strand is then moved by a
c     lattice vector; the energy, the sum of squared distances
c     between group centers, must match the value from the whole,
c     unwrapped coordinates on the energy, gradient and analysis
c     paths
c
c
      subroutine test_geom_duplex (box)
      use atoms
      use energi
      implicit none
      integer irot,nrot
      real*8 energy,e,etrue,eps
      real*8, allocatable :: x0(:)
      real*8, allocatable :: y0(:)
      real*8, allocatable :: z0(:)
      real*8, allocatable :: derivs(:,:)
      logical skiptest
      character*(*) box
      character*8 lab
      character*40 tname
      parameter (nrot=8)
c
c
      tname = 'test_geom_duplex_'//box
      if (skiptest(trim(tname),'geom charmm',2))  return
      call pushdir ('file/geom')
      call loadfix ('bdna3','bdna3_'//box//'.key')
      allocate (x0(n))
      allocate (y0(n))
      allocate (z0(n))
      allocate (derivs(3,n))
      x0(1:n) = x(1:n)
      y0(1:n) = y(1:n)
      z0(1:n) = z(1:n)
c
c     compare each wrapped copy against its whole coordinates
c
      do irot = 1, nrot
         call geom_dnaturn (irot,x0,y0,z0)
         call geom_dnatrue (etrue)
         call bounds
         call geom_dnashift (irot)
         eps = 1.0d-8 * max(1.0d0,etrue)
         write (lab,10)  irot
   10    format (' turn',i2)
         e = energy ()
         call assert_real (eg,etrue,eps,
     &                     trim(tname)//trim(lab)//' (v0)')
         call gradient (e,derivs)
         call assert_real (eg,etrue,eps,
     &                     trim(tname)//trim(lab)//' (v1)')
         call analysis (e)
         call assert_real (eg,etrue,eps,
     &                     trim(tname)//trim(lab)//' (v3)')
      end do
      deallocate (x0)
      deallocate (y0)
      deallocate (z0)
      deallocate (derivs)
      call popdir
      call final
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_geom_duplex_grad  --  duplex gradient  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_geom_duplex_grad" compares the analytical gradient and
c     diagonal virial of the duplex group restraints, with molecules
c     wrapped into the box, against central differences of energy
c
c
      subroutine test_geom_duplex_grad
      use atoms
      implicit none
      real*8, allocatable :: x0(:)
      real*8, allocatable :: y0(:)
      real*8, allocatable :: z0(:)
      logical skiptest
      character*(*) tname
      parameter (tname='test_geom_duplex_grad')
c
c
      if (skiptest(tname,'geom charmm',3))  return
      call pushdir ('file/geom')
      call loadfix ('bdna3','bdna3_cube.key')
      allocate (x0(n))
      allocate (y0(n))
      allocate (z0(n))
      x0(1:n) = x(1:n)
      y0(1:n) = y(1:n)
      z0(1:n) = z(1:n)
      call geom_dnaturn (3,x0,y0,z0)
      call bounds
      call geom_dnashift (2)
      call geom_fdgrad (tname)
      deallocate (x0)
      deallocate (y0)
      deallocate (z0)
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_geom_duplex_refuse  --  duplex refusals  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_geom_duplex_refuse" runs "analyze" on duplex coordinates
c     written to a scratch directory: a strand moved past the group
c     placement limit and a molecule broken across the box are fatal
c     at setup, the latter even where a target taken at setup would
c     reach the limit first, and a group restraint with no distance
c     takes the placed distance as its target, so its energy is zero
c     even for a turned duplex with its strands wrapped apart
c
c
      subroutine test_geom_duplex_refuse
      use atoms
      use boxes
      implicit none
      integer i,ist,iout2
      integer freeunit
      real*8 eread
      real*8, allocatable :: x0(:)
      real*8, allocatable :: y0(:)
      real*8, allocatable :: z0(:)
      logical found,skiptest
      character*(*) tname,work
      character*240 record
      parameter (tname='test_geom_duplex_refuse')
      parameter (work='geom_duplex')
c
c
      if (skiptest(tname,'geom charmm',5))  return
      call geom_dnawork (work)
      call loadfix ('bdna3','bdna3_cube.key')
      allocate (x0(n))
      allocate (y0(n))
      allocate (z0(n))
      x0(1:n) = x(1:n)
      y0(1:n) = y(1:n)
      z0(1:n) = z(1:n)
c
c     strand 2 moved about 21 Ang in a 36 Ang box, past 17 Ang
c
      do i = 380, n
         x(i) = x0(i) + 15.0d0
         y(i) = y0(i) + 15.0d0
      end do
      xbox = 36.0d0
      ybox = 36.0d0
      zbox = 36.0d0
      call lattice
      call geom_dnawrite ('limit.xyz')
      call run_prog ('analyze','limit -k bdna3_cube.key E',
     &               'out.txt',ist)
      if (ist .eq. -1)  goto 20
      call fephas ('out.txt','Past the Group Placement Limit',found)
      call assert_logical (found,.true.,tname//' limit refused')
c
c     half of strand 2 moved by a box length in a 50 Ang box, with
c     targets taken at setup, which must not be placed before the
c     molecules are checked
c
      x(1:n) = x0(1:n)
      y(1:n) = y0(1:n)
      z(1:n) = z0(1:n)
      do i = 570, n
         x(i) = x(i) + 50.0d0
      end do
      xbox = 50.0d0
      ybox = 50.0d0
      zbox = 50.0d0
      call lattice
      call geom_dnawrite ('broken.xyz')
      call run_prog ('analyze','broken -k bdna3_default.key E',
     &               'out.txt',ist)
      call fephas ('out.txt','Restrained Groups must be Whole',found)
      call assert_logical (found,.true.,tname//' broken refused')
c
c     turned and wrapped duplex with targets taken at setup
c
      call geom_dnaturn (5,x0,y0,z0)
      call bounds
      call geom_dnashift (5)
      call geom_dnawrite ('turned.xyz')
      call run_prog ('analyze','turned -k bdna3_default.key E',
     &               'out.txt',ist)
      eread = -1.0d0
      iout2 = freeunit ()
      open (unit=iout2,file='out.txt',status='old')
   10 continue
      read (iout2,'(a240)',end=15)  record
      i = index(record,'Geometric Restraints')
      if (i .eq. 0)  goto 10
      read (record(i+20:),*)  eread
   15 continue
      close (unit=iout2)
      call assert_real (eread,0.0d0,1.0d-8,tname//' default target')
   20 continue
      deallocate (x0)
      deallocate (y0)
      deallocate (z0)
      call popdir
      call final
      call tnist_clean (work)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_geom_duplex_hess  --  duplex Hessian  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_geom_duplex_hess" compares rows of the analytical
c     Hessian of the duplex group restraints, with one strand moved
c     by a lattice vector, against central differences of the
c     gradient; the rows are those of the first atom of each group,
c     which hold the cross terms between groups ("testhess" itself
c     skips the numerical Hessian above 300 atoms)
c
c
      subroutine test_geom_duplex_hess
      use atoms
      implicit none
      integer nsel
      integer iatom(3)
      real*8, allocatable :: x0(:)
      real*8, allocatable :: y0(:)
      real*8, allocatable :: z0(:)
      logical skiptest
      character*(*) tname
      parameter (tname='test_geom_duplex_hess')
      parameter (nsel=3)
      data iatom  / 1, 180, 320 /
c
c
      if (skiptest(tname,'geom charmm',3))  return
      call pushdir ('file/geom')
      call loadfix ('bdna3','bdna3_cube.key')
      allocate (x0(n))
      allocate (y0(n))
      allocate (z0(n))
      x0(1:n) = x(1:n)
      y0(1:n) = y(1:n)
      z0(1:n) = z(1:n)
      call geom_dnaturn (3,x0,y0,z0)
      call bounds
      call geom_dnashift (2)
      call geom_fdhess (nsel,iatom,tname)
      deallocate (x0)
      deallocate (y0)
      deallocate (z0)
      call popdir
      call final
      return
      end
c
c
c     ########################################################
c     ##                                                    ##
c     ##  subroutine test_geom_boxlim  --  box half widths  ##
c     ##                                                    ##
c     ########################################################
c
c
c     "test_geom_boxlim" checks the half widths between opposite
c     faces from "boxlim" for each type of periodic box; prisms
c     are checked against the box volume over the area of each
c     face from the lattice vectors, and truncated octahedron and
c     rhombic dodecahedron against half their shortest lattice
c     vector, sqrt(3)/2 and 1 times the a-axis length
c
c
      subroutine test_geom_boxlim
      use boxes
      use math
      implicit none
      integer i,j,k,ibox
      real*8 xl,yl,zl,vol
      real*8 got(3),ref(3)
      real*8 cr(3)
      real*8 edge(3,5),angle(3,5)
      logical skiptest
      character*5 lab(5)
      character*1 axis(3)
      character*(*) tname
      parameter (tname='test_geom_boxlim')
      data edge   / 30.0d0, 32.0d0, 34.0d0,  30.0d0, 32.0d0, 34.0d0,
     &              30.0d0, 32.0d0, 34.0d0,  60.0d0, 60.0d0, 60.0d0,
     &              50.0d0, 50.0d0, 0.0d0 /
      data angle  / 90.0d0, 90.0d0, 90.0d0,  90.0d0, 70.0d0, 90.0d0,
     &              80.0d0, 70.0d0, 60.0d0,  90.0d0, 90.0d0, 90.0d0,
     &              90.0d0, 90.0d0, 90.0d0 /
      data lab    / 'ortho', 'mono', 'tri', 'oct', 'dodec' /
      data axis   / 'x', 'y', 'z' /
c
c
      if (skiptest(tname,'geom',2))  return
      call pushdir ('file/geom')
      call loadfix ('bdna3','bdna3_cube.key')
      do ibox = 1, 5
         xbox = edge(1,ibox)
         ybox = edge(2,ibox)
         zbox = edge(3,ibox)
         if (ibox .eq. 5)  zbox = root2 * xbox
         alpha = angle(1,ibox)
         beta = angle(2,ibox)
         gamma = angle(3,ibox)
         octahedron = (ibox .eq. 4)
         dodecadron = (ibox .eq. 5)
         call lattice
         call boxlim (xl,yl,zl)
         got(1) = xl
         got(2) = yl
         got(3) = zl
c
c     prism half widths are volume over twice each face area
c
         if (ibox .le. 3) then
            vol = lvec(1,1)*(lvec(2,2)*lvec(3,3)-lvec(2,3)*lvec(3,2))
     &          - lvec(1,2)*(lvec(2,1)*lvec(3,3)-lvec(2,3)*lvec(3,1))
     &          + lvec(1,3)*(lvec(2,1)*lvec(3,2)-lvec(2,2)*lvec(3,1))
            do i = 1, 3
               j = mod(i,3) + 1
               k = mod(i+1,3) + 1
               cr(1) = lvec(j,2)*lvec(k,3) - lvec(j,3)*lvec(k,2)
               cr(2) = lvec(j,3)*lvec(k,1) - lvec(j,1)*lvec(k,3)
               cr(3) = lvec(j,1)*lvec(k,2) - lvec(j,2)*lvec(k,1)
               ref(i) = 0.5d0 * abs(vol)
     &                     / sqrt(cr(1)**2+cr(2)**2+cr(3)**2)
            end do
         else if (ibox .eq. 4) then
            ref = 0.25d0 * sqrt(3.0d0) * xbox
         else
            ref = 0.5d0 * xbox
         end if
         do i = 1, 3
            call assert_real (got(i),ref(i),1.0d-10,tname//' '//
     &                        trim(lab(ibox))//' '//axis(i))
         end do
      end do
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_geom_massless  --  massless group parts  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_geom_massless" checks group restraints on groups that
c     hold a molecule with no mass, as the anchor molecule of one
c     group and as another molecule of the other; such a molecule
c     adds nothing to a group center, so energy, gradient, virial
c     and analysis must match those of the same groups without it;
c     the fixture is moved by half the box along x and y, where a
c     massless center taken at the origin would be past the group
c     placement limit, and each molecule then by a lattice vector
c
c
      subroutine test_geom_massless
      use atoms
      use boxes
      use energi
      use virial
      implicit none
      integer i,ikey
      real*8 energy,e,eps
      real*8 e0,ea0
      real*8 vir0(3,3)
      real*8, allocatable :: g0(:,:)
      real*8, allocatable :: derivs(:,:)
      logical skiptest
      character*12 key(2)
      character*40 lab
      character*(*) tname
      parameter (tname='test_geom_massless')
      data key  / 'massless_ref', 'massless' /
c
c
      if (skiptest(tname,'geom amoeba',2))  return
      call pushdir ('file/geom')
      eps = 1.0d-9
      do ikey = 1, 2
         lab = tname//' '//trim(key(ikey))
         call loadfix ('test_local_frame2',trim(key(ikey))//'.key')
         if (ikey .eq. 1) then
            allocate (g0(3,n))
            allocate (derivs(3,n))
         end if
         do i = 1, n
            x(i) = x(i) + 0.5d0*xbox
            y(i) = y(i) + 0.5d0*ybox
         end do
         call geom_molshift
c
c     values without the massless molecules, then compared
c
         if (ikey .eq. 1) then
            call gradient (e0,g0)
            vir0 = vir
            call analysis (e)
            ea0 = eg
            call assert_real (ea0,e0,eps,trim(lab)//' (v3)')
         else
            e = energy ()
            call assert_real (e,e0,eps,trim(lab)//' (v0)')
            call gradient (e,derivs)
            call assert_real (e,e0,eps,trim(lab)//' grad-e (v1)')
            call assert_grad (derivs,g0,n,eps,trim(lab)//' grad (v1)')
            call assert_grad (vir,vir0,3,eps,trim(lab)//' virial (v1)')
            call analysis (e)
            call assert_real (eg,ea0,eps,trim(lab)//' (v3)')
         end if
         call final
      end do
      deallocate (g0)
      deallocate (derivs)
      call popdir
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_geom_empty_refuse  --  empty group fatal  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_geom_empty_refuse" runs "analyze" on the local frame
c     fixture with a group restraint on a group that is never
c     defined, so it has no atoms, which is fatal at setup
c
c
      subroutine test_geom_empty_refuse
      implicit none
      integer ist,ikey
      integer freeunit
      logical found,skiptest
      character*(*) tname,work
      parameter (tname='test_geom_empty_refuse')
      parameter (work='geom_empty')
c
c
      if (skiptest(tname,'geom amoeba',5))  return
      call pushdir ('file')
      call execute_command_line ('rm -rf '//work//' ; mkdir -p '//
     &         work//' ; cp geom/test_local_frame2.xyz '//work)
      call popdir
      call pushdir ('file/'//work)
c
c     groups 1 and 3 are defined, group 2 is not
c
      ikey = freeunit ()
      open (unit=ikey,file='empty.key',status='replace')
      write (ikey,'(a)')  'parameters  ../commit_6fe8e913/amoeba09'
      write (ikey,'(a)')  'a-axis  30.0'
      write (ikey,'(a)')  'restrainterm  only'
      write (ikey,'(a)')  'group  1  5'
      write (ikey,'(a)')  'group  3  7'
      write (ikey,'(a)')  'restrain-groups  1  2  1.0  2.0'
      close (unit=ikey)
      call run_prog ('analyze','test_local_frame2 -k empty.key E',
     &               'out.txt',ist)
      if (ist .ne. -1) then
         call fephas ('out.txt','Restrained Group     2 has no Atoms',
     &                found)
         call assert_logical (found,.true.,tname//' refused')
      end if
      call popdir
      call tnist_clean (work)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine geom_dnawork  --  duplex scratch directory  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "geom_dnawork" makes a scratch directory beside the fixtures
c     holding the duplex coordinates and keyfiles, and enters it,
c     so files written by a case cannot collide with another test
c
c
      subroutine geom_dnawork (work)
      implicit none
      character*(*) work
c
c
      call pushdir ('file')
      call execute_command_line ('rm -rf '//work//' ; mkdir -p '//
     &         work//' ; cp geom/bdna3.xyz geom/bdna3_cube.key '//
     &         'geom/bdna3_default.key '//work)
      call popdir
      call pushdir ('file/'//work)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine geom_dnaturn  --  turned copy of the duplex  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "geom_dnaturn" sets the coordinates to copy "irot" of the
c     duplex: the stored coordinates turned about their mean by a
c     fixed angle and axis, then shifted toward or past the faces
c     of the box
c
c
      subroutine geom_dnaturn (irot,x0,y0,z0)
      use atoms
      use math
      implicit none
      integer i,irot
      real*8 x0(*),y0(*),z0(*)
      real*8 ang(8),ax(3,8),sh(3,8)
      real*8 c(3),k(3),r(3,3)
      real*8 ct,st,dx,dy,dz,norm
      data ang  / 0.0d0, 2.0d0, 37.0d0, 90.0d0, 133.0d0,
     &            200.0d0, 290.0d0, 61.0d0 /
      data ax   / 0.0d0, 0.0d0, 1.0d0,   0.0d0, 0.0d0, 1.0d0,
     &            1.0d0, 0.0d0, 0.0d0,   0.0d0, 1.0d0, 0.0d0,
     &            1.0d0, 1.0d0, 0.0d0,   1.0d0, 1.0d0, 1.0d0,
     &            1.0d0, -1.0d0, 2.0d0,  2.0d0, 1.0d0, -3.0d0 /
      data sh   / 0.0d0, 0.0d0, 0.0d0,   0.0d0, 0.0d0, 0.0d0,
     &            24.0d0, 0.0d0, 0.0d0,  0.0d0, 23.0d0, 11.0d0,
     &            -20.0d0, 7.0d0, 24.0d0,  13.0d0, -24.0d0, 5.0d0,
     &            25.0d0, 25.0d0, 25.0d0,  -17.0d0, 30.0d0, -9.0d0 /
c
c
c     rotation matrix about the unit axis by the Rodrigues formula
c
      norm = sqrt(ax(1,irot)**2 + ax(2,irot)**2 + ax(3,irot)**2)
      k(1) = ax(1,irot) / norm
      k(2) = ax(2,irot) / norm
      k(3) = ax(3,irot) / norm
      ct = cos(ang(irot)/radian)
      st = sin(ang(irot)/radian)
      r(1,1) = ct + (1.0d0-ct)*k(1)*k(1)
      r(1,2) = (1.0d0-ct)*k(1)*k(2) - st*k(3)
      r(1,3) = (1.0d0-ct)*k(1)*k(3) + st*k(2)
      r(2,1) = (1.0d0-ct)*k(2)*k(1) + st*k(3)
      r(2,2) = ct + (1.0d0-ct)*k(2)*k(2)
      r(2,3) = (1.0d0-ct)*k(2)*k(3) - st*k(1)
      r(3,1) = (1.0d0-ct)*k(3)*k(1) - st*k(2)
      r(3,2) = (1.0d0-ct)*k(3)*k(2) + st*k(1)
      r(3,3) = ct + (1.0d0-ct)*k(3)*k(3)
c
c     turn about the mean of the stored coordinates, then shift
c
      c(1) = sum(x0(1:n)) / dble(n)
      c(2) = sum(y0(1:n)) / dble(n)
      c(3) = sum(z0(1:n)) / dble(n)
      do i = 1, n
         dx = x0(i) - c(1)
         dy = y0(i) - c(2)
         dz = z0(i) - c(3)
         x(i) = c(1) + sh(1,irot) + r(1,1)*dx + r(1,2)*dy + r(1,3)*dz
         y(i) = c(2) + sh(2,irot) + r(2,1)*dx + r(2,2)*dy + r(2,3)*dz
         z(i) = c(3) + sh(3,irot) + r(3,1)*dx + r(3,2)*dy + r(3,3)*dz
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine geom_dnatrue  --  group energy, whole copy  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "geom_dnatrue" sums the squared distances between the centers
c     of each pair of restrained groups from the current whole and
c     unwrapped coordinates, with nothing imaged
c
c
      subroutine geom_dnatrue (etrue)
      use atomid
      use atoms
      use group
      use restrn
      implicit none
      integer i,j,k,m,ig
      real*8 etrue,weigh
      real*8 c(3,2)
c
c
      etrue = 0.0d0
      do i = 1, ngfix
         do m = 1, 2
            ig = igfix(m,i)
            c(1,m) = 0.0d0
            c(2,m) = 0.0d0
            c(3,m) = 0.0d0
            do j = igrp(1,ig), igrp(2,ig)
               k = kgrp(j)
               c(1,m) = c(1,m) + mass(k)*x(k)
               c(2,m) = c(2,m) + mass(k)*y(k)
               c(3,m) = c(3,m) + mass(k)*z(k)
            end do
            weigh = max(1.0d0,grpmass(ig))
            c(1,m) = c(1,m) / weigh
            c(2,m) = c(2,m) / weigh
            c(3,m) = c(3,m) / weigh
         end do
         etrue = etrue + (c(1,1)-c(1,2))**2 + (c(2,1)-c(2,2))**2
     &              + (c(3,1)-c(3,2))**2
      end do
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine geom_dnawrite  --  write duplex coordinates  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "geom_dnawrite" writes the current coordinates and box to a
c     Tinker XYZ file; a box line read from the file takes the
c     place of the keyfile box
c
c
      subroutine geom_dnawrite (fname)
      implicit none
      integer ixyz,freeunit
      character*(*) fname
c
c
      ixyz = freeunit ()
      open (unit=ixyz,file=fname,status='replace')
      call prtxyz (ixyz)
      close (unit=ixyz)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine geom_dnashift  --  move one duplex strand  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "geom_dnashift" moves one strand of the duplex by a lattice
c     vector, strand 2 for an even "irot" and strand 1 for an odd
c     one, so the strands are stored in different cells and the
c     group centers need molecules placed by lattice shifts; copy 1
c     is left as "bounds" wrapped it
c
c
      subroutine geom_dnashift (irot)
      use atoms
      use boxes
      implicit none
      integer i,j,irot
      integer first,last
      real*8 sgn
c
c
      if (irot .le. 1)  return
      first = 1
      last = 379
      if (mod(irot,2) .eq. 0) then
         first = 380
         last = n
      end if
      j = mod(irot,3) + 1
      sgn = 1.0d0
      if (mod(irot,4) .ge. 2)  sgn = -1.0d0
      do i = first, last
         x(i) = x(i) + sgn*lvec(j,1)
         y(i) = y(i) + sgn*lvec(j,2)
         z(i) = z(i) + sgn*lvec(j,3)
      end do
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine geom_molshift  --  move molecules by lattice  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "geom_molshift" moves each molecule by a different lattice
c     vector, without wrapping; the first molecule, Na+ of the local
c     frame fixture, moves by minus the sum of the lattice vectors,
c     next to the other molecules
c
c
      subroutine geom_molshift
      use atoms
      use boxes
      use molcul
      implicit none
      integer i,j,k,m,mm
      integer ks(3,6)
      real*8 t(3)
      data ks  / -1, -1, -1,   1, 0, 0,   0, -1, 0,
     &            0, 0, 1,     1, 1, 0,  -1, 0, 1 /
c
c
      do m = 1, nmol
         mm = mod(m-1,6) + 1
         do j = 1, 3
            t(j) = ks(1,mm)*lvec(1,j) + ks(2,mm)*lvec(2,j)
     &                + ks(3,mm)*lvec(3,j)
         end do
         do i = imol(1,m), imol(2,m)
            k = kmol(i)
            x(k) = x(k) + t(1)
            y(k) = y(k) + t(2)
            z(k) = z(k) + t(3)
         end do
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine geom_fdgrad  --  gradient and virial check  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "geom_fdgrad" compares the analytical gradient and diagonal
c     virial at the current coordinates against central differences
c     of the energy, from moved atoms and from strains of the
c     coordinates and box
c
c
      subroutine geom_fdgrad (tname)
      use atoms
      use boxes
      use virial
      implicit none
      integer i,j
      real*8 energy,e,eps,save
      real*8 eplus,eminus,scale
      real*8 vnum
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: numg(:,:)
      character*1 axis(3)
      character*(*) tname
      data axis  / 'x', 'y', 'z' /
c
c
      allocate (derivs(3,n))
      allocate (numg(3,n))
      call gradient (e,derivs)
c
c     numerical gradient by central differences of the energy
c
      eps = 1.0d-5
      do i = 1, n
         do j = 1, 3
            if (j .eq. 1)  save = x(i)
            if (j .eq. 2)  save = y(i)
            if (j .eq. 3)  save = z(i)
            if (j .eq. 1)  x(i) = save + eps
            if (j .eq. 2)  y(i) = save + eps
            if (j .eq. 3)  z(i) = save + eps
            eplus = energy ()
            if (j .eq. 1)  x(i) = save - eps
            if (j .eq. 2)  y(i) = save - eps
            if (j .eq. 3)  z(i) = save - eps
            eminus = energy ()
            if (j .eq. 1)  x(i) = save
            if (j .eq. 2)  y(i) = save
            if (j .eq. 3)  z(i) = save
            numg(j,i) = (eplus-eminus) / (2.0d0*eps)
         end do
      end do
      call assert_grad (derivs,numg,n,1.0d-6,tname//' gradient')
c
c     diagonal virial from strains of coordinates and box
c
      do j = 1, 3
         eplus = 0.0d0
         eminus = 0.0d0
         do i = 1, 2
            scale = 1.0d0 + eps
            if (i .eq. 2)  scale = 1.0d0 - eps
            if (j .eq. 1)  x(1:n) = x(1:n) * scale
            if (j .eq. 2)  y(1:n) = y(1:n) * scale
            if (j .eq. 3)  z(1:n) = z(1:n) * scale
            if (j .eq. 1)  xbox = xbox * scale
            if (j .eq. 2)  ybox = ybox * scale
            if (j .eq. 3)  zbox = zbox * scale
            call lattice
            if (i .eq. 1)  eplus = energy ()
            if (i .eq. 2)  eminus = energy ()
            if (j .eq. 1)  x(1:n) = x(1:n) / scale
            if (j .eq. 2)  y(1:n) = y(1:n) / scale
            if (j .eq. 3)  z(1:n) = z(1:n) / scale
            if (j .eq. 1)  xbox = xbox / scale
            if (j .eq. 2)  ybox = ybox / scale
            if (j .eq. 3)  zbox = zbox / scale
            call lattice
         end do
         vnum = (eplus-eminus) / (2.0d0*eps)
         call assert_real (vir(j,j),vnum,1.0d-5,
     &                     tname//' virial '//axis(j))
      end do
      deallocate (derivs)
      deallocate (numg)
      return
      end
c
c
c     #####################################################
c     ##                                                 ##
c     ##  subroutine geom_fdhess  --  Hessian row check  ##
c     ##                                                 ##
c     #####################################################
c
c
c     "geom_fdhess" compares the rows of the analytical Hessian for
c     the selected atoms at the current coordinates against central
c     differences of the gradient ("testhess" itself skips the
c     numerical Hessian above 300 atoms)
c
c
      subroutine geom_fdhess (nsel,iatom,tname)
      use atoms
      use hescut
      implicit none
      integer i,j,k,m,ii,jj,isel
      integer nsel,index
      integer iatom(*)
      integer, allocatable :: hindex(:)
      integer, allocatable :: hinit(:,:)
      integer, allocatable :: hstop(:,:)
      real*8 e,eps,old,worst
      real*8, allocatable :: h(:)
      real*8, allocatable :: hdiag(:,:)
      real*8, allocatable :: g(:,:)
      real*8, allocatable :: g0(:,:)
      character*(*) tname
c
c
      allocate (hindex(3*n*(3*n-1)/2))
      allocate (hinit(3,n))
      allocate (hstop(3,n))
      allocate (h(3*n*(3*n-1)/2))
      allocate (hdiag(3,n))
      allocate (g(3,n))
      allocate (g0(3,n))
      hesscut = 0.0d0
      call hessian (h,hinit,hstop,hindex,hdiag)
c
c     largest difference over the selected rows
c
      eps = 1.0d-5
      worst = 0.0d0
      do isel = 1, nsel
         i = iatom(isel)
         do j = 1, 3
            if (j .eq. 1)  old = x(i)
            if (j .eq. 2)  old = y(i)
            if (j .eq. 3)  old = z(i)
            do m = 1, 2
               if (j .eq. 1)  x(i) = old + (dble(m)-1.5d0)*eps
               if (j .eq. 2)  y(i) = old + (dble(m)-1.5d0)*eps
               if (j .eq. 3)  z(i) = old + (dble(m)-1.5d0)*eps
               if (m .eq. 1)  call gradient (e,g0)
               if (m .eq. 2)  call gradient (e,g)
            end do
            if (j .eq. 1)  x(i) = old
            if (j .eq. 2)  y(i) = old
            if (j .eq. 3)  z(i) = old
            worst = max(worst,abs(hdiag(j,i)-(g(j,i)-g0(j,i))/eps))
            do k = hinit(j,i), hstop(j,i)
               index = hindex(k)
               jj = mod(index,3)
               if (jj .eq. 0)  jj = 3
               ii = (index+2) / 3
               worst = max(worst,abs(h(k)-(g(jj,ii)-g0(jj,ii))/eps))
            end do
         end do
      end do
      call assert_real (worst,0.0d0,1.0d-7,tname//' rows')
      deallocate (hindex)
      deallocate (hinit)
      deallocate (hstop)
      deallocate (h)
      deallocate (hdiag)
      deallocate (g)
      deallocate (g0)
      return
      end
