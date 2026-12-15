c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_pyramid  --  pyramid multipole site tests  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_pyramid" checks multipoles at pyramidal inversion centers
c     set by the "pyramid" and "pyramid-even" keywords, whose local
c     multipole M(u) = E + u*O + (1-u**2)*C lives in the plane frame
c     of the center's neighbors at centers, and by default in the bond
c     frame along the bond to the center at neighbor sites
c
c     keys cover vacuum, PME, neighbor lists, replicas, the vacuum
c     cell dipole boundary, HIPPO-style terms, AMOEBA+ terms (GORDON2
c     penetration and Thole-d polarization), group scaling and
c     mutation with lambda derivatives; "bond_list" is the bond frame
c     under PME with a neighbor list, and "lmda_list_st" the list key
c     with single topology polarization
c
c     the tests of the energy and its derivatives run with each
c     pyramidality measure V, H and A; for H and A "pyrmkey" rewrites
c     the PYRAMID lines of the fixture key with the reference of a
c     symmetric center of the same V
c
c     the cluster fixture holds two methylamines (Z-Bisect N with N-H
c     hydrogen sites, one near the reference geometry and one nearly
c     planar), an ammonia past planar (3-Fold N, axial symmetry) and a
c     chiral methylamine with distinct N-H hydrogen types (Z-then-X N
c     frame with a y-axis atom and nonzero y-odd components)
c
c     the ammonia fixture holds three distorted ammonias whose N-H
c     hydrogens have AAA, ABB and ABC types (3-Fold, Z-Bisect and
c     Z-then-X N frames), with every component allowed by the frame
c     symmetry nonzero, plus two renumbered copies of the same system
c
c     the plane keys set "pyramid-frame plane", directly or through
c     the parameter file, so every site uses the plane frame; the
c     "bond" keys keep the default bond frame except for one N-H
c     hydrogen of the chiral methylamine, set back to the plane frame
c     by "pyramid-plane", and "ammonia_bond" keeps it for every N-H
c     hydrogen of the ammonia fixture
c
c
      subroutine test_pyramid
      implicit none
      integer im
      character*1 meas,mlist(3)
      data mlist  / 'V', 'H', 'A' /
c
c
c     tests of the energy and its derivatives with each measure
c
      do im = 1, 3
         meas = mlist(im)
         call test_pyramid_grad ('vac','clus',.true.,meas)
         call test_pyramid_grad ('pme','clus',.false.,meas)
         call test_pyramid_grad ('list','clus',.false.,meas)
         call test_pyramid_grad ('hippo','clus',.false.,meas)
         call test_pyramid_grad ('lmda','clus',.true.,meas)
         call test_pyramid_grad ('hippo_lmda','clus',.false.,meas)
         call test_pyramid_grad ('aplus','clus',.true.,meas)
         call test_pyramid_grad ('aplus_pme','clus',.false.,meas)
         call test_pyramid_grad ('aplus_lmda','clus',.false.,meas)
         call test_pyramid_grad ('vac','chiral',.true.,meas)
         call test_pyramid_grad ('lmda_list','clus',.false.,meas)
         call test_pyramid_grad ('lmda_list_st','clus',.false.,meas)
         call test_pyramid_grad ('lmda_rep','clus',.false.,meas)
         call test_pyramid_grad ('grp','clus',.true.,meas)
         call test_pyramid_grad ('hippo_grp','clus',.false.,meas)
         call test_pyramid_grad ('cflux_lmda','clus',.false.,meas)
         call test_pyramid_grad ('hippo_lmda_st','clus',.false.,meas)
         call test_pyramid_grad ('exf','clus',.true.,meas)
         call test_pyramid_grad ('lmda_exf','clus',.true.,meas)
         call test_pyramid_grad ('ammonia','ammonia',.true.,meas)
         call test_pyramid_grad ('bond','clus',.true.,meas)
         call test_pyramid_grad ('bond_pme','clus',.false.,meas)
         call test_pyramid_grad ('bond_list','clus',.false.,meas)
         call test_pyramid_grad ('bond_hippo','clus',.false.,meas)
         call test_pyramid_grad ('bond_aplus','clus',.true.,meas)
         call test_pyramid_grad ('bond_lmda','clus',.true.,meas)
         call test_pyramid_grad ('ammonia_bond','ammonia',.true.,meas)
         call test_pyramid_dedu ('vac',meas)
         call test_pyramid_dedu ('pme',meas)
         call test_pyramid_dedu ('hippo',meas)
         call test_pyramid_dedu ('lmda',meas)
         call test_pyramid_dedu ('hippo_lmda',meas)
         call test_pyramid_dedu ('aplus',meas)
         call test_pyramid_dedu ('aplus_lmda',meas)
         call test_pyramid_dedu ('lmda_list',meas)
         call test_pyramid_dedu ('cflux_lmda',meas)
         call test_pyramid_dedu ('grp',meas)
         call test_pyramid_dedu ('exf',meas)
         call test_pyramid_dedu ('lmda_exf',meas)
         call test_pyramid_dedu ('bond',meas)
         call test_pyramid_dedu ('bond_hippo',meas)
         call test_pyramid_dedu ('bond_aplus',meas)
         call test_pyramid_bond (meas)
         call test_pyramid_perm ('vac',meas)
         call test_pyramid_perm ('bond',meas)
         call test_pyramid_ammonia ('ammonia',meas)
         call test_pyramid_ammonia ('ammonia_bond',meas)
         call test_pyramid_mirror ('vac',meas)
         call test_pyramid_mirror ('hippo',meas)
         call test_pyramid_mirror ('aplus',meas)
         call test_pyramid_mirror ('bond',meas)
         call test_pyramid_mirror ('bond_hippo',meas)
         call test_pyramid_frame (meas)
         call test_pyramid_rot (meas)
         call test_pyramid_scan (meas)
         call test_pyramid_lmda ('lmda','Dual',meas)
         call test_pyramid_lmda ('hippo_lmda','Dual',meas)
         call test_pyramid_lmda ('aplus_lmda','Dual',meas)
         call test_pyramid_lmda ('lmda_list','Dual',meas)
         call test_pyramid_lmda ('lmda_list_st','Single',meas)
         call test_pyramid_lmda ('lmda_rep','Dual',meas)
         call test_pyramid_lmda ('cflux_lmda','Dual',meas)
         call test_pyramid_lmda ('hippo_lmda_st','Single',meas)
         call test_pyramid_lmda ('lmda_exf','Dual',meas)
         call test_pyramid_lmda ('bond_lmda','Dual',meas)
         call test_pyramid_vir ('hippo_lmda',meas)
         call test_pyramid_vir ('cflux_lmda',meas)
         call test_pyramid_vir ('aplus_lmda',meas)
      end do
c
c     measure values, keywords and invalid input
c
      call test_pyramid_meas
      call test_pyramid_fold
      call test_pyramid_prm
      call test_pyramid_refuse ('bad_sym','Breaks the Symmetry')
      call test_pyramid_refuse ('bad_mpole','Breaks the Symmetry')
      call test_pyramid_refuse ('bad_frame','a Bisector Frame')
      call test_pyramid_refuse ('bad_even','Requires PYRAMID')
      call test_pyramid_refuse ('bad_comp','EVEN Needs a Type')
      call test_pyramid_refuse ('bad_solv','with Solvation')
      call test_pyramid_refuse ('bad_bond_cen','PYRAMID-BOND Type')
      call test_pyramid_refuse ('bad_bond_site','PYRAMID-BOND Type')
      call test_pyramid_refuse ('bad_bond_comp','Odd in the Bond')
      call test_pyramid_refuse ('bad_plane_comp','Odd in the Plane')
      call test_pyramid_refuse ('bad_bond_sym','Breaks the Symmetry')
      call test_pyramid_refuse ('bad_bond_nopyr','BOND Requires')
      call test_pyramid_refuse ('bad_frame_over','Odd in the Bond')
      call test_pyramid_refuse ('bad_plane_cen','PYRAMID-PLANE Type')
      call test_pyramid_refuse ('bad_plane_nopyr','PLANE Requires')
      call test_pyramid_refuse ('bad_frame_nopyr','FRAME Requires')
      call test_pyramid_refuse ('bad_frame_word','FRAME Needs')
      call test_pyramid_refuse ('bad_meas','Must Be V, H or A')
      call test_pyramid_refuse ('bad_comma','Atom Type and a Ref')
      call test_pyramid_refuse ('bad_trail','Text after the Meas')
      call test_pyramid_refuse ('bad_href','Reference Outside')
      call test_pyramid_refuse ('bad_aref','Reference Outside')
      call test_pyramid_refxyz ('tshape.xyz','tshape',
     &                          'Degenerate Triple')
      call test_pyramid_refxyz ('halfplane.xyz','halfplane',
     &                          'Degenerate Triple')
      call test_pyramid_archive
      call test_pyramid_off
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_pyramid_grad  --  analytic vs numeric grad  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_pyramid_grad" compares the analytic gradient with central
c     finite differences of the energy, and for a free system also the
c     virial built from positions and gradient
c
c
      subroutine test_pyramid_grad (key,base,dovir,meas)
      use atoms
      use virial
      implicit none
      integer i,j,k
      real*8 energy,e
      real*8 eplus,eminus
      real*8 eps,save
      real*8 vnum(3,3)
      real*8 pos(3)
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: numg(:,:)
      logical skiptest,dovir
      character*(*) key,base
      character*1 meas
      character*72 cname
c
c
      cname = 'test_pyramid_grad_'//trim(key)//'_'//trim(base)
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',3))  return
      call pushdir ('file/pyramid')
      call pyrload (base,trim(key)//'.key',meas)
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
      call assert_grad (derivs,numg,n,1.0d-5,trim(cname)//
     &                  ' gradient')
c
c     virial of a free system from positions and gradient
c
      if (dovir) then
         do j = 1, 3
            do k = 1, 3
               vnum(k,j) = 0.0d0
            end do
         end do
         do i = 1, n
            pos(1) = x(i)
            pos(2) = y(i)
            pos(3) = z(i)
            do j = 1, 3
               do k = 1, 3
                  vnum(k,j) = vnum(k,j) + 0.5d0*(pos(k)*derivs(j,i)
     &                                          +pos(j)*derivs(k,i))
               end do
            end do
         end do
         call assert_grad (vir,vnum,3,1.0d-6,trim(cname)//' virial')
      end if
      deallocate (derivs)
      deallocate (numg)
      call popdir
      call final
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_pyramid_dedu  --  energy derivative with u  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_pyramid_dedu" compares the derivative of the energy with
c     the pyramidality of each site, summed by the gradient over all
c     energy terms, with central finite differences of the energy in
c     the testing offset added to u
c
c
      subroutine test_pyramid_dedu (key,meas)
      use atoms
      use pyramid
      implicit none
      integer i,ii
      real*8 energy,e
      real*8 eplus,eminus,eps
      real*8, allocatable :: derivs(:,:)
      logical skiptest
      character*(*) key
      character*1 meas
      character*72 cname
c
c
      cname = 'test_pyramid_dedu_'//trim(key)
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',3))  return
      call pushdir ('file/pyramid')
      call pyrload ('clus',trim(key)//'.key',meas)
      call assert_int (npyr,13,trim(cname)//' sites')
      allocate (derivs(3,n))
      do i = 1, n
         pyrdedu(i) = 0.0d0
      end do
      pyrsave = .true.
      call gradient (e,derivs)
      pyrsave = .false.
      eps = 1.0d-5
      do ii = 1, npyr
         i = ipyr(ii)
         pyrudel(i) = eps
         eplus = energy ()
         pyrudel(i) = -eps
         eminus = energy ()
         pyrudel(i) = 0.0d0
         call assert_real (pyrdedu(i),(eplus-eminus)/(2.0d0*eps),
     &                     1.0d-6,trim(cname)//' dE/du')
      end do
      deallocate (derivs)
      call popdir
      call final
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_pyramid_perm  --  renumbered equivalents  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_pyramid_perm" checks that swapping the atom numbers of the
c     two equivalent N-H hydrogens of a methylamine, which swaps them
c     in the pyramid triples, leaves the energy and gradient unchanged
c     with the keyfile "key"
c
c
      subroutine test_pyramid_perm (key,meas)
      use atoms
      implicit none
      integer i,j,k
      integer map(7)
      real*8 e1,e2
      real*8, allocatable :: g1(:,:)
      real*8, allocatable :: g2(:,:)
      real*8, allocatable :: gm(:,:)
      logical skiptest
      character*(*) key
      character*1 meas
      character*72 cname
      data map  / 1, 2, 3, 4, 5, 7, 6 /
c
c
      cname = 'test_pyramid_perm'
      if (key .ne. 'vac')  cname = trim(cname)//'_'//trim(key)
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call pyrload ('clus',trim(key)//'.key',meas)
      allocate (g1(3,n))
      allocate (g2(3,n))
      allocate (gm(3,n))
      call gradient (e1,g1)
      call final
      call pyrload ('clus_perm',trim(key)//'.key',meas)
      call gradient (e2,g2)
      do i = 1, n
         k = i
         if (i .le. 7)  k = map(i)
         do j = 1, 3
            gm(j,i) = g2(j,k)
         end do
      end do
      call assert_real (e2,e1,1.0d-10,trim(cname)//' energy')
      call assert_grad (gm,g1,n,1.0d-10,trim(cname)//' gradient')
      deallocate (g1)
      deallocate (g2)
      deallocate (gm)
      call popdir
      call final
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_pyramid_ammonia  --  renumbered ammonias  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_pyramid_ammonia" loads three distorted ammonias whose N-H
c     hydrogens have AAA, ABB and ABC types, then two renumbered copies
c     of the same system; kmpole fills equivalent frame slots in atom
c     number order, so the first copy reverses the AAA triple and the
c     second cycles it, both moving the AAA x-axis to another hydrogen,
c     and both reverse the ABB triple; a reversed triple flips the
c     plane normal and the sign of u together, while the ABC triple
c     follows the atom types in both copies; every component the frame
c     symmetry allows is nonzero, so a frame that depends on the slot
c     order changes the energy; the energy and the mapped gradient
c     must be unchanged, and u and the x-axis atom at each center are
c     checked to confirm that each copy makes the intended change;
c     "key" is the keyfile, which also names the test
c
c
      subroutine test_pyramid_ammonia (key,meas)
      use atoms
      use pyramid
      implicit none
      integer i,j,k,ip,jc
      integer ic(3),xat(3)
      integer usgn(3,2)
      integer map(12,2)
      real*8 e1,e2,u
      real*8 u1(3)
      real*8 a(3,3)
      real*8 dadr(3,3,3,4)
      real*8 dudr(3,4)
      real*8, allocatable :: g1(:,:)
      real*8, allocatable :: g2(:,:)
      real*8, allocatable :: gm(:,:)
      logical skiptest,moved
      logical xmove(3,2)
      character*1 tag
      character*3 sym(3)
      character*(*) key
      character*1 meas
      character*72 cname,pname
      data ic  / 1, 5, 9 /
      data sym  / 'AAA', 'ABB', 'ABC' /
      data map  / 9, 11, 10, 12, 5, 6, 8, 7, 1, 4, 3, 2,
     &            12, 11, 9, 10, 4, 2, 3, 1, 8, 6, 7, 5 /
      data usgn  / -1, -1, 1, 1, -1, 1 /
      data xmove  / .true., .false., .false.,
     &              .true., .false., .false. /
c
c
      cname = 'test_pyramid_'//trim(key)
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call pyrload ('ammonia',trim(key)//'.key',meas)
      call assert_int (n,12,trim(cname)//' atoms')
      call assert_int (npyr,12,trim(cname)//' sites')
      allocate (g1(3,n))
      allocate (g2(3,n))
      allocate (gm(3,n))
      call gradient (e1,g1)
      do k = 1, 3
         call pyrgeom (ic(k),a,u,0,dadr,dudr)
         u1(k) = u
         xat(k) = pyrtri(1,ic(k))
      end do
      call final
c
c     atom i of the original numbering is atom map(i,ip) in copy ip
c
      do ip = 1, 2
         write (tag,'(i1)')  ip
         pname = trim(cname)//' perm'//tag
         call pyrload ('ammonia_perm'//tag,trim(key)//'.key',meas)
         call assert_int (n,12,trim(pname)//' atoms')
         call gradient (e2,g2)
         do i = 1, n
            do j = 1, 3
               gm(j,i) = g2(j,map(i,ip))
            end do
         end do
         call assert_real (e2,e1,1.0d-10,trim(pname)//' energy')
         call assert_grad (gm,g1,n,1.0d-10,trim(pname)//' gradient')
c
c     u flips sign with a reversed triple, and the x-axis atom moves
c     only when the triple atom 1 is one of three equivalent atoms
c
         do k = 1, 3
            jc = map(ic(k),ip)
            call pyrgeom (jc,a,u,0,dadr,dudr)
            call assert_real (u,dble(usgn(k,ip))*u1(k),1.0d-12,
     &                        trim(pname)//' '//sym(k)//' u')
            moved = (pyrtri(1,jc) .ne. map(xat(k),ip))
            call assert_logical (moved,xmove(k,ip),trim(pname)//' '//
     &                           sym(k)//' x-axis atom')
         end do
         call final
      end do
      deallocate (g1)
      deallocate (g2)
      deallocate (gm)
      call popdir
      return
      end
c
c
c     #########################################################
c     ##                                                     ##
c     ##  subroutine test_pyramid_bond  --  bond frame axes  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "test_pyramid_bond" checks the bond frame at each bond site of
c     the cluster: z points from the site to its center, y equals the
c     plane frame y, and x is the triple plane normal less its part
c     along z, normalized; the frame derivatives from pyrgeom must
c     match central differences of the axes for every coordinate of
c     the triple and center atoms
c
c
      subroutine test_pyramid_bond (meas)
      use atoms
      use pyramid
      implicit none
      integer i,ii,j,k,l,m
      integer s,q,nb
      integer iat(4)
      real*8 u,rn,eps,save,worst
      real*8 dot
      real*8 a(3,3),ab(3,3)
      real*8 ap(3,3),am(3,3)
      real*8 zb(3),xb(3)
      real*8 b(3),c(3),nv(3)
      real*8 dadr(3,3,3,4)
      real*8 dtmp(3,3,3,4)
      real*8 dudr(3,4)
      logical skiptest
      character*1 meas
      character*72 cname
c
c
      cname = 'test_pyramid_bond'
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call pyrload ('clus','bond.key',meas)
      nb = 0
      worst = 0.0d0
      eps = 1.0d-6
      do ii = 1, npyr
         i = ipyr(ii)
         if (.not. pyrbnd(i))  goto 10
         nb = nb + 1
         call pyrgeom (i,ab,u,2,dadr,dudr)
c
c     axes against the bond, the plane frame y and the plane normal
c
         j = pyrcen(i)
         rn = sqrt((x(j)-x(i))**2 + (y(j)-y(i))**2 + (z(j)-z(i))**2)
         zb(1) = (x(j)-x(i)) / rn
         zb(2) = (y(j)-y(i)) / rn
         zb(3) = (z(j)-z(i)) / rn
         call assert_array1 (ab(1,3),zb,3,1.0d-12,trim(cname)//
     &                       ' z-axis')
         pyrbnd(i) = .false.
         call pyrgeom (i,a,u,0,dtmp,dudr)
         pyrbnd(i) = .true.
         call assert_array1 (ab(1,2),a(1,2),3,1.0d-12,trim(cname)//
     &                       ' y-axis')
         k = pyrtri(1,i)
         l = pyrtri(2,i)
         m = pyrtri(3,i)
         b(1) = x(l) - x(k)
         b(2) = y(l) - y(k)
         b(3) = z(l) - z(k)
         c(1) = x(m) - x(k)
         c(2) = y(m) - y(k)
         c(3) = z(m) - z(k)
         nv(1) = b(2)*c(3) - b(3)*c(2)
         nv(2) = b(3)*c(1) - b(1)*c(3)
         nv(3) = b(1)*c(2) - b(2)*c(1)
         dot = nv(1)*zb(1) + nv(2)*zb(2) + nv(3)*zb(3)
         do l = 1, 3
            xb(l) = nv(l) - dot*zb(l)
         end do
         rn = sqrt(xb(1)**2 + xb(2)**2 + xb(3)**2)
         do l = 1, 3
            xb(l) = xb(l) / rn
         end do
         call assert_array1 (ab(1,1),xb,3,1.0d-12,trim(cname)//
     &                       ' x-axis')
c
c     frame derivatives against central differences
c
         do s = 1, 3
            iat(s) = pyrtri(s,i)
         end do
         iat(4) = pyrcen(i)
         do s = 1, 4
            k = iat(s)
            do q = 1, 3
               if (q .eq. 1)  save = x(k)
               if (q .eq. 2)  save = y(k)
               if (q .eq. 3)  save = z(k)
               if (q .eq. 1)  x(k) = save + eps
               if (q .eq. 2)  y(k) = save + eps
               if (q .eq. 3)  z(k) = save + eps
               call pyrgeom (i,ap,u,0,dtmp,dudr)
               if (q .eq. 1)  x(k) = save - eps
               if (q .eq. 2)  y(k) = save - eps
               if (q .eq. 3)  z(k) = save - eps
               call pyrgeom (i,am,u,0,dtmp,dudr)
               if (q .eq. 1)  x(k) = save
               if (q .eq. 2)  y(k) = save
               if (q .eq. 3)  z(k) = save
               do m = 1, 3
                  do l = 1, 3
                     worst = max(worst,abs((ap(l,m)-am(l,m))
     &                          /(2.0d0*eps)-dadr(l,m,q,s)))
                  end do
               end do
            end do
         end do
   10    continue
      end do
      call assert_int (nb,8,trim(cname)//' sites')
      call assert_real (worst,0.0d0,1.0d-7,trim(cname)//' dadr')
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_pyramid_mirror  --  mirror image system  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_pyramid_mirror" loads the cluster and its mirror image
c     (x -> -x), whose pyramid sites hold nonzero y-odd components;
c     the plane frame maps to (Rx,Ry,-Rz) and u to -u, so the energy
c     must be unchanged and the gradient mirrored, and chkpole flips
c     the chiral Z-then-X center in exactly one of the two loads, so
c     equal local multipoles there show that kpyramid undid the flip
c
c
      subroutine test_pyramid_mirror (key,meas)
      use atoms
      use mpole
      implicit none
      integer i,j,ic
      real*8 e1,e2
      real*8 p1(13)
      real*8, allocatable :: g1(:,:)
      real*8, allocatable :: g2(:,:)
      logical skiptest
      character*(*) key
      character*1 meas
      character*72 cname
c
c
      cname = 'test_pyramid_mirror_'//trim(key)
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call pyrload ('clus',trim(key)//'.key',meas)
      allocate (g1(3,n))
      allocate (g2(3,n))
      ic = 0
      do i = 1, n
         if (type(i) .eq. 422)  ic = i
      end do
      do j = 1, 13
         p1(j) = pole(j,ic)
      end do
      call gradient (e1,g1)
      call final
      call pyrload ('clus_mirror',trim(key)//'.key',meas)
      call assert_array1 (pole(1,ic),p1,13,1.0d-14,trim(cname)//
     &                    ' chiral center')
      call gradient (e2,g2)
      do i = 1, n
         g2(1,i) = -g2(1,i)
      end do
      call assert_real (e2,e1,1.0d-10,trim(cname)//' energy')
      call assert_grad (g2,g1,n,1.0d-8,trim(cname)//' gradient')
      deallocate (g1)
      deallocate (g2)
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_pyramid_meas  --  measure values and du  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_pyramid_meas" sets each pyramidality measure at every site
c     of the cluster with a unit reference, so u equals the measure,
c     and checks the four centers against values found independently
c     from the coordinates, with H as the distance of the center from
c     the plane of the unit vector tips and A as the mean of the three
c     improper torsions computed one by one; every neighbor site must
c     see the |u| of its center, and the analytic derivatives of u
c     must match central differences for each atom of every site
c
c
      subroutine test_pyramid_meas
      use atoms
      use math
      use pyramid
      implicit none
      integer i,ii,k,s,q,im
      integer iat(4),cen(4)
      real*8 u,uc,up,um,eps,save
      real*8 worst,wperm,fac
      real*8 qval(4,3)
      real*8 a(3,3)
      real*8 dadr(3,3,3,4)
      real*8 dudr(3,4),dtmp(3,4)
      logical skiptest
      character*1 meas,mlist(3)
      character*72 cname
      data mlist  / 'V', 'H', 'A' /
      data cen  / 2, 9, 15, 20 /
      data qval  / -0.7879338948d0, -0.1175668915d0,
     &             -0.5763871768d0, -0.6986568977d0,
     &             -0.3442429134d0, -0.0453670763d0,
     &             -0.2349065624d0, -0.2945957114d0,
     &             -61.6474586126d0, -8.9944283590d0,
     &             -44.3064482525d0, -54.0950272590d0 /
c
c
      cname = 'test_pyramid_meas'
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call loadfix ('clus','vac.key')
      eps = 1.0d-6
      do im = 1, 3
         meas = mlist(im)
         do ii = 1, npyr
            i = ipyr(ii)
            pyrmeas(i) = meas
            pyrqref(i) = 1.0d0
         end do
c
c     measure values at the centers, A in degrees
c
         fac = 1.0d0
         if (meas .eq. 'A')  fac = radian
         do k = 1, 4
            call pyrgeom (cen(k),a,u,0,dadr,dudr)
            call assert_real (fac*u,qval(k,im),1.0d-9,trim(cname)//
     &                        ' '//meas//' value')
         end do
c
c     neighbor sites against their center, and du/dr numerically
c
         wperm = 0.0d0
         worst = 0.0d0
         do ii = 1, npyr
            i = ipyr(ii)
            call pyrgeom (pyrcen(i),a,uc,0,dadr,dudr)
            call pyrgeom (i,a,u,1,dadr,dudr)
            wperm = max(wperm,abs(abs(u)-abs(uc)))
            do s = 1, 3
               iat(s) = pyrtri(s,i)
            end do
            iat(4) = pyrcen(i)
            do s = 1, 4
               k = iat(s)
               do q = 1, 3
                  if (q .eq. 1)  save = x(k)
                  if (q .eq. 2)  save = y(k)
                  if (q .eq. 3)  save = z(k)
                  if (q .eq. 1)  x(k) = save + eps
                  if (q .eq. 2)  y(k) = save + eps
                  if (q .eq. 3)  z(k) = save + eps
                  call pyrgeom (i,a,up,0,dadr,dtmp)
                  if (q .eq. 1)  x(k) = save - eps
                  if (q .eq. 2)  y(k) = save - eps
                  if (q .eq. 3)  z(k) = save - eps
                  call pyrgeom (i,a,um,0,dadr,dtmp)
                  if (q .eq. 1)  x(k) = save
                  if (q .eq. 2)  y(k) = save
                  if (q .eq. 3)  z(k) = save
                  worst = max(worst,abs((up-um)/(2.0d0*eps)
     &                                     -dudr(q,s)))
               end do
            end do
         end do
         call assert_real (wperm,0.0d0,1.0d-12,trim(cname)//' '//
     &                     meas//' neighbor sites')
         call assert_real (worst,0.0d0,1.0d-8,trim(cname)//' '//
     &                     meas//' du/dr')
      end do
      call popdir
      call final
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_pyramid_fold  --  monotonic deep folding  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_pyramid_fold" places the hydrogens of the cluster ammonia
c     symmetrically about an axis through its N at a tilt beta from
c     the axis, from 90 degrees (planar) down to 20 degrees, so the
c     bond angle falls from 120 to 34 degrees; |u| must grow at every
c     step with the H and A measures, but not with V, which peaks at
c     a 90 degree bond angle, and |H| must equal cos(beta)
c
c
      subroutine test_pyramid_fold
      use atoms
      use math
      use pyramid
      implicit none
      integer k,l,im,ic,ia
      integer nstep,ndown
      real*8 u,uold,beta,phi
      real*8 rb,worst
      real*8 a(3,3)
      real*8 dadr(3,3,3,4)
      real*8 dudr(3,4)
      logical skiptest
      character*1 meas,mlist(3)
      character*72 cname
      data mlist  / 'V', 'H', 'A' /
c
c
      cname = 'test_pyramid_fold'
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call loadfix ('clus','vac.key')
      ic = 15
      call assert_int (pyrcen(ic),ic,trim(cname)//' center')
      rb = 1.01d0
      nstep = 70
      worst = 0.0d0
      do im = 1, 3
         meas = mlist(im)
         pyrmeas(ic) = meas
         pyrqref(ic) = 1.0d0
         ndown = 0
         uold = 0.0d0
         do k = 0, nstep
            beta = (90.0d0-dble(k)) / radian
            do l = 1, 3
               ia = pyrtri(l,ic)
               phi = dble(l-1) * 2.0d0 * pi / 3.0d0
               x(ia) = x(ic) + rb*sin(beta)*cos(phi)
               y(ia) = y(ic) + rb*sin(beta)*sin(phi)
               z(ia) = z(ic) + rb*cos(beta)
            end do
            call pyrgeom (ic,a,u,0,dadr,dudr)
            if (k.gt.0 .and. abs(u).le.uold)  ndown = ndown + 1
            uold = abs(u)
            if (meas .eq. 'H')
     &         worst = max(worst,abs(abs(u)-cos(beta)))
         end do
         if (meas .eq. 'V') then
            call assert_logical (ndown.gt.0,.true.,trim(cname)//
     &                           ' V not monotonic')
         else
            call assert_int (ndown,0,trim(cname)//' '//meas//
     &                       ' monotonic')
         end if
      end do
      call assert_real (worst,0.0d0,1.0d-12,trim(cname)//
     &                  ' H equals cos(beta)')
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_pyramid_prm  --  keywords in parameters  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_pyramid_prm" checks that pyramid keywords placed in the
c     parameter file instead of the keyfile give the same sites and
c     energy, and that a keyfile line overrides a parameter file one;
c     a later PYRAMID line sets the measure of its type, which the
c     neighbor sites follow, an omitted letter means V, and an
c     explicit V gives the same energy
c
c
      subroutine test_pyramid_prm
      use math
      use pyramid
      implicit none
      integer np,pyrbad
      real*8 energy,e1,e2
      logical skiptest
      character*72 cname
      character*240 tkey
c
c
      cname = 'test_pyramid_prm'
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call loadfix ('clus','vac.key')
      e1 = energy ()
      call final
      call loadfix ('clus','prmkw.key')
      np = npyr
      e2 = energy ()
      call assert_int (np,13,trim(cname)//' sites')
      call assert_real (e2,e1,1.0d-10,trim(cname)//' energy')
      call final
      call loadfix ('clus','prmkw_over.key')
      call assert_real (pyrqref(2),0.8d0,1.0d-12,trim(cname)//
     &                  ' keyfile override')
      call final
c
c     measure letters on later PYRAMID lines
c
      call loadfix_keyadd ('clus','vac.key','pyramid  402  0.35  H')
      call assert_int (pyrbad(402,'H',0.35d0),0,trim(cname)//
     &                 ' H override')
      call assert_int (pyrbad(411,'V',0.84491834d0),0,trim(cname)//
     &                 ' other type kept')
      call final
      call loadfix_keyadd ('clus','vac.key','pyramid  411  45.5  a')
      call assert_int (pyrbad(411,'A',45.5d0/radian),0,trim(cname)//
     &                 ' A override')
      call final
      call loadfix_keyadd ('clus','vac.key',
     &                     'pyramid  402  0.78793392  V')
      e2 = energy ()
      call assert_real (e2,e1,1.0d-10,trim(cname)//' explicit V')
      call final
      call pyrmkey ('vac.key','H',tkey)
      call loadfix_keyadd ('clus',tkey,'pyramid  402  0.78793392')
      call pyrrmkey ('H')
      call assert_int (pyrbad(402,'V',0.78793392d0),0,trim(cname)//
     &                 ' omitted letter')
      call assert_int (pyrbad(422,'H',0.3439744057d0),0,trim(cname)//
     &                 ' H key kept')
      call popdir
      call final
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_pyramid_frame  --  site frame keywords  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_pyramid_frame" checks that "pyramid-plane" lines for every
c     neighbor type match "pyramid-frame plane", and that the last of
c     contradicting "pyramid-frame", "pyramid-bond" and "pyramid-plane"
c     lines wins
c
c
      subroutine test_pyramid_frame (meas)
      use atoms
      use pyramid
      implicit none
      integer i,nbad
      real*8 energy,e1,e2
      logical skiptest
      logical, allocatable :: bsave(:)
      character*1 meas
      character*72 cname
c
c
      cname = 'test_pyramid_frame'
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
c
c     per-type plane frame lines against the plane frame default
c
      call pyrload ('clus','vac.key',meas)
      e1 = energy ()
      call final
      call pyrload ('clus','frame_type.key',meas)
      e2 = energy ()
      nbad = 0
      do i = 1, n
         if (pyrbnd(i))  nbad = nbad + 1
      end do
      call assert_int (nbad,0,trim(cname)//' plane sites')
      call assert_real (e2,e1,1.0d-10,trim(cname)//' plane energy')
      call final
c
c     contradicting lines in the order that must give the bond key
c
      call pyrload ('clus','bond.key',meas)
      e1 = energy ()
      allocate (bsave(n))
      do i = 1, n
         bsave(i) = pyrbnd(i)
      end do
      call final
      call pyrload ('clus','frame_order.key',meas)
      e2 = energy ()
      nbad = 0
      do i = 1, n
         if (pyrbnd(i) .neqv. bsave(i))  nbad = nbad + 1
      end do
      deallocate (bsave)
      call assert_int (nbad,0,trim(cname)//' order sites')
      call assert_real (e2,e1,1.0d-10,trim(cname)//' order energy')
      call popdir
      call final
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_pyramid_rot  --  rigid rotation of system  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_pyramid_rot" checks that a rigid rotation of the free
c     cluster leaves the energy unchanged
c
c
      subroutine test_pyramid_rot (meas)
      use atoms
      implicit none
      integer i
      real*8 energy,e1,e2
      real*8 c,s,xi,yi,zi
      logical skiptest
      character*1 meas
      character*72 cname
c
c
      cname = 'test_pyramid_rot'
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',1))  return
      call pushdir ('file/pyramid')
      call pyrload ('clus','vac.key',meas)
      e1 = energy ()
      c = cos(0.7d0)
      s = sin(0.7d0)
      do i = 1, n
         xi = x(i)
         yi = y(i)
         zi = z(i)
         x(i) = c*xi - s*yi
         y(i) = s*c*xi + c*c*yi - s*zi
         z(i) = s*s*xi + s*c*yi + c*zi
      end do
      e2 = energy ()
      call assert_real (e2,e1,1.0d-9,trim(cname)//' energy')
      call popdir
      call final
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_pyramid_scan  --  inversion through planar  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_pyramid_scan" moves the N of a methylamine along the normal
c     of its neighbor plane from the pyramidal geometry through planar
c     to the mirror side, and checks that the energy is smooth with no
c     frame flip: the second difference of the energy stays small
c
c
      subroutine test_pyramid_scan (meas)
      use atoms
      implicit none
      integer k,nstep
      real*8 energy,h,step
      real*8 ax,ay,az,bx,by,bz
      real*8 cx,cy,cz,rn
      real*8 x0,y0,z0
      real*8 d2,d2max
      real*8 e(0:200)
      logical skiptest
      character*1 meas
      character*72 cname
c
c
      cname = 'test_pyramid_scan'
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',3))  return
      call pushdir ('file/pyramid')
      call pyrload ('meth','vac.key',meas)
c
c     unit normal of the plane of the N neighbors (atoms 1, 6, 7)
c
      ax = x(6) - x(1)
      ay = y(6) - y(1)
      az = z(6) - z(1)
      bx = x(7) - x(1)
      by = y(7) - y(1)
      bz = z(7) - z(1)
      cx = ay*bz - az*by
      cy = az*bx - ax*bz
      cz = ax*by - ay*bx
      rn = sqrt(cx*cx + cy*cy + cz*cz)
      cx = cx / rn
      cy = cy / rn
      cz = cz / rn
      h = (x(2)-x(1))*cx + (y(2)-y(1))*cy + (z(2)-z(1))*cz
c
c     scan the N height from h to -h in small steps
c
      x0 = x(2)
      y0 = y(2)
      z0 = z(2)
      nstep = 120
      step = 2.0d0 * h / dble(nstep)
      do k = 0, nstep
         x(2) = x0 - dble(k)*step*cx
         y(2) = y0 - dble(k)*step*cy
         z(2) = z0 - dble(k)*step*cz
         e(k) = energy ()
      end do
      d2max = 0.0d0
      do k = 1, nstep-1
         d2 = abs(e(k+1) - 2.0d0*e(k) + e(k-1))
         d2max = max(d2max,d2)
      end do
      call assert_real (d2max,0.0d0,1.0d-3,trim(cname)//
     &                  ' second difference')
      call popdir
      call final
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_pyramid_lmda  --  lambda derivative check  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_pyramid_lmda" runs "testlmda" with a mutated chiral
c     methylamine, checks that polarization takes the topology "topo"
c     and compares the analytical lambda derivatives against the
c     program's numerical values; dual topology also has second and
c     force lambda derivatives, which single topology prints as zero
c
c
      subroutine test_pyramid_lmda (key,topo,meas)
      implicit none
      integer ist,iout2,freeunit
      integer i,ia,ios
      real*8 an(4),nu(4),ga(3),gn(3)
      real*8 an2(4),nu2(4)
      real*8 worst
      logical skiptest,gota,gotn
      logical gota2,gotn2,dual
      character*(*) key,topo
      character*8 got
      character*1 meas
      character*72 cname
      character*240 line
      character*240 tkey
      character*512 args
c
c
      cname = 'test_pyramid_lmda_'//trim(key)
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba lambda',3))  return
      call pushdir ('file/pyramid')
      call execute_command_line ('rm -f out.txt')
      call pyrmkey (trim(key)//'.key',meas,tkey)
      args = '-k '//trim(tkey)//' clus.xyz Y Y 1e-4'
      call run_prog ('testlmda',trim(args),'out.txt',ist)
      call pyrrmkey (meas)
      if (ist .eq. -1) then
         call popdir
         return
      end if
c
c     read the analytical and numerical derivatives
c
      iout2 = freeunit ()
      open (unit=iout2,file='out.txt',status='old')
      gota = .false.
      gotn = .false.
      gota2 = .false.
      gotn2 = .false.
      got = ' '
      worst = 0.0d0
      do while (.true.)
         read (iout2,10,end=20)  line
   10    format (a240)
         if (index(line,'Polarization Topology') .ne. 0) then
            read (line(23:240),*)  got
         else if (index(line,'Analytical 2nd Lambda Derivatives')
     &               .ne. 0) then
            read (iout2,*)  (an2(i),i=1,4)
            gota2 = .true.
         else if (index(line,'Numerical 2nd Lambda Derivatives')
     &               .ne. 0) then
            read (iout2,*)  (nu2(i),i=1,4)
            gotn2 = .true.
         else if (index(line,'Analytical Lambda Derivatives')
     &               .ne. 0) then
            read (iout2,*)  (an(i),i=1,4)
            gota = .true.
         else if (index(line,'Numerical Lambda Derivatives')
     &               .ne. 0) then
            read (iout2,*)  (nu(i),i=1,4)
            gotn = .true.
         else if (line(1:6) .eq. ' Anlyt') then
            read (line(7:240),*,iostat=ios)  ia,(ga(i),i=1,3)
            if (ios .eq. 0) then
               read (iout2,10)  line
               read (line(7:240),*)  ia,(gn(i),i=1,3)
               do i = 1, 3
                  worst = max(worst,abs(ga(i)-gn(i)))
               end do
            end if
         end if
      end do
   20 continue
      close (unit=iout2)
      call execute_command_line ('rm -f out.txt')
      call assert_logical (gota.and.gotn.and.gota2.and.gotn2,.true.,
     &                     trim(cname)//' output')
      call assert_logical (got.eq.topo,.true.,trim(cname)//
     &                     ' topology '//trim(topo))
      do i = 1, 4
         call assert_real (an(i),nu(i),1.0d-4,trim(cname)//' dE/dL')
      end do
c
c     second and force lambda derivatives exist only in dual topology,
c     where the second derivative tolerance absorbs Ewald round-off
c
      dual = (topo .eq. 'Dual')
      if (dual) then
         do i = 1, 4
            call assert_real (an2(i),nu2(i),5.0d-4,trim(cname)//
     &                        ' d2E/dL2')
         end do
         call assert_real (worst,0.0d0,1.0d-4,trim(cname)//' dF/dL')
      end if
      call popdir
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_pyramid_vir  --  periodic virial check  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_pyramid_vir" runs "testvir" on a periodic fixture, where
c     the virial is not the sum of position times gradient, and checks
c     the analytical virial against the program's numerical one from
c     lattice strain; the tolerance covers the three printed decimals
c
c
      subroutine test_pyramid_vir (key,meas)
      implicit none
      integer ist
      real*8 vira(3,3),virn(3,3)
      logical skiptest,founda,foundn
      character*(*) key
      character*1 meas
      character*72 cname
      character*240 tkey
      character*512 args
c
c
      cname = 'test_pyramid_vir_'//trim(key)
      cname = trim(cname)//'_'//meas
      if (skiptest(cname,'pyramid amoeba',3))  return
      call pushdir ('file/pyramid')
      call execute_command_line ('rm -f out.txt')
      call pyrmkey (trim(key)//'.key',meas,tkey)
      args = '-k '//trim(tkey)//' clus.xyz'
      call run_prog ('testvir',trim(args),'out.txt',ist)
      call pyrrmkey (meas)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      call read_tensor ('out.txt','Analytical Virial Tensor',
     &                     vira,founda)
      call read_tensor ('out.txt','Numerical Virial Tensor',
     &                     virn,foundn)
      call execute_command_line ('rm -f out.txt')
      call assert_logical (founda.and.foundn,.true.,trim(cname)//
     &                     ' output')
      call assert_grad (vira,virn,3,1.0d-2,trim(cname)//' virial')
      call popdir
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_pyramid_refuse  --  invalid pyramid input  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_pyramid_refuse" runs "analyze" with an invalid key and
c     checks that it stops with the expected message
c
c
      subroutine test_pyramid_refuse (key,text)
      implicit none
      character*(*) key,text
c
c
      call test_pyramid_refxyz ('clus.xyz',key,text)
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_pyramid_refxyz  --  invalid input with xyz  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_pyramid_refxyz" runs "analyze" on the coordinate file
c     "xyzfile" with an invalid key and checks that it stops with the
c     expected message
c
c
      subroutine test_pyramid_refxyz (xyzfile,key,text)
      implicit none
      integer ist,iout2,freeunit
      logical skiptest,found
      character*(*) xyzfile,key,text
      character*72 cname
      character*240 line
c
c
      cname = 'test_pyramid_refuse_'//trim(key)
      if (skiptest(cname,'pyramid amoeba',5))  return
      call pushdir ('file/pyramid')
      call execute_command_line ('rm -f out.txt')
      call run_prog ('analyze',trim(xyzfile)//' -k '//trim(key)//
     &               '.key E','out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      found = .false.
      iout2 = freeunit ()
      open (unit=iout2,file='out.txt',status='old')
      do while (.true.)
         read (iout2,10,end=20)  line
   10    format (a240)
         if (index(line,text) .ne. 0)  found = .true.
      end do
   20 continue
      close (unit=iout2)
      call execute_command_line ('rm -f out.txt')
      call assert_logical (found,.true.,trim(cname)//' message')
      call popdir
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_pyramid_archive  --  check at each frame  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_pyramid_archive" runs "analyze" on an archive whose first
c     frame is a pyramidal ammonia and whose second is T-shaped, with
c     the A measure, and checks that the first frame passes setup and
c     the stop comes at the second, from the check made before each
c     multipole rotation
c
c
      subroutine test_pyramid_archive
      implicit none
      integer ist,iout2,freeunit
      integer nline,lframe,lstop
      logical skiptest
      character*72 cname
      character*240 line
c
c
      cname = 'test_pyramid_archive'
      if (skiptest(cname,'pyramid amoeba',5))  return
      call pushdir ('file/pyramid')
      call execute_command_line ('rm -f out.txt')
      call run_prog ('analyze','tshape.arc -k tshape.key E',
     &               'out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      nline = 0
      lframe = 0
      lstop = 0
      iout2 = freeunit ()
      open (unit=iout2,file='out.txt',status='old')
      do while (.true.)
         read (iout2,10,end=20)  line
   10    format (a240)
         nline = nline + 1
         if (index(line,'Archive Structure') .ne. 0)  lframe = nline
         if (index(line,'Degenerate Triple') .ne. 0)  lstop = nline
      end do
   20 continue
      close (unit=iout2)
      call execute_command_line ('rm -f out.txt')
      call assert_logical (lframe.gt.0 .and. lstop.gt.lframe,.true.,
     &                     trim(cname)//' stop at second frame')
      call popdir
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_pyramid_off  --  multipole terms absent  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_pyramid_off" runs "analyze" with pyramid keywords in the
c     parameter file but only the charge term active, where no atom
c     has a multipole site, and checks that the keywords are ignored
c
c
      subroutine test_pyramid_off
      implicit none
      integer ist,iout2,freeunit
      logical skiptest,gote,gotp
      character*72 cname
      character*240 line
c
c
      cname = 'test_pyramid_off'
      if (skiptest(cname,'pyramid amoeba',5))  return
      call pushdir ('file/pyramid')
      call execute_command_line ('rm -f out.txt')
      call run_prog ('analyze','clus.xyz -k off.key E','out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      gote = .false.
      gotp = .false.
      iout2 = freeunit ()
      open (unit=iout2,file='out.txt',status='old')
      do while (.true.)
         read (iout2,10,end=20)  line
   10    format (a240)
         if (index(line,'Total Potential Energy') .ne. 0)  gote = .true.
         if (index(line,'KPYRAMID') .ne. 0)  gotp = .true.
      end do
   20 continue
      close (unit=iout2)
      call execute_command_line ('rm -f out.txt')
      call assert_logical (gote.and..not.gotp,.true.,trim(cname)//
     &                     ' energy')
      call popdir
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine pyrmkey  --  keyfile with a pyramidal measure  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "pyrmkey" names a keyfile like "key" whose PYRAMID lines use the
c     measure "meas": "key" itself for V, and otherwise a temporary
c     copy where each "pyramid type vref" line takes the H or A value
c     of a symmetric center with V = vref, so a fixture site keeps
c     about the same u; the fixture lines must hold V values with no
c     measure letter; "pyrrmkey" deletes the copy
c
c
      subroutine pyrmkey (key,meas,tkey)
      use iounit
      use math
      implicit none
      integer ikey,itmp,freeunit
      integer next,it,k
      real*8 vr,h,c,d,ref
      character*1 meas
      character*20 keyword,word
      character*240 record
      character*(*) key,tkey
c
c
      if (meas .eq. 'V') then
         tkey = key
         return
      end if
      tkey = 'tinkertest-pyrmeas.key'
      ikey = freeunit ()
      open (unit=ikey,file=key,status='old')
      itmp = freeunit ()
      open (unit=itmp,file=tkey,status='replace')
      do while (.true.)
         read (ikey,10,end=40)  record
   10    format (a240)
         next = 1
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword .eq. 'PYRAMID') then
            read (record(next:240),*)  it,vr
            call gettext (record,word,next)
            call gettext (record,word,next)
            word = ' '
            call gettext (record,word,next)
            if (word .ne. ' ') then
               write (iout,15)  trim(record)
   15          format (/,' PYRMKEY  --  Fixture PYRAMID Line Already',
     &                    ' Has a Measure :  ',a)
               call fatal
            end if
c
c     solve V = c h (1-h**2), c = 3 sqrt(3)/2, by Newton steps that
c     rise to the root below h = 1/sqrt(3), then D = (9 h**2 - 1)/2
c
            c = 1.5d0 * sqrt(3.0d0)
            h = vr / c
            do k = 1, 50
               h = h - (c*h*(1.0d0-h*h)-vr)/(c*(1.0d0-3.0d0*h*h))
            end do
            if (meas .eq. 'H') then
               ref = h
            else
               d = 0.5d0 * (9.0d0*h*h-1.0d0)
               ref = (2.0d0/3.0d0) * atan2(vr,-d) * radian
            end if
            write (itmp,20)  it,ref,meas
   20       format ('pyramid',i8,f16.10,2x,a1)
         else
            write (itmp,30)  trim(record)
   30       format (a)
         end if
      end do
   40 continue
      close (unit=ikey)
      close (unit=itmp)
      return
      end
c
c
c     #######################################################
c     ##                                                   ##
c     ##  subroutine pyrrmkey  --  delete measure keyfile  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "pyrrmkey" deletes the temporary keyfile of "pyrmkey" for the
c     measure "meas", which is none for V
c
c
      subroutine pyrrmkey (meas)
      implicit none
      integer itmp,freeunit
      character*1 meas
c
c
      if (meas .eq. 'V')  return
      itmp = freeunit ()
      open (unit=itmp,file='tinkertest-pyrmeas.key',status='old')
      close (unit=itmp,status='delete')
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine pyrload  --  load fixture with a measure  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "pyrload" reads coordinates "base" with keyfile "key" changed
c     by "pyrmkey" to the pyramidality measure "meas"
c
c
      subroutine pyrload (base,key,meas)
      implicit none
      character*1 meas
      character*240 tkey
      character*(*) base,key
c
c
      call pyrmkey (key,meas,tkey)
      call loadfix (base,tkey)
      call pyrrmkey (meas)
      return
      end
c
c
c     #######################################################
c     ##                                                   ##
c     ##  function pyrbad  --  sites off a type's measure  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "pyrbad" counts the pyramid sites whose center has atom type
c     "it" but whose measure or reference differs from "meas" and
c     "ref", or returns -1 if no site has a center of that type
c
c
      function pyrbad (it,meas,ref)
      use atoms
      use pyramid
      implicit none
      integer pyrbad,it,i,ii,nfound
      real*8 ref
      character*1 meas
c
c
      pyrbad = 0
      nfound = 0
      do ii = 1, npyr
         i = ipyr(ii)
         if (type(pyrcen(i)) .ne. it)  cycle
         nfound = nfound + 1
         if (pyrmeas(i).ne.meas .or. abs(pyrqref(i)-ref).gt.1.0d-12)
     &      pyrbad = pyrbad + 1
      end do
      if (nfound .eq. 0)  pyrbad = -1
      return
      end
