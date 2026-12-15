c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_potential  --  potential program tests  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     this file collects Tinker system tests that run the
c     "test_potential" program as a subprocess and compare its output
c     against a stored reference with a floating-point tolerance
c
c
      subroutine test_potential
      implicit none
c
c
      call test_potential_tip3p
      call test_potential_amoeba
      call test_potential_hippo
      call test_potential_pyramid ('V')
      call test_potential_pyramid ('H')
      call test_potential_pyramid ('A')
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_potential_tip3p  --  TIP3P potential fit  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_potential_tip3p" reproduces the TIP3P run of the manual
c     water potential-fitting example and checks the full program output
c     against the reference, allowing floats to differ within tolerance
c
c
      subroutine test_potential_tip3p
      implicit none
      integer ist
      logical skiptest
      character*240 rpath
      character*(*) tname
      character*(*) tpre
      parameter (tname='potential_tip3p')
      parameter (tpre='test_')
c
c
      if (skiptest(tpre//tname,'tip3p',5))  return
      call pushdir ('file/potential')
      call run_prog ('potential',
     &               '-k water.tip3p 6 water water n 0.001',
     &               'out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      call refpath ('potential',tname//'.txt',rpath)
      call assert_files (rpath,'out.txt',1.0d-3,tpre//tname)
      call execute_command_line ('rm -f water.key* out.txt')
      call popdir
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_potential_amoeba  --  AMOEBA potential fit  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_potential_amoeba" reproduces the AMOEBA run of the manual
c     water potential-fitting example and checks the full program output
c     against the reference, allowing floats to differ within tolerance
c
c
      subroutine test_potential_amoeba
      implicit none
      integer ist
      logical skiptest
      character*240 rpath
      character*(*) tname
      character*(*) tpre
      parameter (tname='potential_amoeba')
      parameter (tpre='test_')
c
c
      if (skiptest(tpre//tname,'amoeba',5))  return
      call pushdir ('file/potential')
      call run_prog ('potential',
     &               '-k water.amoeba 6 water water n 0.001',
     &               'out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      call refpath ('potential',tname//'.txt',rpath)
      call assert_files (rpath,'out.txt',1.0d-3,tpre//tname)
      call execute_command_line ('rm -f water.key* out.txt')
      call popdir
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_potential_hippo  --  HIPPO potential fit  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_potential_hippo" reproduces the HIPPO run of the manual
c     water potential-fitting example and checks the full program output
c     against the reference, allowing floats to differ within tolerance
c
c
      subroutine test_potential_hippo
      implicit none
      integer ist
      logical skiptest
      character*240 rpath
      character*(*) tname
      character*(*) tpre
      parameter (tname='potential_hippo')
      parameter (tpre='test_')
c
c
      if (skiptest(tpre//tname,'hippo',5))  return
      call pushdir ('file/potential')
      call run_prog ('potential',
     &               '-k water.hippo 6 water water n 0.001',
     &               'out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      call refpath ('potential',tname//'.txt',rpath)
      call assert_files (rpath,'out.txt',1.0d-3,tpre//tname)
      call execute_command_line ('rm -f water.key* out.txt')
      call popdir
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_potential_pyramid  --  pyramid site fit  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_potential_pyramid" makes a target potential for an ammonia
c     whose N-H hydrogens are 3-Fold pyramid neighbor sites, then fits
c     the multipoles from a start with an axial hydrogen quadrupole;
c     the PYRAMID and PYRAMID-FRAME PLANE keywords are in the keyfile,
c     which fitting hides, and the hydrogen sites use their plane
c     frame, which is not axial, so the fit must keep the pyramid sites
c     and their frame, and recover the distinct target Qxx and Qyy;
c     "meas" is the pyramidality measure set in both keyfiles
c
c
      subroutine test_potential_pyramid (meas)
      implicit none
      integer ist,iout2,freeunit
      real*8 d(3),q(6)
      logical skiptest,found
      character*1 meas
      character*72 cname
      character*240 line,tkey
c
c
      cname = 'test_potential_pyramid_'//meas
      if (skiptest(cname,'pyramid',3))  return
      call pushdir ('file/potential')
      call execute_command_line ('rm -f pyr3ref.grid pyr3ref.pot* '//
     &                           'pyr3fold.pot pyr3fold.key_* out.txt')
c
c     target potential on a grid from the reference multipoles
c
      call pyrmkey ('pyr3ref.key',meas,tkey)
      call run_prog ('potential','-k '//trim(tkey)//' 3 pyr3ref Y',
     &               'out.txt',ist)
      call pyrrmkey (meas)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      call assert_int (ist,0,trim(cname)//' target status')
      call execute_command_line ('cp pyr3ref.pot pyr3fold.pot')
c
c     fit from the starting multipoles, without restraints
c
      call pyrmkey ('pyr3fold.key',meas,tkey)
      call run_prog ('potential','-k '//trim(tkey)//
     &               ' 6 pyr3fold pyr3fold n 0.001','out.txt',ist)
      call pyrrmkey (meas)
      call assert_int (ist,0,trim(cname)//' fit status')
c
c     read the fitted hydrogen multipole from the output keyfile
c
      found = .false.
      iout2 = freeunit ()
      open (unit=iout2,file='pyr3fold.key_2',status='old',err=20)
      do while (.not. found)
         read (iout2,10,end=20)  line
   10    format (a240)
         if (index(line,'multipole   432') .eq. 1) then
            read (iout2,*,err=20,end=20)  d(1),d(2),d(3)
            read (iout2,*,err=20,end=20)  q(1)
            read (iout2,*,err=20,end=20)  q(2),q(3)
            read (iout2,*,err=20,end=20)  q(4),q(5),q(6)
            found = .true.
         end if
      end do
   20 continue
      close (unit=iout2)
      call assert_logical (found,.true.,trim(cname)//' fitted key')
      if (found) then
         call assert_real (d(1),0.15d0,2.0d-4,trim(cname)//' dx')
         call assert_real (d(3),0.05d0,2.0d-4,trim(cname)//' dz')
         call assert_real (q(1),0.02d0,2.0d-4,trim(cname)//' Qxx')
         call assert_real (q(3),0.05d0,2.0d-4,trim(cname)//' Qyy')
         call assert_real (q(6),-0.07d0,2.0d-4,trim(cname)//' Qzz')
      end if
      call execute_command_line ('rm -f pyr3ref.grid pyr3ref.pot* '//
     &                           'pyr3fold.pot pyr3fold.key_* out.txt')
      call popdir
      return
      end

