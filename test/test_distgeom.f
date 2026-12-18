c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_distgeom  --  distance geometry run  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_distgeom" runs DISTGEOM on alanine tetrapeptide with
c     distance, angle, torsional and group restraints that have no
c     target values, and checks that it embeds one structure and
c     exits cleanly; "distgeom" calls "kgeom" without the molecule
c     and group setup of "mechanic", and once stopped at exit after
c     an out-of-range write in "kvdw"
c
c
      subroutine test_distgeom
      implicit none
      integer ist
      logical skiptest,exist
      character*(*) tname
      parameter (tname='test_distgeom')
c
c
      if (skiptest(tname,'distgeom',5))  return
      call pushdir ('file/distgeom')
      call execute_command_line ('rm -f alatet.0* out.txt')
      call run_prog_input ('distgeom','alatet.xyz -k alatet.key',
     &                     'alatet.in','out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      call assert_int (ist,0,tname//' exit status')
      inquire (file='alatet.001',exist=exist)
      call assert_logical (exist,.true.,tname//' structure written')
      call execute_command_line ('grep -q "Radius of Gyration after'//
     &         ' Refinement" out.txt',exitstat=ist)
      call assert_int (ist,0,tname//' embedding finished')
      call execute_command_line ('rm -f alatet.0* out.txt')
      call popdir
      return
      end
