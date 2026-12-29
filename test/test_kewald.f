c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_kewald  --  Ewald coefficients and grids  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_kewald" checks the Ewald coefficients and PME grid sizes
c     chosen from the cutoffs and the box, how EWALD-EPS and
c     PME-DENSITY change them, that keywords setting them directly
c     take priority, and that values out of range stop the setup
c
c
      subroutine test_kewald
      implicit none
c
c
      call test_kewald_values
      call test_kewald_fatal
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_kewald_values  --  chosen coefficients  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_kewald_values" loads a HIPPO water box with Ewald sums for
c     electrostatics and dispersion, sets three different axis lengths
c     and repeats the Ewald setup with keywords added to the key
c
c     the reference coefficients solve erfc(a*cutoff)/cutoff = eps for
c     the cutoff and tolerance, found outside Tinker by bisection
c
c
      subroutine test_kewald_values
      use bound
      use boxes
      use ewald
      use keys
      use limits
      use pme
      implicit none
      real*8 a7,a65,d7
      logical skiptest
      character*240, allocatable :: lines(:)
      character*(*) tname
      parameter (tname='test_kewald')
      parameter (a7=0.41802405349340d0)
      parameter (a65=0.58792891887086d0)
      parameter (d7=0.54459051633620d0)
c
c
      if (skiptest(tname,'kewald',1))  return
      call pushdir ('file/truncated8')
      call loadfix ('octwater','octhippoc6.key')
      xbox = 70.0d0
      ybox = 62.23d0
      zbox = 100.0d0
c
c     make room in the key for two added lines
c
      allocate (lines(nkey+2))
      lines(1:nkey) = keyline(1:nkey)
      call move_alloc (lines,keyline)
c
c     the default tolerance and density
c
      call test_kewald_one (tname//' default',' ',' ',
     &                      a7,a7,a7,64,60,90)
      call assert_int (ndfft1,64,tname//' default ndfft1')
      call assert_int (ndfft2,60,tname//' default ndfft2')
      call assert_int (ndfft3,90,tname//' default ndfft3')
      call assert_logical (boundary.eq.'TINFOIL',.true.,
     &                     tname//' default boundary')
      call test_kewald_one (tname//' vacuum','EWALD-BOUNDARY',' ',
     &                      a7,a7,a7,64,60,90)
      call assert_logical (boundary.eq.'VACUUM',.true.,
     &                     tname//' vacuum boundary')
c
c     a tighter tolerance and finer grid at a shorter cutoff
c
      ewaldcut = 6.5d0
      call test_kewald_one (tname//' both','EWALD-EPS 1.0D-8',
     &                      'PME-DENSITY 1.2',a65,a65,d7,90,80,120)
      call test_kewald_one (tname//' eps','EWALD-EPS 1.0D-8',' ',
     &                      a65,a65,d7,64,60,90)
c
c     keywords for the coefficients and grid come first in any order,
c     and EWALD-ALPHA sets all three coefficients except those with
c     a keyword of their own
c
      call test_kewald_one (tname//' alpha','EWALD-ALPHA 0.4',
     &                      'EWALD-EPS 1.0D-8',0.4d0,0.4d0,0.4d0,
     &                      64,60,90)
      call test_kewald_one (tname//' palpha','EWALD-EPS 1.0D-8',
     &                      'PEWALD-ALPHA 0.4',a65,0.4d0,d7,64,60,90)
      call test_kewald_one (tname//' alphas','EWALD-ALPHA 0.4',
     &                      'PEWALD-ALPHA 0.5',0.4d0,0.5d0,0.4d0,
     &                      64,60,90)
      call test_kewald_one (tname//' alphas2','PEWALD-ALPHA 0.5',
     &                      'EWALD-ALPHA 0.4',0.4d0,0.5d0,0.4d0,
     &                      64,60,90)
      call test_kewald_one (tname//' dalpha','EWALD-ALPHA 0.4',
     &                      'DEWALD-ALPHA 0.3',0.4d0,0.4d0,0.3d0,
     &                      64,60,90)
      call test_kewald_one (tname//' dalpha2','DEWALD-ALPHA 0.3',
     &                      'EWALD-ALPHA 0.4',0.4d0,0.4d0,0.3d0,
     &                      64,60,90)
      call test_kewald_one (tname//' dalpha3','DEWALD-ALPHA 0.3',
     &                      'EWALD-EPS 1.0D-8',a65,a65,0.3d0,
     &                      64,60,90)
      ewaldcut = 7.0d0
      call test_kewald_one (tname//' grid','PME-GRID 72 64 96',
     &                      'PME-DENSITY 1.2',a7,a7,a7,72,64,96)
c
c     the dispersion grid uses the same density or takes DPME-GRID
c
      call assert_int (ndfft1,90,tname//' ndfft1')
      call assert_int (ndfft2,80,tname//' ndfft2')
      call assert_int (ndfft3,120,tname//' ndfft3')
      call test_kewald_one (tname//' dgrid','DPME-GRID 36 40 48',' ',
     &                      a7,a7,a7,64,60,90)
      call assert_int (ndfft1,36,tname//' dgrid ndfft1')
      call assert_int (ndfft2,40,tname//' dgrid ndfft2')
      call assert_int (ndfft3,48,tname//' dgrid ndfft3')
c
c     a box of 5 Angstroms raises the polarization coefficient, except
c     one set by its own keyword, and uses at least 64 grid points
c
      xbox = 5.0d0
      ybox = 5.0d0
      zbox = 5.0d0
      call test_kewald_one (tname//' small',' ',' ',
     &                      a7,0.5d0*(1.0d0+a7),a7,64,64,64)
      call test_kewald_one (tname//' small alpha','EWALD-ALPHA 0.4',
     &                      ' ',0.4d0,0.7d0,0.4d0,64,64,64)
      call test_kewald_one (tname//' small palpha',' ',
     &                      'PEWALD-ALPHA 0.5',a7,0.5d0,a7,64,64,64)
c
c     without a box the axes are twice the largest atom distance of
c     27.2427 plus the cutoff of 7, with 0.7 grid points per Angstrom;
c     "lattice" turns periodicity back on for the box made each time
c
      use_bounds = .false.
      octahedron = .false.
      call test_kewald_one (tname//' nobox',' ',' ',
     &                      a7,a7,a7,48,48,48)
      call assert_int (ndfft1,48,tname//' nobox ndfft1')
      use_bounds = .false.
      call test_kewald_one (tname//' nobox density',' ',
     &                      'PME-DENSITY 0.9',a7,a7,a7,64,64,64)
      call assert_int (ndfft1,64,tname//' nobox density ndfft1')
      call assert_logical (boundary.eq.'NONE',.true.,
     &                     tname//' nobox boundary')
      use_bounds = .false.
      call test_kewald_one (tname//' nobox vacuum','EWALD-BOUNDARY',
     &                      ' ',a7,a7,a7,48,48,48)
      call assert_logical (boundary.eq.'VACUUM',.true.,
     &                     tname//' nobox vacuum boundary')
c
c     clean up
c
      call popdir
      call final
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_kewald_one  --  one pair of keywords  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_kewald_one" repeats the Ewald setup with two keyword lines
c     added to the key, and checks the coefficients for electrostatics,
c     polarization and dispersion and the electrostatic grid
c
c
      subroutine test_kewald_one (label,key1,key2,ae,ap,ad,n1,n2,n3)
      use ewald
      use keys
      use pme
      implicit none
      integer n1,n2,n3
      real*8 ae,ap,ad
      real*8 eps
      character*(*) label,key1,key2
c
c
      eps = 1.0d-9
      keyline(nkey+1) = key1
      keyline(nkey+2) = key2
      nkey = nkey + 2
      call kewald
      nkey = nkey - 2
      call assert_real (aeewald,ae,eps,label//' aeewald')
      call assert_real (apewald,ap,eps,label//' apewald')
      call assert_real (adewald,ad,eps,label//' adewald')
      call assert_int (nefft1,n1,label//' nefft1')
      call assert_int (nefft2,n2,label//' nefft2')
      call assert_int (nefft3,n3,label//' nefft3')
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_kewald_fatal  --  values outside limits  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_kewald_fatal" runs "analyze" with one keyword line added
c     to the key, and checks that tolerances, densities or coefficients
c     out of range stop with a message and allowed ones print an energy
c
c
      subroutine test_kewald_fatal
      implicit none
      logical skiptest
c
c
      if (skiptest('test_kewald_fatal','kewald',5))  return
      call pushdir ('file/truncated8')
      call test_kewald_run ('EWALD-EPS 0.0',.true.)
      call test_kewald_run ('EWALD-EPS -1.0D-6',.true.)
      call test_kewald_run ('EWALD-EPS',.true.)
      call test_kewald_run ('EWALD-EPS 0.2',.true.)
      call test_kewald_run ('EWALD-EPS nan',.true.)
      call test_kewald_run ('EWALD-ALPHA -0.4',.true.)
      call test_kewald_run ('PEWALD-ALPHA -0.4',.true.)
      call test_kewald_run ('DEWALD-ALPHA -0.4',.true.)
      call test_kewald_run ('PME-DENSITY 0.0',.true.)
      call test_kewald_run ('PME-DENSITY -0.9',.true.)
      call test_kewald_run ('PME-DENSITY none',.true.)
      call test_kewald_run ('PME-DENSITY nan',.true.)
      call test_kewald_run ('PME-DENSITY 1.0D9',.true.)
      call test_kewald_run ('EWALD-EPS 1.0D-8',.false.)
      call test_kewald_run ('PME-DENSITY 1.2',.false.)
      call popdir
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_kewald_run  --  run one added line  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_kewald_run" runs "analyze" on the octahedral water box and
c     checks for the message if "stops" is set, else for the energy
c
c
      subroutine test_kewald_run (key,stops)
      implicit none
      integer ist,iout
      logical stops,found,energy
      character*(*) key
      character*240 line
c
c
      found = .false.
      energy = .false.
      call execute_command_line ('(cat octamoeba.key; echo "'//key//
     &                           '") > tinkertest-kewald.key')
      call run_prog ('analyze','-k tinkertest-kewald.key octwater E',
     &               'out.txt',ist)
      if (ist .ne. -1) then
         open (newunit=iout,file='out.txt',status='old')
         do while (.true.)
            read (iout,'(a)',end=10)  line
            if (index(line,'must be Positive') .ne. 0)  found = .true.
            if (index(line,'Total Potential Energy') .ne. 0)
     &         energy = .true.
         end do
   10    continue
         close (unit=iout)
      end if
      call execute_command_line ('rm -f out.txt tinkertest-kewald.key')
      call assert_logical (found,stops,'test_kewald '//key//' stops')
      call assert_logical (energy,.not.stops,
     &                     'test_kewald '//key//' runs')
      return
      end
