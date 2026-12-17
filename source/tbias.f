c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ################################################################
c     ##                                                            ##
c     ##  module tbias  --  torsional bias terms and their samples  ##
c     ##                                                            ##
c     ################################################################
c
c
c     ntbias     total number of biased torsional angles in the system
c     itbias     numbers of the atoms in each biased torsional angle
c     tbias1     1-fold bias amplitude, phase, cosine and sine
c     tbias2     2-fold bias amplitude, phase, cosine and sine
c     tbias3     3-fold bias amplitude, phase, cosine and sine
c     tbias4     4-fold bias amplitude, phase, cosine and sine
c     tbias5     5-fold bias amplitude, phase, cosine and sine
c     tbias6     6-fold bias amplitude, phase, cosine and sine
c     ntgbias    total number of biased bitorsions in the system
c     itgbias    atoms, grid and grid kind of each biased bitorsion
c     tgnx       number of columns in each bias grid
c     tgny       number of rows in each bias grid
c     tgx        angle values for first torsion of each bias grid
c     tgy        angle values for second torsion of each bias grid
c     tgf        function values at points on each bias grid
c     tgfx       gradient over first torsion of each bias grid
c     tgfy       gradient over second torsion of each bias grid
c     tgfxy      cross derivative over both torsions of each grid
c     ntbterm    number of bias parameter lines matching a torsion
c     tbterm     bias parameter lines as written in a bias file
c     tbiasint   number of dynamics steps between bias samples
c     ntbsamp    number of bias samples taken during this run
c     ntbbuf     number of bias samples waiting to be written
c     tbstep0    step that the steps of this run are added to
c     tbstep     dynamics step of each bias sample not yet written
c     tblmda     lambda value of each unwritten bias sample
c     tbener     bias energy of each unwritten bias sample
c     tbvost     OST g kernel bias of each unwritten bias sample
c     tbdt       dynamics time step in ps for the bias samples
c     tbtime0    time of step tbstep0 in a continued bias file
c     tbkt       thermal energy in kcal/mol for the bias average
c     tbnbin     number of lambda bins of a moving lambda run
c     ntbwin     number of lambda windows or bins with samples
c     tbwlast    window or bin of the latest bias sample
c     tbwcnt     number of bias samples in each window or bin
c     tbwlmda    lambda value of each window or bin center
c     tbwsum     shifted exponential sums of each window or bin
c     tbwslot    window holding each lambda bin, or zero if none
c     tbbinned   flag set when the samples are split into bins
c     tbiasrun   flag set when dynamics samples the torsional bias
c     tbiasfile  name of the file holding the bias energy samples
c
c
      module tbias
      implicit none
      integer ntbias
      integer ntgbias
      integer ntbterm
      integer tbiasint
      integer ntbsamp
      integer ntbbuf
      integer tbstep0
      integer tbnbin
      integer ntbwin
      integer tbwlast
      integer, allocatable :: tbwcnt(:)
      integer, allocatable :: tbwslot(:)
      integer, allocatable :: itbias(:,:)
      integer, allocatable :: itgbias(:,:)
      integer, allocatable :: tgnx(:)
      integer, allocatable :: tgny(:)
      integer, allocatable :: tbstep(:)
      real*8 tbdt,tbkt
      real*8 tbtime0
      real*8, allocatable :: tbias1(:,:)
      real*8, allocatable :: tbias2(:,:)
      real*8, allocatable :: tbias3(:,:)
      real*8, allocatable :: tbias4(:,:)
      real*8, allocatable :: tbias5(:,:)
      real*8, allocatable :: tbias6(:,:)
      real*8, allocatable :: tgx(:,:)
      real*8, allocatable :: tgy(:,:)
      real*8, allocatable :: tgf(:,:)
      real*8, allocatable :: tgfx(:,:)
      real*8, allocatable :: tgfy(:,:)
      real*8, allocatable :: tgfxy(:,:)
      real*8, allocatable :: tblmda(:)
      real*8, allocatable :: tbener(:)
      real*8, allocatable :: tbvost(:)
      real*8, allocatable :: tbwlmda(:)
      real*8, allocatable :: tbwsum(:,:)
      logical tbiasrun
      logical tbbinned
      character*240 tbiasfile
      character*240, allocatable :: tbterm(:)
      save
      end
