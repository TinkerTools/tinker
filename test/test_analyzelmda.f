c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_analyzelmda  --  lambda free energy tests  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_analyzelmda" runs "analyzelmda" on a short orthogonal
c     space tempering and adaptive biasing force history, comparing
c     every file written against its stored reference, and on the same
c     orthogonal space tempering history on a finer flambda grid that
c     gives a nonzero kernel mean force; on a hand made
c     metadynamics history with one gaussian, whose free energy and
c     profile have a closed form; on the history written by a short
c     metadynamics run; on hand made TI files whose totals are exact,
c     whose errors follow from the spread of their block averages, or
c     whose totals cannot be found; on TI files and bias histories
c     written by the tests, whose bootstrap and window scatter errors
c     are known; and on history files written by another method than
c     the one chosen; the bin count and theta map
c     keyword rules shared with dynamics are checked directly, and the
c     FEP mode is checked by "test_bar" on its FEP files
c
c
      subroutine test_analyzelmda
      implicit none
      logical skiptest
c
c
      if (skiptest('test_analyzelmda','lambda',5))  return
      call test_lmda_ost
      call test_lmda_ostkernel
      call test_lmda_abf
      call test_lmda_meta
      call test_lmda_metadyn
      call test_lmda_ti
      call test_lmda_tiblock
      call test_lmda_scatter
      call test_lmda_abfboot
      call test_lmda_ostboot
      call test_lmda_wrong
      call test_lmda_keys
      call test_lmda_layout
      call test_lmda_numexp
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_lmda_ost  --  OST output regression  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_lmda_ost" analyzes a short orthogonal space tempering
c     history on the coarser grid set by its keyfile, and compares the
c     time series, free energy and g kernel files to their references
c
c
      subroutine test_lmda_ost
      implicit none
      integer ist
c
c
      call pushdir ('file/analyzelmda')
      call lmdawipe ('wost')
      call run_prog ('analyzelmda','1 wost','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda ost status')
         call lmdacmp ('wost.series','test_analyzelmda ost series')
         call lmdacmp ('wost.freeenergy',
     &                 'test_analyzelmda ost free energy')
         call lmdacmp ('wost.gkernel','test_analyzelmda ost gkernel')
      end if
      call lmdawipe ('wost')
      call popdir
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_lmda_abf  --  ABF output regression  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_lmda_abf" analyzes a short adaptive biasing force history
c     on the finer grid set by its keyfile, compares the time series
c     and free energy files to their references, and checks that no
c     g kernel file is written
c
c
      subroutine test_lmda_abf
      implicit none
      integer ist
      logical exist
c
c
      call pushdir ('file/analyzelmda')
      call lmdawipe ('wabf')
      call run_prog ('analyzelmda','3 wabf','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda abf status')
         call lmdacmp ('wabf.series','test_analyzelmda abf series')
         call lmdacmp ('wabf.freeenergy',
     &                 'test_analyzelmda abf free energy')
         inquire (file='wabf.gkernel',exist=exist)
         call assert_logical (exist,.false.,
     &                        'test_analyzelmda abf no gkernel')
      end if
      call lmdawipe ('wabf')
      call popdir
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_lmda_meta  --  one gaussian metadynamics  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_lmda_meta" analyzes a metadynamics history holding one
c     gaussian of height 0.5 and width 0.1 at lambda 0.3, cut off at
c     four widths; with its image at -0.3 the bias gives a free energy
c     change of Vbias(0) - Vbias(1) = 0.044318484119 and a bias part
c     of G(0.5) of Vbias(0) - Vbias(0.5) = -0.225636348447 kcal/mol,
c     to which the profile adds kT ln(J(0.5)/J(0)) for the theta map,
c     with the default smoothed triangle map and with the sine squared
c     map, where T is the lambda particle temperature stored in the
c     history or else the bath, and Monte Carlo lambda moves drop the
c     theta map term; the profile runs from zero to the free energy
c     change, and a keyfile bin count below three rebuilds it on three
c     bins
c
c
      subroutine test_lmda_meta
      use dlmda
      use units
      implicit none
      integer ist
      real*8 eps
      real*8 value,err
      real*8 dg,g0,g1
      real*8 sig,cut,rt
      real*8 gbias,gmid
      real*8 lmdathjac
      logical found
c
c
      eps = 1.0d-9
      sig = 0.1d0
      cut = 4.0d0 * sig
      rt = gasconst * 298.0d0
      gbias = -0.225636348447d0
      call pushdir ('file/analyzelmda')
      call lmdawipe ('meta1')
      call run_prog ('analyzelmda','2 meta1','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda meta status')
         call lmdacmp ('meta1.series','test_analyzelmda meta series')
         call barfind ('meta1.freeenergy','Delta G',found,dg,err)
         call assert_logical (found,.true.,
     &                        'test_analyzelmda meta delta g found')
         call assert_real (dg,0.044318484119d0,eps,
     &                     'test_analyzelmda meta delta g')
         call lmdaprof ('meta1.freeenergy',0.5d0,found,value)
         call assert_logical (found,.true.,
     &                        'test_analyzelmda meta profile found')
         lmdathmap = 'TRI'
         lmdathalpha = 0.999999999d0
         gmid = gbias + rt*log(lmdathjac(0.5d0,sig,cut)
     &                         /lmdathjac(0.0d0,sig,cut))
         call assert_real (value,gmid,eps,
     &                     'test_analyzelmda meta profile middle')
         call lmdaprof ('meta1.freeenergy',0.0d0,found,g0)
         call assert_real (g0,0.0d0,eps,
     &                     'test_analyzelmda meta profile start')
         call lmdaprof ('meta1.freeenergy',1.0d0,found,g1)
         call assert_real (g1,dg,eps,
     &                     'test_analyzelmda meta profile end')
      end if
      call lmdawipe ('meta1')
c
c     the sine squared theta map named in the keyfile changes the
c     profile but not the free energy change
c
      call lmdawipe ('meta1sin')
      call run_prog ('analyzelmda','2 meta1sin','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda meta sin status')
         call barfind ('meta1sin.freeenergy','Delta G',found,value,err)
         call assert_real (value,dg,eps,
     &                     'test_analyzelmda meta sin delta g')
         call lmdaprof ('meta1sin.freeenergy',0.5d0,found,value)
         lmdathmap = 'SIN'
         gmid = gbias + rt*log(lmdathjac(0.5d0,sig,cut)
     &                         /lmdathjac(0.0d0,sig,cut))
         call assert_real (value,gmid,eps,
     &                     'test_analyzelmda meta sin profile middle')
         call lmdaprof ('meta1sin.freeenergy',1.0d0,found,g1)
         call assert_real (g1,dg,eps,
     &                     'test_analyzelmda meta sin profile end')
      end if
      call lmdawipe ('meta1sin')
c
c     a history that stores a lambda temperature of 894 K, three times
c     the bath, applies the theta map factor at that temperature while
c     the free energy change stays the same
c
      call lmdawipe ('meta1hot')
      call run_prog ('analyzelmda','2 meta1hot','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda meta hot status')
         call barfind ('meta1hot.freeenergy','Delta G',found,value,err)
         call assert_real (value,dg,eps,
     &                     'test_analyzelmda meta hot delta g')
         call barfind ('meta1hot.freeenergy','Lambda Temperature',
     &                 found,value,err)
         call assert_real (value,894.0d0,eps,
     &                     'test_analyzelmda meta hot temperature')
         call lmdaprof ('meta1hot.freeenergy',0.5d0,found,value)
         lmdathmap = 'SIN'
         gmid = gbias + 3.0d0*rt*log(lmdathjac(0.5d0,sig,cut)
     &                               /lmdathjac(0.0d0,sig,cut))
         call assert_real (value,gmid,eps,
     &                     'test_analyzelmda meta hot profile middle')
         call lmdaprof ('meta1hot.freeenergy',1.0d0,found,g1)
         call assert_real (g1,dg,eps,
     &                     'test_analyzelmda meta hot profile end')
      end if
      call lmdawipe ('meta1hot')
c
c     Monte Carlo trials named in the keyfile move lambda itself, so
c     the profile is the bias part alone whatever the theta map
c
      call lmdawipe ('meta1mc')
      call run_prog ('analyzelmda','2 meta1mc','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda meta mc status')
         call barfind ('meta1mc.freeenergy','Delta G',found,value,err)
         call assert_real (value,dg,eps,
     &                     'test_analyzelmda meta mc delta g')
         call lmdaprof ('meta1mc.freeenergy',0.5d0,found,value)
         call assert_real (value,gbias,eps,
     &                     'test_analyzelmda meta mc profile middle')
         call lmdaprof ('meta1mc.freeenergy',1.0d0,found,g1)
         call assert_real (g1,dg,eps,
     &                     'test_analyzelmda meta mc profile end')
      end if
      call lmdawipe ('meta1mc')
      lmdathmap = 'TRI'
c
c     a bin count below three rebuilds the history on three bins, as
c     in dynamics, leaving the free energy and the profile unchanged
c
      call lmdawipe ('meta1nb1')
      call run_prog ('analyzelmda','2 meta1nb1','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda meta nbin 1 status')
         call barfind ('meta1nb1.freeenergy','Delta G',found,value,err)
         call assert_real (value,dg,eps,
     &                     'test_analyzelmda meta nbin 1 delta g')
         call lmdaprof ('meta1nb1.freeenergy',0.5d0,found,value)
         call assert_logical (found,.true.,
     &                        'test_analyzelmda meta nbin 1 middle bin')
         lmdathmap = 'TRI'
         lmdathalpha = 0.999999999d0
         gmid = gbias + rt*log(lmdathjac(0.5d0,sig,cut)
     &                         /lmdathjac(0.0d0,sig,cut))
         call assert_real (value,gmid,eps,
     &                     'test_analyzelmda meta nbin 1 middle')
         call lmdaprof ('meta1nb1.freeenergy',0.1d0,found,value)
         call assert_logical (found,.false.,
     &                        'test_analyzelmda meta nbin 1 three bins')
      end if
      call lmdawipe ('meta1nb1')
      call popdir
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_lmda_metadyn  --  metadynamics round trip  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_lmda_metadyn" runs a short metadynamics simulation that
c     writes its history through the shared lambda bias header, then
c     checks that the history is read back with the number of gaussians
c     and the free energy given in the header by dynamics; the wide
c     gaussians reach the end points, and the run starts off center
c     with taller gaussians, so the free energy compared is not zero
c
c
      subroutine test_lmda_metadyn
      implicit none
      integer i,ist,ios
      integer nhead(4)
      integer unit,freeunit
      real*8 value,err
      real*8 head(7)
      logical found
      character*240 line
      character*512 cmd
c
c
c     copy the structure and keyfile into a scratch directory, and
c     switch the keyfile to metadynamics with frequent, wide and tall
c     deposits that start away from the middle of the lambda range
c
      call pushdir ('file/mutate')
      cmd = 'rm -rf ../lmda_metadyn ; mkdir -p ../lmda_metadyn ;'//
     &      ' cp water2.xyz ../lmda_metadyn/ ;'//
     &      ' cp vsoft_default_ost.key ../lmda_metadyn/water2.key'
      call execute_command_line (cmd)
      call popdir
      call pushdir ('file/lmda_metadyn')
      call tnist_append ('water2.key','lambda-mode META')
      call tnist_append ('water2.key','lambda-interval 10')
      call tnist_append ('water2.key','wlhist 0.1')
      call tnist_append ('water2.key','lambda 0.3')
      call tnist_append ('water2.key','hbias 0.01')
      call run_prog ('dynamic','water2 40 1.0 0.01 2 298','out.txt',
     &               ist)
      if (ist .eq. -1)  goto 30
      call assert_int (ist,0,'test_analyzelmda metadyn dynamics')
c
c     read the gaussian count and free energy from the history header
c
      found = .false.
      unit = freeunit ()
      open (unit=unit,file='water2.meta',status='old',iostat=ios)
      if (ios .eq. 0) then
         read (unit,'(a)',iostat=ios)  line
         found = (index(line,'Metadynamics History') .ne. 0)
         read (unit,'(a)',iostat=ios)  line
         read (unit,*,iostat=ios)  (nhead(i),i=1,4)
         read (unit,'(a)',iostat=ios)  line
         read (unit,'(a)',iostat=ios)  line
         read (unit,'(a)',iostat=ios)  line
         read (unit,*,iostat=ios)  (head(i),i=1,7)
         if (ios .ne. 0)  found = .false.
         close (unit=unit)
      end if
      call assert_logical (found,.true.,
     &                     'test_analyzelmda metadyn header')
      if (.not. found)  goto 30
      call assert_logical (abs(head(7)).gt.1.0d-6,.true.,
     &                     'test_analyzelmda metadyn nonzero delta g')
c
c     analyze the history and compare with the header values
c
      call run_prog ('analyzelmda','2 water2','out2.txt',ist)
      if (ist .eq. -1)  goto 30
      call assert_int (ist,0,'test_analyzelmda metadyn status')
      call barfind ('water2.freeenergy','Number of Gaussians',found,
     &              value,err)
      call assert_real (value,dble(nhead(3)),0.0d0,
     &                  'test_analyzelmda metadyn gaussians')
      call barfind ('water2.freeenergy','Delta G',found,value,err)
      call assert_real (value,head(7),1.0d-9,
     &                  'test_analyzelmda metadyn delta g')
c
c     rows without their fixed columns must give the same results
c
      call layfree ('water2','waterf','.meta','Gaussian History',12)
      call run_prog ('analyzelmda','2 waterf','out2.txt',ist)
      call assert_int (ist,0,'test_analyzelmda metadyn layout status')
      call assert_files ('water2.series','waterf.series',0.0d0,
     &                   'test_analyzelmda metadyn layout')
   30 continue
      call popdir
      call tnist_clean ('lmda_metadyn')
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_lmda_ti  --  free energy from TI files  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_lmda_ti" analyzes hand made TI files; a derivative linear
c     in lambda and constant within each window, written from lambda
c     1 down to 0 or from 0 up to 1, gives a trapezoid total of
c     exactly 4 kcal/mol with no error; two blocks per window at 0,
c     0.5 and 1 with means 2, 4 and 5 and standard errors 1, 2 and 0
c     give 3.75 +/- sqrt(1.0625); windows short of lambda 1, or fewer
c     than the file header gives, leave the totals out, and a single
c     window stops with a message
c
c
      subroutine test_lmda_ti
      implicit none
      integer ist
      real*8 eps
      real*8 value,err
      logical found,exist
c
c
      eps = 1.0d-4
      call pushdir ('file/analyzelmda')
c
c     linear derivative, with the default and a given trial count
c
      call lmdawipe ('ti_linear')
      call run_prog ('analyzelmda','5 ti_linear','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call assert_int (ist,0,'test_analyzelmda ti linear status')
      call barfind ('ti_linear.freeenergy','TI Full Sample',found,
     &              value,err)
      call assert_real (value,4.0d0,eps,
     &                  'test_analyzelmda ti linear total')
      call assert_real (err,0.0d0,eps,
     &                  'test_analyzelmda ti linear error')
      call barfind ('ti_linear.freeenergy','TI Bootstrap',found,
     &              value,err)
      call assert_real (value,4.0d0,eps,
     &                  'test_analyzelmda ti linear bootstrap')
      call assert_real (err,0.0d0,eps,
     &                  'test_analyzelmda ti linear bootstrap error')
      call lmdawipe ('ti_linear')
      call run_prog ('analyzelmda','5 ti_linear 50','out.txt',ist)
      call barfind ('ti_linear.freeenergy','Bootstrap Trials :',found,
     &              value,err)
      call assert_real (value,50.0d0,0.0d0,
     &                  'test_analyzelmda ti trials given')
      call lmdawipe ('ti_linear')
c
c     the same windows written from lambda 0 up to 1 give the same
c     totals, since the windows are sorted by lambda either way
c
      call lmdawipe ('ti_linear_up')
      call run_prog ('analyzelmda','5 ti_linear_up','out.txt',ist)
      call assert_int (ist,0,'test_analyzelmda ti up status')
      call barfind ('ti_linear_up.freeenergy','TI Full Sample',found,
     &              value,err)
      call assert_real (value,4.0d0,eps,
     &                  'test_analyzelmda ti up total')
      call assert_real (err,0.0d0,eps,
     &                  'test_analyzelmda ti up error')
      call barfind ('ti_linear_up.freeenergy','TI Bootstrap',found,
     &              value,err)
      call assert_real (value,4.0d0,eps,
     &                  'test_analyzelmda ti up bootstrap')
      call lmdawipe ('ti_linear_up')
c
c     standard errors from the spread of the block averages
c
      call lmdawipe ('ti_spread')
      call run_prog ('analyzelmda','5 ti_spread','out.txt',ist)
      call barfind ('ti_spread.freeenergy','TI Full Sample',found,
     &              value,err)
      call assert_real (value,3.75d0,eps,
     &                  'test_analyzelmda ti spread total')
      call assert_real (err,sqrt(1.0625d0),eps,
     &                  'test_analyzelmda ti spread error')
      call barfind ('ti_spread.freeenergy','TI Bootstrap',found,
     &              value,err)
      call assert_logical (found,.true.,
     &                     'test_analyzelmda ti spread bootstrap')
      call lmdawipe ('ti_spread')
c
c     windows short of lambda 1, and fewer than in the header
c
      call lmdawipe ('ti_partial')
      call run_prog ('analyzelmda','5 ti_partial','out.txt',ist)
      call barfind ('ti_partial.freeenergy','do not Span 0 to 1',
     &              found,value,err)
      call assert_logical (found,.true.,
     &                     'test_analyzelmda ti partial note')
      call barfind ('ti_partial.freeenergy','TI Full Sample',found,
     &              value,err)
      call assert_logical (found,.false.,
     &                     'test_analyzelmda ti partial no total')
      call lmdawipe ('ti_partial')
      call lmdawipe ('ti_header')
      call run_prog ('analyzelmda','5 ti_header','out.txt',ist)
      call barfind ('ti_header.freeenergy','Differ from the File',
     &              found,value,err)
      call assert_logical (found,.true.,
     &                     'test_analyzelmda ti header note')
      call barfind ('ti_header.freeenergy','Windows in Header :',
     &              found,value,err)
      call assert_real (value,5.0d0,0.0d0,
     &                  'test_analyzelmda ti header count')
      call lmdawipe ('ti_header')
c
c     a single window stops before any file is written
c
      call lmdawipe ('ti_one')
      call run_prog ('analyzelmda','5 ti_one','out.txt',ist)
      call barfind ('out.txt','Fewer than Two Lambda Windows',found,
     &              value,err)
      call assert_logical (found,.true.,
     &                     'test_analyzelmda ti one window note')
      inquire (file='ti_one.freeenergy',exist=exist)
      call assert_logical (exist,.false.,
     &                     'test_analyzelmda ti one window no file')
      call lmdawipe ('ti_one')
   10 continue
      call execute_command_line ('rm -f out.txt')
      call popdir
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_lmda_tiblock  --  TI block bootstrap  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_lmda_tiblock" checks the bootstrap over blocks of samples
c     on three windows of 40 samples; a file with every sample given
c     five times in a row, resampled in 40 blocks, must match the
c     original file resampled by single samples from the same seed;
c     the error of 20 blocks follows from the block sums, and block
c     counts of 1 and of more than the samples become 2 and 40; for
c     47 samples in 20 blocks of two or three, values whose sum over
c     each block is as expected from the window mean give no error,
c     which fails if any block starts or ends at another sample; a
c     window with fewer samples than the blocks used is counted, even
c     if no window has as many as asked for, and a trial or block
c     count that is not a whole number stops the program
c
c
      subroutine test_lmda_tiblock
      implicit none
      integer i,j,k,ist
      integer lo,hi
      real*8 eps,value,err
      real*8 val1,err1,var
      real*8 ave,wgt(3),lam(3)
      real*8 val(40,3),val5(200,3)
      real*8 valu(47,3)
      logical found,exist
      character*20 args(5)
      data args  / '5 tiblk1 1e4', '5 tiblk1 100 many',
     &             '5 tiblk1 100,7', '5 tiblk1 -5',
     &             '5 tiblk1 3000000000' /
c
c
      eps = 2.0d-4
      call pushdir ('file/analyzelmda')
      call lmdawipe ('tiblk1')
      call lmdawipe ('tiblk5')
      do j = 1, 3
         lam(j) = 0.5d0 * dble(j-1)
         wgt(j) = 0.25d0
         if (j .eq. 2)  wgt(j) = 0.5d0
         do i = 1, 40
            val(i,j) = 50.0d0*sin(0.9d0*dble(i*i+j)) + 10.0d0*dble(j)
            do k = 1, 5
               val5(5*(i-1)+k,j) = val(i,j)
            end do
         end do
      end do
      call tiwrite ('tiblk1',3,40,lam,val,4321)
      call tiwrite ('tiblk5',3,200,lam,val5,4321)
      call run_prog ('analyzelmda','5 tiblk1 2000 1000','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call assert_int (ist,0,'test_analyzelmda ti block status')
      call barfind ('tiblk1.freeenergy','Bootstrap Blocks :',found,
     &              value,err)
      call assert_real (value,40.0d0,0.0d0,
     &                  'test_analyzelmda ti block most')
      call barfind ('tiblk1.freeenergy','TI Bootstrap',found,
     &              val1,err1)
      call run_prog ('analyzelmda','5 tiblk5 2000 40','out.txt',ist)
      call barfind ('tiblk5.freeenergy','TI Bootstrap',found,
     &              value,err)
      call assert_logical (err1.gt.1.0d0,.true.,
     &                     'test_analyzelmda ti block error')
      call assert_real (value,val1,eps,
     &                  'test_analyzelmda ti block repeat mean')
      call assert_real (err,err1,eps,
     &                  'test_analyzelmda ti block repeat error')
      call lmdawipe ('tiblk5')
c
c     compare the error of the default blocks, two samples each, to
c     the value from the spread of the block sums
c
      var = 0.0d0
      do j = 1, 3
         ave = 0.0d0
         do i = 1, 40
            ave = ave + val(i,j)/40.0d0
         end do
         do i = 1, 40, 2
            var = var + (wgt(j)*(val(i,j)+val(i+1,j)-2.0d0*ave)
     &                      /40.0d0)**2
         end do
      end do
      call lmdawipe ('tiblk1')
      call run_prog ('analyzelmda','5 tiblk1 20000','out.txt',ist)
      call barfind ('tiblk1.freeenergy','Bootstrap Blocks :',found,
     &              value,err)
      call assert_real (value,20.0d0,0.0d0,
     &                  'test_analyzelmda ti block default')
      call barfind ('tiblk1.freeenergy','TI Bootstrap',found,
     &              value,err)
      call assert_real (err/sqrt(var),1.0d0,0.03d0,
     &                  'test_analyzelmda ti block known error')
      call lmdawipe ('tiblk1')
      call run_prog ('analyzelmda','5 tiblk1 100 1','out.txt',ist)
      call barfind ('tiblk1.freeenergy','Bootstrap Blocks :',found,
     &              value,err)
      call assert_real (value,2.0d0,0.0d0,
     &                  'test_analyzelmda ti block least')
c
c     fill blocks ending at sample 47*k/20 with values that vary but
c     always average to 10 times the number of the window
c
      do j = 1, 3
         do k = 1, 20
            lo = (47*(k-1))/20 + 1
            hi = (47*k)/20
            do i = lo, hi
               valu(i,j) = 10.0d0*dble(j) + 7.0d0*dble(k)
            end do
            valu(hi,j) = 10.0d0*dble(j) - 7.0d0*dble(k*(hi-lo))
         end do
      end do
      call lmdawipe ('tiblk1')
      call tiwrite ('tiblk1',3,47,lam,valu,4321)
      call run_prog ('analyzelmda','5 tiblk1 500','out.txt',ist)
      call barfind ('tiblk1.freeenergy','TI Bootstrap',found,
     &              value,err)
      call assert_real (value,20.0d0,1.0d-4,
     &                  'test_analyzelmda ti block uneven mean')
      call assert_real (err,0.0d0,1.0d-4,
     &                  'test_analyzelmda ti block uneven error')
      call barfind ('tiblk1.freeenergy','with Fewer Blocks',found,
     &              value,err)
      call assert_logical (found,.false.,
     &                     'test_analyzelmda ti block none fewer')
c
c     keep only the first five samples of the last window
c
      call lmdawipe ('tiblk1')
      call execute_command_line (
     &   'awk ''$1<=99 || !($1+0)'' tiblk1.ti > tiblk5.ti')
      call run_prog ('analyzelmda','5 tiblk5 500','out.txt',ist)
      call barfind ('tiblk5.freeenergy','with Fewer Blocks :',found,
     &              value,err)
      call assert_real (value,1.0d0,0.0d0,
     &                  'test_analyzelmda ti block one fewer')
      call lmdawipe ('tiblk5')
      call run_prog ('analyzelmda','5 tiblk5 100 1000','out.txt',ist)
      call barfind ('tiblk5.freeenergy','with Fewer Blocks :',found,
     &              value,err)
      call assert_real (value,1.0d0,0.0d0,
     &                  'test_analyzelmda ti block fewer than most')
      call lmdawipe ('tiblk5')
c
c     settings that cannot be used stop before any file is written
c
      do k = 1, 5
         call run_prog ('analyzelmda',trim(args(k)),'out.txt',ist)
         if (k .le. 4) then
            call barfind ('out.txt','must be Whole Numbers',found,
     &                    value,err)
         else
            call barfind ('out.txt','is too Large',found,value,err)
         end if
         call assert_logical (found,.true.,
     &                        'test_analyzelmda ti block bad note')
         inquire (file='tiblk1.freeenergy',exist=exist)
         call assert_logical (exist,.false.,
     &                        'test_analyzelmda ti block bad no file')
      end do
   10 continue
      call lmdawipe ('tiblk1')
      call lmdawipe ('tiblk5')
      call execute_command_line ('rm -f tiblk1.* tiblk5.* out.txt')
      call popdir
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_lmda_scatter  --  TI window scatter error  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_lmda_scatter" checks the window scatter error of TI
c     files; a derivative linear in lambda gives zero for even and
c     for uneven windows, and adding e and -e to alternate windows
c     of spacing h gives 2*e*h*sqrt((n-1.5)/1.5) for n windows, for
c     any seed, trials and blocks; 49 windows are too few
c
c
      subroutine test_lmda_scatter
      implicit none
      integer i,k,n,ist
      real*8 eps,value,err
      real*8 h,ref,sign
      real*8 lam(51),val(2,51)
      logical found
c
c
      eps = 1.0d-4
      call pushdir ('file/analyzelmda')
      call lmdawipe ('tiscat')
      do k = 1, 5
         n = 51
         if (k .eq. 4)  n = 50
         if (k .eq. 5)  n = 49
         h = 1.0d0 / dble(n-1)
         sign = 0.0d0
         if (k .ge. 3)  sign = 3.0d0
         ref = 2.0d0 * sign * h * sqrt((dble(n)-1.5d0)/1.5d0)
         do i = 1, n
            lam(i) = h * dble(i-1)
            if (k .eq. 2)  lam(i) = lam(i)**1.7d0
            val(1,i) = 4.0d0 - 7.0d0*lam(i) + sign
            val(2,i) = val(1,i)
            sign = -sign
         end do
         call tiwrite ('tiscat',n,2,lam,val,4321)
         call run_prog ('analyzelmda','5 tiscat 100','out.txt',ist)
         if (ist .eq. -1)  goto 10
         call barfind ('tiscat.freeenergy','Window Scatter Error',
     &                 found,value,err)
         call assert_logical (found,.true.,
     &                        'test_analyzelmda scatter line')
         call assert_real (value,merge(0.0d0,ref,k.eq.5),eps,
     &                     'test_analyzelmda scatter value')
         call barfind ('tiscat.freeenergy','not Available',found,
     &                 value,err)
         call assert_logical (found,k.eq.5,
     &                        'test_analyzelmda scatter windows')
         if (k .eq. 3) then
            call lmdawipe ('tiscat')
            call tiwrite ('tiscat',n,2,lam,val,99)
            call run_prog ('analyzelmda','5 tiscat 500 2','out.txt',
     &                     ist)
            call barfind ('tiscat.freeenergy','Window Scatter Error',
     &                    found,value,err)
            call assert_real (value,ref,eps,
     &                        'test_analyzelmda scatter settings')
         end if
         call lmdawipe ('tiscat')
      end do
   10 continue
      call execute_command_line ('rm -f tiscat.* out.txt')
      call popdir
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_lmda_abfboot  --  ABF block bootstrap  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_lmda_abfboot" checks the bootstrap error of ABF histories
c     on five lambda bins; a constant dU/dlambda in each bin gives no
c     error; two blocks that sample each bin alike and integrate to
c     3 and 7 give 4/(2*sqrt(2)); if each of two blocks misses a bin
c     the other holds, the half of the trials that draw one block
c     twice are left out with a note; at most 1000 blocks are used,
c     and a single sample has no error; if lambda passes only once
c     over 20 bins, one in each block, nearly every trial misses a
c     bin, so all are left out and no error is given
c
c
      subroutine test_lmda_abfboot
      implicit none
      integer i,k,n,ist
      real*8 eps,value,err
      real*8 lam(1500),f(1500)
      logical found
      character*20 args(5)
      data args  / '3 abfbt', '3 abfbt 10000 2', '3 abfbt 10000 2',
     &             '3 abfbt 100 5000', '3 abfbt' /
c
c
      eps = 1.0d-4
      call pushdir ('file/analyzelmda')
      call lmdawipe ('abfbt')
      do k = 1, 5
         n = 200
         if (k .eq. 4)  n = 1500
         if (k .eq. 5)  n = 1
         do i = 1, n
            lam(i) = 0.25d0 * dble(mod(i-1,5))
            f(i) = 1.0d0 + 8.0d0*lam(i)
            if (k .eq. 2) then
               f(i) = 3.0d0
               if (i .gt. n/2)  f(i) = 7.0d0
            else if (k .eq. 3) then
               lam(i) = 0.25d0 * dble(mod(i-1,4))
               if (i .gt. n/2)  lam(i) = lam(i) + 0.25d0
               f(i) = 1.0d0 + 8.0d0*lam(i)
            end if
         end do
         call abfwrite ('abfbt',5,n,lam,f)
         call run_prog ('analyzelmda',trim(args(k)),'out.txt',ist)
         if (ist .eq. -1)  goto 10
         call assert_int (ist,0,'test_analyzelmda abf boot status')
         call barfind ('abfbt.freeenergy','not Available',found,
     &                 value,err)
         call assert_logical (found,k.eq.5,
     &                        'test_analyzelmda abf boot available')
         call barfind ('abfbt.freeenergy','Many Trials Left Out',
     &                 found,value,err)
         call assert_logical (found,k.eq.3,
     &                        'test_analyzelmda abf boot note')
         call barfind ('abfbt.freeenergy','Bootstrap Trials Left Out',
     &                 found,value,err)
         if (k .eq. 3) then
            call assert_real (value,5000.0d0,250.0d0,
     &                        'test_analyzelmda abf boot left half')
         else
            call assert_real (value,0.0d0,0.0d0,
     &                        'test_analyzelmda abf boot left none')
         end if
         if (k .ne. 5) then
            call barfind ('abfbt.freeenergy','Delta G',found,
     &                    value,err)
            call assert_real (value,5.0d0,eps,
     &                        'test_analyzelmda abf boot total')
            call barfind ('abfbt.freeenergy','Bootstrap Mean',found,
     &                    value,err)
            call assert_real (value,5.0d0,merge(0.1d0,eps,k.eq.2),
     &                        'test_analyzelmda abf boot mean')
            call barfind ('abfbt.freeenergy','Bootstrap Error',found,
     &                    value,err)
            if (k .eq. 2) then
               call assert_real (value,sqrt(2.0d0),0.05d0,
     &                           'test_analyzelmda abf boot error')
            else
               call assert_real (value,0.0d0,eps,
     &                           'test_analyzelmda abf boot zero')
            end if
         end if
         call barfind ('abfbt.freeenergy','Bootstrap Blocks',found,
     &                 value,err)
         if (k .eq. 1)  call assert_real (value,20.0d0,0.0d0,
     &                     'test_analyzelmda abf boot default')
         if (k .eq. 4)  call assert_real (value,1000.0d0,0.0d0,
     &                     'test_analyzelmda abf boot most')
         call lmdawipe ('abfbt')
      end do
c
c     use a history with a single pass over lambda
c
      n = 200
      do i = 1, n
         lam(i) = dble((i-1)/10) / 19.0d0
         f(i) = 1.0d0 + 8.0d0*lam(i)
      end do
      call abfwrite ('abfbt',20,n,lam,f)
      call run_prog ('analyzelmda','3 abfbt 1000','out.txt',ist)
      call barfind ('abfbt.freeenergy','Bootstrap Trials Left Out',
     &              found,value,err)
      call assert_real (value,1000.0d0,0.0d0,
     &                  'test_analyzelmda abf boot one pass')
      call barfind ('abfbt.freeenergy','not Available',found,value,
     &              err)
      call assert_logical (found,.true.,
     &                     'test_analyzelmda abf boot pass no error')
      call barfind ('abfbt.freeenergy','made too Few Passes',found,
     &              value,err)
      call assert_logical (found,.true.,
     &                     'test_analyzelmda abf boot pass note')
      call lmdawipe ('abfbt')
   10 continue
      call execute_command_line ('rm -f abfbt.* out.txt')
      call popdir
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_lmda_ostboot  --  OST block bootstrap  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_lmda_ostboot" checks the bootstrap error of the sample
c     estimate for an OST history that visits three lambda bins in
c     turn with a constant dU/dlambda in each, so the estimate is
c     exact and has no error whatever weights the gaussians give the
c     samples, with and without the level of the lambda bin in them
c
c
      subroutine test_lmda_ostboot
      implicit none
      integer i,k,ist
      integer iold,inew
      integer freeunit
      integer step,ibin
      real*8 eps,value,err
      real*8 lam,v(5)
      logical found
      character*240 line
c
c
      eps = 1.0d-4
      call pushdir ('file/analyzelmda')
      call lmdawipe ('ostbt')
      do k = 1, 2
         iold = freeunit ()
         open (unit=iold,file='wost.ost',status='old')
         inew = freeunit ()
         open (unit=inew,file='ostbt.ost',status='replace')
         do i = 1, 8
            read (iold,'(a)')  line
            write (inew,'(a)')  trim(line)
         end do
         do i = 1, 30
            read (iold,*)  step,ibin,v
            lam = 0.5d0 * dble(mod(i-1,3))
            write (inew,20)  step,ibin,lam,1.0d0+8.0d0*lam,0.5d0,
     &                       v(4),v(5)
   20       format (i12,i12,1p,5d26.16)
         end do
         close (unit=iold)
         close (unit=inew)
         open (unit=inew,file='ostbt.key',status='replace')
         write (inew,'(a)')  'lambda-nbin 3'
         write (inew,'(a)')  'flambda-width 1.0'
         if (k .eq. 2)  write (inew,'(a)')  'ost-offset none'
         close (unit=inew)
         call run_prog ('analyzelmda','1 ostbt 1000 5','out.txt',ist)
         if (ist .eq. -1)  goto 10
         call assert_int (ist,0,'test_analyzelmda ost boot status')
         call barfind ('ostbt.freeenergy','Sample Delta G',found,
     &                 value,err)
         call assert_real (value,5.0d0,eps,
     &                     'test_analyzelmda ost boot total')
         call barfind ('ostbt.freeenergy','Sample Bootstrap Mean',
     &                 found,value,err)
         call assert_real (value,5.0d0,eps,
     &                     'test_analyzelmda ost boot mean')
         call barfind ('ostbt.freeenergy','Sample Bootstrap Error',
     &                 found,value,err)
         call assert_logical (found,.true.,
     &                        'test_analyzelmda ost boot label')
         call assert_real (value,0.0d0,eps,
     &                     'test_analyzelmda ost boot error')
         call lmdawipe ('ostbt')
      end do
   10 continue
      call execute_command_line ('rm -f ostbt.* out.txt')
      call popdir
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine tiwrite  --  write a TI file and its key  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "tiwrite" writes a TI file with "nper" samples in each of "nwin"
c     lambda windows, and a keyfile with the given random seed
c
c
      subroutine tiwrite (base,nwin,nper,lam,val,seed)
      implicit none
      integer i,j,k,unit
      integer nwin,nper,seed
      integer freeunit
      real*8 lam(*),val(nper,*)
      character*(*) base
c
c
      unit = freeunit ()
      open (unit=unit,file=base//'.key',status='replace')
      write (unit,'(a,i8)')  'randomseed ',seed
      close (unit=unit)
      open (unit=unit,file=base//'.ti',status='replace')
      write (unit,10)  nwin
   10 format (/,' Number of Lambda Windows',i19,
     &        //,4x,'Index        Lambda               dE/dL',
     &           15x,'StDev',/)
      k = 0
      do j = 1, nwin
         do i = 1, nper
            k = k + 1
            write (unit,20)  k,lam(j),val(i,j),0.1d0
   20       format (i9,f14.8,1p,2e20.10)
         end do
      end do
      close (unit=unit)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine abfwrite  --  write an ABF history and key  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "abfwrite" writes an ABF history of "n" samples on a grid of
c     "nbin" lambda bins, and a keyfile with a fixed random seed
c
c
      subroutine abfwrite (base,nbin,n,lam,f)
      implicit none
      integer i,n,nbin,unit
      integer freeunit
      real*8 lam(*),f(*)
      character*(*) base
c
c
      unit = freeunit ()
      open (unit=unit,file=base//'.key',status='replace')
      write (unit,'(a)')  'randomseed 4321'
      close (unit=unit)
      open (unit=unit,file=base//'.abf',status='replace')
      write (unit,10)  10*n,10,nbin,n,0.5d0,0.8d0,0.0d0
   10 format (' Adaptive Biasing Force History :',
     &        /,' Integer State :',/,4i12,
     &        /,' Lambda State :',/,1p,3d26.16,
     &        /,' Sample History :')
      do i = 1, n
         write (unit,20)  10*i,lam(i),f(i)
   20    format (i12,1p,2d26.16)
      end do
      close (unit=unit)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_lmda_layout  --  rows in other layouts  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_lmda_layout" checks that the rows of an ABF history and of
c     a TI file give the same results whether or not they have the
c     fixed columns written by dynamics, which are read by a faster
c     route
c
c
      subroutine test_lmda_layout
      implicit none
      integer i,j,ist
      real*8 lam(60),f(60)
      real*8 wlam(3),val(20,3)
c
c
      call pushdir ('file/analyzelmda')
      call lmdawipe ('lay?')
      do i = 1, 60
         lam(i) = 0.25d0 * dble(mod(i-1,5))
         f(i) = -7.0d0 + 3.0d0*sin(1.3d0*dble(i))
      end do
      call abfwrite ('laya',5,60,lam,f)
      call layfree ('laya','layb','.abf','Sample History',12)
      call run_prog ('analyzelmda','3 laya','out.txt',ist)
      if (ist .eq. -1)  goto 10
      call run_prog ('analyzelmda','3 layb','out.txt',ist)
      call assert_int (ist,0,'test_analyzelmda abf layout status')
      call assert_files ('laya.series','layb.series',0.0d0,
     &                   'test_analyzelmda abf layout series')
      call assert_files ('laya.freeenergy','layb.freeenergy',0.0d0,
     &                   'test_analyzelmda abf layout total')
c
c     a TI file names itself in the output, so use one name for both
c
      do j = 1, 3
         wlam(j) = 0.5d0 * dble(j-1)
         do i = 1, 20
            val(i,j) = -5.0d0*wlam(j) + cos(2.1d0*dble(i*j))
         end do
      end do
      call tiwrite ('layc',3,20,wlam,val,4321)
      call run_prog ('analyzelmda','5 layc','out.txt',ist)
      call layfree ('layc','layd','.ti','dE/dL',9)
      call execute_command_line ('mv layd.ti layc.ti')
      call run_prog ('analyzelmda','5 layc','out.txt',ist)
      call assert_int (ist,0,'test_analyzelmda ti layout status')
      call assert_files ('layc.freeenergy','layc.freeenergy_2',0.0d0,
     &                   'test_analyzelmda ti layout total')
   10 continue
      call execute_command_line ('rm -f lay?.* out.txt')
      call popdir
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine layfree  --  change the layout of data rows  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "layfree" copies the file "old" with the given suffix and its
c     key to "new", where the rows after the line with the text "head"
c     in turn get one more blank before the second field, get a first
c     field of "iw" columns shifted by one at the same length, or lose
c     the decimal point of a whole number lambda
c
c
      subroutine layfree (old,new,ext,head,iw)
      implicit none
      integer i,iw,ios
      integer iold,inew
      integer iend
      integer freeunit
      integer step
      real*8 lam
      logical body
      character*(*) old,new
      character*(*) ext,head
      character*240 line
c
c
      call execute_command_line ('cp '//old//'.key '//new//'.key')
      iold = freeunit ()
      open (unit=iold,file=old//ext,status='old')
      inew = freeunit ()
      open (unit=inew,file=new//ext,status='replace')
      body = .false.
      i = 0
      do
         read (iold,'(a)',iostat=ios)  line
         if (ios .ne. 0)  exit
         if (body .and. line.ne.' ') then
            i = i + 1
            if (mod(i,3) .eq. 0) then
               line = line(1:iw)//' '//line(iw+1:239)
            else if (mod(i,3) .eq. 1) then
               line = ' '//line(1:iw)//line(iw+2:240)
            else
               read (line,*)  step,lam
               iend = 26 + iw
               if (ext .eq. '.ti')  iend = 14 + iw
               if (lam .eq. aint(lam)) then
                  line(iw+1:iend) = ' '
                  write (line(iend:iend),'(i1)')  nint(lam)
               end if
            end if
         end if
         if (index(line,head) .ne. 0)  body = .true.
         write (inew,'(a)')  trim(line)
      end do
      close (unit=iold)
      close (unit=inew)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_lmda_numexp  --  fast number format  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_lmda_numexp" checks that "numexp" gives the same text as
c     the format it replaces for numbers of every size, for numbers on
c     or next to a rounding tie or a power of ten, and for values that
c     are not finite
c
c
      subroutine test_lmda_numexp
      implicit none
      integer i,j,nbad
      real*8 x,r,zero
      character*20 text,ref
      character*24 wide,wref
c
c
      nbad = 0
      r = 0.5d0
      zero = 0.0d0
      do j = -14, 14
         do i = 1, 3000
            r = mod(r*16807.0d0,2147483647.0d0)
            if (r .lt. 1.0d0)  r = r + 1.0d0
            x = (r/2147483647.0d0) * 10.0d0**j
            if (mod(i,5) .eq. 1)  x = aint(1.0d3*x/10.0d0**j)*10.0d0**j
            if (mod(i,5) .eq. 2)  x = aint(r)*0.5d0**mod(i,40)
            if (mod(i,5) .eq. 3)  x = (1.0d0-1.0d-13*mod(i,99))
     &                                   * 10.0d0**j
            if (mod(i,5) .eq. 4)  x = (1.0d10+dble(i)+0.5d0)
     &                                   * 10.0d0**j
            if (mod(i,2) .eq. 0)  x = -x
            call numexp (x,10,text)
            write (ref,10)  x
   10       format (1p,d20.10)
            if (text .ne. ref)  nbad = nbad + 1
            call numexp (x,12,wide)
            write (wref,20)  x
   20       format (1p,d24.12)
            if (wide .ne. wref)  nbad = nbad + 1
         end do
      end do
      do i = 1, 6
         if (i .eq. 1)  x = zero
         if (i .eq. 2)  x = -zero
         if (i .eq. 3)  x = 1.0d0 / zero
         if (i .eq. 4)  x = zero / zero
         if (i .eq. 5)  x = 1.0d-200
         if (i .eq. 6)  x = 99999999999.5d0
         call numexp (x,10,text)
         write (ref,10)  x
         if (text .ne. ref)  nbad = nbad + 1
      end do
      call assert_int (nbad,0,'test_analyzelmda number format')
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_lmda_wrong  --  history of another method  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_lmda_wrong" chooses a method other than the one that wrote
c     each history file, and checks that the run stops with a message
c     before any output file is written
c
c
      subroutine test_lmda_wrong
      implicit none
      integer ist
      real*8 value,err
      logical found,exist
c
c
      call pushdir ('file/analyzelmda')
      call lmdawipe ('wabf')
      call run_prog ('analyzelmda','1 wabf.abf','out.txt',ist)
      if (ist .ne. -1) then
         call barfind ('out.txt','OST History not Found',found,
     &                 value,err)
         call assert_logical (found,.true.,
     &                        'test_analyzelmda ost on abf file')
         inquire (file='wabf.series',exist=exist)
         call assert_logical (exist,.false.,
     &                        'test_analyzelmda ost on abf no file')
      end if
      call lmdawipe ('wost')
      call run_prog ('analyzelmda','2 wost.ost','out.txt',ist)
      if (ist .ne. -1) then
         call barfind ('out.txt','Metadynamics History not Found',
     &                 found,value,err)
         call assert_logical (found,.true.,
     &                        'test_analyzelmda meta on ost file')
      end if
      call lmdawipe ('wabf')
      call lmdawipe ('wost')
      call execute_command_line ('rm -f out.txt')
      call popdir
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_lmda_ostkernel  --  OST kernel mean force  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_lmda_ostkernel" analyzes the history of "test_lmda_ost"
c     on a flambda grid fine enough that its gaussians spread over
c     several flambda bins, so the kernel mean force differs from zero
c     and from the sample one, with the kernel mean force selected,
c     and compares the time series and free energy files to their
c     references
c
c
      subroutine test_lmda_ostkernel
      implicit none
      integer ist
c
c
      call pushdir ('file/analyzelmda')
      call lmdawipe ('wostk')
      call execute_command_line ('cp wost.ost wostk.ost')
      call run_prog ('analyzelmda','1 wostk','out.txt',ist)
      if (ist .ne. -1) then
         call assert_int (ist,0,'test_analyzelmda ost kernel status')
         call lmdacmp ('wostk.series',
     &                 'test_analyzelmda ost kernel series')
         call lmdacmp ('wostk.freeenergy',
     &                 'test_analyzelmda ost kernel free energy')
      end if
      call lmdawipe ('wostk')
      call execute_command_line ('rm -f wostk.ost')
      call popdir
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine lmdawipe  --  remove the analysis outputs  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "lmdawipe" removes every version of the files "analyzelmda"
c     writes for the given base name, so each run starts clean
c
c
      subroutine lmdawipe (base)
      implicit none
      character*(*) base
c
c
      call execute_command_line ('rm -f '//trim(base)//'.series* '//
     &                           trim(base)//'.freeenergy* '//
     &                           trim(base)//'.gkernel* '//
     &                           trim(base)//'.biasenergy*')
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine lmdacmp  --  compare one analysis output  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "lmdacmp" compares an output file of "analyzelmda" with the
c     reference of the same name
c
c
      subroutine lmdacmp (fname,label)
      implicit none
      real*8 eps
      character*(*) fname,label
      character*240 rpath
c
c
      eps = 1.0d-6
      call refpath ('analyzelmda',fname,rpath)
      call assert_files (rpath,fname,eps,label)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine lmdaprof  --  free energy profile at lambda  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "lmdaprof" finds the value of the free energy profile at the
c     given lambda in a metadynamics free energy file
c
c
      subroutine lmdaprof (fname,lambda,found,value)
      implicit none
      integer ios,k
      integer unit,freeunit
      real*8 lambda,value
      real*8 x,g
      logical found,table
      character*(*) fname
      character*240 line
c
c
      found = .false.
      table = .false.
      value = 0.0d0
      unit = freeunit ()
      open (unit=unit,file=fname,status='old',iostat=ios)
      do while (ios .eq. 0)
         read (unit,'(a)',iostat=ios)  line
         if (ios .ne. 0)  goto 10
         if (index(line,'Free Energy Profile') .ne. 0) then
            table = .true.
         else if (table) then
            read (line,*,iostat=k)  x,g
            if (k.eq.0 .and. abs(x-lambda).lt.1.0d-6) then
               found = .true.
               value = g
               goto 10
            end if
         end if
      end do
   10 continue
      close (unit=unit)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_lmda_keys  --  shared lambda keywords  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_lmda_keys" checks the bin count rule shared by dynamics
c     and the analysis keys, which keeps an odd count of at least
c     three, and the theta map keywords with their defaults and the
c     replacement of an unknown map or a sharpness outside (0,1)
c
c
      subroutine test_lmda_keys
      use dlmda
      use keys
      implicit none
      integer lmdanbin
      real*8 eps
c
c
      eps = 1.0d-12
      call assert_int (lmdanbin(-4),3,'lmdanbin negative count')
      call assert_int (lmdanbin(0),3,'lmdanbin zero count')
      call assert_int (lmdanbin(1),3,'lmdanbin one bin')
      call assert_int (lmdanbin(2),3,'lmdanbin two bins')
      call assert_int (lmdanbin(4),5,'lmdanbin even count')
      call assert_int (lmdanbin(11),11,'lmdanbin odd count')
c
c     no keywords give the smoothed triangle map and its sharpness
c
      if (allocated(keyline))  deallocate (keyline)
      allocate (keyline(2))
      nkey = 0
      lmdathmap = 'SIN'
      lmdathalpha = 0.5d0
      call lmdathkey
      call assert_logical (lmdathmap.eq.'TRI',.true.,
     &                     'lmdathkey default map')
      call assert_real (lmdathalpha,0.999999999d0,eps,
     &                  'lmdathkey default sharpness')
c
c     a named map and a valid sharpness are kept
c
      nkey = 2
      keyline(1) = 'lambda-theta-map sin'
      keyline(2) = 'LAMBDA-THETA-ALPHA 0.5'
      call lmdathkey
      call assert_logical (lmdathmap.eq.'SIN',.true.,
     &                     'lmdathkey sine squared map')
      call assert_real (lmdathalpha,0.5d0,eps,
     &                  'lmdathkey given sharpness')
c
c     an unknown map and a sharpness outside (0,1) take the defaults
c
      keyline(1) = 'LAMBDA-THETA-MAP COS'
      keyline(2) = 'LAMBDA-THETA-ALPHA 1.5'
      call lmdathkey
      call assert_logical (lmdathmap.eq.'TRI',.true.,
     &                     'lmdathkey unknown map')
      call assert_real (lmdathalpha,0.999999999d0,eps,
     &                  'lmdathkey sharpness out of range')
c
c     restore an empty keyword list and the default theta map
c
      nkey = 0
      deallocate (keyline)
      call lmdathkey
      return
      end
