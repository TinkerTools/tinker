c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ######################################################
c     ##                                                  ##
c     ##  module dlmda  --  lambda derivative components  ##
c     ##                                                  ##
c     ######################################################
c
c
c     cvlmdaapmn    power exponent for collective variable asym map
c     cvlmdaexp     exponent for collective variable exponential map
c     cvlmdainvn    inverse-power exponent for collective variable map
c     elmdaapmn     power exponent for electrostatic asymmetric map
c     elmdaexp      exponent for electrostatic exponential mapping
c     elmdainvn     inverse-power exponent for electrostatic mapping
c     epdtexp       polarization lambda exponent for dual topology
c     lmdaintv      steps in each adaptive bias sample interval
c     lmdakeepn     most recent history entries the bias may keep
c     lmdamctrial   mean number of steps between lambda trial moves
c     lmdanpa       steps propagating the lambda particle
c     lmdanpb       steps equilibrating at the frozen lambda
c     lmdanpc       steps averaged at the frozen lambda
c     lmdastep      dynamics step count of the adaptive lambda bias
c     lmdawin       index of the current sequential lambda window
c     lmdawineq     equilibration steps in the current lambda window
c     lmdawinlen    total dynamics steps in the current lambda window
c     nlmda         number of lambda bins
c     nlmdabadd     history entries added to the kept mean force
c     nlmdadrop     oldest history entries left out of the bias
c     nlmdahist     number of saved lambda bias history entries
c     nlmdamcacc    number of accepted Monte Carlo lambda moves
c     nlmdamctry    number of attempted Monte Carlo lambda moves
c     nlmdasave     history entries already written to the file
c     nlmdawin      number of sequential lambda windows
c     nnlmdaapmn    power exponent for neural network asymmetric map
c     nnlmdaexp     exponent for neural network exponential mapping
c     nnlmdainvn    inverse-power exponent for neural network mapping
c     plmdaapmn     power exponent for polarization asymmetric map
c     plmdaexp      exponent for polarization exponential mapping
c     plmdainvn     inverse-power exponent for polarization mapping
c     sizelmdahist  allocation size of the lambda bias history
c     vlmdaapmn     power exponent for van der Waals asymmetric map
c     vlmdaexp      exponent for van der Waals exponential mapping
c     vlmdainvn     inverse-power exponent for van der Waals mapping
c     lmdabfirst    oldest kept history entry of each lambda bin
c     lmdablast     newest kept history entry of each lambda bin
c     lmdabnext     next newer kept history entry in the same bin
c     lmdabprev     next older kept history entry in the same bin
c     lmdabsplit    first kept entry of the newer half of each bin, 0
c                     when that half is empty
c     lmdaihist     step at which each history entry was saved
c     lmdawinend    last dynamics step belonging to each lambda window
c     cvlmdaapmrho  endpoint slope ratio for collective variable map
c     cvlmdainveps  shift for collective variable inverse-power map
c     d2cvldlmda2   second derivative of cvlambda wrt main lambda
c     d2edl2        total energy second order lambda derivative
c     d2eldlmda2    second derivative of elambda wrt main lambda
c     d2emdl2       multipole second order lambda derivative
c     d2epdl2       polarization second order lambda derivative
c     d2evdl2       van der Waals second order lambda derivative
c     d2nnldlmda2   second derivative of nnlambda wrt main lambda
c     d2pldlmda2    second derivative of plambda wrt main lambda
c     d2vldlmda2    second derivative of vlambda wrt main lambda
c     dcvldlmda     derivative of cvlambda wrt main lambda
c     dedl          total unbiased energy lambda derivative
c     dedlavg       interval average of dU/dlambda, or its recorded
c                     value at the last step after a deposit
c     dedlstd       interval deviation of dU/dlambda
c     deffdl        effective lambda derivative for propagation
c     deldlmda      derivative of elambda wrt main lambda
c     demdl         multipole lambda derivative
c     depdl         polarization lambda derivative
c     devdl         van der Waals lambda derivative
c     dnnldlmda     derivative of nnlambda wrt main lambda
c     dpldlmda      derivative of plambda wrt main lambda
c     dvldlmda      derivative of vlambda wrt main lambda
c     elmdaapmrho   endpoint slope ratio for electrostatic asym map
c     elmdainveps   shift for electrostatic inverse-power mapping
c     lmdaavg       interval average of the main lambda, or its
c                     recorded value at the last step after a deposit
c     lmdacvrat     max ratio of interval deviation to its average
c     lmdacvstd     max interval deviation of dU/dlambda
c     lmdaddgdl     current dDeltaG/dlambda of the lambda bias
c     lmdadeltag    current free energy estimate of the lambda bias
c     lmdadfdl      saved bias free energy derivative for dynamics
c     lmdadropf     fraction of the run whose samples the bias drops
c     lmdadt        time step of the theta lambda coordinate
c     lmdafillr     lambda reach of the bias fill of unsampled bins
c     lmdafric      friction coefficient of theta lambda coordinate
c     lmdakelvin    temperature of the lambda particle in Kelvin
c     lmdamass      fictitious mass of the theta lambda coordinate
c     lmdamcmove    maximum size of a Monte Carlo lambda move
c     lmdaparatio   interval fraction propagating the lambda particle
c     lmdapbratio   interval fraction equilibrating at fixed lambda
c     lmdastd       interval deviation of the main lambda
c     lmdathalpha   sharpness of the smoothed triangle theta map
c     lmdatheta     theta coordinate used to propagate lambda
c     lmdavbias     saved lambda bias energy shift
c     lmdavtheta    velocity of the theta lambda coordinate
c     lmdawinratio  fraction of each lambda window spent equilibrating
c     nnlmdaapmrho  endpoint slope ratio for neural network asym map
c     nnlmdainveps  shift for neural network inverse-power mapping
c     plmdaapmrho   endpoint slope ratio for polarization asym map
c     plmdainveps   shift for polarization inverse-power mapping
c     qntcvlmda0    sublambda lower bound for collective variables
c     qntcvlmda1    sublambda upper bound for collective variables
c     qntelmda0     sublambda lower bound for electrostatics
c     qntelmda1     sublambda upper bound for electrostatics
c     qntnnlmda0    sublambda lower bound for neural network terms
c     qntnnlmda1    sublambda upper bound for neural network terms
c     qntplmda0     sublambda lower bound for polarization
c     qntplmda1     sublambda upper bound for polarization
c     qntvlmda0     sublambda lower bound for van der Waals
c     qntvlmda1     sublambda upper bound for van der Waals
c     vlmdaapmrho   endpoint slope ratio for van der Waals asym map
c     vlmdainveps   shift for van der Waals inverse-power mapping
c     wlmda         width of lambda bins
c     wlmda2        half width of lambda bins
c     relstghi      upper main lambda bound of each staged leg
c     relstglo      lower main lambda bound of each staged leg
c     demvirdl      multipole virial lambda derivative
c     depvirdl      polarization virial lambda derivative
c     devvirdl      van der Waals virial lambda derivative
c     dvirdl        total virial lambda derivative
c     bdplorig      original bdpl
c     lmdabbg       reference g of the newer half total of each bin
c     lmdabbs       weighted dU/dlambda sum of the newer half of each
c                     bin, relative to lmdabbg for ost
c     lmdabbw       total weight of the newer half of each bin
c     lmdabgmax     reference g of the kept ost samples in each bin
c     lmdabmean     mean force of each lambda bin from the samples
c                     the bias keeps under LAMBDA-BIASDROP or
c                     LAMBDA-BIASKEEPN, which the bias reads in place
c                     of lmdafmean; zero in a bin without kept data
c     lmdabsufg     reference g of the total from each kept entry of
c                     the older half of its bin to the end of that half
c     lmdabsufs     weighted dU/dlambda sum of that total
c     lmdabsufw     total weight of that total
c     lmdabwt       total weight of the kept samples of each bin,
c                     relative to lmdabgmax for ost
c     lmdafhist     dU/dlambda value of each history entry
c     lmdaflist     dU/dlambda values saved within an interval
c     lmdafmean     mean force of each lambda bin that drives lambda,
c                     zero in a bin without data; the bias reads a
c                     filled copy built in "efreebias", or lmdabmean
c                     under LAMBDA-BIASDROP or LAMBDA-BIASKEEPN; for
c                     ost it is a copy of the kernel or the sample
c                     mean force, whichever OST-MEANFORCE selects
c     lmdafsum      weighted dU/dlambda sum of each lambda bin
c     lmdafwt       total weight of each lambda bin, a sample count
c                     for abf; for ost both are scaled by a factor of
c                     the bin, gkernelmax or gsamplemax, so only their
c                     ratio and a positive weight have a meaning
c     lmdalhist     lambda value of each history entry
c     lmdallist     lambda values saved within an interval
c     lmdawinfrac   fraction of the run spent in each lambda window
c     lmdawinlist   main lambda of each window in schedule order
c     pchgorig      original pchg
c     pcoreorig     original pcore
c     polarityorig  original polarity
c     prepeporig    original prepep
c     pvalorig      original pval
c     dfmdl         multipole force lambda derivative
c     dfpdl         polarization force lambda derivative
c     dfsumdl       total force lambda derivative
c     dfvdl         van der Waals force lambda derivative
c     dpscdl        exchange polarization scaling lambda derivative
c     lcmp          cmp for lambda derivative
c     lcphi         cphi for lambda derivative
c     lfmp          fmp for lambda derivative
c     lfphi         fphi for lambda derivative
c     poleorig      original pole
c     histrewrite   flag that the history file just read is rewritten
c                     in full when continued, as it holds rows past its
c                     saved count, left by an interrupted save, or a
c                     header older than the stored lambda temperature
c     use_abf       flag to use adaptive biasing force
c     use_abfdyn    flag to propagate abf lambda particle
c     use_cvdlmda   flag that the collective variable restraint has a
c                     lambda deriv
c     use_cvlmdamap flag that cvlambda follows the main lambda map
c     use_d2lmda    flag that second, force and virial lambda derivs
c                     are needed, beyond the first lambda derivative;
c                     also selects dual topology polarization
c     use_dlmda     logical flag governing use of lambda derivative
c     use_edlmda    flag that the multipole term has a lambda deriv
c     use_elmdamap  flag that elambda follows the main lambda map
c     use_epdt      flag governing use of polarization dual topology
c     use_fep       flag to use free energy perturbation over windows
c     use_lmdacv    flag to gate interval samples by convergence
c     use_lmdadrop  flag that the bias drops the oldest fraction of
c                     the run
c     use_lmdafill  flag to fill unsampled bins of the bias mean force
c     use_lmdakeep  flag that the bias keeps only the most recent
c                     lmdakeepn history entries
c     use_lmdahold  flag that ost and abf hold lambda to equilibrate and
c                     average, else lambda moves at every step
c     use_lmdalast  flag that ost and abf record the last step of each
c                     interval, else the interval average
c     use_lmdamc    flag to move lambda by Monte Carlo trial moves
c     use_mainlmda  flag that a main lambda value was specified
c     use_meta      flag to use metadynamics
c     use_metadyn   flag to propagate metadynamics lambda particle
c     use_nndlmda   flag that the neural network terms have a lambda
c                     deriv
c     use_nnlmdamap flag that nnlambda follows the main lambda map
c     use_ost       flag to use orthogonal space tempering
c     use_ostdyn    flag to propagate lambda particle
c     use_pdlmda    flag that the polarization term has a lambda deriv
c     use_plmdamap  flag that plambda follows the main lambda map
c     use_prst      flag for polarization single topology at plambda
c     use_ti        flag to use thermodynamic integration
c     use_vdlmda    flag that the van der Waals term has a lambda deriv
c     use_vlmdamap  flag that vlambda follows the main lambda map
c     use_relstg    flag that each staged leg is declared, stored as
c                     LIG2, VDWM, LIG1, LIGNN2 and LIGNN1
c     douindorig    original douind
c     cvlmdamap     mapping type from main to collective variable lambda
c     elmdamap      mapping type from main to electrostatic lambda
c     nnlmdamap     mapping type from main to neural network lambda
c     plmdamap      mapping type from main to polarization lambda
c     vlmdamap      mapping type from main to van der Waals lambda
c     lmdathmap     mapping type from theta to main lambda, SIN or TRI
c     lmdasampmode  lambda sampling method, OST, META, TI, ABF or NONE
c     relstage      active leg of the staged schedule
c     abflabel      history label record of the abf history file
c     abftitle      title record of the abf history file
c     lmdasavefile  name of the file holding the lambda bias history
c                     or the sequential lambda window output
c
c
      module dlmda
      implicit none
      integer cvlmdaapmn
      integer cvlmdaexp
      integer cvlmdainvn
      integer elmdaapmn
      integer elmdaexp
      integer elmdainvn
      integer epdtexp
      integer lmdaintv
      integer lmdakeepn
      integer lmdamctrial
      integer lmdanpa
      integer lmdanpb
      integer lmdanpc
      integer lmdastep
      integer lmdawin
      integer lmdawineq
      integer lmdawinlen
      integer nlmda
      integer nlmdabadd
      integer nlmdadrop
      integer nlmdahist
      integer nlmdamcacc
      integer nlmdamctry
      integer nlmdasave
      integer nlmdawin
      integer nnlmdaapmn
      integer nnlmdaexp
      integer nnlmdainvn
      integer plmdaapmn
      integer plmdaexp
      integer plmdainvn
      integer sizelmdahist
      integer vlmdaapmn
      integer vlmdaexp
      integer vlmdainvn
      integer, allocatable :: lmdabfirst(:)
      integer, allocatable :: lmdablast(:)
      integer, allocatable :: lmdabnext(:)
      integer, allocatable :: lmdabprev(:)
      integer, allocatable :: lmdabsplit(:)
      integer, allocatable :: lmdaihist(:)
      integer, allocatable :: lmdawinend(:)
      real*8 cvlmdaapmrho
      real*8 cvlmdainveps
      real*8 d2cvldlmda2
      real*8 d2edl2
      real*8 d2eldlmda2
      real*8 d2emdl2
      real*8 d2epdl2
      real*8 d2evdl2
      real*8 d2nnldlmda2
      real*8 d2pldlmda2
      real*8 d2vldlmda2
      real*8 dcvldlmda
      real*8 dedl
      real*8 dedlavg
      real*8 dedlstd
      real*8 deffdl
      real*8 deldlmda
      real*8 demdl
      real*8 depdl
      real*8 devdl
      real*8 dnnldlmda
      real*8 dpldlmda
      real*8 dvldlmda
      real*8 elmdaapmrho
      real*8 elmdainveps
      real*8 lmdaavg
      real*8 lmdacvrat
      real*8 lmdacvstd
      real*8 lmdaddgdl
      real*8 lmdadeltag
      real*8 lmdadfdl
      real*8 lmdadropf
      real*8 lmdadt
      real*8 lmdafillr
      real*8 lmdafric
      real*8 lmdakelvin
      real*8 lmdamass
      real*8 lmdamcmove
      real*8 lmdaparatio
      real*8 lmdapbratio
      real*8 lmdastd
      real*8 lmdathalpha
      real*8 lmdatheta
      real*8 lmdavbias
      real*8 lmdavtheta
      real*8 lmdawinratio
      real*8 nnlmdaapmrho
      real*8 nnlmdainveps
      real*8 plmdaapmrho
      real*8 plmdainveps
      real*8 qntcvlmda0
      real*8 qntcvlmda1
      real*8 qntelmda0
      real*8 qntelmda1
      real*8 qntnnlmda0
      real*8 qntnnlmda1
      real*8 qntplmda0
      real*8 qntplmda1
      real*8 qntvlmda0
      real*8 qntvlmda1
      real*8 vlmdaapmrho
      real*8 vlmdainveps
      real*8 wlmda
      real*8 wlmda2
      real*8 relstghi(5)
      real*8 relstglo(5)
      real*8 demvirdl(3,3)
      real*8 depvirdl(3,3)
      real*8 devvirdl(3,3)
      real*8 dvirdl(3,3)
      real*8, allocatable :: bdplorig(:)
      real*8, allocatable :: lmdabbg(:)
      real*8, allocatable :: lmdabbs(:)
      real*8, allocatable :: lmdabbw(:)
      real*8, allocatable :: lmdabgmax(:)
      real*8, allocatable :: lmdabmean(:)
      real*8, allocatable :: lmdabsufg(:)
      real*8, allocatable :: lmdabsufs(:)
      real*8, allocatable :: lmdabsufw(:)
      real*8, allocatable :: lmdabwt(:)
      real*8, allocatable :: lmdafhist(:)
      real*8, allocatable :: lmdaflist(:)
      real*8, allocatable :: lmdafmean(:)
      real*8, allocatable :: lmdafsum(:)
      real*8, allocatable :: lmdafwt(:)
      real*8, allocatable :: lmdalhist(:)
      real*8, allocatable :: lmdallist(:)
      real*8, allocatable :: lmdawinfrac(:)
      real*8, allocatable :: lmdawinlist(:)
      real*8, allocatable :: pchgorig(:)
      real*8, allocatable :: pcoreorig(:)
      real*8, allocatable :: polarityorig(:)
      real*8, allocatable :: prepeporig(:)
      real*8, allocatable :: pvalorig(:)
      real*8, allocatable :: dfmdl(:,:)
      real*8, allocatable :: dfpdl(:,:)
      real*8, allocatable :: dfsumdl(:,:)
      real*8, allocatable :: dfvdl(:,:)
      real*8, allocatable :: dpscdl(:,:,:)
      real*8, allocatable :: lcmp(:,:)
      real*8, allocatable :: lcphi(:,:)
      real*8, allocatable :: lfmp(:,:)
      real*8, allocatable :: lfphi(:,:)
      real*8, allocatable :: poleorig(:,:)
      logical histrewrite
      logical use_abf
      logical use_abfdyn
      logical use_cvdlmda
      logical use_cvlmdamap
      logical use_d2lmda
      logical use_dlmda
      logical use_edlmda
      logical use_elmdamap
      logical use_epdt
      logical use_fep
      logical use_lmdacv
      logical use_lmdadrop
      logical use_lmdafill
      logical use_lmdakeep
      logical use_lmdahold
      logical use_lmdalast
      logical use_lmdamc
      logical use_mainlmda
      logical use_meta
      logical use_metadyn
      logical use_nndlmda
      logical use_nnlmdamap
      logical use_ost
      logical use_ostdyn
      logical use_pdlmda
      logical use_plmdamap
      logical use_prst
      logical use_ti
      logical use_vdlmda
      logical use_vlmdamap
      logical use_relstg(5)
      logical, allocatable :: douindorig(:)
      character*3 cvlmdamap
      character*3 elmdamap
      character*3 nnlmdamap
      character*3 plmdamap
      character*3 vlmdamap
      character*3 lmdathmap
      character*4 lmdasampmode
      character*4 relstage
      character*40 abflabel
      character*40 abftitle
      character*240 lmdasavefile
      parameter (abflabel=' Sample History :')
      parameter (abftitle=' Adaptive Biasing Force History :')
      save
      end
