c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ##################################################
c     ##                                              ##
c     ##  subroutine test_mutate  --  mutation tests  ##
c     ##                                              ##
c     ##################################################
c
c
c     "test_mutate" checks AMOEBA mutation energy, gradient, virial
c     and named energy component regressions
c
c
      subroutine test_mutate
      implicit none
c
c
      call test_mutate_refresh
      call test_mutate_lmda
      call test_mutate_nnlmda
      call test_mutate_lmdamode
      call test_mutate_mv
      call test_mutate_mp
      call test_mutate_ast
      call test_mutate_adt
      call test_mutate_qnt
      call test_mutate_exp
      call test_mutate_inv
      call test_mutate_exf
      call test_mutate_emplar
      call test_mutate_qntrng
      call test_mutate_rels
      call test_mutate_lmdafix
      call test_mutate_lmdadrv
      call test_mutate_lmdapin
      call test_mutate_relsmap
      call test_mutate_relstg
      call test_mutate_stgscale
      call test_mutate_apm
      call test_mutate_vsoft
      call test_mutate_g3
      call test_mutate_hal
      call test_mutate_mpole4
      call test_mutate_frames
      call test_mutate_mirror
      call test_mutate_polst
      call test_mutate_deriv1
      call test_mutate_vsoft1
      call test_mutate_scend
      call test_mutate_noewald
      call test_mutate_ion
      call test_mutate_overlap
      call test_mutate_scexp
      call test_mutate_repsc
      call test_mutate_dspsc
      call test_mutate_unsup
      call test_mutate_sampreset
      call test_mutate_lmdastart
      call test_mutate_biasdef
      call test_mutate_rpolesave
      call test_mutate_cthess
      call test_mutate_epdtsave
      call test_mutate_gate
      call test_mutate_flat
      call test_mutate_chiral
      call test_mutate_cflux
      call test_mutate_cpol
      call test_mutate_crel
      call test_mutate_ctscale
      call test_mutate_ctrel
      call test_mutate_reprel
      call test_mutate_dsprel
      call test_mutate_fixchg
      call test_mutate_tip4
      call test_mutate_dsprelne
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_refresh  --  lambda state refresh  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_refresh" advances a TI window while leaving the old
c     mapped parameter arrays installed, then checks that energy,
c     analysis and gradient refresh the complete lambda state before use
c
c
      subroutine test_mutate_refresh
      use atoms
      use dlmda
      use energi
      use mutant
      use thrmint
      implicit none
      real*8 energy
      real*8 e,eref,earef
      real*8 eoneref,emoneref
      real*8 emref,epref,evref
      real*8 emaref,eparef,evaref
      real*8 dedlref,d2edlref
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: derivsref(:,:)
      logical skiptest
c
c
      if (skiptest('test_mutate_refresh','mutate',2))  return
      call pushdir ('file/mutate')
      call loadfix ('water2','056_water_exp_ast_l05.key')
      allocate (derivs(3,n))
      allocate (derivsref(3,n))
c
c     replace OST ownership with a fixed three-window TI schedule
c
      use_ost = .false.
      use_ostdyn = .false.
      use_meta = .false.
      use_metadyn = .false.
      use_ti = .true.
      use_mainlmda = .true.
      nlmdawin = 3
      lmdawin = 1
      lmdawinratio = 0.0d0
      tinstepavg = 1
      if (allocated(lmdawinlist))  deallocate (lmdawinlist)
      if (allocated(lmdawinend))  deallocate (lmdawinend)
      allocate (lmdawinlist(nlmdawin))
      allocate (lmdawinend(nlmdawin))
      lmdawinlist(1) = 0.50d0
      lmdawinlist(2) = 0.25d0
      lmdawinlist(3) = 1.00d0
      lmdawinend(1) = 10
      lmdawinend(2) = 20
      lmdawinend(3) = 30
      lambda = lmdawinlist(2)
      call mapsublmda (lambda)
      call altelec
      eref = energy ()
      emref = em
      epref = ep
      evref = ev
      call analysis (earef)
      emaref = em
      eparef = ep
      evaref = ev
      call gradient (eref,derivsref)
      dedlref = dedl
      d2edlref = d2edl2
c
c     install the first-window arrays, advance only the authoritative TI
c     lambda, and require energy to rebuild dependent parameter state
c
      lmdawin = 1
      lambda = lmdawinlist(1)
      call mapsublmda (lambda)
      call altelec
      call nextlmdawin
      call assert_real (lambda,0.25d0,0.0d0,
     &                  'energy refresh TI window')
      call assert_real (elambda,0.50d0,0.0d0,
     &                  'energy refresh stale elambda')
      e = energy ()
      call assert_real (elambda,0.25d0,0.0d0,
     &                  'energy refresh elambda')
      call assert_real (e,eref,1.0d-10,
     &                  'energy refresh total')
      call assert_real (em,emref,1.0d-10,
     &                  'energy refresh multipole')
      call assert_real (ep,epref,1.0d-10,
     &                  'energy refresh polarization')
      call assert_real (ev,evref,1.0d-10,
     &                  'energy refresh van der Waals')
c
c     returning from a fractional state to one must restore originals
c
      lambda = lmdawinlist(3)
      call mapsublmda (lambda)
      call altelec
      eoneref = energy ()
      emoneref = em
      lmdawin = 2
      lambda = lmdawinlist(2)
      call mapsublmda (lambda)
      call altelec
      call nextlmdawin
      e = energy ()
      call assert_real (elambda,1.0d0,0.0d0,
     &                  'energy refresh endpoint elambda')
      call assert_real (e,eoneref,1.0d-10,
     &                  'energy refresh endpoint total')
      call assert_real (em,emoneref,1.0d-10,
     &                  'energy refresh endpoint multipole')
c
c     repeat with stale first-window arrays at the analysis boundary
c
      lmdawin = 1
      lambda = lmdawinlist(1)
      call mapsublmda (lambda)
      call altelec
      call nextlmdawin
      call analysis (e)
      call assert_real (e,earef,1.0d-10,
     &                  'analysis refresh total')
      call assert_real (em,emaref,1.0d-10,
     &                  'analysis refresh multipole')
      call assert_real (ep,eparef,1.0d-10,
     &                  'analysis refresh polarization')
      call assert_real (ev,evaref,1.0d-10,
     &                  'analysis refresh van der Waals')
c
c     poison the mapped scalars as well as leaving first-window arrays
c     installed, then require gradient to refresh values and derivatives
c
      lmdawin = 1
      lambda = lmdawinlist(1)
      call mapsublmda (lambda)
      call altelec
      call nextlmdawin
      elambda = -1.0d0
      plambda = -1.0d0
      vlambda = -1.0d0
      deldlmda = -1.0d0
      dpldlmda = -1.0d0
      dvldlmda = -1.0d0
      call gradient (e,derivs)
      call assert_real (elambda,0.25d0,0.0d0,
     &                  'gradient refresh elambda')
      call assert_real (plambda,0.0625d0,1.0d-15,
     &                  'gradient refresh plambda')
      call assert_real (vlambda,0.015625d0,1.0d-15,
     &                  'gradient refresh vlambda')
      call assert_real (e,eref,1.0d-10,
     &                  'gradient refresh total')
      call assert_real (dedl,dedlref,1.0d-10,
     &                  'gradient refresh dE/dL')
      call assert_real (d2edl2,d2edlref,1.0d-10,
     &                  'gradient refresh d2E/dL2')
      call assert_grad (derivs,derivsref,n,1.0d-10,
     &                  'gradient refresh Cartesian gradient')
c
c     clean up the molecular fixture and schedule storage
c
      deallocate (derivs)
      deallocate (derivsref)
      call popdir
      call final
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_mutate_lmda  --  main lambda keyword  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_mutate_lmda" checks that the "LAMBDA" keyword drives the
c     sublambdas that name a map; with no map keyword at all it drives
c     all three linearly, while a map keyword restricts it to the terms
c     named and leaves the rest fully coupled at one; each mapped
c     fixture is compared against the explicit sublambda fixture it
c     should match
c
c
      subroutine test_mutate_lmda
      use atoms
      use dlmda
      use mutant
      use potent
      implicit none
      real*8 energy
      real*8 e,eref
      logical skiptest
c
c
      if (skiptest('test_mutate_lmda','mutate',2))  return
      call pushdir ('file/mutate')
c
c     a main lambda with no map keyword drives all three sublambdas
c
      call loadfix ('water2','089_water_lmda_ast_l05.key')
      call assert_logical (use_mainlmda,.true.,
     &                  'lmda linear use_mainlmda')
      call assert_logical (use_elmdamap,.true.,
     &                  'lmda linear use_elmdamap')
      call assert_logical (use_plmdamap,.true.,
     &                  'lmda linear use_plmdamap')
      call assert_logical (use_vlmdamap,.true.,
     &                  'lmda linear use_vlmdamap')
      call assert_real (elambda,0.5d0,0.0d0,'lmda linear elambda')
      call assert_real (plambda,0.5d0,0.0d0,'lmda linear plambda')
      call assert_real (vlambda,0.5d0,0.0d0,'lmda linear vlambda')
      call assert_real (deldlmda,1.0d0,0.0d0,'lmda linear deldlmda')
      call assert_real (dpldlmda,1.0d0,0.0d0,'lmda linear dpldlmda')
      call assert_real (dvldlmda,1.0d0,0.0d0,'lmda linear dvldlmda')
      e = energy ()
      call final
      call loadfix ('water2','090_water_lmda_ast_e05.key')
      eref = energy ()
      call assert_real (e,eref,1.0d-10,'lmda linear energy')
      call final
c
c     the fully coupled endpoint matches a fixture with no lambda
c
      call loadfix ('water2','091_water_lmda_ast_l10.key')
      call assert_real (elambda,1.0d0,0.0d0,'lmda endpoint elambda')
      call assert_real (plambda,1.0d0,0.0d0,'lmda endpoint plambda')
      call assert_real (vlambda,1.0d0,0.0d0,'lmda endpoint vlambda')
      call assert_real (scalphav,0.0d0,0.0d0,
     &                  'lmda endpoint scalphav')
      call assert_real (scexp,2.0d0,0.0d0,'lmda endpoint scexp')
      e = energy ()
      call final
      call loadfix ('water2','092_water_lmda_ast_none.key')
      eref = energy ()
      call assert_real (e,eref,1.0d-10,'lmda endpoint energy')
      call final
c
c     an explicit electrostatic map drives electrostatics alone, with
c     polarization no longer following it
c
      call loadfix ('water2','093_water_lmda_qnt_l05.key')
      call assert_logical (use_elmdamap,.true.,
     &                  'lmda ele only use_elmdamap')
      call assert_logical (use_plmdamap,.false.,
     &                  'lmda ele only use_plmdamap')
      call assert_logical (use_vlmdamap,.false.,
     &                  'lmda ele only use_vlmdamap')
      call assert_real (elambda,0.5d0,1.0d-15,'lmda ele only elambda')
      call assert_real (plambda,1.0d0,0.0d0,'lmda ele only plambda')
      call assert_real (vlambda,1.0d0,0.0d0,'lmda ele only vlambda')
      call assert_real (deldlmda,1.875d0,1.0d-15,
     &                  'lmda ele only deldlmda')
      call assert_real (dpldlmda,0.0d0,0.0d0,'lmda ele only dpldlmda')
      call assert_real (dvldlmda,0.0d0,0.0d0,'lmda ele only dvldlmda')
      call final
c
c     each sublambda follows the map named for it, so the three reach
c     different values with different chain factors; the polarization
c     window starts at the main lambda, leaving it on the flat side of
c     its taper and fully decoupled
c
      call loadfix ('water2','094_water_lmda_vexp_l05.key')
      call assert_logical (vlmdamap.eq.'EXP',.true.,
     &                  'lmda mixed vlmdamap')
      call assert_real (elambda,0.31744d0,1.0d-12,
     &                  'lmda mixed elambda')
      call assert_real (plambda,0.0d0,0.0d0,'lmda mixed plambda')
      call assert_real (vlambda,0.125d0,1.0d-15,'lmda mixed vlambda')
      call assert_real (deldlmda,3.456d0,1.0d-12,
     &                  'lmda mixed deldlmda')
      call assert_real (dpldlmda,0.0d0,0.0d0,'lmda mixed dpldlmda')
      call assert_real (dvldlmda,0.75d0,1.0d-15,'lmda mixed dvldlmda')
      call final
c
c     naming two maps drives those terms and leaves the third fully
c     coupled, matching the same state set by explicit sublambdas
c
      call loadfix ('water2','095_water_lmda_mp05.key')
      call assert_logical (use_elmdamap,.true.,
     &                  'lmda pair use_elmdamap')
      call assert_logical (use_plmdamap,.true.,
     &                  'lmda pair use_plmdamap')
      call assert_logical (use_vlmdamap,.false.,
     &                  'lmda pair use_vlmdamap')
      call assert_real (elambda,0.5d0,1.0d-15,'lmda pair elambda')
      call assert_real (plambda,0.5d0,1.0d-15,'lmda pair plambda')
      call assert_real (vlambda,1.0d0,0.0d0,'lmda pair vlambda')
      call assert_real (deldlmda,1.0d0,1.0d-15,'lmda pair deldlmda')
      call assert_real (dpldlmda,1.0d0,1.0d-15,'lmda pair dpldlmda')
      call assert_real (dvldlmda,0.0d0,0.0d0,'lmda pair dvldlmda')
      e = energy ()
      call final
      call loadfix ('water2','096_water_lmda_mp05_expl.key')
      call assert_real (vlambda,1.0d0,0.0d0,'lmda pair expl vlambda')
      eref = energy ()
      call assert_real (e,eref,1.0d-10,'lmda pair energy')
      call final
c
c     a collective variable map alone drives the collective variable
c     sublambda, and is the map a lambda derivative asks for
c
      call loadfix ('water2','mut_cv_qnt.key')
      call assert_logical (use_cvlmdamap,.true.,
     &                  'lmda cv only use_cvlmdamap')
      call assert_logical (use_elmdamap,.false.,
     &                  'lmda cv only use_elmdamap')
      call assert_logical (use_vlmdamap,.false.,
     &                  'lmda cv only use_vlmdamap')
      call assert_real (cvlambda,0.5d0,1.0d-15,'lmda cv only cvlambda')
      call assert_real (dcvldlmda,9.375d0,1.0d-12,
     &                  'lmda cv only dcvldlmda')
      call assert_real (d2cvldlmda2,0.0d0,1.0d-12,
     &                  'lmda cv only d2cvldlmda2')
      call assert_real (elambda,1.0d0,0.0d0,'lmda cv only elambda')
      call assert_real (deldlmda,0.0d0,0.0d0,'lmda cv only deldlmda')
      call final
c
c     a collective variable sublambda without its map is held at the
c     value of its own keyword and leaves the chain rule
c
      call loadfix ('water2','mut_cv_held.key')
      call assert_logical (use_cvlmdamap,.false.,
     &                  'lmda cv held use_cvlmdamap')
      call assert_real (cvlambda,0.7d0,1.0d-15,'lmda cv held cvlambda')
      call assert_real (dcvldlmda,0.0d0,0.0d0,'lmda cv held dcvldlmda')
      call assert_real (vlambda,0.3d0,1.0d-15,'lmda cv held vlambda')
      call assert_real (dvldlmda,1.0d0,1.0d-15,'lmda cv held dvldlmda')
      call final
c
c     with no map named, the collective variable sublambda follows the
c     main lambda along with the other three
c
      call loadfix ('water2','mut_cv_default.key')
      call assert_logical (use_cvlmdamap,.true.,
     &                  'lmda cv default use_cvlmdamap')
      call assert_real (cvlambda,0.3d0,1.0d-15,
     &                  'lmda cv default cvlambda')
      call assert_real (dcvldlmda,1.0d0,1.0d-15,
     &                  'lmda cv default dcvldlmda')
      call final
c
c     the collective variable restraint is on only with a RESTRAIN-CV
c     line or its deprecated alias LAMBDA-CV, and has a lambda
c     derivative only where its own map drives it; CVTERM and the
c     potential ONLY keywords switch it off
c
      call loadfix ('water2','mut_cv_qnt.key')
      call assert_logical (use_colvar,.false.,
     &                  'cvterm no restraint use_colvar')
      call assert_logical (use_cvdlmda,.false.,
     &                  'cvterm no restraint use_cvdlmda')
      call final
      call loadfix ('water2','mut_cvterm_map.key')
      call assert_logical (use_colvar,.true.,'cvterm map use_colvar')
      call assert_logical (use_cvdlmda,.true.,'cvterm map use_cvdlmda')
      call final
      call loadfix ('water2','mut_cvterm_held.key')
      call assert_logical (use_colvar,.true.,'cvterm held use_colvar')
      call assert_logical (use_cvdlmda,.false.,
     &                  'cvterm held use_cvdlmda')
      call final
      call loadfix ('water2','mut_cvterm_none.key')
      call assert_logical (use_colvar,.false.,'cvterm none use_colvar')
      call final
      call loadfix ('water2','mut_cvterm_vdwonly.key')
      call assert_logical (use_colvar,.false.,
     &                  'cvterm vdw only use_colvar')
      call final
c
c     a fixed RESTRAIN-CV line turns the restraint on with no LAMBDA
c     keyword, and a moving one takes its derivative from its map
c
      call loadfix ('water2','mut_cvterm_restrain.key')
      call assert_logical (use_mainlmda,.false.,
     &                  'cvterm restrain use_mainlmda')
      call assert_logical (use_colvar,.true.,
     &                  'cvterm restrain use_colvar')
      call assert_logical (use_cvdlmda,.false.,
     &                  'cvterm restrain use_cvdlmda')
      call final
      call loadfix ('water2','mut_cvterm_restrain_map.key')
      call assert_logical (use_colvar,.true.,
     &                  'cvterm restrain map use_colvar')
      call assert_logical (use_cvdlmda,.true.,
     &                  'cvterm restrain map use_cvdlmda')
      call final
      call loadfix ('water2','mut_cvterm_restrain_none.key')
      call assert_logical (use_colvar,.false.,
     &                  'cvterm restrain none use_colvar')
      call final
c
c     the collective variable window is kept in [0,1] and ordered, and
c     its held value in [0,1], as for the other three sublambdas
c
      call loadfix ('water2','mut_cv_range_swap.key')
      call assert_real (qntcvlmda0,0.2d0,0.0d0,'lmda cv range swap lo')
      call assert_real (qntcvlmda1,0.8d0,0.0d0,'lmda cv range swap hi')
      call final
      call loadfix ('water2','mut_cv_range_clamp.key')
      call assert_real (qntcvlmda0,0.0d0,0.0d0,
     &                  'lmda cv range clamp lo')
      call assert_real (qntcvlmda1,1.0d0,0.0d0,
     &                  'lmda cv range clamp hi')
      call final
      call loadfix ('water2','mut_cv_lam_clamp.key')
      call assert_real (cvlambda,1.0d0,0.0d0,'lmda cv held clamp')
      call final
c
c     the parameters of the collective variable map are kept in range
c     as for the other three maps
c
      call loadfix ('water2','mut_cv_map_clamp.key')
      call assert_int (cvlmdaexp,1,'lmda cv exp clamp')
      call assert_int (cvlmdainvn,1,'lmda cv inv-n clamp')
      call assert_real (cvlmdainveps,0.2d0,0.0d0,
     &                  'lmda cv inv-eps clamp')
      call final
c
c     the staged relative schedule holds a collective variable
c     sublambda that names no map, which leaves the chain rule
c
      call loadfix ('water2','085_water_rels_ye_l050.key')
      call assert_real (dcvldlmda,0.0d0,0.0d0,'lmda cv rel held chain')
      call final
      call popdir
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_nnlmda  --  neural network lambda  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_nnlmda" checks the neural network sublambda, which
c     only Tinker9 applies to the neural network coupling of mutated
c     atoms; it follows its own map from the main lambda, carries a
c     lambda derivative only with mutated atoms and named neural
c     network terms, joins the default exponential map, is held by its
c     own keyword, is kept in range like the other sublambdas, and on
c     the staged relative schedule follows the same rule as the
c     electrostatic coupling, its LIGNN2 and LIGNN1 legs removing the
c     coupling of ligand 2 anywhere before the van der Waals morph and
c     restoring that of ligand 1 anywhere after it, before, after or
c     across the charge legs
c
c
      subroutine test_mutate_nnlmda
      use dlmda
      use mutant
      use potent
      implicit none
      real*8 sub,dsub,d2sub
      real*8 sc(0:2),dsc(0:2)
      logical skiptest
c
c
      if (skiptest('test_mutate_nnlmda','mutate',2))  return
      call pushdir ('file/mutate')
c
c     a neural network map alone drives the neural network sublambda,
c     which has nothing to couple without mutated atoms
c
      call loadfix ('water2','mut_nn_qnt.key')
      call assert_logical (use_nnlmdamap,.true.,
     &                  'lmda nn only use_nnlmdamap')
      call assert_logical (use_nndlmda,.false.,
     &                  'lmda nn only use_nndlmda')
      call assert_logical (use_mutate,.false.,
     &                  'lmda nn only use_mutate')
      call assert_logical (use_elmdamap,.false.,
     &                  'lmda nn only use_elmdamap')
      call assert_logical (use_vlmdamap,.false.,
     &                  'lmda nn only use_vlmdamap')
      call assert_real (nnlambda,0.5d0,1.0d-15,'lmda nn only nnlambda')
      call assert_real (dnnldlmda,9.375d0,1.0d-12,
     &                  'lmda nn only dnnldlmda')
      call assert_real (d2nnldlmda2,0.0d0,1.0d-12,
     &                  'lmda nn only d2nnldlmda2')
      call assert_real (elambda,1.0d0,0.0d0,'lmda nn only elambda')
      call assert_real (deldlmda,0.0d0,0.0d0,'lmda nn only deldlmda')
      call final
c
c     the lambda derivative needs both a ligand and named neural
c     network terms
c
      call loadfix ('water2','mut_nn_qnt_lig.key')
      call assert_logical (use_nn,.true.,'lmda nn ligand use_nn')
      call assert_logical (use_mutate,.true.,
     &                  'lmda nn ligand use_mutate')
      call assert_logical (use_nndlmda,.true.,
     &                  'lmda nn ligand use_nndlmda')
      call assert_real (dnnldlmda,9.375d0,1.0d-12,
     &                  'lmda nn ligand dnnldlmda')
      call final
      call loadfix ('water2','mut_nn_qnt_noterm.key')
      call assert_logical (use_nn,.false.,'lmda nn no term use_nn')
      call assert_logical (use_nndlmda,.false.,
     &                  'lmda nn no term use_nndlmda')
      call final
c
c     neural network valence terms see only bonded neighbors and are
c     not coupled to lambda
c
      call loadfix ('water2','mut_nn_qnt_val.key')
      call assert_logical (use_nn,.false.,'lmda nn valence use_nn')
      call assert_logical (use_nndlmda,.false.,
     &                  'lmda nn valence use_nndlmda')
      call final
c
c     a neural network sublambda without its map is held at the value
c     of its own keyword and leaves the chain rule
c
      call loadfix ('water2','mut_nn_held.key')
      call assert_logical (use_nnlmdamap,.false.,
     &                  'lmda nn held use_nnlmdamap')
      call assert_logical (use_nndlmda,.false.,
     &                  'lmda nn held use_nndlmda')
      call assert_real (nnlambda,0.7d0,1.0d-15,'lmda nn held nnlambda')
      call assert_real (dnnldlmda,0.0d0,0.0d0,'lmda nn held dnnldlmda')
      call assert_real (vlambda,0.3d0,1.0d-15,'lmda nn held vlambda')
      call final
c
c     with no map named, the neural network sublambda follows the main
c     lambda along with the other four when neural network terms are
c     coupled to lambda, and is held otherwise
c
      call loadfix ('water2','mut_nn_default.key')
      call assert_logical (use_nnlmdamap,.true.,
     &                  'lmda nn default use_nnlmdamap')
      call assert_logical (nnlmdamap.eq.'EXP',.true.,
     &                  'lmda nn default nnlmdamap')
      call assert_logical (use_nndlmda,.false.,
     &                  'lmda nn default use_nndlmda')
      call assert_real (nnlambda,0.3d0,1.0d-15,
     &                  'lmda nn default nnlambda')
      call assert_real (dnnldlmda,1.0d0,1.0d-15,
     &                  'lmda nn default dnnldlmda')
      call final
      call loadfix ('water2','mut_cv_default.key')
      call assert_logical (use_nnlmdamap,.false.,
     &                  'lmda nn default no term use_nnlmdamap')
      call assert_real (nnlambda,1.0d0,0.0d0,
     &                  'lmda nn default no term nnlambda')
      call final
      call loadfix ('water2','mut_nn_default_noterm.key')
      call assert_real (nnlambda,0.6d0,1.0d-15,
     &                  'lmda nn default no term held')
      call final
c
c     the exponential and inverse power maps take their own neural
c     network parameters
c
      call loadfix ('water2','mut_nn_exp.key')
      call lmdapwr (0.5d0,2.0d0,.true.,sub,dsub,d2sub)
      call assert_real (nnlambda,sub,1.0d-15,'lmda nn exp nnlambda')
      call assert_real (dnnldlmda,dsub,1.0d-15,'lmda nn exp dnnldlmda')
      call assert_real (d2nnldlmda2,d2sub,1.0d-15,
     &                  'lmda nn exp d2nnldlmda2')
      call assert_real (nnlambda,0.25d0,1.0d-15,'lmda nn exp square')
      call final
      call loadfix ('water2','mut_nn_inv.key')
      call sublmdainvpower (0.5d0,3,0.2d0,sub,dsub,d2sub)
      call assert_real (nnlambda,sub,1.0d-15,'lmda nn inv nnlambda')
      call assert_real (dnnldlmda,dsub,1.0d-15,'lmda nn inv dnnldlmda')
      call assert_real (d2nnldlmda2,d2sub,1.0d-15,
     &                  'lmda nn inv d2nnldlmda2')
      call final
c
c     the neural network window is kept in [0,1] and ordered, its held
c     value in [0,1], and its map parameters in range
c
      call loadfix ('water2','mut_nn_range_swap.key')
      call assert_real (qntnnlmda0,0.2d0,0.0d0,'lmda nn range swap lo')
      call assert_real (qntnnlmda1,0.8d0,0.0d0,'lmda nn range swap hi')
      call final
      call loadfix ('water2','mut_nn_range_clamp.key')
      call assert_real (qntnnlmda0,0.0d0,0.0d0,
     &                  'lmda nn range clamp lo')
      call assert_real (qntnnlmda1,1.0d0,0.0d0,
     &                  'lmda nn range clamp hi')
      call final
      call loadfix ('water2','mut_nn_lam_clamp.key')
      call assert_real (nnlambda,1.0d0,0.0d0,'lmda nn held clamp')
      call final
      call loadfix ('water2','mut_nn_map_clamp.key')
      call assert_int (nnlmdaexp,1,'lmda nn exp clamp')
      call assert_int (nnlmdainvn,1,'lmda nn inv-n clamp')
      call assert_real (nnlmdainveps,0.2d0,0.0d0,
     &                  'lmda nn inv-eps clamp')
      call final
c
c     on the staged relative schedule the electrostatic and neural
c     network terms are couplings of one ligand that follow one rule:
c     no ligand is coupled within the van der Waals morph, the leg of
c     the active side walks the map of the term, a side without its
c     leg is uncoupled when the run has the morph or the other leg of
c     the term, and the coupling is held at its own value otherwise;
c     "grpscale" picks the coupled ligand for both
c
      call loadfix ('water2','085_water_rels_ye_l050.key')
      call assert_logical (relstage.eq.'VDWM',.true.,
     &                  'lmda nn rel morph leg')
      call assert_logical (use_nnlmdamap,.false.,
     &                  'lmda nn rel morph no term use_nnlmdamap')
      call assert_real (nnlambda,0.0d0,0.0d0,'lmda nn rel morph nn')
      call assert_real (elambda,0.0d0,0.0d0,'lmda nn rel morph ele')
      call assert_real (dnnldlmda,0.0d0,0.0d0,
     &                  'lmda nn rel morph nn chain')
      call grpscale (nnlambda,sc,dsc)
      call assert_real (sc(1)+sc(2),0.0d0,0.0d0,
     &                  'lmda nn rel morph scale')
      call final
c
c     a charge leg joined to the morph with no neural network leg
c     leaves the neural network coupling off, as a neural network leg
c     joined to the morph with no charge leg leaves the charge off
c
      call loadfix ('water2','mut_rel_nn_held_noterm.key')
      call assert_logical (use_nnlmdamap,.false.,
     &                  'lmda nn rel held no term use_nnlmdamap')
      call final
      call loadfix ('water2','mut_rel_nn_hold_off.key')
      call assert_logical (use_nnlmdamap,.true.,
     &                  'lmda nn rel nn off use_nnlmdamap')
      call assert_logical (relstage.eq.'LIG2',.true.,
     &                  'lmda nn rel nn off leg')
      call assert_real (nnlambda,0.0d0,0.0d0,'lmda nn rel nn off value')
      call assert_logical (use_nndlmda,.false.,
     &                  'lmda nn rel nn off use_nndlmda')
      call final
c
c     a run with a charge leg and neither the morph nor a neural
c     network leg holds the neural network coupling of its ligand, as a
c     run with a neural network leg and neither the morph nor a charge
c     leg holds the charge
c
      call loadfix ('water2','mut_rel_nn_lig2_on.key')
      call assert_logical (relstage.eq.'LIG2',.true.,
     &                  'lmda nn rel lone lig2 leg')
      call assert_logical (use_nnlmdamap,.false.,
     &                  'lmda nn rel lone lig2 use_nnlmdamap')
      call assert_real (nnlambda,1.0d0,0.0d0,
     &                  'lmda nn rel lone lig2 value')
      call grpscale (nnlambda,sc,dsc)
      call assert_real (sc(2),1.0d0,0.0d0,
     &                  'lmda nn rel lone lig2 scale lig2')
      call assert_real (sc(1),0.0d0,0.0d0,
     &                  'lmda nn rel lone lig2 scale lig1')
      call final
      call loadfix ('water2','mut_rel_nn2_only.key')
      call assert_logical (relstage.eq.'LIG2',.true.,
     &                  'lmda nn rel alone leg')
      call assert_logical (use_elmdamap,.false.,
     &                  'lmda nn rel alone use_elmdamap')
      call assert_real (nnlambda,0.5d0,1.0d-12,
     &                  'lmda nn rel alone value')
      call assert_real (dnnldlmda,-1.875d0,1.0d-12,
     &                  'lmda nn rel alone chain')
      call assert_real (elambda,1.0d0,0.0d0,
     &                  'lmda nn rel alone elambda')
      call assert_real (deldlmda,0.0d0,0.0d0,
     &                  'lmda nn rel alone deldlmda')
      call assert_real (vlambda,0.0d0,0.0d0,
     &                  'lmda nn rel alone vlambda')
      call final
      call loadfix ('water2','mut_rel_nn2_only_e0.key')
      call assert_real (elambda,0.0d0,0.0d0,
     &                  'lmda nn rel alone discharged')
      call assert_real (plambda,0.0d0,0.0d0,
     &                  'lmda nn rel alone discharged pol')
      call final
c
c     the full schedule removes the neural network coupling of ligand
c     2 before its charge leg and restores that of ligand 1 after its
c     charge leg, each walking the quintic map on its own range
c
      call loadfix ('water2','282_water_rels5_nn2_l005.key')
      call assert_logical (use_nnlmdamap,.true.,
     &                  'lmda nn rel legs use_nnlmdamap')
      call assert_logical (use_nndlmda,.true.,
     &                  'lmda nn rel legs use_nndlmda')
      call assert_logical (relstage.eq.'LIG2',.true.,
     &                  'lmda nn rel nn2 side')
      call assert_real (nnlambda,0.5d0,1.0d-12,'lmda nn rel nn2 value')
      call assert_real (dnnldlmda,-18.75d0,1.0d-12,
     &                  'lmda nn rel nn2 chain')
      call assert_real (d2nnldlmda2,0.0d0,1.0d-10,
     &                  'lmda nn rel nn2 curvature')
      call assert_real (elambda,1.0d0,0.0d0,'lmda nn rel nn2 elambda')
      call assert_real (plambda,1.0d0,0.0d0,'lmda nn rel nn2 plambda')
      call assert_real (vlambda,0.0d0,0.0d0,'lmda nn rel nn2 vlambda')
      call assert_real (deldlmda,0.0d0,0.0d0,
     &                  'lmda nn rel nn2 deldlmda')
      call assert_real (dvldlmda,0.0d0,0.0d0,
     &                  'lmda nn rel nn2 dvldlmda')
      call grpscale (nnlambda,sc,dsc)
      call assert_real (sc(0),1.0d0,0.0d0,'lmda nn rel nn2 scale env')
      call assert_real (sc(1),0.0d0,0.0d0,'lmda nn rel nn2 scale lig1')
      call assert_real (sc(2),0.5d0,1.0d-12,
     &                  'lmda nn rel nn2 scale lig2')
      call mapsublmda (0.0d0)
      call assert_real (nnlambda,1.0d0,0.0d0,'lmda nn rel start value')
      call assert_real (elambda,1.0d0,0.0d0,'lmda nn rel start ele')
      call mapsublmda (0.25d0)
      call assert_logical (relstage.eq.'LIG2',.true.,
     &                  'lmda nn rel lig2 side')
      call assert_real (nnlambda,0.0d0,0.0d0,'lmda nn rel lig2 value')
      call assert_real (dnnldlmda,0.0d0,0.0d0,'lmda nn rel lig2 chain')
      call mapsublmda (0.55d0)
      call assert_logical (relstage.eq.'VDWM',.true.,
     &                  'lmda nn rel vdwm side')
      call assert_real (nnlambda,0.0d0,0.0d0,'lmda nn rel vdwm value')
      call assert_real (elambda,0.0d0,0.0d0,'lmda nn rel vdwm ele')
      call mapsublmda (0.95d0)
      call assert_logical (relstage.eq.'LIG1',.true.,
     &                  'lmda nn rel nn1 side')
      call assert_real (nnlambda,0.5d0,1.0d-12,'lmda nn rel nn1 value')
      call assert_real (dnnldlmda,18.75d0,1.0d-12,
     &                  'lmda nn rel nn1 chain')
      call assert_real (elambda,1.0d0,0.0d0,'lmda nn rel nn1 elambda')
      call assert_real (vlambda,1.0d0,0.0d0,'lmda nn rel nn1 vlambda')
      call grpscale (nnlambda,sc,dsc)
      call assert_real (sc(1),0.5d0,1.0d-12,
     &                  'lmda nn rel nn1 scale lig1')
      call assert_real (sc(2),0.0d0,0.0d0,'lmda nn rel nn1 scale lig2')
      call mapsublmda (1.0d0)
      call assert_real (nnlambda,1.0d0,0.0d0,'lmda nn rel end value')
      call final
c
c     a neural network leg sharing the range of its charge leg scales
c     both at once, each on its own map
c
      call loadfix ('water2','mut_rel_nn_full.key')
      call assert_logical (relstage.eq.'LIG2',.true.,
     &                  'lmda nn rel full side')
      call assert_real (elambda,0.5d0,1.0d-12,'lmda nn rel full ele')
      call assert_real (deldlmda,-4.6875d0,1.0d-12,
     &                  'lmda nn rel full ele chain')
      call assert_real (nnlambda,0.5d0,1.0d-12,'lmda nn rel full nn')
      call assert_real (dnnldlmda,-4.6875d0,1.0d-12,
     &                  'lmda nn rel full nn chain')
      call final
c
c     a neural network leg partly overlapping its charge leg walks its
c     own range
c
      call loadfix ('water2','mut_rel_nn_partial.key')
      call sublmdamap (1.0d0/3.0d0,'QNT',1,4,0.3d0,12,4.0d0,
     &                 0.0d0,1.0d0,sub,dsub,d2sub)
      call assert_real (elambda,1.0d0-sub,1.0d-12,
     &                  'lmda nn rel partial ele')
      call assert_real (deldlmda,-dsub/0.3d0,1.0d-10,
     &                  'lmda nn rel partial ele chain')
      call sublmdamap (2.0d0/3.0d0,'QNT',1,4,0.3d0,12,4.0d0,
     &                 0.0d0,1.0d0,sub,dsub,d2sub)
      call assert_real (nnlambda,1.0d0-sub,1.0d-12,
     &                  'lmda nn rel partial nn')
      call assert_real (dnnldlmda,-dsub/0.3d0,1.0d-10,
     &                  'lmda nn rel partial nn chain')
      call final
c
c     the neural network leg may follow the charge leg, removing the
c     coupling of an already discharged ligand
c
      call loadfix ('water2','mut_rel_nn_eleafter.key')
      call assert_logical (relstage.eq.'LIG2',.true.,
     &                  'lmda nn rel ele first side')
      call assert_real (elambda,0.0d0,0.0d0,
     &                  'lmda nn rel ele first ele')
      call assert_real (deldlmda,0.0d0,0.0d0,
     &                  'lmda nn rel ele first ele chain')
      call assert_real (nnlambda,0.5d0,1.0d-12,
     &                  'lmda nn rel ele first nn')
      call assert_real (dnnldlmda,-18.75d0,1.0d-10,
     &                  'lmda nn rel ele first nn chain')
      call final
c
c     a run from LIGNN2 through LIG1 leaves ligand 1 uncoupled at the
c     end of the run, as a run from LIG2 through LIG1 without LIGNN legs
c     leaves both uncoupled from the neural network terms
c
      call loadfix ('water2','mut_rel_nn_open.key')
      call assert_real (nnlambda,0.5d0,1.0d-12,
     &                  'lmda nn rel open value')
      call mapsublmda (1.0d0)
      call assert_logical (relstage.eq.'LIG1',.true.,
     &                  'lmda nn rel open end side')
      call assert_real (nnlambda,0.0d0,0.0d0,
     &                  'lmda nn rel open end value')
      call assert_real (elambda,1.0d0,0.0d0,
     &                  'lmda nn rel open end ele')
      call final
      call popdir
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_lmdamode  --  lambda sampling mode  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_lmdamode" checks that the "LAMBDA-MODE" keyword
c     turns on the sampling method it names along with the lambda
c     derivative and main lambda, and that an unknown mode leaves
c     every sampling method off
c
c
      subroutine test_mutate_lmdamode
      use dlmda
      use mutant
      use ost
      implicit none
      logical skiptest
c
c
      if (skiptest('test_mutate_lmdamode','mutate',2))  return
      call pushdir ('file/mutate')
c
c     an abf mode turns on abf alone and drives the main lambda
c
      call loadfix_keyadd ('water2','093_water_lmda_qnt_l05.key',
     &                     'LAMBDA-MODE abf')
      call assert_logical (lmdasampmode.eq.'ABF',.true.,
     &                     'lmdamode abf lmdasampmode')
      call assert_logical (use_abf,.true.,'lmdamode abf use_abf')
      call assert_logical (use_ost,.false.,'lmdamode abf use_ost')
      call assert_logical (use_meta,.false.,'lmdamode abf use_meta')
      call assert_logical (use_ti,.false.,'lmdamode abf use_ti')
      call assert_logical (use_dlmda,.true.,'lmdamode abf use_dlmda')
      call assert_logical (use_mainlmda,.true.,
     &                     'lmdamode abf use_mainlmda')
c
c     abf allocates only its samples, interval lists and lambda bins
c
      call assert_logical (allocated(lmdaihist),.true.,
     &                     'lmdamode abf allocates lmdaihist')
      call assert_logical (allocated(lmdalhist),.true.,
     &                     'lmdamode abf allocates lmdalhist')
      call assert_logical (allocated(lmdafhist),.true.,
     &                     'lmdamode abf allocates lmdafhist')
      call assert_logical (allocated(lmdallist),.true.,
     &                     'lmdamode abf allocates lmdallist')
      call assert_logical (allocated(lmdaflist),.true.,
     &                     'lmdamode abf allocates lmdaflist')
      call assert_logical (allocated(lmdafmean),.true.,
     &                     'lmdamode abf allocates lmdafmean')
      call assert_logical (allocated(lmdafsum),.true.,
     &                     'lmdamode abf allocates lmdafsum')
      call assert_logical (allocated(lmdafwt),.true.,
     &                     'lmdamode abf allocates lmdafwt')
      call assert_logical (allocated(lmdabmean),.true.,
     &                     'lmdamode abf allocates lmdabmean')
      call assert_logical (allocated(ostghist),.false.,
     &                     'lmdamode abf allocates no ostghist')
      call assert_logical (allocated(osthist),.false.,
     &                     'lmdamode abf allocates no osthist')
      call assert_logical (allocated(osthead),.false.,
     &                     'lmdamode abf allocates no osthead')
      call assert_logical (allocated(osthhist),.false.,
     &                     'lmdamode abf allocates no osthhist')
      call assert_logical (allocated(gkernel),.false.,
     &                     'lmdamode abf allocates no gkernel')
      call assert_logical (allocated(gkernelmax),.false.,
     &                     'lmdamode abf allocates no gkernelmax')
      call assert_logical (allocated(fkernelmean),.false.,
     &                     'lmdamode abf allocates no fkernelmean')
      call assert_logical (allocated(fsamplemean),.false.,
     &                     'lmdamode abf allocates no fsamplemean')
      call final
c
c     ost leaves pinned polarization in absolute single topology
c
      call loadfix_keyadd ('water2','113_water_lmda_ast_epin_l05.key',
     &                     'LAMBDA-MODE ost')
      call assert_logical (use_ost,.true.,'lmdamode ost use_ost')
      call assert_logical (use_pdlmda,.false.,
     &                     'lmdamode ost pinned use_pdlmda')
      call assert_logical (use_epdt,.false.,
     &                     'lmdamode ost pinned use_epdt')
      call assert_logical (use_prst,.true.,
     &                     'lmdamode ost pinned use_prst')
      call final
c
c     ost uses dual topology when polarization follows the main lambda
c
      call loadfix_keyadd ('water2','095_water_lmda_mp05.key',
     &                     'LAMBDA-MODE ost')
      call assert_logical (use_pdlmda,.true.,
     &                     'lmdamode ost mapped use_pdlmda')
      call assert_logical (use_epdt,.true.,
     &                     'lmdamode ost mapped use_epdt')
      call assert_logical (use_prst,.false.,
     &                     'lmdamode ost mapped use_prst')
      call final
c
c     the first lambda derivative alone keeps polarization on one state
c
      call loadfix_keyadd ('water2','095_water_lmda_mp05.key',
     &                     'LAMBDA-DERIV')
      call assert_logical (use_dlmda,.true.,'lmdaderiv use_dlmda')
      call assert_logical (use_d2lmda,.false.,'lmdaderiv use_d2lmda')
      call assert_logical (use_epdt,.false.,'lmdaderiv use_epdt')
      call assert_logical (use_prst,.true.,'lmdaderiv use_prst')
      call final
c
c     second lambda derivatives need dual topology polarization
c
      call loadfix_keyadd ('water2','095_water_lmda_mp05.key',
     &                     'LAMBDA-DERIV2')
      call assert_logical (use_dlmda,.true.,'lmdaderiv2 use_dlmda')
      call assert_logical (use_d2lmda,.true.,'lmdaderiv2 use_d2lmda')
      call assert_logical (use_epdt,.true.,'lmdaderiv2 use_epdt')
      call assert_logical (use_prst,.false.,'lmdaderiv2 use_prst')
      call final
c
c     the staged relative legs choose the polarization path the same way
c
      call loadfix ('water2','142_water_rels_st_l085.key')
      call assert_logical (use_rel,.true.,'rels deriv use_rel')
      call assert_logical (use_epdt,.false.,'rels deriv use_epdt')
      call assert_logical (use_prst,.true.,'rels deriv use_prst')
      call final
      call loadfix ('water2','083_water_rels_ye_l085.key')
      call assert_logical (use_rel,.true.,'rels deriv2 use_rel')
      call assert_logical (use_epdt,.true.,'rels deriv2 use_epdt')
      call assert_logical (use_prst,.false.,'rels deriv2 use_prst')
      call final
c
c     an unknown mode leaves every sampling method off
c
      call loadfix_keyadd ('water2','093_water_lmda_qnt_l05.key',
     &                     'LAMBDA-MODE bogus')
      call assert_logical (use_abf,.false.,'lmdamode bogus use_abf')
      call assert_logical (use_ost,.false.,'lmdamode bogus use_ost')
      call assert_logical (use_meta,.false.,'lmdamode bogus use_meta')
      call assert_logical (use_ti,.false.,'lmdamode bogus use_ti')
      call assert_logical (use_dlmda,.false.,
     &                     'lmdamode bogus use_dlmda')
      call assert_logical (use_lmdacv,.false.,
     &                     'lmdamode convcri gate off by default')
      call final
c
c     a meta mode turns on metadynamics alone
c
      call loadfix_keyadd ('water2','093_water_lmda_qnt_l05.key',
     &                     'LAMBDA-MODE meta')
      call assert_logical (use_meta,.true.,'lmdamode meta use_meta')
      call assert_logical (use_ost,.false.,'lmdamode meta use_ost')
      call final
c
c     the convergence gate reads the deviation then the ratio
c
      call loadfix_keyadd ('water2','093_water_lmda_qnt_l05.key',
     &                     'LAMBDA-CONVCRI 5.0 0.2')
      call assert_logical (use_lmdacv,.true.,
     &                     'lmdamode convcri use_lmdacv')
      call assert_real (lmdacvstd,5.0d0,0.0d0,
     &                  'lmdamode convcri lmdacvstd')
      call assert_real (lmdacvrat,0.2d0,0.0d0,
     &                  'lmdamode convcri lmdacvrat')
      call final
c
c     a bare convergence keyword keeps the default tolerances
c
      call loadfix_keyadd ('water2','093_water_lmda_qnt_l05.key',
     &                     'LAMBDA-CONVCRI')
      call assert_logical (use_lmdacv,.true.,
     &                     'lmdamode bare convcri use_lmdacv')
      call assert_real (lmdacvstd,50.0d0,0.0d0,
     &                  'lmdamode bare convcri lmdacvstd')
      call assert_real (lmdacvrat,0.5d0,0.0d0,
     &                  'lmdamode bare convcri lmdacvrat')
      call final
      call popdir
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_mv  --  mutation lambda-scan cases  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_mv" runs the nine water mutation fixtures; cases
c     001-006 isolate electrostatics at three ele-lambda values with
c     Ewald on and off, while cases 007-009 isolate van der Waals at
c     three vdw-lambda values
c
c
      subroutine test_mutate_mv
      implicit none
c
c
      call test_mutate_fixed ('001_water_ye_m10.key',
     &   '001_water_ye_m10.txt','001_water_ye_m10',
     &   .true.,  .true.,  .false., .true.)
      call test_mutate_fixed ('002_water_ne_m10.key',
     &   '002_water_ne_m10.txt','002_water_ne_m10',
     &   .true.,  .true.,  .false., .false.)
      call test_mutate_fixed ('003_water_ye_m05.key',
     &   '003_water_ye_m05.txt','003_water_ye_m05',
     &   .true.,  .true.,  .false., .true.)
      call test_mutate_fixed ('004_water_ne_m05.key',
     &   '004_water_ne_m05.txt','004_water_ne_m05',
     &   .true.,  .true.,  .false., .false.)
      call test_mutate_fixed ('005_water_ye_m00.key',
     &   '005_water_ye_m00.txt','005_water_ye_m00',
     &   .true.,  .true.,  .false., .true.)
      call test_mutate_fixed ('006_water_ne_m00.key',
     &   '006_water_ne_m00.txt','006_water_ne_m00',
     &   .true.,  .true.,  .false., .false.)
      call test_mutate_fixed ('007_water_v10.key',
     &   '007_water_v10.txt','007_water_v10',
     &   .false., .false., .true.,  .true.)
      call test_mutate_fixed ('008_water_v05.key',
     &   '008_water_v05.txt','008_water_v05',
     &   .false., .false., .true.,  .true.)
      call test_mutate_fixed ('009_water_v00.key',
     &   '009_water_v00.txt','009_water_v00',
     &   .false., .false., .true.,  .true.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_mp  --  electrostatic lambda cases  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_mp" runs the twenty water mutation fixtures that
c     scan the electrostatic lambda values; cases 010-015 keep only the
c     multipole term at three ele-lambda values with Ewald on and off,
c     cases 016-021 keep only the polarization term at three pol-lambda
c     values, and cases 022-029 leave both terms active while varying
c     ele-lambda and pol-lambda together
c
c
      subroutine test_mutate_mp
      implicit none
c
c
      call test_mutate_fixed ('010_water_ye_m10.key',
     &   '010_water_ye_m10.txt','010_water_ye_m10',
     &   .true.,  .false., .false., .true.)
      call test_mutate_fixed ('011_water_ne_m10.key',
     &   '011_water_ne_m10.txt','011_water_ne_m10',
     &   .true.,  .false., .false., .false.)
      call test_mutate_fixed ('012_water_ye_m05.key',
     &   '012_water_ye_m05.txt','012_water_ye_m05',
     &   .true.,  .false., .false., .true.)
      call test_mutate_fixed ('013_water_ne_m05.key',
     &   '013_water_ne_m05.txt','013_water_ne_m05',
     &   .true.,  .false., .false., .false.)
      call test_mutate_fixed ('014_water_ye_m00.key',
     &   '014_water_ye_m00.txt','014_water_ye_m00',
     &   .true.,  .false., .false., .true.)
      call test_mutate_fixed ('015_water_ne_m00.key',
     &   '015_water_ne_m00.txt','015_water_ne_m00',
     &   .true.,  .false., .false., .false.)
      call test_mutate_fixed ('016_water_ye_p10.key',
     &   '016_water_ye_p10.txt','016_water_ye_p10',
     &   .false., .true.,  .false., .true.)
      call test_mutate_fixed ('017_water_ne_p10.key',
     &   '017_water_ne_p10.txt','017_water_ne_p10',
     &   .false., .true.,  .false., .false.)
      call test_mutate_fixed ('018_water_ye_p05.key',
     &   '018_water_ye_p05.txt','018_water_ye_p05',
     &   .false., .true.,  .false., .true.)
      call test_mutate_fixed ('019_water_ne_p05.key',
     &   '019_water_ne_p05.txt','019_water_ne_p05',
     &   .false., .true.,  .false., .false.)
      call test_mutate_fixed ('020_water_ye_p00.key',
     &   '020_water_ye_p00.txt','020_water_ye_p00',
     &   .false., .true.,  .false., .true.)
      call test_mutate_fixed ('021_water_ne_p00.key',
     &   '021_water_ne_p00.txt','021_water_ne_p00',
     &   .false., .true.,  .false., .false.)
      call test_mutate_fixed ('022_water_ye_m10p05.key',
     &   '022_water_ye_m10p05.txt','022_water_ye_m10p05',
     &   .true.,  .true.,  .false., .true.)
      call test_mutate_fixed ('023_water_ne_m10p05.key',
     &   '023_water_ne_m10p05.txt','023_water_ne_m10p05',
     &   .true.,  .true.,  .false., .false.)
      call test_mutate_fixed ('024_water_ye_m05p10.key',
     &   '024_water_ye_m05p10.txt','024_water_ye_m05p10',
     &   .true.,  .true.,  .false., .true.)
      call test_mutate_fixed ('025_water_ne_m05p10.key',
     &   '025_water_ne_m05p10.txt','025_water_ne_m05p10',
     &   .true.,  .true.,  .false., .false.)
      call test_mutate_fixed ('026_water_ye_m05p00.key',
     &   '026_water_ye_m05p00.txt','026_water_ye_m05p00',
     &   .true.,  .true.,  .false., .true.)
      call test_mutate_fixed ('027_water_ne_m05p00.key',
     &   '027_water_ne_m05p00.txt','027_water_ne_m05p00',
     &   .true.,  .true.,  .false., .false.)
      call test_mutate_fixed ('028_water_ye_m00p05.key',
     &   '028_water_ye_m00p05.txt','028_water_ye_m00p05',
     &   .true.,  .true.,  .false., .true.)
      call test_mutate_fixed ('029_water_ne_m00p05.key',
     &   '029_water_ne_m00p05.txt','029_water_ne_m00p05',
     &   .true.,  .true.,  .false., .false.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_ast  --  single topology lambda  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_ast" runs the eighteen absolute single topology water
c     fixtures 030-040, 122 and 126-131, each carrying "lambda-deriv2"
c     (126-131 carry "lambda-deriv", first derivatives only), and drives
c     them through "test_mutate_calc" with the level 4 lambda derivative
c     checks enabled; cases 030-035 keep only the
c     multipole term at three ele-lambda values with Ewald on and off;
c     cases 036-038 keep only the van der Waals term at three vdw-lambda
c     values, and cases 039-040 leave the multipole and polarization
c     terms active with Ewald on and off; case 122 leaves all three
c     nonbonded terms active and annihilates van der Waals interactions;
c     cases 126-131 leave all three nonbonded terms active at matched
c     vdw-lambda, ele-lambda and pol-lambda values 1.0, 0.5 and 0.0 with
c     Ewald on and off; the no-Ewald cases take the van der Waals list
c     in place of the full pairwise neighbor list
c
c
      subroutine test_mutate_ast
      implicit none
c
c
      call test_mutate_calc ('water2','030_water_ast_ye_m10.key',
     &   '030_water_ast_ye_m10.txt','030_water_ast_ye_m10',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2','031_water_ast_ne_m10.key',
     &   '031_water_ast_ne_m10.txt','031_water_ast_ne_m10',
     &   .true.,  .false., .false., .false., .true.)
      call test_mutate_calc ('water2','032_water_ast_ye_m05.key',
     &   '032_water_ast_ye_m05.txt','032_water_ast_ye_m05',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2','033_water_ast_ne_m05.key',
     &   '033_water_ast_ne_m05.txt','033_water_ast_ne_m05',
     &   .true.,  .false., .false., .false., .true.)
      call test_mutate_calc ('water2','034_water_ast_ye_m00.key',
     &   '034_water_ast_ye_m00.txt','034_water_ast_ye_m00',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2','035_water_ast_ne_m00.key',
     &   '035_water_ast_ne_m00.txt','035_water_ast_ne_m00',
     &   .true.,  .false., .false., .false., .true.)
      call test_mutate_calc ('water2','036_water_ast_v10.key',
     &   '036_water_ast_v10.txt','036_water_ast_v10',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','037_water_ast_v05.key',
     &   '037_water_ast_v05.txt','037_water_ast_v05',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','038_water_ast_v00.key',
     &   '038_water_ast_v00.txt','038_water_ast_v00',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','039_water_ast_ye_mp05.key',
     &   '039_water_ast_ye_mp05.txt','039_water_ast_ye_mp05',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','040_water_ast_ne_mp05.key',
     &   '040_water_ast_ne_mp05.txt','040_water_ast_ne_mp05',
     &   .true.,  .true.,  .false., .false., .true.)
      call test_mutate_calc ('water2',
     &   '122_water_ast_v05_annihilate.key',
     &   '122_water_ast_v05_annihilate.txt',
     &   '122_water_ast_v05_annihilate',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','126_water_ast_ye_l10.key',
     &   '126_water_ast_ye_l10.txt','126_water_ast_ye_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','127_water_ast_ne_l10.key',
     &   '127_water_ast_ne_l10.txt','127_water_ast_ne_l10',
     &   .true.,  .true.,  .true.,  .false., .true.)
      call test_mutate_calc ('water2','128_water_ast_ye_l05.key',
     &   '128_water_ast_ye_l05.txt','128_water_ast_ye_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','129_water_ast_ne_l05.key',
     &   '129_water_ast_ne_l05.txt','129_water_ast_ne_l05',
     &   .true.,  .true.,  .true.,  .false., .true.)
      call test_mutate_calc ('water2','130_water_ast_ye_l00.key',
     &   '130_water_ast_ye_l00.txt','130_water_ast_ye_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','131_water_ast_ne_l00.key',
     &   '131_water_ast_ne_l00.txt','131_water_ast_ne_l00',
     &   .true.,  .true.,  .true.,  .false., .true.)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_mutate_adt  --  abs dual topo lambda  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_mutate_adt" runs the eight absolute polarization dual
c     topology water fixtures 041-048, each carrying the
c     "lambda-deriv2" keyword and the POL-DUALTOPO keyword, and drives
c     them through "test_mutate_calc" with the level 4 lambda derivative
c     checks enabled; cases 041-046 keep only the polarization term at
c     three pol-lambda values, and cases 047-048 also keep the multipole
c     term, on its single topology path, with Ewald on and off; the
c     no-Ewald cases take the van der Waals list in place of the full
c     pairwise neighbor list
c
c
      subroutine test_mutate_adt
      implicit none
c
c
      call test_mutate_calc ('water2','041_water_adt_ye_p10.key',
     &   '041_water_adt_ye_p10.txt','041_water_adt_ye_p10',
     &   .false., .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','042_water_adt_ne_p10.key',
     &   '042_water_adt_ne_p10.txt','042_water_adt_ne_p10',
     &   .false., .true.,  .false., .false., .true.)
      call test_mutate_calc ('water2','043_water_adt_ye_p05.key',
     &   '043_water_adt_ye_p05.txt','043_water_adt_ye_p05',
     &   .false., .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','044_water_adt_ne_p05.key',
     &   '044_water_adt_ne_p05.txt','044_water_adt_ne_p05',
     &   .false., .true.,  .false., .false., .true.)
      call test_mutate_calc ('water2','045_water_adt_ye_p00.key',
     &   '045_water_adt_ye_p00.txt','045_water_adt_ye_p00',
     &   .false., .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','046_water_adt_ne_p00.key',
     &   '046_water_adt_ne_p00.txt','046_water_adt_ne_p00',
     &   .false., .true.,  .false., .false., .true.)
      call test_mutate_calc ('water2','047_water_adt_ye_mp05.key',
     &   '047_water_adt_ye_mp05.txt','047_water_adt_ye_mp05',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','048_water_adt_ne_mp05.key',
     &   '048_water_adt_ne_mp05.txt','048_water_adt_ne_mp05',
     &   .true.,  .true.,  .false., .false., .true.)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_mutate_qnt  --  quintic lambda map  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_mutate_qnt" runs the six water fixtures 049-054 that map the
c     main lambda to the electrostatics, polarization and van der Waals
c     sub-lambdas with the quintic "qnt" scheme; each carries the "ost"
c     keyword and drives "test_mutate_calc" with the level 4 lambda
c     derivative checks enabled; cases 049-051 use single topology and
c     052-054 use polarization dual topology with single topology
c     multipoles and van der Waals switched off, each at main lambda
c     values 1.0, 0.5 and 0.0; all fixtures use Ewald and support a
c     pairwise neighbor list
c
c
      subroutine test_mutate_qnt
      implicit none
c
c
      call test_mutate_calc ('water2','049_water_qnt_ast_l10.key',
     &   '049_water_qnt_ast_l10.txt','049_water_qnt_ast_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','050_water_qnt_ast_l05.key',
     &   '050_water_qnt_ast_l05.txt','050_water_qnt_ast_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','051_water_qnt_ast_l00.key',
     &   '051_water_qnt_ast_l00.txt','051_water_qnt_ast_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','052_water_qnt_adt_l10.key',
     &   '052_water_qnt_adt_l10.txt','052_water_qnt_adt_l10',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','053_water_qnt_adt_l05.key',
     &   '053_water_qnt_adt_l05.txt','053_water_qnt_adt_l05',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','054_water_qnt_adt_l00.key',
     &   '054_water_qnt_adt_l00.txt','054_water_qnt_adt_l00',
     &   .true.,  .true.,  .false., .true.,  .true.)
      return
      end
c
c
c     ######################################################
c     ##                                                  ##
c     ##  subroutine test_mutate_exp  --  exp lambda map  ##
c     ##                                                  ##
c     ######################################################
c
c
c     "test_mutate_exp" runs the six water fixtures 055-060 that map the
c     main lambda to the electrostatics, polarization and van der Waals
c     sub-lambdas with the exponential "exp" scheme; each carries the
c     "ost" keyword and drives "test_mutate_calc" with the level 4
c     lambda derivative checks enabled; cases 055-057 use single
c     topology and 058-060 use polarization dual topology with single
c     topology multipoles and van der Waals switched off, each at main
c     lambda values 1.0, 0.5 and 0.0; all fixtures use Ewald and
c     support a pairwise neighbor list
c
c
      subroutine test_mutate_exp
      implicit none
c
c
      call test_mutate_calc ('water2','055_water_exp_ast_l10.key',
     &   '055_water_exp_ast_l10.txt','055_water_exp_ast_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','056_water_exp_ast_l05.key',
     &   '056_water_exp_ast_l05.txt','056_water_exp_ast_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','057_water_exp_ast_l00.key',
     &   '057_water_exp_ast_l00.txt','057_water_exp_ast_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','058_water_exp_adt_l10.key',
     &   '058_water_exp_adt_l10.txt','058_water_exp_adt_l10',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','059_water_exp_adt_l05.key',
     &   '059_water_exp_adt_l05.txt','059_water_exp_adt_l05',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','060_water_exp_adt_l00.key',
     &   '060_water_exp_adt_l00.txt','060_water_exp_adt_l00',
     &   .true.,  .true.,  .false., .true.,  .true.)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_mutate_inv  --  inverse lambda map  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_mutate_inv" runs the six water fixtures 061-066 that map the
c     main lambda to the electrostatics, polarization and van der Waals
c     sub-lambdas with the inverse "inv" scheme; each carries the "ost"
c     keyword and drives "test_mutate_calc" with the level 4 lambda
c     derivative checks enabled; cases 061-063 use single topology and
c     064-066 use polarization dual topology with single topology
c     multipoles and van der Waals switched off, each at main lambda
c     values 1.0, 0.5 and 0.0; all fixtures use Ewald and support a
c     pairwise neighbor list
c
c
      subroutine test_mutate_inv
      implicit none
c
c
      call test_mutate_calc ('water2','061_water_inv_ast_l10.key',
     &   '061_water_inv_ast_l10.txt','061_water_inv_ast_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','062_water_inv_ast_l05.key',
     &   '062_water_inv_ast_l05.txt','062_water_inv_ast_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','063_water_inv_ast_l00.key',
     &   '063_water_inv_ast_l00.txt','063_water_inv_ast_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','064_water_inv_adt_l10.key',
     &   '064_water_inv_adt_l10.txt','064_water_inv_adt_l10',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','065_water_inv_adt_l05.key',
     &   '065_water_inv_adt_l05.txt','065_water_inv_adt_l05',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','066_water_inv_adt_l00.key',
     &   '066_water_inv_adt_l00.txt','066_water_inv_adt_l00',
     &   .true.,  .true.,  .false., .true.,  .true.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_exf  --  applied external field  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_exf" runs the thirteen water fixtures 067-073,
c     123-125 and 132-134 that apply an external electric
c     field to a mutated system, each carrying "lambda-deriv2" (132-134
c     carry "lambda-deriv") so the level 4 checks are enabled;
c     cases 067-069 keep only the multipole term under single topology
c     at ele-lambda values 1.0, 0.5 and 0.0; cases 070-072 keep only the
c     polarization term under absolute dual topology at pol-lambda
c     values 1.0, 0.5 and 0.0, since the
c     induced dipoles respond to the applied field through the direct
c     field; case 073 leaves the multipole and polarization terms active
c     together under absolute polarization dual topology with single
c     topology multipoles; cases 123-125 leave all three nonbonded terms
c     active under the same topology at matched ele-lambda and
c     pol-lambda values 1.0, 0.5 and 0.0, so the unscaled van der Waals
c     term is carried alongside the field-driven multipole and
c     polarization terms; cases 132-134 repeat that all-term case under
c     single topology at matched vdw-lambda, ele-lambda and pol-lambda
c     values 1.0, 0.5 and 0.0; the dual topology cases use an exponent
c     of two, since with the default exponent of one the dual topology
c     weighting of the external field term cannot be distinguished from
c     a linear scaling; all fixtures use Ewald and support a pairwise
c     neighbor list
c
c
      subroutine test_mutate_exf
      implicit none
c
c
      call test_mutate_calc ('water2','067_water_exf_ast_m10.key',
     &   '067_water_exf_ast_m10.txt','067_water_exf_ast_m10',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2','068_water_exf_ast_m05.key',
     &   '068_water_exf_ast_m05.txt','068_water_exf_ast_m05',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2','069_water_exf_ast_m00.key',
     &   '069_water_exf_ast_m00.txt','069_water_exf_ast_m00',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2','070_water_exf_adt_p10.key',
     &   '070_water_exf_adt_p10.txt','070_water_exf_adt_p10',
     &   .false., .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','071_water_exf_adt_p05.key',
     &   '071_water_exf_adt_p05.txt','071_water_exf_adt_p05',
     &   .false., .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','072_water_exf_adt_p00.key',
     &   '072_water_exf_adt_p00.txt','072_water_exf_adt_p00',
     &   .false., .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','073_water_exf_adt_mp05.key',
     &   '073_water_exf_adt_mp05.txt','073_water_exf_adt_mp05',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','123_water_exf_adt_l10.key',
     &   '123_water_exf_adt_l10.txt','123_water_exf_adt_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','124_water_exf_adt_l05.key',
     &   '124_water_exf_adt_l05.txt','124_water_exf_adt_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','125_water_exf_adt_l00.key',
     &   '125_water_exf_adt_l00.txt','125_water_exf_adt_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','132_water_exf_ast_l10.key',
     &   '132_water_exf_ast_l10.txt','132_water_exf_ast_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','133_water_exf_ast_l05.key',
     &   '133_water_exf_ast_l05.txt','133_water_exf_ast_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','134_water_exf_ast_l00.key',
     &   '134_water_exf_ast_l00.txt','134_water_exf_ast_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_emplar  --  mpole plus polar dt  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_emplar" runs the six water fixtures 074-079 that
c     keep the multipole and polarization terms active together at
c     matched ele-lambda and pol-lambda values, each carrying the
c     "lambda-deriv2" keyword and the POL-DUALTOPO keyword, and drives
c     them through "test_mutate_calc" with the level 4 lambda derivative
c     checks enabled; the multipoles use single topology, and each case
c     sits at ele-/pol-lambda values 1.0, 0.5 and 0.0 with Ewald on and
c     off; the polarization term uses an interpolation exponent of
c     three; the no-Ewald cases take the van der Waals list in place of
c     the full pairwise neighbor list
c
c
      subroutine test_mutate_emplar
      implicit none
c
c
      call test_mutate_calc ('water2','074_water_adt_ye_l10.key',
     &   '074_water_adt_ye_l10.txt','074_water_adt_ye_l10',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','075_water_adt_ne_l10.key',
     &   '075_water_adt_ne_l10.txt','075_water_adt_ne_l10',
     &   .true.,  .true.,  .false., .false., .true.)
      call test_mutate_calc ('water2','076_water_adt_ye_l05.key',
     &   '076_water_adt_ye_l05.txt','076_water_adt_ye_l05',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','077_water_adt_ne_l05.key',
     &   '077_water_adt_ne_l05.txt','077_water_adt_ne_l05',
     &   .true.,  .true.,  .false., .false., .true.)
      call test_mutate_calc ('water2','078_water_adt_ye_l00.key',
     &   '078_water_adt_ye_l00.txt','078_water_adt_ye_l00',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','079_water_adt_ne_l00.key',
     &   '079_water_adt_ne_l00.txt','079_water_adt_ne_l00',
     &   .true.,  .true.,  .false., .false., .true.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_qntrng  --  narrowed quintic range  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_qntrng" runs the two water fixtures 080-081 that
c     narrow the quintic sub-lambda windows to 0.1-0.9 with the
c     "ele-lmda-range", "pol-lmda-range" and "vdw-lmda-range" keywords,
c     then sample the main lambda at the 1.0 and 0.0 endpoints which
c     now sit outside every window; there the quintic taper is on its
c     flat plateau, so each sub-lambda is pinned fully coupled at 1.0
c     and fully decoupled at 0.0 while every first and second lambda
c     derivative vanishes, which the level 4 checks confirm; both use
c     polarization dual topology with single topology multipoles and
c     van der Waals switched off, and both use Ewald and support a
c     pairwise neighbor list
c
c
      subroutine test_mutate_qntrng
      implicit none
c
c
      call test_mutate_calc ('water2','080_water_qnt_adt_l10.key',
     &   '080_water_qnt_adt_l10.txt','080_water_qnt_adt_l10',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2','081_water_qnt_adt_l00.key',
     &   '081_water_qnt_adt_l00.txt','081_water_qnt_adt_l00',
     &   .true.,  .true.,  .false., .true.,  .true.)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_mutate_rels  --  staged rel dual topo  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_mutate_rels" runs the twelve water fixtures 082-088, 111-112
c     and 142-144 that drive the staged relative free energy schedule,
c     each of them
c     naming the one leg it walks, so ligand 2 is discharged on the LIG2
c     leg, van der Waals morphs between the ligands on the VDWM leg, and
c     ligand 1 is charged on the LIG1 leg; the cases sit one per regime,
c     at main lambda values 1.0 and 0.0 where a leg is flat and only the
c     coupled endpoint is built, 0.85 and 0.15 inside the two mixing
c     legs, and 0.5 in the middle of the morph window where both ligands
c     are annihilated and every electrostatic lambda derivative vanishes
c
c     the leg boundaries at 0.7 and 0.3 are each run twice, once from
c     either side, since the quintic taper is flat at both ends of every
c     window and leaves the boundary state derivative free; 086 and 111
c     are the same state reached from the LIG2 and VDWM legs, and 084
c     and 112 the same state reached from the VDWM and LIG1 legs, so
c     each pair shares one set of reference values
c
c     the first nine carry the "lambda-deriv2" keyword, so polarization
c     takes the dual topology path between the annihilated endpoints;
c     142 and 143 repeat 083 and 117 with the "lambda-deriv" keyword, so
c     polarization takes the single topology path and only the first
c     lambda derivative is checked; 144 drops the "lambda" keyword from
c     082, so REL-STAGE must default the main lambda to one and match
c     the 082 reference; all run the level 4 checks
c
c
      subroutine test_mutate_rels
      implicit none
c
c
      call test_mutate_calc ('water2','082_water_rels_ye_l100.key',
     &   '082_water_rels_ye_l100.txt','082_water_rels_ye_l100',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','083_water_rels_ye_l085.key',
     &   '083_water_rels_ye_l085.txt','083_water_rels_ye_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','084_water_rels_ye_l070.key',
     &   '084_water_rels_ye_l070.txt','084_water_rels_ye_l070',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','112_water_rels_ye_lig1_l070.key',
     &   '112_water_rels_ye_lig1_l070.txt',
     &   '112_water_rels_ye_lig1_l070',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','085_water_rels_ye_l050.key',
     &   '085_water_rels_ye_l050.txt','085_water_rels_ye_l050',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','086_water_rels_ye_l030.key',
     &   '086_water_rels_ye_l030.txt','086_water_rels_ye_l030',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','111_water_rels_ye_vdwm_l030.key',
     &   '111_water_rels_ye_vdwm_l030.txt',
     &   '111_water_rels_ye_vdwm_l030',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','087_water_rels_ye_l015.key',
     &   '087_water_rels_ye_l015.txt','087_water_rels_ye_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','088_water_rels_ye_l000.key',
     &   '088_water_rels_ye_l000.txt','088_water_rels_ye_l000',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','142_water_rels_st_l085.key',
     &   '142_water_rels_st_l085.txt','142_water_rels_st_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '143_water_rels_st_lig2_exp_l030.key',
     &   '143_water_rels_st_lig2_exp_l030.txt',
     &   '143_water_rels_st_lig2_exp_l030',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','144_water_rels_nolmda.key',
     &   '082_water_rels_ye_l100.txt','144_water_rels_nolmda',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_lmdafix  --  main lambda fixtures  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_lmdafix" runs the eight water fixtures 089-096 that
c     drive the sublambdas from the "lambda" keyword at a fixed lambda
c     value; no fixture carries a lambda derivative keyword, so the
c     level 4 checks stay off and only the energy, gradient, virial and
c     named components are verified; cases 089 and 090, 091 and 092, and
c     095 and 096 are pairs that must agree, respectively matching the
c     linear map against explicit sublambdas, the fully coupled endpoint
c     against a fixture with no lambda at all, and two named maps
c     against the same state set by explicit sublambdas; case 093 maps
c     only electrostatics while 094 maps only van der Waals, each
c     leaving the unnamed terms fully coupled; all fixtures use Ewald
c     and support a neighbor list
c
c
      subroutine test_mutate_lmdafix
      implicit none
c
c
      call test_mutate_calc ('water2','089_water_lmda_ast_l05.key',
     &   '089_water_lmda_ast_l05.txt','089_water_lmda_ast_l05',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','090_water_lmda_ast_e05.key',
     &   '090_water_lmda_ast_e05.txt','090_water_lmda_ast_e05',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','091_water_lmda_ast_l10.key',
     &   '091_water_lmda_ast_l10.txt','091_water_lmda_ast_l10',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','092_water_lmda_ast_none.key',
     &   '092_water_lmda_ast_none.txt','092_water_lmda_ast_none',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','093_water_lmda_qnt_l05.key',
     &   '093_water_lmda_qnt_l05.txt','093_water_lmda_qnt_l05',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','094_water_lmda_vexp_l05.key',
     &   '094_water_lmda_vexp_l05.txt','094_water_lmda_vexp_l05',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','095_water_lmda_mp05.key',
     &   '095_water_lmda_mp05.txt','095_water_lmda_mp05',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','096_water_lmda_mp05_expl.key',
     &   '096_water_lmda_mp05_expl.txt','096_water_lmda_mp05_expl',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_lmdadrv  --  driven sublambda sets  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_lmdadrv" runs the fourteen water fixtures 097-110
c     that name each combination of the electrostatic, polarization and
c     van der Waals maps at a main lambda of 0.6, so every fixture
c     drives one subset of the sublambdas on the identity map and holds
c     the rest fully coupled at one; all three nonbonded terms stay
c     active throughout, so an undriven term is present in the energy
c     rather than switched off; cases 097-103 carry no "lambda-deriv2"
c     keyword while 104-110 repeat them with it, and the two halves
c     share their energy, gradient and virial values, which holds the
c     plain and the lambda derivative energy routines to the same
c     result; the level 4 checks run only for the derivative half
c
c
      subroutine test_mutate_lmdadrv
      implicit none
c
c
      call test_mutate_calc ('water2','097_water_lmda_e_l06.key',
     &   '097_water_lmda_e_l06.txt','097_water_lmda_e_l06',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','098_water_lmda_p_l06.key',
     &   '098_water_lmda_p_l06.txt','098_water_lmda_p_l06',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','099_water_lmda_v_l06.key',
     &   '099_water_lmda_v_l06.txt','099_water_lmda_v_l06',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','100_water_lmda_ep_l06.key',
     &   '100_water_lmda_ep_l06.txt','100_water_lmda_ep_l06',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','101_water_lmda_ev_l06.key',
     &   '101_water_lmda_ev_l06.txt','101_water_lmda_ev_l06',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','102_water_lmda_pv_l06.key',
     &   '102_water_lmda_pv_l06.txt','102_water_lmda_pv_l06',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','103_water_lmda_epv_l06.key',
     &   '103_water_lmda_epv_l06.txt','103_water_lmda_epv_l06',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','104_water_dlmda_e_l06.key',
     &   '104_water_dlmda_e_l06.txt','104_water_dlmda_e_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','105_water_dlmda_p_l06.key',
     &   '105_water_dlmda_p_l06.txt','105_water_dlmda_p_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','106_water_dlmda_v_l06.key',
     &   '106_water_dlmda_v_l06.txt','106_water_dlmda_v_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','107_water_dlmda_ep_l06.key',
     &   '107_water_dlmda_ep_l06.txt','107_water_dlmda_ep_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','108_water_dlmda_ev_l06.key',
     &   '108_water_dlmda_ev_l06.txt','108_water_dlmda_ev_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','109_water_dlmda_pv_l06.key',
     &   '109_water_dlmda_pv_l06.txt','109_water_dlmda_pv_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','110_water_dlmda_epv_l06.key',
     &   '110_water_dlmda_epv_l06.txt','110_water_dlmda_epv_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_lmdapin  --  pinned sublambda legs  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_lmdapin" runs the three water fixtures 113, 114 and
c     115 that hold one term at a fixed coupling state while the main
c     lambda morphs another, the way a leg of a two simulation free
c     energy split is set up; the "epin" fixtures pin electrostatics and
c     polarization decoupled by their own keywords and drive van der
c     Waals from the "lambda" keyword, while the "vpin" fixtures pin
c     van der Waals decoupled and drive the other two
c
c     the fixtures walk one topology and one map form each, 113 and
c     114 absolute single topology on the exponential map at a main
c     lambda of 0.5, and 115 absolute polarization dual topology on the
c     quintic map at 0.6; 114 carries POL-DUALTOPO even though
c     the rest of that pair is single topology, since "epolar4"
c     supplies the polarization lambda derivative only through dual
c     topology
c
c     a pinned sublambda is held at its own keyword value and leaves the
c     chain rule, so every fixture names the "lambda-deriv2" keyword and
c     runs the level 4 checks, where the pinned terms report exact zeros
c     and the driven ones carry the whole derivative; all three
c     nonbonded terms stay active, so a pinned term is still present in
c     the energy rather than switched off, and all three fixtures use
c     Ewald and support a neighbor list
c
c
      subroutine test_mutate_lmdapin
      implicit none
c
c
      call test_mutate_calc ('water2','113_water_lmda_ast_epin_l05.key',
     &   '113_water_lmda_ast_epin_l05.txt',
     &   '113_water_lmda_ast_epin_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','114_water_lmda_ast_vpin_l05.key',
     &   '114_water_lmda_ast_vpin_l05.txt',
     &   '114_water_lmda_ast_vpin_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','115_water_lmda_adt_vpin_l06.key',
     &   '115_water_lmda_adt_vpin_l06.txt',
     &   '115_water_lmda_adt_vpin_l06',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_relsmap  --  staged leg map forms  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_relsmap" runs the six water fixtures 116-121 that
c     drive a staged relative leg with a map form and a dual topology
c     exponent that the staged schedule once refused, every leg now
c     walking the map named for the one term it drives and honoring the
c     exponent of that term as any other relative leg does
c
c     116 to 118 name a map other than the quintic, taking the VDWM leg
c     on the exponential, the LIG2 leg on the exponential through the
c     complement that discharges ligand 2, and the LIG1 leg on the
c     inverse power; the exponential and inverse power maps carry no
c     window, so these three walk the whole main lambda range rather
c     than a slice of it and are each a run of their own
c
c     119 to 121 exercise the dual topology exponents, 119 and 120 on
c     the quintic windows of 085 and 083 and 121 on the inverse power,
c     so each is the state of an existing fixture reached with a
c     different endpoint weight; the exponent is placed on the term the
c     leg drives, since a ligand leg pins the van der Waals endpoint and
c     the VDWM leg holds both electrostatic endpoints at the same
c     decoupled state, leaving the other exponents with nothing to scale
c
c     every fixture names the "lambda-deriv2" keyword and runs the level
c     4 checks, all three nonbonded terms stay active, and all six use
c     Ewald and support a neighbor list
c
c
      subroutine test_mutate_relsmap
      implicit none
c
c
      call test_mutate_calc ('water2',
     &   '116_water_rels_ye_vdwm_exp_l050.key',
     &   '116_water_rels_ye_vdwm_exp_l050.txt',
     &   '116_water_rels_ye_vdwm_exp_l050',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '117_water_rels_ye_lig2_exp_l030.key',
     &   '117_water_rels_ye_lig2_exp_l030.txt',
     &   '117_water_rels_ye_lig2_exp_l030',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '118_water_rels_ye_lig1_inv_l070.key',
     &   '118_water_rels_ye_lig1_inv_l070.txt',
     &   '118_water_rels_ye_lig1_inv_l070',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '119_water_rels_ye_vdwm_vx3_l050.key',
     &   '119_water_rels_ye_vdwm_vx3_l050.txt',
     &   '119_water_rels_ye_vdwm_vx3_l050',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '120_water_rels_ye_lig1_ex3_l085.key',
     &   '120_water_rels_ye_lig1_ex3_l085.txt',
     &   '120_water_rels_ye_lig1_ex3_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '121_water_rels_ye_lig2_ix2_l015.key',
     &   '121_water_rels_ye_lig2_ix2_l015.txt',
     &   '121_water_rels_ye_lig2_ix2_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_relstg  --  several staged legs  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_relstg" runs the twelve water fixtures 189-200 that
c     declare the lambda range of each staged relative leg on the
c     "rel-stage" keyword, so one main lambda walks several legs; the
c     082-088 set is that same schedule taken one leg at a time, with
c     ligand 2 discharged over 0.0 to 0.3, van der Waals morphed over
c     0.3 to 0.7 and ligand 1 charged over 0.7 to 1.0, so every case
c     here is held to the reference of the single leg fixture that sits
c     at the same state and no reference of its own is needed
c
c     189 to 195 declare all three legs and repeat 082 to 088 at main
c     lambda values 1.0, 0.85, 0.7, 0.5, 0.3, 0.15 and 0.0, where 0.7
c     and 0.3 are the junctions between legs; 196 repeats 190 with the
c     "lambda-deriv" keyword against 142; 197 and 198 declare only the
c     VDWM and LIG1 legs, 198 placing the main lambda below both so the
c     lower end state of the VDWM leg is held with a flat slope; 199
c     shortens the LIG2 leg to leave a gap and sits inside it, where
c     the end state of the LIG2 leg is held; 200 declares the VDWM leg
c     alone with its bounds reversed, which are swapped on input
c
c
      subroutine test_mutate_relstg
      implicit none
c
c
      call test_mutate_calc ('water2','189_water_rels3_l100.key',
     &   '082_water_rels_ye_l100.txt','189_water_rels3_l100',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','190_water_rels3_l085.key',
     &   '083_water_rels_ye_l085.txt','190_water_rels3_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','191_water_rels3_l070.key',
     &   '084_water_rels_ye_l070.txt','191_water_rels3_l070',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','192_water_rels3_l050.key',
     &   '085_water_rels_ye_l050.txt','192_water_rels3_l050',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','193_water_rels3_l030.key',
     &   '086_water_rels_ye_l030.txt','193_water_rels3_l030',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','194_water_rels3_l015.key',
     &   '087_water_rels_ye_l015.txt','194_water_rels3_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','195_water_rels3_l000.key',
     &   '088_water_rels_ye_l000.txt','195_water_rels3_l000',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','196_water_rels3_st_l085.key',
     &   '142_water_rels_st_l085.txt','196_water_rels3_st_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','197_water_rels2_l085.key',
     &   '083_water_rels_ye_l085.txt','197_water_rels2_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','198_water_rels2_l015.key',
     &   '111_water_rels_ye_vdwm_l030.txt','198_water_rels2_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','199_water_rels3_gap_l025.key',
     &   '086_water_rels_ye_l030.txt','199_water_rels3_gap_l025',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','200_water_rels1_flip_l050.key',
     &   '085_water_rels_ye_l050.txt','200_water_rels1_flip_l050',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
c
c     the neural network legs hold the ligand 2 and ligand 1 end
c     states, which only Tinker9 adds neural network terms to, so the
c     energy, gradient and virial are those of the three leg schedule
c     at its ends, with no lambda derivative from the ligand terms
c
      call test_mutate_calc ('water2','282_water_rels5_nn2_l005.key',
     &   '088_water_rels_ye_l000.txt','282_water_rels5_nn2_l005',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      call test_mutate_calc ('water2','283_water_rels5_nn1_l095.key',
     &   '082_water_rels_ye_l100.txt','283_water_rels5_nn1_l095',
     &   .true.,  .true.,  .true.,  .true.,  .false.)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_mutate_stgscale  --  staged leg rescale  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_mutate_stgscale" runs the water fixture 201, which walks
c     the LIG2 leg of 117 on the same exponential map but over the main
c     lambda range 0.0 to 0.5, at a main lambda of 0.15; the map is
c     taken on the local coordinate of the leg, so this is the state of
c     117 at its main lambda of 0.3 with the leg compressed to half the
c     width; the energy, gradient and virial must match the reference
c     of 117, while the first lambda derivatives are twice and the
c     second four times those of 117
c
c
      subroutine test_mutate_stgscale
      use atoms
      use dlmda
      use energi
      use virial
      implicit none
      integer i,j,nat,natl
      real*8 e,ref_e,ref_ei
      real*8 eps_e,eps_g,eps_v,eps_l
      real*8 refv(3,3)
      real*8 ref_dedl(4),ref_d2edl2(4),ref_dvdl(3,3)
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: refg(:,:)
      real*8, allocatable :: ref_lg(:,:)
      logical skiptest
      character*240 rpath
      character*40 pre
c
c
      pre = 'test_201_water_rels1_lig2_exp_l015'
      if (skiptest(trim(pre),'mutate',2))  return
c
c     set up the compressed leg and read the reference of the full one
c
      call pushdir ('file/mutate')
      call loadfix ('water2','201_water_rels1_lig2_exp_l015.key')
      allocate (derivs(3,n))
      allocate (refg(3,n))
      allocate (ref_lg(3,n))
      call refpath ('mutate','117_water_rels_ye_lig2_exp_l030.txt',
     &              rpath)
      call load_ref (rpath,n,ref_e,ref_ei,refv,refg,nat)
      call load_lmdaref (rpath,n,ref_dedl,ref_d2edl2,ref_lg,
     &                   ref_dvdl,natl)
      eps_e = 1.0d-4
      eps_g = 1.0d-4
      eps_v = 1.0d-3
      eps_l = 1.0d-4
c
c     a leg of half the width doubles the slope of its local coordinate
c
      do i = 1, 4
         ref_dedl(i) = 2.0d0 * ref_dedl(i)
         ref_d2edl2(i) = 4.0d0 * ref_d2edl2(i)
      end do
      do i = 1, n
         do j = 1, 3
            ref_lg(j,i) = 2.0d0 * ref_lg(j,i)
         end do
      end do
      do i = 1, 3
         do j = 1, 3
            ref_dvdl(j,i) = 2.0d0 * ref_dvdl(j,i)
         end do
      end do
c
c     the state matches the full leg and the lambda derivatives scale
c
      call gradient (e,derivs)
      call assert_real (esum,ref_e,eps_e,trim(pre)//' energy')
      call assert_grad (derivs,refg,n,eps_g,trim(pre)//' grad')
      call assert_grad (vir,refv,3,eps_v,trim(pre)//' virial')
      call assert_real (dedl,ref_dedl(1),2.0d0*eps_l,
     &                  trim(pre)//' dE/dL')
      call assert_real (devdl,ref_dedl(2),2.0d0*eps_l,
     &                  trim(pre)//' dEV/dL')
      call assert_real (demdl,ref_dedl(3),2.0d0*eps_l,
     &                  trim(pre)//' dEM/dL')
      call assert_real (depdl,ref_dedl(4),2.0d0*eps_l,
     &                  trim(pre)//' dEP/dL')
      call assert_real (d2edl2,ref_d2edl2(1),4.0d0*eps_l,
     &                  trim(pre)//' d2E/dL2')
      call assert_real (d2evdl2,ref_d2edl2(2),4.0d0*eps_l,
     &                  trim(pre)//' d2EV/dL2')
      call assert_real (d2emdl2,ref_d2edl2(3),4.0d0*eps_l,
     &                  trim(pre)//' d2EM/dL2')
      call assert_real (d2epdl2,ref_d2edl2(4),4.0d0*eps_l,
     &                  trim(pre)//' d2EP/dL2')
      call assert_grad (dfsumdl,ref_lg,n,2.0d0*eps_g,
     &                  trim(pre)//' lgrad')
      call assert_grad (dvirdl,ref_dvdl,3,2.0d0*eps_v,
     &                  trim(pre)//' dV/dL')
c
c     clean up
c
      deallocate (derivs)
      deallocate (refg)
      deallocate (ref_lg)
      call popdir
      call final
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_apm  --  asymmetric power map legs  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_apm" runs the four water fixtures 135-138 that map
c     the main lambda onto a sublambda with the asymmetric power "apm"
c     scheme, whose shape is compiled into "mutate_dlmda" rather than
c     read from the keyfile, so a fixture names the map and nothing
c     else; each carries the "lambda-deriv" keyword and drives
c     "test_mutate_calc" with the level 4 lambda derivative checks
c     enabled, which is where the map earns its keep, since its chain
c     rule factor is neither the unit slope of the linear map nor the
c     vanishing endpoint slope of the quintic taper
c
c     the fixtures pin one set of terms and drive the rest the way the
c     113-115 set does; 135 copies 113, pinning electrostatics and
c     polarization decoupled by their own keywords and driving van der
c     Waals across the map at a main lambda of 0.5, while 136-138 copy
c     114, pinning van der Waals decoupled and driving electrostatics
c     and polarization at main lambda values of 0.0, 0.5 and 1.0; the
c     three walk the whole interval, so they cover both endpoints of
c     the map, where the slope ratio it normalizes to is defined, as
c     well as the interior; 136-138 carry POL-DUALTOPO for the same
c     reason 114 does, "epolar4" supplying the polarization lambda
c     derivative only through dual topology
c
c     all four use Ewald and support a pairwise neighbor list, and all
c     three nonbonded terms stay active, so a pinned term is still
c     present in the energy rather than switched off
c
c
      subroutine test_mutate_apm
      implicit none
c
c
      call test_mutate_calc ('water2','135_water_apm_ast_vpin_l05.key',
     &   '135_water_apm_ast_vpin_l05.txt',
     &   '135_water_apm_ast_vpin_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','136_water_apm_ast_epin_l00.key',
     &   '136_water_apm_ast_epin_l00.txt',
     &   '136_water_apm_ast_epin_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','137_water_apm_ast_epin_l05.key',
     &   '137_water_apm_ast_epin_l05.txt',
     &   '137_water_apm_ast_epin_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','138_water_apm_ast_epin_l10.key',
     &   '138_water_apm_ast_epin_l10.txt',
     &   '138_water_apm_ast_epin_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_mutate_vsoft  --  softcore vdw settings  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_mutate_vsoft" runs the three water fixtures 139-141 that
c     scan an exponential van der Waals lambda map using a small
c     softcore alpha and a cubic softcore exponent; electrostatics and
c     polarization are pinned decoupled while van der Waals is checked
c     at both endpoints and the midpoint; each fixture carries the
c     "lambda-deriv" keyword and runs the level 4 lambda derivative
c     checks, and all three use Ewald and support a neighbor list
c
c
      subroutine test_mutate_vsoft
      implicit none
c
c
      call test_mutate_calc ('water2','139_water_vsoft_l10.key',
     &   '139_water_vsoft_l10.txt','139_water_vsoft_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','140_water_vsoft_l05.key',
     &   '140_water_vsoft_l05.txt','140_water_vsoft_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','141_water_vsoft_l00.key',
     &   '141_water_vsoft_l00.txt','141_water_vsoft_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_mutate_g3  --  flexible guest ligand  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_mutate_g3" runs the four fixtures 146-149 on SAMPL8 guest 3,
c     a cyclopentylacetate anion with the 29 waters nearest to it, which
c     has the 1-4 and 1-5 pairs the water fixtures lack; electrostatics,
c     polarization and van der Waals all follow the main lambda on the
c     identity map, fixtures 146 and 147 decouple the guest at a main
c     lambda of 1.0 and 0.5, 148 annihilates it with a van der Waals
c     1-4 scale of one half and the artificial "vdw14" values from
c     "g3_vdw14.prm", so the soft core pairs inside the guest carry a
c     fractional exclusion scale and 1-4 radii and well depths, and 149
c     repeats 147 as an isolated cluster with no box, whose list run
c     takes the full neighbor list and so the no-Ewald multipole list
c     path; the cluster sits at the corner of the periodic cell so the
c     method of lights wraps along all three axes; every fixture carries
c     "lambda-deriv2" and runs the level 4 checks
c
c
      subroutine test_mutate_g3
      implicit none
c
c
      call test_mutate_calc ('g3','146_g3_ast_ye_l10.key',
     &   '146_g3_ast_ye_l10.txt','146_g3_ast_ye_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','147_g3_ast_ye_l05.key',
     &   '147_g3_ast_ye_l05.txt','147_g3_ast_ye_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','148_g3_ast_annih_l05.key',
     &   '148_g3_ast_annih_l05.txt','148_g3_ast_annih_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','149_g3_ast_nobox_l05.key',
     &   '149_g3_ast_nobox_l05.txt','149_g3_ast_nobox_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_mutate_hal  --  14-7 vdw lambda paths  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_mutate_hal" runs the four water fixtures 150-153 that reach
c     the buffered 14-7 lambda derivative paths the other water cases
c     leave out; 150 annihilates the ligand with the long range van der
c     Waals correction, 151 and 152 repeat the single topology midpoint
c     in a monoclinic and a triclinic cell, and 153 is a staged relative
c     van der Waals leg whose second ligand has pairs in the switching
c     window, at a main lambda of 0.4 so the two ligands sit at unequal
c     soft core strengths; every fixture carries "lambda-deriv2", runs
c     the level 4 checks, uses Ewald and supports a neighbor list
c
c
      subroutine test_mutate_hal
      implicit none
c
c
      call test_mutate_calc ('water2',
     &   '150_water_ast_vcorr_annih_l05.key',
     &   '150_water_ast_vcorr_annih_l05.txt',
     &   '150_water_ast_vcorr_annih_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','151_water_ast_mono_l05.key',
     &   '151_water_ast_mono_l05.txt','151_water_ast_mono_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','152_water_ast_tric_l05.key',
     &   '152_water_ast_tric_l05.txt','152_water_ast_tric_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '153_water_rels_ye_vdwm_lig2t_l040.key',
     &   '153_water_rels_ye_vdwm_lig2t_l040.txt',
     &   '153_water_rels_ye_vdwm_lig2t_l040',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_mpole4  --  multipole lambda paths  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_mpole4" runs the four fixtures 154-157 that
c     reach the multipole lambda derivative paths the other cases leave
c     out; 154 is the water single topology midpoint without Ewald, with
c     a multipole cutoff of 6.5 so its list run can take the full
c     neighbor list and the no-Ewald multipole list path; 155 and 156
c     are the charging and discharging legs of a staged relative
c     mutation from the charged guest 3 to one of its waters, so the
c     uniform background term carries a lambda derivative with a second
c     ligand present; 157 is the water discharging leg without Ewald,
c     again with the shorter multipole cutoff so its list run is
c     available; every fixture carries "lambda-deriv2" and runs the
c     level 4 checks
c
c
      subroutine test_mutate_mpole4
      implicit none
c
c
      call test_mutate_calc ('water2','154_water_ast_ne_mcut_l05.key',
     &   '154_water_ast_ne_mcut_l05.txt','154_water_ast_ne_mcut_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','155_g3_rels_lig1_l085.key',
     &   '155_g3_rels_lig1_l085.txt','155_g3_rels_lig1_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','156_g3_rels_lig2_l015.key',
     &   '156_g3_rels_lig2_l015.txt','156_g3_rels_lig2_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '157_water_rels_ne_lig2_l015.key',
     &   '157_water_rels_ne_lig2_l015.txt',
     &   '157_water_rels_ne_lig2_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_frames  --  local frame torques  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_frames" runs the two fixtures 158 and 159 on an
c     acetonitrile and ammonia dimer system from the amoeba09 force
c     field, whose multipole sites use the z-only, 3-fold and z-bisector
c     local frames that water and guest 3 lack; the ligand is the
c     acetonitrile and the first ammonia, so the lambda torques reach
c     every frame type on both mutated and environment sites; 158 uses
c     Ewald in a periodic cell and 159 is an isolated cluster, so the
c     two cover all four multipole summation paths; both carry
c     "lambda-deriv2" and run the level 4 checks
c
c
      subroutine test_mutate_frames
      implicit none
c
c
      call test_mutate_calc ('frames','158_frames_ast_ye_l05.key',
     &   '158_frames_ast_ye_l05.txt','158_frames_ast_ye_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('frames','159_frames_ast_nobox_l05.key',
     &   '159_frames_ast_nobox_l05.txt','159_frames_ast_nobox_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_mirror  --  mirrored chiral frames  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_mirror" runs the four chignolin fixtures 160-163 in
c     the amoebabio09 force field, whose chiral alpha carbon multipoles
c     carry nonzero y components, unlike the later protein parameters;
c     161 and 163 repeat 160 and 162 on the mirror image, so "chkpole"
c     inverts the chiral sites in one of each pair and a lost inversion
c     under lambda would show up as a mirror whose values differ from
c     the original; the ligand is residues three to six, which spans
c     the three chiral alpha carbon types; 160 and 161 are isolated and
c     162 and 163 use Ewald, so the pairs cover all four multipole
c     summation paths; every fixture carries "lambda-deriv2" and runs
c     the level 4 checks
c
c
      subroutine test_mutate_mirror
      implicit none
c
c
      call test_mutate_calc ('chig','160_chig_ast_nobox_l05.key',
     &   '160_chig_ast_nobox_l05.txt','160_chig_ast_nobox_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('chigm','161_chigm_ast_nobox_l05.key',
     &   '161_chigm_ast_nobox_l05.txt','161_chigm_ast_nobox_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('chig','162_chig_ast_ye_l05.key',
     &   '162_chig_ast_ye_l05.txt','162_chig_ast_ye_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('chigm','163_chigm_ast_ye_l05.key',
     &   '163_chigm_ast_ye_l05.txt','163_chigm_ast_ye_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_mutate_polst  --  single topology polar  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_mutate_polst" runs the five fixtures 164-168
c     that repeat earlier cases with "lambda-deriv" alone, so
c     polarization takes the single topology scalar derivative of
c     "epolar4d" instead of the dual topology interpolation that
c     "lambda-deriv2" selects; 164 is the water midpoint without Ewald
c     and with the shorter multipole cutoff, so its list run reaches
c     the no-Ewald list field routines; 165 and 166 decouple guest 3 at
c     a main lambda of 0.5 and 0.0, the latter taking the zero
c     polarizability branch, on a charged ligand with multi-site
c     polarization groups and 1-4 and 1-5 polarization scaling; 167 and
c     168 are the charging and discharging legs of the relative mutation
c     from guest 3 to one of its waters; every fixture runs the level 4
c     checks, whose second, force and virial lambda derivatives stay
c     zero on the single topology path
c
c
      subroutine test_mutate_polst
      implicit none
c
c
      call test_mutate_calc ('water2',
     &   '164_water_ast_ne_mcut_d1_l05.key',
     &   '164_water_ast_ne_mcut_d1_l05.txt',
     &   '164_water_ast_ne_mcut_d1_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','165_g3_ast_d1_l05.key',
     &   '165_g3_ast_d1_l05.txt','165_g3_ast_d1_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','166_g3_ast_d1_l00.key',
     &   '166_g3_ast_d1_l00.txt','166_g3_ast_d1_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','167_g3_rels_lig1_d1_l085.key',
     &   '167_g3_rels_lig1_d1_l085.txt','167_g3_rels_lig1_d1_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('g3','168_g3_rels_lig2_d1_l015.key',
     &   '168_g3_rels_lig2_d1_l015.txt','168_g3_rels_lig2_d1_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_deriv1  --  first derivative only  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_deriv1" runs the three water fixtures 169-171 that
c     carry "lambda-deriv" alone on paths otherwise only tested with
c     second lambda derivatives; 169 forces dual topology polarization
c     with a squared weight at a main lambda of 0.6, so the second
c     weight derivative is nonzero but must be cleared by "lmdachain";
c     170 annihilates the ligand van der Waals with the long range
c     correction, and 171 is a staged relative van der Waals leg at a
c     main lambda of 0.4; the level 4 checks confirm that the second,
c     force and virial lambda derivatives stay zero
c
c
      subroutine test_mutate_deriv1
      implicit none
c
c
      call test_mutate_calc ('water2','169_water_adt_d1_x2_l06.key',
     &   '169_water_adt_d1_x2_l06.txt','169_water_adt_d1_x2_l06',
     &   .false., .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '170_water_ast_vcorr_annih_d1_l05.key',
     &   '170_water_ast_vcorr_annih_d1_l05.txt',
     &   '170_water_ast_vcorr_annih_d1_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '171_water_rels_ye_vdwm_d1_l040.key',
     &   '171_water_rels_ye_vdwm_d1_l040.txt',
     &   '171_water_rels_ye_vdwm_d1_l040',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_vsoft1  --  linear softcore vdw  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_vsoft1" runs the four water fixtures 172-174 and 284
c     that use a softcore exponent of one; 172 and 173 annihilate the
c     ligand van der Waals on the identity map at a main lambda of 0.0
c     and 0.05, and 174 is a staged relative van der Waals leg at a
c     main lambda of 1.0, where the second ligand group sits at its
c     decoupled endpoint; these three request only the first lambda
c     derivative, as do TI, ABF and metadynamics, so the level 4 checks
c     confirm that the second, force and virial ones stay zero
c
c     284 is the relative leg of 174 with second lambda derivatives, as
c     OST requests, which must stay finite and nonzero at the endpoint
c
c
      subroutine test_mutate_vsoft1
      implicit none
c
c
      call test_mutate_calc ('water2','172_water_vsoft_n1_d1_l00.key',
     &   '172_water_vsoft_n1_d1_l00.txt','172_water_vsoft_n1_d1_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','173_water_vsoft_n1_d1_l005.key',
     &   '173_water_vsoft_n1_d1_l005.txt','173_water_vsoft_n1_d1_l005',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '174_water_rels_vdwm_n1_d1_l10.key',
     &   '174_water_rels_vdwm_n1_d1_l10.txt',
     &   '174_water_rels_vdwm_n1_d1_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '284_water_rels_vdwm_n1_d2_l10.key',
     &   '284_water_rels_vdwm_n1_d2_l10.txt',
     &   '284_water_rels_vdwm_n1_d2_l10',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_mutate_scend  --  soft core at zero lambda  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_mutate_scend" runs the three fixtures 285-287 that place a
c     soft core with a lambda shift exponent between zero and one at
c     zero lambda with second lambda derivatives, for the buffered 14-7
c     potential, the Pauli repulsion and the Lennard-Jones potential;
c     there the derivatives of the shift alone diverge, while their
c     products with the scale vanish, so all lambda derivatives must
c     be zero
c
c
      subroutine test_mutate_scend
      implicit none
c
c
      call test_mutate_calc ('water2','285_water_vsoft_m05_d2_l00.key',
     &   '285_water_vsoft_m05_d2_l00.txt','285_water_vsoft_m05_d2_l00',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('hipwat',
     &   '286_hipwat_rsoft_m02_d2_l00.key',
     &   '286_hipwat_rsoft_m02_d2_l00.txt',
     &   '286_hipwat_rsoft_m02_d2_l00',
     &   .false., .false., .false., .false., .true.)
      call test_mutate_calc ('../testlmda/tip3box',
     &   '287_tip3_lj_m05_d2_l00.key',
     &   '287_tip3_lj_m05_d2_l00.txt','287_tip3_lj_m05_d2_l00',
     &   .false., .false., .true.,  .true.,  .true.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_noewald  --  cutoff electrostatics  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_noewald" runs the three water fixtures 176-178 that
c     repeat Ewald fixtures with a 6.5 Ang multipole cutoff instead;
c     176 is the single topology staged ligand 1 leg of 142 and 177 the
c     dual topology one of 083, both at a main lambda of 0.85, and 178
c     is the first derivative only dual topology polarization of 169
c
c
      subroutine test_mutate_noewald
      implicit none
c
c
      call test_mutate_calc ('water2','176_water_rels_st_ne_l085.key',
     &   '176_water_rels_st_ne_l085.txt','176_water_rels_st_ne_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','177_water_rels_ne_l085.key',
     &   '177_water_rels_ne_l085.txt','177_water_rels_ne_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2','178_water_adt_d1_ne_l06.key',
     &   '178_water_adt_d1_ne_l06.txt','178_water_adt_d1_ne_l06',
     &   .false., .true.,  .false., .true.,  .true.)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_mutate_ion  --  charged ligand pol  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_mutate_ion" runs fixture 179, which decouples the chloride
c     of the two sodium, chloride and water cluster with single topology
c     multipoles and polarization under Ewald, so the uniform background
c     term carries a lambda scaled net charge alongside polarization
c
c
      subroutine test_mutate_ion
      implicit none
c
c
      call test_mutate_calc ('ionwat','179_ionwat_ast_l05.key',
     &   '179_ionwat_ast_l05.txt','179_ionwat_ast_l05',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_cflux  --  chgpen and charge flux  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_cflux" runs fixtures 202 to 204, which take lambda
c     derivatives of multipoles with charge penetration and charge
c     flux: a HIPPO water pair under Ewald, a single AMOEBA+ water
c     hydrogen whose flux bond reaches into the environment under
c     Ewald, and an AMOEBA+ ethanol in an alcohol tetramer without
c     a cutoff; fixture 209 repeats the water hydrogen without lambda
c     derivatives, so the scaled flux and the geometry dependent net
c     charge go through "empole1" instead of "empole4"
c
c
      subroutine test_mutate_cflux
      implicit none
      logical skiptest
c
c
      call test_mutate_calc ('hipwat','202_hipwat_flux_ewald_l04.key',
     &   '202_hipwat_flux_ewald_l04.txt','202_hipwat_flux_ewald_l04',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('apgas','203_apgas_cross_ewald_l04.key',
     &   '203_apgas_cross_ewald_l04.txt','203_apgas_cross_ewald_l04',
     &   .true.,  .false., .false., .true.,  .true.)
      call test_mutate_calc ('aptetra','204_aptetra_flux_l04.key',
     &   '204_aptetra_flux_l04.txt','204_aptetra_flux_l04',
     &   .true.,  .false., .false., .false., .true.)
      call test_mutate_calc ('apgas',
     &   '209_apgas_cross_ewald_nold_l04.key',
     &   '209_apgas_cross_ewald_nold_l04.txt',
     &   '209_apgas_cross_ewald_nold_l04',
     &   .true.,  .false., .false., .true.,  .false.)
c
c     the lambda derivatives of 203 take another code path, which must
c     leave the energy of 209, the same key without them
c
      if (.not. skiptest('test_mutate_cflux_paths','mutate',5)) then
         call test_mutate_sccase ('203_apgas_cross_ewald_l04.key',
     &      '209_apgas_cross_ewald_nold_l04.key','apgas','',
     &      'test_mutate_cflux paths')
      end if
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_cpol  --  chgpen and flux polarize  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_cpol" runs fixtures 205 to 208, which add
c     polarization lambda derivatives with charge penetration and
c     charge flux: a HIPPO water pair under Ewald in single and dual
c     topology, an AMOEBA+ ethanol in an alcohol tetramer without a
c     cutoff in single topology, and a single AMOEBA+ water hydrogen
c     whose flux bond reaches into the environment under Ewald in
c     dual topology; fixture 212 puts the HIPPO water pair at different
c     electrostatic and polarization lambdas without lambda
c     derivatives, so "epolar1p" rescales the multipoles to the
c     polarization lambda; fixture 213 adds charge transfer to 212,
c     which follows the polarization lambda, and fixture 214 takes
c     charge transfer alone under orthogonal space tempering with a
c     squared dual topology weight, which charge transfer ignores
c
c
      subroutine test_mutate_cpol
      implicit none
c
c
      call test_mutate_calc ('hipwat','205_hipwat_pol_ewald_st_l04.key',
     &   '205_hipwat_pol_ewald_st_l04.txt',
     &   '205_hipwat_pol_ewald_st_l04',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('hipwat','206_hipwat_pol_ewald_dt_l04.key',
     &   '206_hipwat_pol_ewald_dt_l04.txt',
     &   '206_hipwat_pol_ewald_dt_l04',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('aptetra','207_aptetra_pol_st_l04.key',
     &   '207_aptetra_pol_st_l04.txt','207_aptetra_pol_st_l04',
     &   .true.,  .true.,  .false., .false., .true.)
      call test_mutate_calc ('apgas','208_apgas_pol_ewald_dt_l04.key',
     &   '208_apgas_pol_ewald_dt_l04.txt','208_apgas_pol_ewald_dt_l04',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('hipwat',
     &   '212_hipwat_pol_split_nold_l04.key',
     &   '212_hipwat_pol_split_nold_l04.txt',
     &   '212_hipwat_pol_split_nold_l04',
     &   .true.,  .true.,  .false., .true.,  .false.)
      call test_mutate_calc ('hipwat',
     &   '213_hipwat_pol_ct_split_nold_l04.key',
     &   '213_hipwat_pol_ct_split_nold_l04.txt',
     &   '213_hipwat_pol_ct_split_nold_l04',
     &   .true.,  .true.,  .false., .true.,  .false.)
      call test_mutate_calc ('hipwat','214_hipwat_ct_dtexp_l04.key',
     &   '214_hipwat_ct_dtexp_l04.txt','214_hipwat_ct_dtexp_l04',
     &   .false., .false., .false., .false., .true.)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_mutate_crel  --  chgpen relative legs  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_mutate_crel" runs fixtures 210 and 211, relative legs
c     with charge penetration and charge flux: HIPPO water 1 charging
c     into water 2 under Ewald on the first ligand stage, and an
c     AMOEBA+ methanol into ethanol in an alcohol tetramer without a
c     cutoff on the second ligand stage
c
c
      subroutine test_mutate_crel
      implicit none
c
c
      call test_mutate_calc ('hipwat',
     &   '210_hipwat_rel_lig1_ewald_l085.key',
     &   '210_hipwat_rel_lig1_ewald_l085.txt',
     &   '210_hipwat_rel_lig1_ewald_l085',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('aptetra',
     &   '211_aptetra_rel_lig2_l015.key',
     &   '211_aptetra_rel_lig2_l015.txt',
     &   '211_aptetra_rel_lig2_l015',
     &   .true.,  .true.,  .false., .false., .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_ctscale  --  CT group pair scales  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_ctscale" checks the charge transfer lambda scale;
c     fixtures 215 to 217 mutate the whole AMOEBA+ water and ethanol
c     gas dimer, so every pair lies within the ligand, and at a half
c     polarization lambda charge transfer must give a quarter of the
c     coupled energy, from the product of the two group scales, and
c     must do so as well under dual topology polarization, which
c     leaves charge transfer in single topology; fixtures 218 to 221
c     annihilate the ethanol of an AMOEBA+ alcohol tetramer, whose
c     environment keeps its own charge transfer, and hold the keys
c     with second lambda derivatives, which turn on dual topology
c     polarization, to the references without them at each end of
c     the main lambda
c
c
      subroutine test_mutate_ctscale
      use energi
      implicit none
      real*8 energy
      real*8 e,e1,e05,e05dt
      logical skiptest
c
c
      if (.not. skiptest('test_mutate_ctscale','mutate',2)) then
         call pushdir ('file/mutate')
c
c     the coupled energy of the dimer with every pair in the ligand
c
         call loadfix ('apgas','215_apgas_ct_all_st_p10.key')
         e = energy ()
         e1 = ect
         call final
c
c     single topology scales a ligand pair by the square of lambda
c
         call loadfix ('apgas','216_apgas_ct_all_st_p05.key')
         e = energy ()
         e05 = ect
         call final
         call assert_real (e05,0.25d0*e1,1.0d-10,
     &                     'ctscale single topology ligand pair')
c
c     dual topology polarization leaves the ligand pair scale alone
c
         call loadfix ('apgas','217_apgas_ct_all_dt_p05.key')
         e = energy ()
         e05dt = ect
         call final
         call assert_real (e05dt,e05,1.0d-10,
     &                     'ctscale dual topology key ligand pair')
         call popdir
      end if
c
c     second lambda derivatives keep both end states
c
      call test_mutate_calc ('aptetra','218_aptetra_ct_st_l00.key',
     &   '218_aptetra_ct_st_l00.txt','218_aptetra_ct_st_l00',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','219_aptetra_ct_dt_l00.key',
     &   '218_aptetra_ct_st_l00.txt','219_aptetra_ct_dt_l00',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','220_aptetra_ct_st_l10.key',
     &   '220_aptetra_ct_st_l10.txt','220_aptetra_ct_st_l10',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','221_aptetra_ct_dt_l10.key',
     &   '220_aptetra_ct_st_l10.txt','221_aptetra_ct_dt_l10',
     &   .false., .false., .false., .false., .false.)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_mutate_ctrel  --  CT on relative legs  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_mutate_ctrel" runs charge transfer alone on the staged
c     relative legs of an AMOEBA+ alcohol tetramer, with a methanol
c     as ligand 1 and an ethanol as ligand 2 in contact with it;
c     fixture 222 is the ligand 1 leg with second lambda derivatives
c     and its own reference, and fixtures 223 to 232 hold each end
c     state of the schedule to an absolute fixture of the same
c     physics, so main lambda 1.0 matches ligand 2 annihilated, 0.0
c     matches ligand 1 annihilated, and the van der Waals leg and the
c     four leg junctions, reached from either side, match both
c     annihilated
c
c     inside the ligand 1 leg, ligand 2 must contribute nothing at all,
c     so the charge transfer energy at main lambda 0.85, under single
c     and dual topology polarization, must equal that of the tetramer
c     with the ethanol deleted, mutated as an absolute ligand at the
c     same polarization lambda
c
c
      subroutine test_mutate_ctrel
      use energi
      use mutant
      implicit none
      real*8 energy
      real*8 e,erel,plmda
      logical skiptest
c
c
      if (.not. skiptest('test_mutate_ctrel','mutate',2)) then
         call pushdir ('file/mutate')
c
c     the ligand 1 leg leaves ligand 2 out in single topology
c
         call loadfix ('aptetra','233_aptetra_ct_rel_lig1_st_l085.key')
         e = energy ()
         erel = ect
         plmda = plambda
         call final
         call loadfix ('aptno2','234_aptno2_ct_abs1_st.key')
         plambda = plmda
         e = energy ()
         call final
         call assert_real (ect,erel,1.0d-10,
     &                     'ctrel single topology without ligand 2')
c
c     the ligand 1 leg leaves ligand 2 out under dual topology
c     polarization
c
         call loadfix ('aptetra','222_aptetra_ct_rel_lig1_dt_l085.key')
         e = energy ()
         erel = ect
         plmda = plambda
         call final
         call loadfix ('aptno2','235_aptno2_ct_abs1_dt.key')
         plambda = plmda
         e = energy ()
         call final
         call assert_real (ect,erel,1.0d-10,
     &                     'ctrel dual topology key without ligand 2')
         call popdir
      end if
c
c     the ligand 1 leg with lambda derivatives
c
      call test_mutate_calc ('aptetra',
     &   '222_aptetra_ct_rel_lig1_dt_l085.key',
     &   '222_aptetra_ct_rel_lig1_dt_l085.txt',
     &   '222_aptetra_ct_rel_lig1_dt_l085',
     &   .false., .false., .false., .false., .true.)
c
c     the end states of the schedule match absolute fixtures
c
      call test_mutate_calc ('aptetra','224_aptetra_ct_abs2_l00.key',
     &   '224_aptetra_ct_abs2_l00.txt','224_aptetra_ct_abs2_l00',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','223_aptetra_ct_rel_l100.key',
     &   '224_aptetra_ct_abs2_l00.txt','223_aptetra_ct_rel_l100',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','226_aptetra_ct_abs1_l00.key',
     &   '226_aptetra_ct_abs1_l00.txt','226_aptetra_ct_abs1_l00',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','225_aptetra_ct_rel_l000.key',
     &   '226_aptetra_ct_abs1_l00.txt','225_aptetra_ct_rel_l000',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','228_aptetra_ct_abs12_l00.key',
     &   '228_aptetra_ct_abs12_l00.txt','228_aptetra_ct_abs12_l00',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra','227_aptetra_ct_rel_l050.key',
     &   '228_aptetra_ct_abs12_l00.txt','227_aptetra_ct_rel_l050',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra',
     &   '229_aptetra_ct_rel_lig2_l030.key',
     &   '228_aptetra_ct_abs12_l00.txt','229_aptetra_ct_rel_lig2_l030',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra',
     &   '230_aptetra_ct_rel_vdwm_l030.key',
     &   '228_aptetra_ct_abs12_l00.txt','230_aptetra_ct_rel_vdwm_l030',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra',
     &   '231_aptetra_ct_rel_vdwm_l070.key',
     &   '228_aptetra_ct_abs12_l00.txt','231_aptetra_ct_rel_vdwm_l070',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('aptetra',
     &   '232_aptetra_ct_rel_lig1_l070.key',
     &   '228_aptetra_ct_abs12_l00.txt','232_aptetra_ct_rel_lig1_l070',
     &   .false., .false., .false., .false., .false.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_overlap  --  coincident ligands  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_overlap" runs fixtures 180-188, 236-239 and 279-280,
c     where an annihilated ligand sits exactly on other atoms; 180-183
c     are two waters with the second a ghost on the first or 1.0d-6 Ang
c     off it, at fixed lambdas and with van der Waals on the main
c     lambda, and every term is zero so no energy component is listed;
c     184 repeats 181 under Ewald; 185 and 186 place ligand 2 of the
c     staged relative water on ligand 1, as the Ewald ligand 1 leg of
c     120 and the cutoff ligand 2 leg of 157, where the charging ligand
c     keeps its lambda derivative; 187 and 188 are the middle leg of
c     116, with both ligands uncharged, on that geometry and 1.0d-6 Ang
c     off it; 236-239 repeat the ghost with charge penetration, charge
c     flux and charge transfer: 236 is the HIPPO water pair at zero
c     elambda and plambda, 237 the same at lambda zero under dual
c     topology polarization, 238 the AMOEBA+ Ewald water box with a
c     ghost water, and 239 the HIPPO ligand 1 leg of 185; 279 and 280
c     put an uncharged ghost on a water of the TIP3P box, 279 at fixed
c     lambdas and 280 with van der Waals on the main lambda and a
c     polarization lambda that no term reads, so the ghost still counts
c     as dead
c
c
      subroutine test_mutate_overlap
      implicit none
c
c
      call test_mutate_calc ('wat2ovl','180_wat2ovl_m00v00.key',
     &   '180_wat2ovl_m00v00.txt','180_wat2ovl_m00v00',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('wat2ovl','181_wat2ovl_m00_d1_l00.key',
     &   '181_wat2ovl_m00_d1_l00.txt','181_wat2ovl_m00_d1_l00',
     &   .false., .false., .false., .false., .true.)
      call test_mutate_calc ('wat2near','182_wat2near_m00v00.key',
     &   '182_wat2near_m00v00.txt','182_wat2near_m00v00',
     &   .false., .false., .false., .false., .false.)
      call test_mutate_calc ('wat2near','183_wat2near_m00_d1_l00.key',
     &   '183_wat2near_m00_d1_l00.txt','183_wat2near_m00_d1_l00',
     &   .false., .false., .false., .false., .true.)
      call test_mutate_calc ('wat2ovl','184_wat2ovl_ye_m00_d1_l00.key',
     &   '184_wat2ovl_ye_m00_d1_l00.txt','184_wat2ovl_ye_m00_d1_l00',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2ovl',
     &   '185_water2ovl_rels_ye_lig1_ex3_l085.key',
     &   '185_water2ovl_rels_ye_lig1_ex3_l085.txt',
     &   '185_water2ovl_rels_ye_lig1_ex3_l085',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2ovl',
     &   '186_water2ovl_rels_ne_lig2_l015.key',
     &   '186_water2ovl_rels_ne_lig2_l015.txt',
     &   '186_water2ovl_rels_ne_lig2_l015',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2ovl',
     &   '187_water2ovl_rels_ye_vdwm_exp_l050.key',
     &   '187_water2ovl_rels_ye_vdwm_exp_l050.txt',
     &   '187_water2ovl_rels_ye_vdwm_exp_l050',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('water2near',
     &   '188_water2near_rels_ye_vdwm_exp_l050.key',
     &   '188_water2near_rels_ye_vdwm_exp_l050.txt',
     &   '188_water2near_rels_ye_vdwm_exp_l050',
     &   .true.,  .true.,  .true.,  .true.,  .true.)
      call test_mutate_calc ('wat2ovl','236_wat2ovl_hip_m00p00.key',
     &   '236_wat2ovl_hip_m00p00.txt','236_wat2ovl_hip_m00p00',
     &   .false., .false., .false., .true.,  .false.)
      call test_mutate_calc ('wat2ovl',
     &   '237_wat2ovl_hip_m00_d2_l00.key',
     &   '237_wat2ovl_hip_m00_d2_l00.txt','237_wat2ovl_hip_m00_d2_l00',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2ovl','238_water2ovl_ap_m00p00.key',
     &   '238_water2ovl_ap_m00p00.txt','238_water2ovl_ap_m00p00',
     &   .true.,  .true.,  .false., .true.,  .false.)
      call test_mutate_calc ('water2ovl',
     &   '239_water2ovl_hip_rels_lig1_ex3_l085.key',
     &   '239_water2ovl_hip_rels_lig1_ex3_l085.txt',
     &   '239_water2ovl_hip_rels_lig1_ex3_l085',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('tip3ovl','279_tip3ovl_amber_m00v05.key',
     &   '279_tip3ovl_amber_m00v05.txt','279_tip3ovl_amber_m00v05',
     &   .false., .false., .true.,  .true.,  .false.)
      call test_mutate_calc ('tip3ovl',
     &   '280_tip3ovl_amber_m00p05_d1_l050.key',
     &   '280_tip3ovl_amber_m00p05_d1_l050.txt',
     &   '280_tip3ovl_amber_m00p05_d1_l050',
     &   .false., .false., .true.,  .true.,  .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_scexp  --  softcore exponent gate  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_scexp" runs "analyze" on keyfiles with buffered
c     14-7 soft core parameters outside the allowed limits; each such
c     parameter is reset to its default, so all must run with the
c     energy of a keyfile holding the reset values, including an
c     exponent of 1.5 or a one minus lambda shift exponent of 1.5 with
c     "lambda-deriv2" or OST, while an exponent of 1.5 with TI runs
c
c     an exponent of one is kept with "lambda-deriv2" and OST, so both
c     run with the energy found for the first lambda derivative alone,
c     but there a lambda shift exponent of 0.5 is reset to zero
c
c
      subroutine test_mutate_scexp
      implicit none
      logical skiptest
c
c
      if (skiptest('test_mutate_scexp','mutate',5))  return
      call pushdir ('file/mutate')
      call test_mutate_sccase ('vsoft_n05_d1.key',
     &   'vsoft_default_d1.key','water2','',
     &   'test_mutate_scexp n05 deriv')
      call test_mutate_sccase ('vsoft_n15_d2.key',
     &   'vsoft_default_d2.key','water2','',
     &   'test_mutate_scexp n15 deriv2')
      call test_mutate_sccase ('vsoft_n15_ost.key',
     &   'vsoft_default_ost.key','water2','',
     &   'test_mutate_scexp n15 ost')
      call test_mutate_sccase ('vsoft_a_neg_d1.key',
     &   'vsoft_a07_d1.key','water2','',
     &   'test_mutate_scexp alpha')
      call test_mutate_sccase ('vsoft_m_neg_d1.key',
     &   'vsoft_default_d1.key','water2','',
     &   'test_mutate_scexp m')
      call test_mutate_sccase ('vsoft_p05_d1.key',
     &   'vsoft_default_d1.key','water2','',
     &   'test_mutate_scexp p05')
      call test_mutate_sccase ('vsoft_p15_d2.key',
     &   'vsoft_default_d2.key','water2','',
     &   'test_mutate_scexp p15 deriv2')
      call test_mutate_sccase ('175_water_vsoft_n15_ti_l00.key',
     &   '175_water_vsoft_n15_ti_l00.key','water2','',
     &   'test_mutate_scexp n15 ti')
      call test_mutate_sccase ('vsoft_n1_d2.key',
     &   'vsoft_n1_d1.key','water2','',
     &   'test_mutate_scexp n1 deriv2')
      call test_mutate_sccase ('vsoft_n1_ost.key',
     &   'vsoft_n1_d1.key','water2','',
     &   'test_mutate_scexp n1 ost')
      call test_mutate_sccase ('vsoft_n1_m05_d2.key',
     &   'vsoft_n1_d1.key','water2','',
     &   'test_mutate_scexp n1 m05 deriv2')
      call popdir
      call test_mutate_scexpti
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_scexpti  --  TI softcore exponent  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_scexpti" evaluates fixture 175, a softcore exponent
c     of 1.5 under TI, in its first window at a main lambda of zero;
c     TI asks for only the first lambda derivative, the ligand van der
c     Waals is fully decoupled, so energy, gradient and virial match
c     fixture 172 with an exponent of one, and the lambda derivative
c     vanishes since the softcore weight is flat at the endpoint
c
c
      subroutine test_mutate_scexpti
      use atoms
      use dlmda
      use energi
      use mutant
      use virial
      implicit none
      integer nat
      real*8 e,ref_e,ref_ei
      real*8 refv(3,3)
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: refg(:,:)
      logical skiptest
      character*240 rpath
      character*(*) tname
      parameter (tname='test_mutate_scexpti')
c
c
      if (skiptest(tname,'mutate',2))  return
      call pushdir ('file/mutate')
      call loadfix_keyadd ('water2','175_water_vsoft_n15_ti_l00.key',
     &                     'lambda-window 0.0')
      allocate (derivs(3,n))
      allocate (refg(3,n))
      call refpath ('mutate','172_water_vsoft_n1_d1_l00.txt',rpath)
      call load_ref (rpath,n,ref_e,ref_ei,refv,refg,nat)
      call assert_logical (use_ti,.true.,tname//' TI mode')
      call assert_logical (use_d2lmda,.false.,tname//' first only')
      call assert_real (lambda,0.0d0,0.0d0,tname//' lambda')
      call gradient (e,derivs)
      call assert_real (esum,ref_e,1.0d-4,tname//' energy')
      call assert_grad (derivs,refg,n,1.0d-4,tname//' gradient')
      call assert_grad (vir,refv,3,1.0d-3,tname//' virial')
      call assert_real (dedl,0.0d0,1.0d-8,tname//' dE/dL')
      call assert_real (d2edl2,0.0d0,0.0d0,tname//' d2E/dL2')
      deallocate (derivs)
      deallocate (refg)
      call popdir
      call final
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_mutate_repsc  --  repulsion soft core gate  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_mutate_repsc" runs "analyze" on HIPPO water keyfiles with
c     soft core Pauli repulsion parameters outside the allowed limits;
c     each such parameter is reset to its default, so all must run,
c     including an exponent below two or a one minus lambda shift
c     exponent between one and two with "lambda-deriv2"; repulsion
c     and dispersion both run with lambda derivatives
c
c     an exponent of one is kept with "lambda-deriv2" and OST, so both
c     run with the energy found for the first lambda derivative alone
c
c
      subroutine test_mutate_repsc
      implicit none
      logical skiptest
c
c
      if (skiptest('test_mutate_repsc','mutate',5))  return
      call pushdir ('file/mutate')
      call test_mutate_repsccase ('rsoft_a_neg_d1.key','',
     &   'test_mutate_repsc alpha')
      call test_mutate_repsccase ('rsoft_n05_d1.key','',
     &   'test_mutate_repsc n05')
      call test_mutate_repsccase ('rsoft_n15_m3_d1.key','',
     &   'test_mutate_repsc n15 m3')
      call test_mutate_repsccase ('rsoft_m_neg_d1.key','',
     &   'test_mutate_repsc m negative')
      call test_mutate_repsccase ('rsoft_p05_d1.key','',
     &   'test_mutate_repsc p05')
      call test_mutate_repsccase ('rsoft_n18_d2.key','',
     &   'test_mutate_repsc n18 deriv2')
      call test_mutate_repsccase ('rsoft_p15_d2.key','',
     &   'test_mutate_repsc p15 deriv2')
      call test_mutate_repsccase ('rsoft_n18_d1.key','',
     &   'test_mutate_repsc n18 deriv')
      call test_mutate_repsccase ('rsoft_p15_d1.key','',
     &   'test_mutate_repsc p15 deriv')
      call test_mutate_repsccase ('rsoft_default_d2.key','',
     &   'test_mutate_repsc repulsion deriv2')
      call test_mutate_repsccase ('rsoft_disp_d2.key','',
     &   'test_mutate_repsc dispersion deriv2')
      call test_mutate_sccase ('rsoft_n1_d2.key',
     &   'rsoft_n1_d1.key','hipwat','',
     &   'test_mutate_repsc n1 deriv2')
      call test_mutate_sccase ('rsoft_n1_ost.key',
     &   'rsoft_n1_d1.key','hipwat','',
     &   'test_mutate_repsc n1 ost')
      call popdir
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_repsccase  --  one soft core gate  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_repsccase" runs "analyze" on one HIPPO water keyfile
c     and checks for the setup error containing "phrase", or that no
c     setup error is printed if "phrase" is blank
c
c
      subroutine test_mutate_repsccase (key,phrase,label)
      implicit none
      integer ist,iout
      logical found,halted
      character*(*) key,phrase,label
      character*240 line
      character*512 args
c
c
      call execute_command_line ('rm -f out.txt')
      args = '-k '//key//' hipwat.xyz E'
      call run_prog ('analyze',trim(args),'out.txt',ist)
      if (ist .eq. -1)  return
c
c     find any setup error and the phrase it must contain
c
      found = .false.
      halted = .false.
      open (newunit=iout,file='out.txt',status='old')
      do while (.true.)
         read (iout,'(a)',end=10)  line
         if (index(line,'MUTATE_CHECK') .ne. 0) then
            halted = .true.
            if (len(phrase) .gt. 0) then
               if (index(line,phrase) .ne. 0)  found = .true.
            end if
         end if
      end do
   10 continue
      close (unit=iout)
      if (len(phrase) .gt. 0) then
         call assert_logical (found,.true.,label//' stops')
      else
         call assert_logical (halted,.false.,label//' runs')
      end if
      call execute_command_line ('rm -f out.txt')
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_dspsc  --  dispersion soft core  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_dspsc" runs "analyze" on HIPPO water keyfiles with
c     soft core damped dispersion parameters outside the allowed limits,
c     including a switch radius beyond the dispersion cutoff, or beyond
c     the start of its taper with the long range correction, and, with
c     "lambda-deriv2", an exponent between one and two or an exponent
c     sum below two; each such parameter is reset to its default, so
c     the energy must match that of a keyfile holding the reset values,
c     and lambda derivatives with the long range dispersion correction
c     must run and leave the energy unchanged
c
c
      subroutine test_mutate_dspsc
      implicit none
      logical skiptest
c
c
      if (skiptest('test_mutate_dspsc','mutate',5))  return
      call pushdir ('file/mutate')
      call test_mutate_sccase ('dsoft_rs_neg_d1.key',
     &   'dsoft_default_d1.key','hipwat','',
     &   'test_mutate_dspsc radius')
      call test_mutate_sccase ('dsoft_n05_d1.key',
     &   'dsoft_default_d1.key','hipwat','',
     &   'test_mutate_dspsc n05')
      call test_mutate_sccase ('dsoft_q0_d1.key',
     &   'dsoft_default_d1.key','hipwat','',
     &   'test_mutate_dspsc q0')
      call test_mutate_sccase ('dsoft_n15_d2.key',
     &   'dsoft_default_d1.key','hipwat','',
     &   'test_mutate_dspsc n15 deriv2')
      call test_mutate_sccase ('dsoft_n1_q05_d2.key',
     &   'dsoft_n1_d1.key','hipwat','',
     &   'test_mutate_dspsc n1 q05 deriv2')
      call test_mutate_sccase ('dsoft_rs_big_d1.key',
     &   'dsoft_box_d1.key','hipwat','',
     &   'test_mutate_dspsc radius cutoff')
      call test_mutate_sccase ('dsoft_rs_taper_d0.key',
     &   'dsoft_box_dcorr_d0.key','hipwat','',
     &   'test_mutate_dspsc radius taper')
      call test_mutate_sccase ('dsoft_dcorr_d1.key',
     &   'dsoft_dcorr_d0.key','hipwat','',
     &   'test_mutate_dspsc correction deriv')
      call popdir
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_mutate_unsup  --  unsupported setups  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_mutate_unsup" runs "analyze" on keyfiles that mutate atoms
c     under a van der Waals form with no lambda scaling, that ask for
c     lambda derivatives or lambda dynamics with implicit solvation,
c     whose parameters are scaled once at setup, that ask for lambda
c     derivatives under potential smoothing, or that ask for a lambda
c     derivative across a quintic map of zero width; each must stop
c     with its setup error, while lambda derivatives of Lennard-Jones
c     van der Waals and partial charge electrostatics leave the energy
c     of the keyfile without them, soft core Lennard-Jones exponents
c     outside their range are reset to the defaults, lambda keywords
c     given without a value are skipped, a negative sublambda is taken
c     as zero and one above one as one, where a non-integer soft core
c     shift exponent would otherwise find no power of a negative base,
c     leaving the energy of the keyfile without them
c
c
      subroutine test_mutate_unsup
      implicit none
      logical skiptest
c
c
      if (skiptest('test_mutate_unsup','mutate',5))  return
      call pushdir ('file/mutate')
      call test_mutate_sccase ('mut_buck_fatal.key','','water2',
     &   'Buffered 14-7 and Lennard-Jones',
     &   'test_mutate_unsup buckingham')
      call test_mutate_sccase ('mut_solv_ti_fatal.key','','water2',
     &   'Available with Implicit Solvation',
     &   'test_mutate_unsup solvation ti')
      call test_mutate_sccase ('mut_solv_deriv_fatal.key','','water2',
     &   'Available with Implicit Solvation',
     &   'test_mutate_unsup solvation deriv')
      call test_mutate_sccase ('mut_lj_deriv.key','mut_lj_noderiv.key',
     &   '../chglj/trp_charmm','',
     &   'test_mutate_unsup lennard-jones deriv')
      call test_mutate_sccase ('mut_chg_deriv.key',
     &   'mut_chg_noderiv.key','../chglj/trp_charmm','',
     &   'test_mutate_unsup partial charge deriv')
      call test_mutate_sccase ('mut_nolig_deriv.key',
     &   'mut_nolig_noderiv.key','../chglj/trp_charmm','',
     &   'test_mutate_unsup deriv without ligand')
      call test_mutate_sccase ('mut_smooth_deriv_fatal.key','',
     &   '../chglj/trp_charmm','Available with Potential Smoothing',
     &   'test_mutate_unsup smoothing deriv')
      call test_mutate_sccase ('mut_smooth_fatal.key','',
     &   '../chglj/trp_charmm','Available with Potential Smoothing',
     &   'test_mutate_unsup smoothing')
      call test_mutate_sccase ('mut_ljsoft_bad.key',
     &   'mut_lj_noderiv.key','../chglj/trp_charmm','',
     &   'test_mutate_unsup lj soft core range')
      call test_mutate_sccase ('mut_ljsoft_d2.key',
     &   'mut_lj_noderiv.key','../chglj/trp_charmm','',
     &   'test_mutate_unsup lj soft core deriv2')
      call test_mutate_sccase ('mut_ljsoft_pw.key',
     &   'mut_lj_noderiv.key','../chglj/trp_charmm','',
     &   'test_mutate_unsup lj soft core power')
      call test_mutate_sccase ('mut_ljsoft_n1_m04.key',
     &   'mut_lj_noderiv.key','../chglj/trp_charmm','',
     &   'test_mutate_unsup lj soft core n1 m04')
      call test_mutate_sccase ('mut_ljsoft_m05_d2.key',
     &   'mut_ljsoft_n2.key','../chglj/trp_charmm','',
     &   'test_mutate_unsup lj soft core n2 m05 deriv2')
      call test_mutate_sccase ('mut_bare_kw.key','vsoft_default_d1.key',
     &   'water2','','test_mutate_unsup bare keywords')
      call test_mutate_sccase ('mut_elam_neg.key',
     &   'vsoft_default_d1.key','water2','',
     &   'test_mutate_unsup negative sublambda')
      call test_mutate_sccase ('mut_lam_big.key','mut_lam_one.key',
     &   'water2','','test_mutate_unsup sublambda above one')
      call test_mutate_sccase ('mut_ost_reset.key',
     &   'vsoft_default_ost.key','water2','',
     &   'test_mutate_unsup ost sample interval')
      call test_mutate_sccase ('mut_qnt_step_fatal.key','','water2',
     &   'range of nonzero width','test_mutate_unsup qnt step')
      call test_mutate_sccase ('mut_cvqnt_step_fatal.key','','water2',
     &   'range of nonzero width','test_mutate_unsup cv qnt step')
      call test_mutate_sccase ('mut_cvlam_map_fatal.key','','water2',
     &   'LAMBDA drives cvlambda','test_mutate_unsup cv lambda map')
      call test_mutate_sccase ('mut_nnqnt_step_fatal.key','','water2',
     &   'range of nonzero width','test_mutate_unsup nn qnt step')
      call test_mutate_sccase ('mut_nnlam_map_fatal.key','','water2',
     &   'LAMBDA drives nnlambda','test_mutate_unsup nn lambda map')
      call test_mutate_sccase ('mut_rel_nn_gap_fatal.key','','water2',
     &   'requires the VDWM leg between them',
     &   'test_mutate_unsup rel nn legs without morph')
      call test_mutate_sccase ('mut_rel_nn_order_fatal.key','',
     &   'water2','LIGNN2 must end before',
     &   'test_mutate_unsup rel nn leg order')
      call test_mutate_sccase ('mut_rel_nn_held_fatal.key','',
     &   'water2','keep ELE-LAMBDA or NN-LAMBDA only',
     &   'test_mutate_unsup rel nn held value with morph')
      call test_mutate_sccase ('mut_rel_nn2_only_implicit_fatal.key',
     &   '','water2','give ELE-LAMBDA as 1',
     &   'test_mutate_unsup rel nn leg alone implicit charge')
      call test_mutate_sccase ('mut_rel_nn2_only_half_fatal.key',
     &   '','water2','give ELE-LAMBDA as 1',
     &   'test_mutate_unsup rel nn leg alone half charge')
      call test_mutate_sccase ('mut_rel_nn_noterm_fatal.key','',
     &   'water2','add NNTERM METAL',
     &   'test_mutate_unsup rel nn leg without terms')
      call test_mutate_sccase ('mut_rel_nn_implicit_fatal.key','',
     &   'water2','give NN-LAMBDA as 1',
     &   'test_mutate_unsup rel nn implicit coupling')
      call test_mutate_sccase ('mut_nnlam_default_fatal.key','',
     &   'water2','LAMBDA drives nnlambda',
     &   'test_mutate_unsup nn lambda default map')
      call test_mutate_sccase ('mut_rel_nn_map_fatal.key','','water2',
     &   'requires the QNT lambda map',
     &   'test_mutate_unsup rel nn map')
      call test_mutate_sccase ('mut_nwin_mid_fatal.key','','water2',
     &   'Evenly spaced lambda windows start',
     &   'test_mutate_unsup nwindow interior start')
      call popdir
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_mutate_sampreset  --  sampling defaults  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_mutate_sampreset" sets up keyfiles whose lambda sampling
c     parameters are out of range, a TI block, window equilibration
c     ratio and FEP interval below their limits, and held OST ratios
c     that leave no samples with an interval too short for its three
c     phases, and checks that each is reset to its default
c
c
      subroutine test_mutate_sampreset
      use dlmda
      use fep
      use thrmint
      implicit none
      logical skiptest
      character*(*) tname
      parameter (tname='test_mutate_sampreset')
c
c
      if (skiptest(tname,'mutate',2))  return
      call pushdir ('file/mutate')
      call loadfix ('water2','mut_ti_reset.key')
      call assert_int (tinstepavg,10,tname//' ti block')
      call assert_real (lmdawinratio,0.5d0,0.0d0,
     &                  tname//' window ratio')
      call assert_int (fepintv,10,tname//' fep interval')
      call final
      call loadfix ('water2','mut_ost_reset.key')
      call assert_int (lmdaintv,100,tname//' ost interval')
      call assert_real (lmdaparatio,0.3d0,0.0d0,
     &                  tname//' ost propagation ratio')
      call assert_real (lmdapbratio,0.3d0,0.0d0,
     &                  tname//' ost equilibration ratio')
      call assert_int (lmdanpa+lmdanpb+lmdanpc,100,
     &                 tname//' ost phases')
      call final
      call popdir
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_mutate_lmdastart  --  schedule start  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_mutate_lmdastart" checks that a LAMBDA of zero turns the
c     evenly spaced TI and FEP windows around to climb from zero over
c     the same lambda values as the default descending schedule, and
c     that a LAMBDA of one keeps the descending schedule
c
c
      subroutine test_mutate_lmdastart
      use dlmda
      use mutant
      implicit none
      integer i
      real*8 up(101)
      logical skiptest
      logical rising
      logical mirror
      character*(*) tname
      parameter (tname='test_mutate_lmdastart')
c
c
      if (skiptest(tname,'mutate',2))  return
      call pushdir ('file/mutate')
c
c     a zero LAMBDA climbs over the default number of windows
c
      call loadfix ('water2','mut_ti_reset.key')
      call assert_int (nlmdawin,101,tname//' ti up count')
      call assert_real (lambda,0.0d0,0.0d0,tname//' ti up start')
      call assert_real (lmdawinlist(1),0.0d0,0.0d0,
     &                  tname//' ti up first')
      call assert_real (lmdawinlist(101),1.0d0,0.0d0,
     &                  tname//' ti up last')
      rising = .true.
      do i = 2, 101
         if (lmdawinlist(i) .le. lmdawinlist(i-1))  rising = .false.
      end do
      call assert_logical (rising,.true.,tname//' ti up rising')
c
c     the climbing windows mirror the descending ones exactly
c
      do i = 1, 101
         up(i) = lmdawinlist(i)
      end do
      call setlmdasched (0,.false.)
      mirror = .true.
      do i = 1, 101
         if (up(i) .ne. lmdawinlist(102-i))  mirror = .false.
      end do
      call assert_logical (mirror,.true.,tname//' ti up mirror')
      call final
c
c     a LAMBDA of one keeps the descending schedule
c
      call loadfix_keyadd ('water2','mut_ti_reset.key','lambda 1.0')
      call assert_int (nlmdawin,101,tname//' ti down count')
      call assert_real (lambda,1.0d0,0.0d0,tname//' ti down start')
      call assert_real (lmdawinlist(101),0.0d0,0.0d0,
     &                  tname//' ti down last')
      call final
c
c     free energy perturbation climbs the same way
c
      call loadfix ('water2','mut_fep_up.key')
      call assert_logical (use_fep,.true.,tname//' fep mode')
      call assert_int (nlmdawin,3,tname//' fep up count')
      call assert_real (lambda,0.0d0,0.0d0,tname//' fep up start')
      call assert_real (lmdawinlist(1),0.0d0,0.0d0,
     &                  tname//' fep up 1')
      call assert_real (lmdawinlist(2),0.5d0,1.0d-12,
     &                  tname//' fep up 2')
      call assert_real (lmdawinlist(3),1.0d0,0.0d0,
     &                  tname//' fep up 3')
      call final
      call popdir
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_mutate_biasdef  --  lambda bias setup  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_mutate_biasdef" checks the lambda sampling defaults of
c     each method, that ABF and OST move lambda through a short
c     interval with an overdamped particle, that a held lambda gets a
c     longer interval unless one is given before or after it, and that
c     metadynamics shares the defaults of OST
c
c
      subroutine test_mutate_biasdef
      use dlmda
      use fep
      use ost
      use thrmint
      implicit none
      logical skiptest
      character*28 key
      character*(*) tname
      parameter (tname='test_mutate_biasdef')
c
c
      if (skiptest(tname,'mutate',2))  return
      call pushdir ('file/mutate')
      key = '093_water_lmda_qnt_l05.key'
c
c     ost moves lambda at every step and tempers its gaussians
c
      call loadfix_keyadd ('water2',key,'lambda-mode ost')
      call assert_logical (use_lmdahold,.false.,tname//' ost moving')
      call assert_int (lmdaintv,10,tname//' ost interval')
      call assert_int (lmdanpa,10,tname//' ost propagation')
      call assert_int (lmdanpc,10,tname//' ost average')
      call assert_real (lmdamass,0.06d0,0.0d0,tname//' ost mass')
      call assert_real (lmdafric,1000.0d0,0.0d0,tname//' ost friction')
      call assert_real (lmdadt,0.002d0,0.0d0,tname//' ost time step')
      call assert_real (hbias,0.00025d0,0.0d0,tname//' ost weight')
      call assert_real (wlhist,0.01d0,0.0d0,tname//' ost wlhist')
      call assert_real (wfhist,5.0d0,0.0d0,tname//' ost wfhist')
      call assert_logical (use_ostgtemp,.true.,tname//' ost global')
      call assert_logical (use_ostltemp,.true.,tname//' ost local')
      call assert_real (ostgthresh,5.0d0,0.0d0,
     &                  tname//' ost global threshold')
      call assert_real (ostgtempgamma,1.0d0,0.0d0,
     &                  tname//' ost global factor')
      call assert_real (ostlthresh,2.5d0,0.0d0,
     &                  tname//' ost local threshold')
      call assert_real (ostltempgamma,1.0d0,0.0d0,
     &                  tname//' ost local factor')
      call final
c
c     a held lambda gets the longer interval split into phases
c
      call loadfix_keyadd ('water2','lmdasample_ionwat.key',
     &                     'lambda-eqratio 0.3 0.3')
      call assert_logical (use_lmdahold,.true.,tname//' abf held')
      call assert_int (lmdaintv,100,tname//' abf held interval')
      call assert_int (lmdanpa,30,tname//' abf held propagation')
      call assert_int (lmdanpb,30,tname//' abf held equilibration')
      call assert_int (lmdanpc,40,tname//' abf held average')
      call assert_real (lmdamass,0.06d0,0.0d0,tname//' abf held mass')
      call final
c
c     an interval given for a held lambda replaces the longer one
c
      call loadfix_keyadd ('water2','lmdasample_ionwat.key',
     &                     'lambda-interval 20')
      call assert_int (lmdaintv,20,tname//' abf held short interval')
      call final
      call loadfix_keyadd ('water2','lmdamc_ionwat.key',
     &                     'lambda-mode abf')
      call assert_logical (use_lmdahold,.true.,tname//' interval first')
      call assert_int (lmdaintv,4,tname//' interval first kept')
      call final
c
c     metadynamics takes the same defaults as ost
c
      call loadfix_keyadd ('water2',key,'lambda-mode meta')
      call assert_int (lmdaintv,10,tname//' meta interval')
      call assert_real (lmdamass,0.06d0,0.0d0,tname//' meta mass')
      call assert_real (lmdafric,1000.0d0,0.0d0,tname//' meta friction')
      call assert_real (lmdadt,0.002d0,0.0d0,tname//' meta time step')
      call assert_real (hbias,0.00025d0,0.0d0,tname//' meta weight')
      call assert_real (wlhist,0.01d0,0.0d0,tname//' meta wlhist')
      call assert_logical (use_ostgtemp,.true.,tname//' meta global')
      call assert_real (ostgthresh,5.0d0,0.0d0,
     &                  tname//' meta global threshold')
      call final
c
c     window methods use many windows with frequent samples
c
      call loadfix_keyadd ('water2','mut_fep_up.key',
     &                     'lambda-mode ti')
      call assert_int (tinstepavg,10,tname//' ti block')
      call final
      call loadfix ('water2','mut_fep_up.key')
      call assert_int (fepintv,10,tname//' fep interval')
      call final
      call popdir
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_rpolesave  --  saved multipoles  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_rpolesave" takes a gradient of HIPPO water with an
c     electrostatic lambda derivative, which rotates the unscaled
c     multipoles; when a dipole is to be saved, the global frame
c     multipoles left behind must be the scaled ones that "rotpole"
c     installs, while without a save they are left unscaled
c
c
      subroutine test_mutate_rpolesave
      use atoms
      use mpole
      use output
      implicit none
      integer i,j
      real*8 e,dmax
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: rsave(:,:)
      logical skiptest
      character*(*) tname
      parameter (tname='test_mutate_rpolesave')
c
c
      if (skiptest(tname,'mutate',2))  return
      call pushdir ('file/mutate')
      call loadfix ('hipwat','mpole_save_dl.key')
      allocate (derivs(3,n))
      allocate (rsave(maxpole,n))
c
c     with no dipole save the unscaled multipoles stay in place
c
      ustcsave = .false.
      uchgsave = .false.
      usyssave = .false.
      call gradient (e,derivs)
      rsave = rpole
      call rotpole ('MPOLE')
      dmax = 0.0d0
      do i = 1, n
         do j = 1, maxpole
            dmax = max(dmax,abs(rpole(j,i)-rsave(j,i)))
         end do
      end do
      call assert_logical (dmax.gt.1.0d-6,.true.,
     &                     tname//' unscaled without save')
c
c     a saved system dipole needs the scaled multipoles
c
      usyssave = .true.
      call gradient (e,derivs)
      rsave = rpole
      call rotpole ('MPOLE')
      dmax = 0.0d0
      do i = 1, n
         do j = 1, maxpole
            dmax = max(dmax,abs(rpole(j,i)-rsave(j,i)))
         end do
      end do
      call assert_real (dmax,0.0d0,0.0d0,tname//' scaled with save')
      usyssave = .false.
      deallocate (derivs)
      deallocate (rsave)
      call popdir
      call final
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_mutate_cthess  --  charge transfer Hessian  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_mutate_cthess" compares the charge transfer Hessian of
c     HIPPO water with a partly decoupled ligand against central
c     differences of the gradient, with a cutoff whose taper window
c     holds ligand pairs, so that both the taper terms and the lambda
c     scaled pair energy enter the Hessian
c
c
      subroutine test_mutate_cthess
      use atoms
      use hessn
      use mutant
      implicit none
      integer i,j,k,m
      integer nwin
      real*8 e,h,r,old
      real*8 xr,yr,zr
      real*8 dmax
      real*8, allocatable :: g0(:,:)
      real*8, allocatable :: g1(:,:)
      real*8, allocatable :: hnum(:,:)
      logical skiptest
      character*(*) tname
      parameter (tname='test_mutate_cthess')
c
c
      if (skiptest(tname,'mutate',3))  return
      call pushdir ('file/mutate')
      call loadfix ('hipwat','ct_hess_taper.key')
      allocate (g0(3,n))
      allocate (g1(3,n))
      allocate (hnum(3,n))
      if (allocated(hessx))  deallocate (hessx)
      if (allocated(hessy))  deallocate (hessy)
      if (allocated(hessz))  deallocate (hessz)
      allocate (hessx(3,n))
      allocate (hessy(3,n))
      allocate (hessz(3,n))
c
c     the check needs ligand and environment pairs in the taper window
c
      nwin = 0
      do i = 1, n-1
         do k = i+1, n
            if ((mutg(i).eq.0) .neqv. (mutg(k).eq.0)) then
               xr = x(i) - x(k)
               yr = y(i) - y(k)
               zr = z(i) - z(k)
               call image (xr,yr,zr)
               r = sqrt(xr*xr+yr*yr+zr*zr)
               if (r.gt.3.0d0 .and. r.lt.4.0d0)  nwin = nwin + 1
            end if
         end do
      end do
      call assert_logical (nwin.gt.0,.true.,tname//' taper pairs')
c
c     compare each Hessian row with central differences of the gradient
c
      h = 1.0d-5
      dmax = 0.0d0
      do i = 1, n
         do k = 1, n
            do j = 1, 3
               hessx(j,k) = 0.0d0
               hessy(j,k) = 0.0d0
               hessz(j,k) = 0.0d0
            end do
         end do
         call echgtrn2 (i)
         do m = 1, 3
            if (m .eq. 1)  old = x(i)
            if (m .eq. 2)  old = y(i)
            if (m .eq. 3)  old = z(i)
            if (m .eq. 1)  x(i) = old + h
            if (m .eq. 2)  y(i) = old + h
            if (m .eq. 3)  z(i) = old + h
            call gradient (e,g1)
            if (m .eq. 1)  x(i) = old - h
            if (m .eq. 2)  y(i) = old - h
            if (m .eq. 3)  z(i) = old - h
            call gradient (e,g0)
            if (m .eq. 1)  x(i) = old
            if (m .eq. 2)  y(i) = old
            if (m .eq. 3)  z(i) = old
            do k = 1, n
               do j = 1, 3
                  hnum(j,k) = (g1(j,k)-g0(j,k)) / (2.0d0*h)
                  if (m .eq. 1)  r = hessx(j,k)
                  if (m .eq. 2)  r = hessy(j,k)
                  if (m .eq. 3)  r = hessz(j,k)
                  dmax = max(dmax,abs(r-hnum(j,k)))
               end do
            end do
         end do
      end do
      call assert_real (dmax,0.0d0,1.0d-5,tname//' analytic vs numer')
      deallocate (g0)
      deallocate (g1)
      deallocate (hnum)
      call popdir
      call final
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_mutate_sccase  --  one soft core gate  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_mutate_sccase" runs "analyze" on one keyfile with the
c     coordinates "xyz" and checks for the setup error containing
c     "phrase", or, if "phrase" is blank, that no setup error is
c     printed and the total energy matches that from the reference
c     keyfile
c
c
      subroutine test_mutate_sccase (key,refkey,xyz,phrase,label)
      implicit none
      real*8 e,eref
      logical found,halted
      character*(*) key,refkey,xyz,phrase,label
c
c
      call test_mutate_scrun (key,xyz,phrase,e,found,halted)
      if (len(phrase) .gt. 0) then
         call assert_logical (found,.true.,label//' stops')
      else
         call assert_logical (halted,.false.,label//' runs')
         call test_mutate_scrun (refkey,xyz,phrase,eref,found,halted)
         call assert_real (e,eref,0.0d0,label//' reset')
      end if
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_mutate_scrun  --  energy and errors  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_mutate_scrun" runs "analyze" on one keyfile with the
c     coordinates "xyz" and returns the total potential energy,
c     whether any setup error from "mutate_check" or "mutate_window"
c     is printed, and whether one contains "phrase"
c
c
      subroutine test_mutate_scrun (key,xyz,phrase,e,found,halted)
      implicit none
      integer ist,iout,k
      real*8 e
      logical found,halted
      character*(*) key,xyz,phrase
      character*240 line
      character*512 args
c
c
      e = 0.0d0
      found = .false.
      halted = .false.
      call execute_command_line ('rm -f out.txt')
      args = '-k '//key//' '//xyz//'.xyz E'
      call run_prog ('analyze',trim(args),'out.txt',ist)
      if (ist .eq. -1)  return
c
c     find the total energy, any setup error and its phrase
c
      open (newunit=iout,file='out.txt',status='old')
      do while (.true.)
         read (iout,'(a)',end=10)  line
         if (index(line,'MUTATE_CHECK').ne.0 .or.
     &       index(line,'MUTATE_WINDOW').ne.0) then
            halted = .true.
            if (len(phrase) .gt. 0) then
               if (index(line,phrase) .ne. 0)  found = .true.
            end if
         end if
         if (index(line,'Total Potential Energy') .ne. 0) then
            k = index(line,':')
            read (line(k+1:),*)  e
         end if
      end do
   10 continue
      close (unit=iout)
      call execute_command_line ('rm -f out.txt')
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine test_mutate_epdtsave  --  dual topology dipoles  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "test_mutate_epdtsave" runs "analyze" on keyfiles that save the
c     induced dipoles or a quantity built from them; dual topology keeps
c     the dipoles of the last end state computed, so each save must
c     stop, whether dual topology is set by "pol-dualtopo" or follows
c     from "lambda-deriv2" with a polarization lambda map; the direct
c     field save is built from the direct induced dipoles and must stop
c     as well; the static and charge dipole saves do not need induced
c     dipoles and must run, as must an induced dipole save with single
c     topology
c
c
      subroutine test_mutate_epdtsave
      implicit none
      logical skiptest
c
c
      if (skiptest('test_mutate_epdtsave','mutate',5))  return
      call pushdir ('file/mutate')
      call test_mutate_epdtcase ('epdtsave_uind.key',.true.,
     &                           'test_mutate_epdtsave uinduce')
      call test_mutate_epdtcase ('epdtsave_udir.key',.true.,
     &                           'test_mutate_epdtsave udirect')
      call test_mutate_epdtcase ('epdtsave_usys.key',.true.,
     &                           'test_mutate_epdtsave usystem')
      call test_mutate_epdtcase ('epdtsave_def.key',.true.,
     &                           'test_mutate_epdtsave defield')
      call test_mutate_epdtcase ('epdtsave_tef_d2.key',.true.,
     &                           'test_mutate_epdtsave tefield deriv2')
      call test_mutate_epdtcase ('epdtsave_perm.key',.false.,
     &                           'test_mutate_epdtsave permanent')
      call test_mutate_epdtcase ('epdtsave_pst.key',.false.,
     &                           'test_mutate_epdtsave single topology')
      call popdir
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_epdtcase  --  one dipole save key  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_epdtcase" runs "analyze" on one keyfile and checks
c     whether it stops with the dual topology dipole save error
c
c
      subroutine test_mutate_epdtcase (key,stops,label)
      implicit none
      integer ist,iout
      logical stops,found
      character*(*) key,label
      character*240 line
      character*512 args
c
c
      call execute_command_line ('rm -f out.txt water2.uind*')
      args = '-k '//key//' water2.xyz E'
      call run_prog ('analyze',trim(args),'out.txt',ist)
      if (ist .eq. -1)  return
c
c     find the dual topology dipole save error
c
      found = .false.
      open (newunit=iout,file='out.txt',status='old')
      do while (.true.)
         read (iout,'(a)',end=10)  line
         if (index(line,'Induced Dipoles cannot be Saved') .ne. 0)
     &      found = .true.
      end do
   10 continue
      close (unit=iout)
      call assert_logical (found,stops,label)
      call execute_command_line ('rm -f out.txt water2.uind*')
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_mutate_chiral  --  chiral frame refresh  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_mutate_chiral" mutates the first residues of trp-cage, whose
c     alpha carbons carry chiral multipole frames, with the multipole
c     term alone at a fixed electrostatic lambda; the shipped alpha
c     carbon multipoles have no y components, so a y dipole is added at
c     every chiral site to make the inversion visible; after the
c     coordinates are mirrored, "chkpole" inverts the chiral multipoles,
c     and a later reinstall of the scaled parameters by "altelec" must
c     keep that inversion, so the mirrored energy equals the original
c
c
      subroutine test_mutate_chiral
      use atoms
      use dlmda
      use mpole
      implicit none
      integer i
      real*8 e0,e1,e2
      real*8 energy
      logical skiptest
c
c
      if (skiptest('test_mutate_chiral','mutate',2))  return
      call pushdir ('file/mutate')
      call loadfix ('../angle/trpcage','145_trpcage_chiral_m05.key')
      do i = 1, n
         if (polaxe(i).eq.'Z-then-X' .and. yaxis(i).ne.0) then
            poleorig(3,i) = 0.1d0
         end if
      end do
      call altelec
      e0 = energy ()
c
c     mirror the structure, which inverts every chiral frame
c
      do i = 1, n
         x(i) = -x(i)
      end do
      e1 = energy ()
      call assert_real (e1,e0,1.0d-8,'test_mutate_chiral mirrored')
c
c     reinstall the scaled parameters from their original values
c
      call altelec
      e2 = energy ()
      call assert_real (e2,e0,1.0d-8,'test_mutate_chiral reinstall')
      call popdir
      call final
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine test_mutate_gate  --  lambda derivative gate  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "test_mutate_gate" runs the staged ligand 1 charging fixture 083,
c     whose multipole second lambda derivative is nonzero, with and
c     without the second, force and virial lambda derivatives; turning
c     them off must leave the energy, gradient and first lambda
c     derivatives unchanged and clear the multipole second, force and
c     virial lambda derivatives
c
c
      subroutine test_mutate_gate
      use atoms
      use dlmda
      implicit none
      integer i,j
      real*8 e,e1,dedl1,demdl1
      real*8 dfm,dvm
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: g1(:,:)
      logical skiptest
c
c
      if (skiptest('test_mutate_gate','mutate',2))  return
      call pushdir ('file/mutate')
      call loadfix ('water2','083_water_rels_ye_l085.key')
      allocate (derivs(3,n))
      allocate (g1(3,n))
c
c     full lambda derivatives as the LAMBDA-DERIV keyword requests
c
      call gradient (e,derivs)
      e1 = e
      dedl1 = dedl
      demdl1 = demdl
      do i = 1, n
         do j = 1, 3
            g1(j,i) = derivs(j,i)
         end do
      end do
      call assert_logical (d2emdl2.ne.0.0d0,.true.,
     &                     'test_mutate_gate d2EM/dL2 built')
c
c     only the first lambda derivative, as TI, META and ABF request
c
      use_d2lmda = .false.
      call gradient (e,derivs)
      call assert_real (e,e1,1.0d-10,'test_mutate_gate energy')
      call assert_grad (derivs,g1,n,1.0d-10,'test_mutate_gate gradient')
      call assert_real (dedl,dedl1,1.0d-10,'test_mutate_gate dE/dL')
      call assert_real (demdl,demdl1,1.0d-10,'test_mutate_gate dEM/dL')
      call assert_real (d2emdl2,0.0d0,0.0d0,
     &                  'test_mutate_gate d2EM/dL2 cleared')
      dfm = 0.0d0
      do i = 1, n
         do j = 1, 3
            dfm = dfm + abs(dfmdl(j,i))
         end do
      end do
      dvm = 0.0d0
      do i = 1, 3
         do j = 1, 3
            dvm = dvm + abs(demvirdl(j,i))
         end do
      end do
      call assert_real (dfm,0.0d0,0.0d0,
     &                  'test_mutate_gate dFM/dL cleared')
      call assert_real (dvm,0.0d0,0.0d0,
     &                  'test_mutate_gate dVM/dL cleared')
      use_d2lmda = .true.
      deallocate (derivs)
      deallocate (g1)
      call popdir
      call final
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_flat  --  flat lambda map dispatch  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_flat" moves the staged ligand 1 charging leg below
c     its 0.7 to 1.0 electrostatic window, where the quintic map is flat
c     and "gradient" takes the plain multipole and polarization
c     routines; the lambda derivatives must be exact zeros, the plain
c     and lambda derivative routines must agree there, and moving back
c     inside the window must restore the multipole lambda derivative;
c     the single topology fixture 142 and the dual topology fixture 083
c     cover both polarization paths, and 176 and 177 repeat them without
c     Ewald
c
c
      subroutine test_mutate_flat
      implicit none
      logical skiptest
c
c
      if (skiptest('test_mutate_flat','mutate',2))  return
      call test_mutate_flatcase ('142_water_rels_st_l085.key',
     &                           'test_mutate_flat single')
      call test_mutate_flatcase ('083_water_rels_ye_l085.key',
     &                           'test_mutate_flat dual')
      call test_mutate_flatcase ('176_water_rels_st_ne_l085.key',
     &                           'test_mutate_flat single noewald')
      call test_mutate_flatcase ('177_water_rels_ne_l085.key',
     &                           'test_mutate_flat dual noewald')
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_flatcase  --  one flat map fixture  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_flatcase" runs the "test_mutate_flat" checks on one
c     staged ligand 1 fixture whose windows span 0.7 to 1.0
c
c
      subroutine test_mutate_flatcase (key,label)
      use atoms
      use deriv
      use dlmda
      use energi
      use mutant
      implicit none
      integer i,j
      real*8 e
      real*8 em1,ep1,em4,ep4
      real*8 vm1(3,3),vp1(3,3)
      real*8 vm4(3,3),vp4(3,3)
      real*8 dfm,dfp,dvm
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: gm1(:,:),gp1(:,:)
      real*8, allocatable :: gm4(:,:),gp4(:,:)
      character*(*) key,label
c
c
      call pushdir ('file/mutate')
      call loadfix ('water2',key)
      allocate (derivs(3,n))
      allocate (gm1(3,n))
      allocate (gp1(3,n))
      allocate (gm4(3,n))
      allocate (gp4(3,n))
c
c     below the window the chain rule is flat and every lambda
c     derivative is an exact zero
c
      lambda = 0.5d0
      call gradient (e,derivs)
      call assert_real (deldlmda,0.0d0,0.0d0,label//' dEL/dL flat')
      call assert_real (dpldlmda,0.0d0,0.0d0,label//' dPL/dL flat')
      call assert_real (dedl,0.0d0,0.0d0,label//' dE/dL')
      call assert_real (d2edl2,0.0d0,0.0d0,label//' d2E/dL2')
      call assert_real (demdl,0.0d0,0.0d0,label//' dEM/dL')
      call assert_real (depdl,0.0d0,0.0d0,label//' dEP/dL')
      dfm = 0.0d0
      dfp = 0.0d0
      do i = 1, n
         do j = 1, 3
            dfm = dfm + abs(dfmdl(j,i))
            dfp = dfp + abs(dfpdl(j,i))
         end do
      end do
      dvm = 0.0d0
      do i = 1, 3
         do j = 1, 3
            dvm = dvm + abs(demvirdl(j,i))
         end do
      end do
      call assert_real (dfm,0.0d0,0.0d0,label//' dFM/dL')
      call assert_real (dfp,0.0d0,0.0d0,label//' dFP/dL')
      call assert_real (dvm,0.0d0,0.0d0,label//' dVM/dL')
c
c     the plain and lambda derivative routines agree at the flat point,
c     which is what lets "gradient" skip the latter; polarization reuses
c     the reciprocal multipole potential left by the multipole call just
c     before it, so each polarization call follows one, and the mixed
c     pairs cover maps whose windows differ
c
      call test_mutate_flatpair (1,1,em1,ep1,gm1,gp1,vm1,vp1)
      call test_mutate_flatpair (4,4,em4,ep4,gm4,gp4,vm4,vp4)
      call assert_real (em4,em1,1.0d-10,label//' EM plain')
      call assert_grad (gm4,gm1,n,1.0d-10,label//' dEM plain')
      call assert_grad (vm4,vm1,3,1.0d-10,label//' VM plain')
      call assert_real (ep4,ep1,1.0d-10,label//' EP plain')
      call assert_grad (gp4,gp1,n,1.0d-10,label//' dEP plain')
      call assert_grad (vp4,vp1,3,1.0d-10,label//' VP plain')
      call test_mutate_flatpair (1,4,em4,ep4,gm4,gp4,vm4,vp4)
      call assert_real (ep4,ep1,1.0d-10,label//' EP mixed 1-4')
      call assert_grad (gp4,gp1,n,1.0d-10,label//' dEP mixed 1-4')
      call assert_grad (vp4,vp1,3,1.0d-10,label//' VP mixed 1-4')
      call test_mutate_flatpair (4,1,em4,ep4,gm4,gp4,vm4,vp4)
      call assert_real (ep4,ep1,1.0d-10,label//' EP mixed 4-1')
      call assert_grad (gp4,gp1,n,1.0d-10,label//' dEP mixed 4-1')
      call assert_grad (vp4,vp1,3,1.0d-10,label//' VP mixed 4-1')
c
c     back inside the window the multipole lambda derivative returns
c
      lambda = 0.85d0
      call gradient (e,derivs)
      call assert_logical (demdl.ne.0.0d0,.true.,
     &                     label//' dEM/dL inside window')
      deallocate (derivs)
      deallocate (gm1)
      deallocate (gp1)
      deallocate (gm4)
      deallocate (gp4)
      call popdir
      call final
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine test_mutate_flatpair  --  mpole and polar pair  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "test_mutate_flatpair" calls the multipole routine chosen by
c     "mflav" and then the polarization routine chosen by "pflav", the
c     plain routine for 1 and the lambda derivative one for 4, in the
c     order "gradient" uses, and returns their energies, gradients and
c     virials
c
c
      subroutine test_mutate_flatpair (mflav,pflav,emo,epo,gmo,gpo,
     &                                 vmo,vpo)
      use atoms
      use deriv
      use energi
      use virial
      implicit none
      integer i,j
      integer mflav,pflav
      real*8 emo,epo
      real*8 gmo(3,*)
      real*8 gpo(3,*)
      real*8 vmo(3,3)
      real*8 vpo(3,3)
c
c
      if (mflav .eq. 4) then
         call empole4
      else
         call empole1
      end if
      if (pflav .eq. 4) then
         call epolar4
      else
         call epolar1
      end if
      emo = em
      epo = ep
      do i = 1, n
         do j = 1, 3
            gmo(j,i) = dem(j,i)
            gpo(j,i) = dep(j,i)
         end do
      end do
      do i = 1, 3
         do j = 1, 3
            vmo(j,i) = emvir(j,i)
            vpo(j,i) = epvir(j,i)
         end do
      end do
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_mutate_fixed  --  one mutation case  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_mutate_fixed" runs a single mutation fixture under each
c     of the three pairwise neighbor methods, checking the level 0/1/3
c     energy, gradient, virial and named component regressions; it is
c     a thin wrapper around "test_mutate_calc" with the level 4 lambda
c     derivative checks disabled, and backs the "test_mutate_mv" and
c     "test_mutate_mp" case lists
c
c
      subroutine test_mutate_fixed
     &   (key,ref,cname,checkm,checkp,checkv,canlist)
      implicit none
      logical checkm,checkp,checkv,canlist
      character*(*) key,ref,cname
c
c
      call test_mutate_calc ('water',key,ref,cname,checkm,checkp,
     &                       checkv,canlist,.false.)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine test_mutate_calc  --  one mutation case  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "test_mutate_calc" runs a single mutation fixture three ways,
c     with the double loop, with a pairwise neighbor list and with the
c     method of lights, and holds all three to the one reference; for
c     each variant the force field is built once, then the checks are
c     repeated twice before teardown, giving six passes per fixture;
c     the "checkm", "checkp" and "checkv" flags select which level 3
c     energy components are verified (Atomic Multipoles, Polarization
c     and Van der Waals), and the Charge-Charge component is verified
c     whenever partial charges are used; the "canlist" flag records
c     whether the full "neighbor-list" keyword is compatible with this
c     fixture, and when it is not (the no-Ewald cases) the list variant
c     uses "vdw-list" so only the van der Waals term takes a list; the
c     method of lights only changes the van der Waals and charge loops,
c     so it applies to every fixture; when "dolmda" is set, the level 4
c     checks also verify the analytical lambda derivatives, second
c     lambda derivatives, per-atom lambda gradient and dV/dL tensor
c     against the reference read by "load_lmdaref", reusing the values
c     already produced by the level 1 gradient call
c
c
      subroutine test_mutate_calc
     &   (base,key,ref,cname,checkm,checkp,checkv,canlist,dolmda)
      use action
      use atoms
      use dlmda
      use energi
      use potent
      use virial
      implicit none
      integer nat,natl,irun,imeth
      real*8 energy,e,ref_e,ref_ei
      real*8 eps_e,eps_g,eps_v,eps_l,refv(3,3)
      real*8 ref_dedl(4),ref_d2edl2(4),ref_dvdl(3,3)
      real*8, allocatable :: derivs(:,:)
      real*8, allocatable :: refg(:,:)
      real*8, allocatable :: ref_lg(:,:)
      logical skiptest,checkm,checkp,checkv,canlist,dolmda
      character*(*) base,key,ref,cname
      character*240 rpath,pre
      character*8 rtag
c
c
      if (skiptest('test_'//trim(cname),'mutate',2))  return
c
c     run each fixture with the double loop, a pairwise neighbor
c     list and the method of lights against the same reference
c
      do imeth = 1, 3
c
c     set up the force field once for this neighbor method
c
         call pushdir ('file/mutate')
         if (imeth .eq. 1) then
            call loadfix (base,key)
            pre = 'test_'//trim(cname)//' nolist'
         else if (imeth .eq. 2) then
            if (canlist) then
               call loadfix_keyadd (base,key,'neighbor-list')
            else
               call loadfix_keyadd (base,key,'vdw-list')
            end if
            pre = 'test_'//trim(cname)//' list'
         else
            call loadfix_keyadd (base,key,'lights')
            pre = 'test_'//trim(cname)//' lights'
         end if
         allocate (derivs(3,n))
         allocate (refg(3,n))
         call refpath ('mutate',ref,rpath)
         call load_ref (rpath,n,ref_e,ref_ei,refv,refg,nat)
         eps_e = 1.0d-4
         eps_g = 1.0d-4
         eps_v = 1.0d-3
         if (index(cname,'_vcorr_') .ne. 0)  eps_v = 1.0d-2
c
c     read the reference lambda derivatives for the level 4 checks
c
         if (dolmda) then
            allocate (ref_lg(3,n))
            call load_lmdaref (rpath,n,ref_dedl,ref_d2edl2,ref_lg,
     &                         ref_dvdl,natl)
            eps_l = 1.0d-4
         end if
c
c     repeat the checks twice against the built system
c
         do irun = 1, 2
            if (irun .eq. 1) then
               rtag = ' run1'
            else
               rtag = ' run2'
            end if
c
c     level 0  --  total potential energy
c
            e = energy ()
            call assert_real (esum,ref_e,eps_e,
     &                        trim(pre)//' energy (v0)'//trim(rtag))
c
c     level 1  --  total energy, Cartesian gradient and virial
c
            call gradient (e,derivs)
            call assert_real (esum,ref_e,eps_e,
     &                        trim(pre)//' grad-e (v1)'//trim(rtag))
            call assert_grad (derivs,refg,n,eps_g,
     &                        trim(pre)//' grad (v1)'//trim(rtag))
            call assert_grad (vir,refv,3,eps_v,
     &                        trim(pre)//' virial (v1)'//trim(rtag))
c
c     level 4  --  lambda derivatives from the level 1 gradient call
c
            if (dolmda) then
               call assert_real (dedl,ref_dedl(1),eps_l,
     &                        trim(pre)//' dE/dL (v4)'//trim(rtag))
               call assert_real (devdl,ref_dedl(2),eps_l,
     &                        trim(pre)//' dEV/dL (v4)'//trim(rtag))
               call assert_real (demdl,ref_dedl(3),eps_l,
     &                        trim(pre)//' dEM/dL (v4)'//trim(rtag))
               call assert_real (depdl,ref_dedl(4),eps_l,
     &                        trim(pre)//' dEP/dL (v4)'//trim(rtag))
               call assert_real (d2edl2,ref_d2edl2(1),eps_l,
     &                        trim(pre)//' d2E/dL2 (v4)'//trim(rtag))
               call assert_real (d2evdl2,ref_d2edl2(2),eps_l,
     &                        trim(pre)//' d2EV/dL2 (v4)'//trim(rtag))
               call assert_real (d2emdl2,ref_d2edl2(3),eps_l,
     &                        trim(pre)//' d2EM/dL2 (v4)'//trim(rtag))
               call assert_real (d2epdl2,ref_d2edl2(4),eps_l,
     &                        trim(pre)//' d2EP/dL2 (v4)'//trim(rtag))
               call assert_grad (dfsumdl,ref_lg,n,eps_g,
     &                        trim(pre)//' lgrad (v4)'//trim(rtag))
               call assert_grad (dvirdl,ref_dvdl,3,eps_v,
     &                        trim(pre)//' dV/dL (v4)'//trim(rtag))
            end if
c
c     level 3  --  total and named AMOEBA energy components
c
            call analysis (e)
            call assert_real (esum,ref_e,eps_e,
     &                        trim(pre)//' analysis (v3)'//trim(rtag))
            if (checkm) then
               call check_engcnt (rpath,'Atomic Multipoles',em,nem,
     &                       eps_e,trim(pre)//' mpole (v3)'//trim(rtag))
            end if
            if (checkp) then
               call check_engcnt (rpath,'Polarization',ep,nep,
     &                       eps_e,trim(pre)//' polar (v3)'//trim(rtag))
            end if
            if (checkv) then
               call check_engcnt (rpath,'Van der Waals',ev,nev,
     &                       eps_e,trim(pre)//' vdw (v3)'//trim(rtag))
            end if
            if (use_charge) then
               call check_engcnt (rpath,'Charge-Charge',ec,nec,
     &                       eps_e,trim(pre)//' chg (v3)'//trim(rtag))
            end if
         end do
c
c     clean up this neighbor method variant
c
         deallocate (derivs)
         deallocate (refg)
         if (dolmda)  deallocate (ref_lg)
         call popdir
         call final
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine test_mutate_reprel  --  relative repulsion  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "test_mutate_reprel" runs fixtures 240 to 246, HIPPO Pauli
c     repulsion on the staged relative legs of a water box, where the
c     second ligand couples as one minus the van der Waals lambda and
c     the two ligands never interact: repulsion alone on the van der
c     Waals leg, then two water ligands under annihilation, the ligand
c     1 leg of fixture 239 with repulsion added for two ligands at the
c     same site, the van der Waals leg of the three leg schedule with
c     every other HIPPO term but dispersion under Ewald, and both ends
c     of the van der Waals leg, where one ligand is fully decoupled;
c     the "testlmda" central difference steps outside the lambda range
c     at those ends, so their lambda derivatives were checked against
c     one-sided differences inside it; fixture 246 puts the van der
c     Waals leg on two ligands at the same site
c
c
      subroutine test_mutate_reprel
      implicit none
c
c
      call test_mutate_calc ('water2',
     &   '240_water2_hip_rep_rels_vdwm_l040.key',
     &   '240_water2_hip_rep_rels_vdwm_l040.txt',
     &   '240_water2_hip_rep_rels_vdwm_l040',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '241_water2_hip_rep_rels_vdwm_annih_l030.key',
     &   '241_water2_hip_rep_rels_vdwm_annih_l030.txt',
     &   '241_water2_hip_rep_rels_vdwm_annih_l030',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2ovl',
     &   '242_water2ovl_hip_rep_rels_lig1_ex3_l085.key',
     &   '242_water2ovl_hip_rep_rels_lig1_ex3_l085.txt',
     &   '242_water2ovl_hip_rep_rels_lig1_ex3_l085',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '243_water2_hip_rep_rels3_l050.key',
     &   '243_water2_hip_rep_rels3_l050.txt',
     &   '243_water2_hip_rep_rels3_l050',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '244_water2_hip_rep_rels_vdwm_l000.key',
     &   '244_water2_hip_rep_rels_vdwm_l000.txt',
     &   '244_water2_hip_rep_rels_vdwm_l000',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '245_water2_hip_rep_rels_vdwm_l100.key',
     &   '245_water2_hip_rep_rels_vdwm_l100.txt',
     &   '245_water2_hip_rep_rels_vdwm_l100',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2ovl',
     &   '246_water2ovl_hip_rep_rels_vdwm_l030.key',
     &   '246_water2ovl_hip_rep_rels_vdwm_l030.txt',
     &   '246_water2ovl_hip_rep_rels_vdwm_l030',
     &   .false., .false., .false., .true.,  .true.)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine test_mutate_dsprel  --  relative dispersion  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "test_mutate_dsprel" runs fixtures 247 to 251, HIPPO damped
c     dispersion under Ewald summation on the staged relative legs of
c     a water box, where reciprocal space carries the environment and
c     the two ligands as separate densities: the van der Waals leg,
c     then two water ligands under annihilation, both ends of the van
c     der Waals leg, whose lambda derivatives were checked against
c     one-sided differences, and the three leg schedule with every
c     HIPPO term under Ewald; 281 annihilates the whole box at lambda
c     zero, where the energy, the reciprocal space and self terms and
c     the lambda derivatives must all vanish
c
c
      subroutine test_mutate_dsprel
      implicit none
c
c
      call test_mutate_calc ('water2',
     &   '247_water2_hip_dsp_ewald_rels_vdwm_l040.key',
     &   '247_water2_hip_dsp_ewald_rels_vdwm_l040.txt',
     &   '247_water2_hip_dsp_ewald_rels_vdwm_l040',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '248_water2_hip_dsp_ewald_rels_vdwm_annih_l040.key',
     &   '248_water2_hip_dsp_ewald_rels_vdwm_annih_l040.txt',
     &   '248_water2_hip_dsp_ewald_rels_vdwm_annih_l040',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '249_water2_hip_dsp_ewald_rels_vdwm_l000.key',
     &   '249_water2_hip_dsp_ewald_rels_vdwm_l000.txt',
     &   '249_water2_hip_dsp_ewald_rels_vdwm_l000',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '250_water2_hip_dsp_ewald_rels_vdwm_l100.key',
     &   '250_water2_hip_dsp_ewald_rels_vdwm_l100.txt',
     &   '250_water2_hip_dsp_ewald_rels_vdwm_l100',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '251_water2_hip_full_rels3_l050.key',
     &   '251_water2_hip_full_rels3_l050.txt',
     &   '251_water2_hip_full_rels3_l050',
     &   .true.,  .true.,  .false., .true.,  .true.)
      call test_mutate_calc ('water2',
     &   '281_water2_hip_dsp_ewald_annih_all_l00.key',
     &   '281_water2_hip_dsp_ewald_annih_all_l00.txt',
     &   '281_water2_hip_dsp_ewald_annih_all_l00',
     &   .false., .false., .false., .true.,  .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_fixchg  --  fixed charge fixtures  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_fixchg" runs fixtures 252 to 257, the soft core
c     Lennard-Jones and partial charge terms of the fixed charge force
c     fields with their lambda derivatives: a TIP3P water box under the
c     AMBER parameters whose two ligand waters sit at the same site on
c     the staged relative legs, the charge leg and the van der Waals
c     leg inside each leg and at its ends, where a dead ligand must be
c     skipped and not give zero times an infinite distance; then the
c     Trp-cage under CHARMM19 with both terms at both ends of an
c     absolute decoupling; the lambda derivatives at the ends were
c     checked against one-sided differences
c
c
      subroutine test_mutate_fixchg
      implicit none
c
c
      call test_mutate_calc ('tip3ovl',
     &   '252_tip3ovl_amber_rels_lig1_l050.key',
     &   '252_tip3ovl_amber_rels_lig1_l050.txt',
     &   '252_tip3ovl_amber_rels_lig1_l050',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('tip3ovl',
     &   '253_tip3ovl_amber_rels_vdwm_l040.key',
     &   '253_tip3ovl_amber_rels_vdwm_l040.txt',
     &   '253_tip3ovl_amber_rels_vdwm_l040',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('tip3ovl',
     &   '254_tip3ovl_amber_rels_lig1_l000.key',
     &   '254_tip3ovl_amber_rels_lig1_l000.txt',
     &   '254_tip3ovl_amber_rels_lig1_l000',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('tip3ovl',
     &   '255_tip3ovl_amber_rels_vdwm_l100.key',
     &   '255_tip3ovl_amber_rels_vdwm_l100.txt',
     &   '255_tip3ovl_amber_rels_vdwm_l100',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('../chglj/trp_charmm',
     &   '256_trp_charmm_both_l000.key',
     &   '256_trp_charmm_both_l000.txt',
     &   '256_trp_charmm_both_l000',
     &   .false., .false., .true.,  .true.,  .true.)
      call test_mutate_calc ('../chglj/trp_charmm',
     &   '257_trp_charmm_both_l100.key',
     &   '257_trp_charmm_both_l100.txt',
     &   '257_trp_charmm_both_l100',
     &   .false., .false., .true.,  .true.,  .true.)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_mutate_tip4  --  four-site water box  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_mutate_tip4" runs fixtures 258 to 277, the soft core
c     Lennard-Jones and partial charge terms with their lambda
c     derivatives on a minimized box of rigid TIP4P water, whose
c     charge sits on the extra site and whose gradient and lambda
c     force derivative on that site are moved onto the H-O-H atoms;
c     each of the double loop, neighbor list and method of lights
c     variants is run under Ewald summation and under a plain cutoff
c     with a taper, with both terms, with the charges or the
c     Lennard-Jones term alone and its own soft core exponents, under
c     decoupling and annihilation, at both ends of lambda, and on the
c     staged relative legs, including two ligand waters at the same
c     site; the energy, gradient, virial and components of the
c     absolute fixtures were taken from the code before these lambda
c     derivatives, which gives the same values, while the relative
c     legs, which that code did not allow for these terms, and the
c     soft core exponents it did not read come from the new code; the
c     lambda derivatives were checked against central differences, and
c     at the ends of lambda against one-sided differences
c
c
      subroutine test_mutate_tip4
      implicit none
c
c
      call test_mutate_calc ('tip4box',
     &   '258_tip4_ew_both_l050.key',
     &   '258_tip4_ew_both_l050.txt',
     &   '258_tip4_ew_both_l050',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '259_tip4_ew_both_annih_l030.key',
     &   '259_tip4_ew_both_annih_l030.txt',
     &   '259_tip4_ew_both_annih_l030',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '260_tip4_ew_chg_l040.key',
     &   '260_tip4_ew_chg_l040.txt',
     &   '260_tip4_ew_chg_l040',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '261_tip4_ew_lj_l060.key',
     &   '261_tip4_ew_lj_l060.txt',
     &   '261_tip4_ew_lj_l060',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '262_tip4_ew_both_l000.key',
     &   '262_tip4_ew_both_l000.txt',
     &   '262_tip4_ew_both_l000',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '263_tip4_ew_both_l100.key',
     &   '263_tip4_ew_both_l100.txt',
     &   '263_tip4_ew_both_l100',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '264_tip4_cut_both_l050.key',
     &   '264_tip4_cut_both_l050.txt',
     &   '264_tip4_cut_both_l050',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '265_tip4_cut_both_annih_l030.key',
     &   '265_tip4_cut_both_annih_l030.txt',
     &   '265_tip4_cut_both_annih_l030',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '266_tip4_cut_chg_l040.key',
     &   '266_tip4_cut_chg_l040.txt',
     &   '266_tip4_cut_chg_l040',
     &   .false., .false., .false., .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '267_tip4_cut_lj_soft_l060.key',
     &   '267_tip4_cut_lj_soft_l060.txt',
     &   '267_tip4_cut_lj_soft_l060',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '268_tip4_cut_both_l000.key',
     &   '268_tip4_cut_both_l000.txt',
     &   '268_tip4_cut_both_l000',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '269_tip4_cut_both_l100.key',
     &   '269_tip4_cut_both_l100.txt',
     &   '269_tip4_cut_both_l100',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '270_tip4_ew_rels_lig1_l050.key',
     &   '270_tip4_ew_rels_lig1_l050.txt',
     &   '270_tip4_ew_rels_lig1_l050',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '271_tip4_ew_rels_lig2_l040.key',
     &   '271_tip4_ew_rels_lig2_l040.txt',
     &   '271_tip4_ew_rels_lig2_l040',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '272_tip4_ew_rels_vdwm_l040.key',
     &   '272_tip4_ew_rels_vdwm_l040.txt',
     &   '272_tip4_ew_rels_vdwm_l040',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '273_tip4_ew_rels3_l015.key',
     &   '273_tip4_ew_rels3_l015.txt',
     &   '273_tip4_ew_rels3_l015',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '274_tip4_cut_rels3_l085.key',
     &   '274_tip4_cut_rels3_l085.txt',
     &   '274_tip4_cut_rels3_l085',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4box',
     &   '275_tip4_cut_rels_vdwm_l060.key',
     &   '275_tip4_cut_rels_vdwm_l060.txt',
     &   '275_tip4_cut_rels_vdwm_l060',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4ovl',
     &   '276_tip4ovl_ew_rels_lig1_l050.key',
     &   '276_tip4ovl_ew_rels_lig1_l050.txt',
     &   '276_tip4ovl_ew_rels_lig1_l050',
     &   .false., .false., .true. , .true.,  .true.)
      call test_mutate_calc ('tip4ovl',
     &   '277_tip4ovl_cut_rels_vdwm_l100.key',
     &   '277_tip4ovl_cut_rels_vdwm_l100.txt',
     &   '277_tip4ovl_cut_rels_vdwm_l100',
     &   .false., .false., .true. , .true.,  .true.)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine test_mutate_dsprelne  --  relative dispersion  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "test_mutate_dsprelne" runs fixture 278, HIPPO damped dispersion
c     without Ewald summation on the van der Waals leg of a relative
c     calculation with two water ligands at the same site, so the
c     energy holds the pairs between the two ligands, which never
c     interact, to zero
c
c
      subroutine test_mutate_dsprelne
      implicit none
c
c
      call test_mutate_calc ('water2ovl',
     &   '278_water2ovl_hip_dsp_rels_vdwm_l030.key',
     &   '278_water2ovl_hip_dsp_rels_vdwm_l030.txt',
     &   '278_water2ovl_hip_dsp_rels_vdwm_l030',
     &   .false., .false., .false., .true.,  .true.)
      return
      end
