c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_testgrad  --  testgrad program tests  ##
c     ##                                                        ##
c     ############################################################
c
c
c     this file collects Tinker system tests that run the "testgrad"
c     program as a subprocess and compare its output against a stored
c     reference with a floating-point tolerance
c
c     cases 12 to 15 weight HIPPO water multipoles by atom group with
c     charge flux active, so the flux potential must carry the group
c     weight; they cover the double loop and the multipole list, with
c     and without lambda derivatives from "empole4"
c
c     case 16 decouples a ligand with Ewald dispersion, whose
c     reciprocal space part combines two rescaled sums
c
c     case 17 weights HIPPO water charge transfer by atom group in
c     a box small enough for its cutoff to reach replicate cells, so
c     the replicate loop must apply the group weight only once
c
c     case 18 decouples a HIPPO DMSO from its liquid through Pauli
c     repulsion alone, with a non-integer REPEL-SOFTCORE exponent and
c     shift shape, by neighbor list
c
c     case 19 decouples a HIPPO DMSO from its liquid through damped
c     dispersion alone, with a DISP-SOFTCORE switch radius that reaches
c     the closest mutated pairs and non-integer exponents, under Ewald
c     summation by neighbor list
c
c     case 20 puts two HIPPO DMSO molecules in a box small enough for
c     the Ewald dispersion cutoff to reach replicate cells holding
c     images of bonded partners, which must not carry the exclusion
c     scale, and case 21 weights a DMSO by atom group under Ewald
c     dispersion, which must scale the damping derivative as well
c
c     cases 22 and 23 hand the AMOEBA water hal tail to an undamped
c     Ewald dispersion sum across a wide vdw switch, by neighbor list
c     beside the vdw list and in a box small enough for replicates
c
c     case 24 repeats case 23 with explicit damped dispersion values
c     on every site, so the handoff weight multiplies the squared
c     damping factor in the real space Ewald dispersion pair term
c
c     case 25 repeats case 22 without the neighbor list, giving the
c     oxygen class an explicit undamped value far from its mapped one
c     and zeroing one oxygen by atom, so only the hydrogens are mapped
c     from hal and the zeroed site drops out of the dispersion sum
c
c     case 26 repeats case 22 with an Ewald dispersion cutoff beyond
c     the vdw cutoff, where the dispersion tail carries its full weight
c
c     case 22 with a vdw long range correction must reproduce case 22,
c     since the Ewald dispersion tail replaces the correction
c
c     case 27 adds a torsional bias with three Fourier terms to the
c     guest torsions of case 7, which prints the bias energy as an
c     extra component
c
c     cases 28 to 31 give the AMOEBA water the bond and angle charge
c     flux of HIPPO water, so charge flux meets Thole damped multipoles
c     with no charge penetration and no lambda: multipoles alone by
c     double loop and under Ewald, then with mutual polarization
c
c
      subroutine test_testgrad
      implicit none
c
c
      call test_testgrad_case ('01_water_ye_m10v10','water2')
      call test_testgrad_case ('02_water_ye_m05v05','water2')
      call test_testgrad_case ('03_water_ye_m00v00','water2')
      call test_testgrad_case ('04_water_ast_ye_l10','water2')
      call test_testgrad_case ('05_water_ast_ye_l05','water2')
      call test_testgrad_case ('06_water_ast_ye_l00','water2')
      call test_testgrad_case ('07_g3','g3')
      call test_testgrad_case ('08_g3_nlist','g3')
      call test_testgrad_case ('09_aplus_thole0','tetramer')
      call test_testgrad_case ('10_aplus_polpair','tetramer')
      call test_testgrad_case ('11_hippo_ast_l05','dmso')
      call test_testgrad_case ('12_hipwat_group_inter','hipwat')
      call test_testgrad_case ('13_hipwat_group_inter_mlist','hipwat')
      call test_testgrad_case ('14_hipwat_group_ost_l04','hipwat')
      call test_testgrad_case ('15_hipwat_group_ost_mlist_l04',
     &                         'hipwat')
      call test_testgrad_case ('16_hippo_dewald_dec_l05','dmso')
      call test_testgrad_case ('17_hipwat_group_ct_replica','hipwat')
      call test_testgrad_case ('18_hippo_rep_sc_real_l04','dmso')
      call test_testgrad_case ('19_hippo_disp_sc_l04','dmso')
      call test_testgrad_case ('20_hippo_dewald_replica_l04','dmso2')
      call test_testgrad_case ('21_hippo_dewald_group_l04','dmso')
      call test_testgrad_case ('22_water_dhal_nlist','water2')
      call test_testgrad_case ('23_water_dhal_replica','water2')
      call test_testgrad_case ('24_water_dhal_damp','water2')
      call test_testgrad_case ('25_water_dhal_override','water2')
      call test_testgrad_case ('26_water_dhal_beyond_vcut','water2')
      call test_testgrad_case ('27_g3_tbias','g3')
      call test_testgrad_case ('28_water_flux','water2')
      call test_testgrad_case ('29_water_flux_ewald','water2')
      call test_testgrad_case ('30_water_pol_flux','water2')
      call test_testgrad_case ('31_water_pol_flux_ewald','water2')
      call test_testgrad_ref ('22_water_dhal_nlist_vcorr','water2',
     &                        '22_water_dhal_nlist')
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine test_testgrad_case  --  one testgrad case  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "test_testgrad_case" runs "testgrad" on the given coordinates with
c     the key file and reference that share the given base name,
c     computing both the analytical and the numerical gradient, and
c     checks the full program output against the reference; the
c     tolerance is loose enough to absorb the finite difference noise in
c     the numerical gradient
c
c
      subroutine test_testgrad_case (base,xyz)
      implicit none
      character*(*) base,xyz
c
c
      call test_testgrad_ref (base,xyz,base)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine test_testgrad_ref  --  case on other ref  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "test_testgrad_ref" runs a testgrad case whose key file must
c     reproduce the reference of another case
c
c
      subroutine test_testgrad_ref (base,xyz,ref)
      implicit none
      integer ist
      logical skiptest
      character*(*) base,xyz,ref
      character*240 rpath
      character*512 args
c
c
      if (skiptest('test_testgrad_'//base,'testgrad',3))  return
      call pushdir ('file/testgrad')
      call execute_command_line ('rm -f out.txt')
c
c     the trailing answer declines the per-component breakdown that
c     "testgrad" only offers for systems above one hundred atoms
c
      args = '-k '//base//'.key '//xyz//' Y Y 0.00001 N'
      call run_prog ('testgrad',trim(args),'out.txt',ist)
      if (ist .eq. -1) then
         call popdir
         return
      end if
      call refpath ('testgrad',ref//'.txt',rpath)
      call assert_files (rpath,'out.txt',1.0d-3,'test_testgrad '//base)
      call execute_command_line ('rm -f out.txt')
      call popdir
      return
      end
