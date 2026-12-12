c
c
c     ###################################################
c     ##  COPYRIGHT (C)  1992  by  Jay William Ponder  ##
c     ##              All Rights Reserved              ##
c     ###################################################
c
c     ###############################################################
c     ##                                                           ##
c     ##  module potent  --  usage of potential energy components  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     use_bond    logical flag governing use of bond stretch potential
c     use_angle   logical flag governing use of angle bend potential
c     use_strbnd  logical flag governing use of stretch-bend potential
c     use_urey    logical flag governing use of Urey-Bradley potential
c     use_angang  logical flag governing use of angle-angle cross term
c     use_opbend  logical flag governing use of out-of-plane bend term
c     use_opdist  logical flag governing use of out-of-plane distance
c     use_improp  logical flag governing use of improper dihedral term
c     use_imptor  logical flag governing use of improper torsion term
c     use_tors    logical flag governing use of torsional potential
c     use_pitors  logical flag governing use of pi-system torsion term
c     use_strtor  logical flag governing use of stretch-torsion term
c     use_angtor  logical flag governing use of angle-torsion term
c     use_tortor  logical flag governing use of torsion-torsion term
c     use_tbias   logical flag governing use of torsional bias term
c     use_vdw     logical flag governing use of van der Waals potential
c     use_repel   logical flag governing use of Pauli repulsion term
c     use_disp    logical flag governing use of dispersion potential
c     use_charge  logical flag governing use of charge-charge potential
c     use_chgdpl  logical flag governing use of charge-dipole potential
c     use_dipole  logical flag governing use of dipole-dipole potential
c     use_mpole   logical flag governing use of multipole potential
c     use_polar   logical flag governing use of polarization term
c     use_chgtrn  logical flag governing use of charge transfer term
c     use_chgflx  logical flag governing use of charge flux term
c     use_rxnfld  logical flag governing use of reaction field term
c     use_solv    logical flag governing use of continuum solvation term
c     use_metal   logical flag governing use of ligand field term
c     use_geom    logical flag governing use of geometric restraints
c     use_extra   logical flag governing use of extra potential term
c     use_born    logical flag governing use of Born radii values
c     use_orbit   logical flag governing use of pisystem computation
c     use_mutate  logical flag governing use of hybrid potential terms
c     use_colvar  logical flag governing use of collective variable
c                   restraints
c     use_nn      logical flag that neural network terms coupled to
c                   lambda are named, which only Tinker9 evaluates
c
c
      module potent
      implicit none
      logical use_bond,use_angle
      logical use_strbnd,use_urey
      logical use_angang,use_opbend
      logical use_opdist,use_improp
      logical use_imptor,use_tors
      logical use_pitors,use_strtor
      logical use_angtor,use_tortor
      logical use_tbias
      logical use_vdw,use_repel
      logical use_disp,use_charge
      logical use_chgdpl,use_dipole
      logical use_mpole,use_polar
      logical use_chgtrn,use_chgflx
      logical use_rxnfld,use_solv
      logical use_metal,use_geom
      logical use_extra,use_born
      logical use_orbit,use_mutate
      logical use_colvar
      logical use_nn
      save
      end
