c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine refreshsublmda  --  refresh active sublambdas  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "refreshsublmda" maps the main lambda onto the component
c     sublambdas and installs the resulting electrostatic state
c
c
      subroutine refreshsublmda
      use dlmda
      use mutant
      implicit none
c
c
c     return when no main lambda drives the sublambda maps
c
      if (.not. use_mainlmda)  return
c
c     update sublambdas, mapping derivatives and endpoint flags
c
      call mapsublmda (lambda)
c
c     the ordinary energy routines consume the installed parameter
c     arrays instead of applying elambda themselves
c
      call altelec
      return
      end
c
c
c     #########################################################
c     ##                                                     ##
c     ##  subroutine grpscale  --  coupling scale per group  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "grpscale" returns the scale applied to the environment and to
c     each ligand group at the coupling value "lmda", along with its
c     derivative with respect to "lmda", for the electrostatic and
c     polarization parameters at elambda and for the neural network
c     coupling at nnlambda; the environment is unscaled, the coupled
c     ligand carries "lmda", and on the staged relative schedule the
c     other ligand is uncoupled
c
c
      subroutine grpscale (lmda,sc,dsc)
      use dlmda
      use mutant
      implicit none
      real*8 lmda
      real*8 sc(0:2)
      real*8 dsc(0:2)
c
c
c     the first ligand group charges unless the leg charges the second
c
      sc(0) = 1.0d0
      dsc(0) = 0.0d0
      sc(1) = lmda
      dsc(1) = 1.0d0
      sc(2) = 0.0d0
      dsc(2) = 0.0d0
      if (use_rel .and. relstage.eq.'LIG2') then
         sc(1) = 0.0d0
         dsc(1) = 0.0d0
         sc(2) = lmda
         dsc(2) = 1.0d0
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine grpvlmda  --  van der Waals lambda of a group  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "grpvlmda" returns the van der Waals lambda "vlmd" seen by the
c     pairs of ligand group "ig" and the sign "vsgn" of its derivative
c     with respect to vlambda, where the second ligand of a relative
c     dual topology couples as the complement of vlambda
c
c
      subroutine grpvlmda (ig,vlmd,vsgn)
      use mutant
      implicit none
      integer ig
      real*8 vlmd,vsgn
c
c
c     the first ligand group couples as vlambda itself
c
      vlmd = vlambda
      vsgn = 1.0d0
      if (ig .eq. 2) then
         vlmd = 1.0d0 - vlambda
         vsgn = -1.0d0
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine grpsoft  --  soft core lambda terms by group  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "grpsoft" sets the soft core scale "lsc" and shift "shf" of each
c     ligand group for the form shared by the buffered 14-7 potential
c     and the Pauli repulsion, with scale lambda^n and shift equal to
c     alpha*lambda^m*(1-lambda)^p, where "pw" is n, "alpha" is alpha,
c     "pm" is m and "pp" is p
c
c
      subroutine grpsoft (pw,alpha,pm,pp,lsc,shf)
      implicit none
      integer ig
      real*8 pw,alpha,pm,pp
      real*8 vlmd,vsgn
      real*8 shf1,shf2
      real*8 lsc(2)
      real*8 shf(2)
c
c
c     set the soft core lambda terms for each ligand group
c
      do ig = 1, 2
         call grpvlmda (ig,vlmd,vsgn)
         lsc(ig) = vlmd**pw
         call lmdapow (vlmd,alpha,pm,pp,.false.,shf(ig),shf1,shf2)
      end do
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine grpsoft4  --  soft core terms and lambda derivs  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "grpsoft4" sets the soft core terms of each ligand group as in
c     "grpsoft" along with the factors needed for their first and
c     second derivatives with respect to the group lambda, where
c     "lsc1" and "lsc2" hold the scale over lambda and lambda squared,
c     and "shf1" and "shf2" hold lambda and lambda squared times the
c     shift derivatives, so that no power of lambda goes negative;
c     "lsc1" also carries the sign of the derivative of the group
c     lambda with respect to vlambda, which is negative for a second
c     ligand group, and the second derivative factors are only set
c     when requested
c
c
      subroutine grpsoft4 (pw,alpha,pm,pp,lsc,shf,lsc1,lsc2,shf1,shf2)
      use dlmda
      implicit none
      integer ig
      real*8 pw,alpha,pm,pp
      real*8 vlmd,vsgn
      real*8 lsc(2),shf(2)
      real*8 lsc1(2),lsc2(2)
      real*8 shf1(2),shf2(2)
c
c
c     set the soft core terms and their lambda derivative factors
c
      do ig = 1, 2
         call grpvlmda (ig,vlmd,vsgn)
         lsc(ig) = vlmd**pw
         lsc1(ig) = vsgn * vlmd**(pw-1.0d0)
         lsc2(ig) = 0.0d0
         if (use_d2lmda)  lsc2(ig) = vlmd**(pw-2.0d0)
         call lmdapow (vlmd,alpha,pm,pp,use_d2lmda,shf(ig),shf1(ig),
     &                 shf2(ig))
      end do
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine grpsoftd  --  soft core terms with raw derivs  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "grpsoftd" sets the soft core scale "lsc" and shift "shf" of each
c     ligand group as in "grpsoft", along with their first and second
c     derivatives with respect to vlambda, which are not factored by
c     powers of the group lambda as in "grpsoft4", so a linear lambda
c     scale keeps a finite second derivative at zero lambda; the first
c     derivatives carry the sign of the derivative of the group lambda
c     with respect to vlambda, and the second derivatives are only set
c     when requested
c
c
      subroutine grpsoftd (pw,alpha,pm,pp,lsc,dlsc,d2lsc,shf,dshf,d2shf)
      use dlmda
      implicit none
      integer ig
      real*8 pw,alpha,pm,pp
      real*8 vlmd,vsgn
      real*8 a,da,d2a
      real*8 b,db,d2b
      real*8 lsc(2),dlsc(2),d2lsc(2)
      real*8 shf(2),dshf(2),d2shf(2)
c
c
c     the shift is alpha times a power of lambda and of one minus
c     lambda, so its derivatives follow from the product rule
c
      do ig = 1, 2
         call grpvlmda (ig,vlmd,vsgn)
         call lmdapwr (vlmd,pw,use_d2lmda,lsc(ig),dlsc(ig),d2lsc(ig))
         call lmdapwr (vlmd,pm,use_d2lmda,a,da,d2a)
         call lmdapwr (1.0d0-vlmd,pp,use_d2lmda,b,db,d2b)
         dlsc(ig) = vsgn * dlsc(ig)
         shf(ig) = alpha * a * b
         dshf(ig) = vsgn * alpha * (da*b-a*db)
         d2shf(ig) = alpha * (d2a*b-2.0d0*da*db+a*d2b)
      end do
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine grpsoftp  --  soft core derivative products  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "grpsoftp" sets the soft core scale "lsc" and shift "shf" of each
c     ligand group as in "grpsoft", along with the coefficients of the
c     vlambda derivatives of a pair energy equal to the scale L times a
c     function T of the shift h, where the first derivative is a1*T +
c     b1*T' and the second derivative is a2*T + b2*T' + c2*T"; so a1 is
c     L', b1 is L*h', a2 is L", b2 is 2*L'*h' + L*h" and c2 is L*h'^2
c
c     each product is expanded into powers of the group lambda and of
c     one minus it, so it takes its true limit at an endpoint, even for
c     a linear scale or a shift whose own derivative diverges; a1 and
c     b1 carry the sign of the derivative of the group lambda with
c     respect to vlambda, and a2, b2 and c2 are zero unless second
c     derivatives are requested
c
c
      subroutine grpsoftp (pw,alpha,pm,pp,lsc,shf,a1,b1,a2,b2,c2)
      use dlmda
      implicit none
      integer ig
      real*8 pw,alpha,pm,pp
      real*8 vlmd,vsgn
      real*8 asq,q1,q2,q3
      real*8 lsc(2),shf(2)
      real*8 a1(2),b1(2)
      real*8 a2(2),b2(2),c2(2)
c
c
c     get the scale, the shift and the first derivative coefficients
c
      asq = alpha * alpha
      do ig = 1, 2
         call grpvlmda (ig,vlmd,vsgn)
         lsc(ig) = vlmd**pw
         call lmdaprd (vlmd,alpha,pm,pp,shf(ig))
         call lmdaprd (vlmd,pw,pw-1.0d0,0.0d0,q1)
         a1(ig) = vsgn * q1
         call lmdaprd (vlmd,alpha*pm,pw+pm-1.0d0,pp,q1)
         call lmdaprd (vlmd,-alpha*pp,pw+pm,pp-1.0d0,q2)
         b1(ig) = vsgn * (q1+q2)
c
c     get the second derivative coefficients as requested
c
         a2(ig) = 0.0d0
         b2(ig) = 0.0d0
         c2(ig) = 0.0d0
         if (use_d2lmda) then
            call lmdaprd (vlmd,pw*(pw-1.0d0),pw-2.0d0,0.0d0,a2(ig))
            call lmdaprd (vlmd,alpha*pm*(2.0d0*pw+pm-1.0d0),
     &                    pw+pm-2.0d0,pp,q1)
            call lmdaprd (vlmd,-2.0d0*alpha*pp*(pw+pm),
     &                    pw+pm-1.0d0,pp-1.0d0,q2)
            call lmdaprd (vlmd,alpha*pp*(pp-1.0d0),
     &                    pw+pm,pp-2.0d0,q3)
            b2(ig) = q1 + q2 + q3
            call lmdaprd (vlmd,asq*pm*pm,
     &                    pw+2.0d0*pm-2.0d0,2.0d0*pp,q1)
            call lmdaprd (vlmd,-2.0d0*asq*pm*pp,
     &                    pw+2.0d0*pm-1.0d0,2.0d0*pp-1.0d0,q2)
            call lmdaprd (vlmd,asq*pp*pp,
     &                    pw+2.0d0*pm,2.0d0*pp-2.0d0,q3)
            c2(ig) = q1 + q2 + q3
         end if
      end do
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine grppcls  --  van der Waals pair class by group  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "grppcls" sets the class "mutcls" of the van der Waals type
c     pairs between the environment (group 0) and the ligand groups,
c     where -1 marks a pair that is skipped, 0 a pair at full weight,
c     and 1 or 2 a pair scaled by the soft core of that ligand group
c
c     a ligand to environment pair takes the soft core of its ligand,
c     the pairs within a ligand keep full weight under decoupling but
c     take its soft core under annihilation, and the two ligands of a
c     relative dual topology never interact
c
c
      subroutine grppcls
      use mutant
      implicit none
      integer g
c
c
c     set the class of each pair of atom groups
c
      mutcls(0,0) = 0
      do g = 1, 2
         mutcls(0,g) = g
         mutcls(g,0) = g
         mutcls(g,g) = 0
         if (vcouple .eq. 1)  mutcls(g,g) = g
      end do
      mutcls(1,2) = -1
      mutcls(2,1) = -1
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine grpvwt  --  van der Waals pair weights by group  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "grpvwt" finds the weights "wg" of the van der Waals type pairs
c     between the environment (group 0) and the ligand groups for the
c     soft core lambda power "pw", along with their first and second
c     derivatives "dwg" and "d2wg" with respect to vlambda
c
c     a pair carries full weight, the lambda power of a ligand group
c     or no weight as its class from "grppcls" sets, which gives the
c     pair loops their soft core group as well
c
c
      subroutine grpvwt (pw,wg,dwg,d2wg)
      use dlmda
      use mutant
      implicit none
      integer g,h,c
      real*8 pw,vlmd,vsgn
      real*8 v(2),dv(2),d2v(2)
      real*8 wg(0:2,0:2)
      real*8 dwg(0:2,0:2)
      real*8 d2wg(0:2,0:2)
c
c
c     get the lambda power of each ligand group and its derivatives
c
      do g = 1, 2
         call grpvlmda (g,vlmd,vsgn)
         call lmdapwr (vlmd,pw,use_d2lmda,v(g),dv(g),d2v(g))
         dv(g) = vsgn * dv(g)
      end do
c
c     weight each pair of groups by its pair class
c
      do g = 0, 2
         do h = 0, 2
            c = mutcls(h,g)
            wg(h,g) = 0.0d0
            dwg(h,g) = 0.0d0
            d2wg(h,g) = 0.0d0
            if (c .eq. 0) then
               wg(h,g) = 1.0d0
            else if (c .gt. 0) then
               wg(h,g) = v(c)
               dwg(h,g) = dv(c)
               d2wg(h,g) = d2v(c)
            end if
         end do
      end do
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  function lmdadrv  --  lambda derivative of a term used  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "lmdadrv" tests whether a term whose lambda derivatives are
c     enabled by "use" must compute them, given the first and second
c     derivatives "dl" and "d2l" of its sublambda map; they are needed
c     while the map has slope, or curvature when second derivatives
c     are requested, since the chain rule zeroes them otherwise
c
c
      function lmdadrv (use,dl,d2l)
      use dlmda
      implicit none
      real*8 dl,d2l
      logical use,lmdadrv
c
c
      lmdadrv = use .and. (dl.ne.0.0d0
     &             .or. (use_d2lmda .and. d2l.ne.0.0d0))
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine vdlflags  --  van der Waals lambda deriv use  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "vdlflags" sets whether the terms that follow the van der Waals
c     lambda compute their first lambda derivatives, as "lmdadrv"
c     decides, and whether they also compute the second, force and
c     virial ones
c
c
      subroutine vdlflags (dodl,dod2)
      use dlmda
      implicit none
      logical dodl,dod2
      logical lmdadrv
c
c
c     the second derivatives are only needed alongside the first
c
      dodl = lmdadrv (use_vdlmda,dvldlmda,d2vldlmda2)
      dod2 = (dodl .and. use_d2lmda)
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine chgdlflags  --  partial charge lambda deriv use  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "chgdlflags" sets whether the partial charges take their first
c     lambda derivatives, as "lmdadrv" decides for the electrostatic
c     lambda, and whether they also take the second, force and virial
c     ones
c
c
      subroutine chgdlflags (dodl,dod2)
      use dlmda
      implicit none
      logical dodl,dod2
      logical lmdadrv
c
c
c     the second derivatives are only needed alongside the first
c
      dodl = lmdadrv (use_edlmda,deldlmda,d2eldlmda2)
      dod2 = (dodl .and. use_d2lmda)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine pdlflags  --  polarization lambda deriv use  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "pdlflags" sets whether the polarization terms take their first
c     lambda derivatives, as "lmdadrv" decides for the polarization
c     lambda, and whether they also take the second, force and virial
c     ones
c
c
      subroutine pdlflags (dodl,dod2)
      use dlmda
      implicit none
      logical dodl,dod2
      logical lmdadrv
c
c
c     the second derivatives are only needed alongside the first
c
      dodl = lmdadrv (use_pdlmda,dpldlmda,d2pldlmda2)
      dod2 = (dodl .and. use_d2lmda)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine chgdlmda  --  partial charge lambda derivs  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "chgdlmda" fills "dq" with the derivative of each partial charge
c     with respect to the electrostatic lambda, which is the original
c     charge times the slope of the "grpscale" scale of its group and
c     is zero outside the charging ligand
c
c
      subroutine chgdlmda (dq)
      use atoms
      use charge
      use dlmda
      use mutant
      implicit none
      integer i,k
      real*8 sc(0:2),dsc(0:2)
      real*8 dq(*)
c
c
c     each charge is linear in the scale of its own group
c
      do i = 1, n
         dq(i) = 0.0d0
      end do
      call grpscale (elambda,sc,dsc)
      do i = 1, nion
         k = iion(i)
         dq(k) = pchgorig(k) * dsc(mutg(k))
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine dlprod  --  lambda derivative of a product  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "dlprod" finds the first lambda derivative "d1" of a product of
c     two group scales "si" and "sk" with lambda derivatives "dsi" and
c     "dsk", each linear in lambda, along with, if "dod2" is set, its
c     second derivative "d2"
c
c
      subroutine dlprod (si,sk,dsi,dsk,dod2,d1,d2)
      implicit none
      real*8 si,sk,dsi,dsk
      real*8 d1,d2
      logical dod2
c
c
      d1 = dsi*sk + si*dsk
      if (dod2)  d2 = 2.0d0 * dsi * dsk
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine dlcscale  --  partial charge pair lambda terms  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "dlcscale" takes the energy "e" and the distance derivatives
c     "de" and "dc" of a partial charge pair found for a unit charge
c     product, finds the first lambda derivative "dlambda" from the
c     charges "qi" and "qk" and their lambda derivatives "dqi" and
c     "dqk", along with, if "mutd2" is set, the second derivative
c     "dlambda2" and the lambda derivatives "dlde" and "dldc" of the
c     distance derivatives, then scales the pair terms by the charge
c     product
c
c
      subroutine dlcscale (qi,qk,dqi,dqk,mutd2,e,de,dc,dlambda,
     &                     dlambda2,dlde,dldc)
      implicit none
      real*8 qi,qk,dqi,dqk
      real*8 e,de,dc
      real*8 qik,dqik,d2qik
      real*8 dlambda,dlambda2
      real*8 dlde,dldc
      logical mutd2
c
c
c     the energy is linear in each charge of the pair
c
      qik = qi * qk
      call dlprod (qi,qk,dqi,dqk,mutd2,dqik,d2qik)
      dlambda = dqik * e
      if (mutd2) then
         dlambda2 = d2qik * e
         dlde = dqik * de
         dldc = dqik * dc
      end if
      e = qik * e
      de = qik * de
      dc = qik * dc
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine dlcpair  --  pair lambda force and virial  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "dlcpair" adds the lambda derivative "dldx", "dldy", "dldz" of
c     the gradient of a central pair of atoms "i" and "k" separated
c     by "xr", "yr", "zr" to the force array "dfl" and its virial to
c     "dvir"
c
c
      subroutine dlcpair (i,k,xr,yr,zr,dldx,dldy,dldz,dfl,dvir)
      implicit none
      integer i,k
      real*8 xr,yr,zr
      real*8 dldx,dldy,dldz
      real*8 dfl(3,*)
      real*8 dvir(3,3)
c
c
      dfl(1,i) = dfl(1,i) + dldx
      dfl(2,i) = dfl(2,i) + dldy
      dfl(3,i) = dfl(3,i) + dldz
      dfl(1,k) = dfl(1,k) - dldx
      dfl(2,k) = dfl(2,k) - dldy
      dfl(3,k) = dfl(3,k) - dldz
      call dlcvir (xr,yr,zr,dldx,dldy,dldz,dvir)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine dlcvir  --  pair lambda derivative virial  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "dlcvir" adds to "dvir" the virial of the lambda derivative
c     "dldx", "dldy", "dldz" of the gradient of a central pair whose
c     separation is "xr", "yr", "zr"
c
c
      subroutine dlcvir (xr,yr,zr,dldx,dldy,dldz,dvir)
      implicit none
      real*8 xr,yr,zr
      real*8 dldx,dldy,dldz
      real*8 vxx,vyx,vzx
      real*8 vyy,vzy,vzz
      real*8 dvir(3,3)
c
c
      vxx = xr * dldx
      vyx = yr * dldx
      vzx = zr * dldx
      vyy = yr * dldy
      vzy = zr * dldy
      vzz = zr * dldz
      dvir(1,1) = dvir(1,1) + vxx
      dvir(2,1) = dvir(2,1) + vyx
      dvir(3,1) = dvir(3,1) + vzx
      dvir(1,2) = dvir(1,2) + vyx
      dvir(2,2) = dvir(2,2) + vyy
      dvir(3,2) = dvir(3,2) + vzy
      dvir(1,3) = dvir(1,3) + vzx
      dvir(2,3) = dvir(2,3) + vzy
      dvir(3,3) = dvir(3,3) + vzz
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine ctlmdasc  --  charge transfer lambda scale  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "ctlmdasc" returns the scale applied to charge transfer pairs
c     for each pair of atom groups, along with its first and second
c     derivatives with respect to the polarization lambda, and flags
c     the group pairs that carry energy or, when "dodl" is set, a
c     lambda derivative; a pair is scaled by the product of the two
c     group scales from "grpscale", as for the multipoles, so in a
c     staged relative leg the other ligand is annihilated and the
c     two ligands never interact
c
c     charge transfer stays in single topology even when polarization
c     uses dual topology, since it is pairwise additive and the path
c     between the shared end states leaves the free energy unchanged
c
c
      subroutine ctlmdasc (dodl,sc,dsc,d2sc,live)
      use mutant
      implicit none
      integer i,k
      real*8 g(0:2),dg(0:2)
      real*8 sc(0:2,0:2)
      real*8 dsc(0:2,0:2)
      real*8 d2sc(0:2,0:2)
      logical dodl
      logical live(0:2,0:2)
c
c
c     take the product of the two group scales
c
      call grpscale (plambda,g,dg)
      do i = 0, 2
         do k = 0, 2
            sc(k,i) = g(k) * g(i)
            call dlprod (g(k),g(i),dg(k),dg(i),.true.,dsc(k,i),
     &                   d2sc(k,i))
         end do
      end do
c
c     a group pair is live while it carries energy or a needed
c     lambda derivative
c
      do i = 0, 2
         do k = 0, 2
            live(k,i) = (sc(k,i) .ne. 0.0d0)
            if (dodl) then
               live(k,i) = (live(k,i) .or. dsc(k,i).ne.0.0d0
     &                         .or. d2sc(k,i).ne.0.0d0)
            end if
         end do
      end do
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine eleclive  --  live electrostatic groups  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "eleclive" flags the atom groups that carry multipoles,
c     polarizability or a lambda slope in the current evaluation;
c     the environment is always live, the charging ligand is live
c     unless it is held uncharged with no lambda derivative left to
c     take, its polarizability counting only with polarization, and
c     in a staged relative leg the other ligand never is;
c     a pair with a site outside the live groups contributes nothing,
c     so the pair loops skip it instead of forming zero times an
c     inverse distance for two sites that may overlap; "doskip" tells
c     the pair loops whether any atom lies outside the live groups
c
c
      subroutine eleclive (live,doskip)
      use atoms
      use dlmda
      use mutant
      use potent
      implicit none
      integer i
      real*8 g(0:2),dg(0:2)
      logical live(0:2)
      logical doskip
      logical edrv,pdrv,dead
      logical lmdadrv
c
c
c     a program that bypasses the mutation setup has no ligand groups,
c     so every atom is put in the environment for the pair loops
c
      if (allocated(mutg)) then
         if (size(mutg) .lt. n)  deallocate (mutg)
      end if
      if (.not. allocated(mutg)) then
         allocate (mutg(n))
         do i = 1, n
            mutg(i) = 0
         end do
      end if
c
c     a term keeps its lambda derivative as "lmdadrv" decides, as in
c     the "gradient" routine
c
      edrv = lmdadrv (use_edlmda,deldlmda,d2eldlmda2)
      pdrv = lmdadrv (use_pdlmda,dpldlmda,d2pldlmda2)
      dead = (elambda.eq.0.0d0 .and. .not.edrv .and. (.not.use_polar
     &           .or. (plambda.eq.0.0d0 .and. .not.pdrv)))
c
c     the environment is always live, and a ligand group only if it
c     is the one that charges, as "grpscale" sets it
c
      call grpscale (1.0d0,g,dg)
      live(0) = .true.
      do i = 1, 2
         live(i) = (g(i).ne.0.0d0 .and. .not.dead)
      end do
c
c     the pair loops test group membership only when some atom
c     belongs to a group that is not live
c
      doskip = .false.
      do i = 1, n
         if (.not. live(mutg(i)))  doskip = .true.
      end do
      return
      end
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine mapsublmda -- map from lambda to sublambda  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "mapsublmda" maps from the main lambda value "lmda" to the
c     collective variable, electrostatic, polarization, van der Waals
c     and neural network sublambdas
c
c
      subroutine mapsublmda (lmda)
      use dlmda
      use mutant
      implicit none
      real*8 lmda
c
c
c     the collective variable sublambda follows its own map, which no
c     leg of the staged relative schedule takes over
c
      if (use_cvlmdamap) then
         call sublmdamap (lmda,cvlmdamap,cvlmdaexp,cvlmdainvn,
     &                    cvlmdainveps,cvlmdaapmn,cvlmdaapmrho,
     &                    qntcvlmda0,qntcvlmda1,cvlambda,dcvldlmda,
     &                    d2cvldlmda2)
      end if
c
c     the staged relative schedule maps the sublambdas its own way
c
      if (use_rel) then
         call maprelstage (lmda)
         return
      end if
c
c     map the main lambda onto each sublambda a map drives
c
      if (use_plmdamap) then
         call sublmdamap (lmda,plmdamap,plmdaexp,plmdainvn,plmdainveps,
     &                    plmdaapmn,plmdaapmrho,qntplmda0,qntplmda1,
     &                    plambda,dpldlmda,d2pldlmda2)
      end if
      if (use_elmdamap) then
         call sublmdamap (lmda,elmdamap,elmdaexp,elmdainvn,elmdainveps,
     &                    elmdaapmn,elmdaapmrho,qntelmda0,qntelmda1,
     &                    elambda,deldlmda,d2eldlmda2)
      end if
      if (use_vlmdamap) then
         call sublmdamap (lmda,vlmdamap,vlmdaexp,vlmdainvn,vlmdainveps,
     &                    vlmdaapmn,vlmdaapmrho,qntvlmda0,qntvlmda1,
     &                    vlambda,dvldlmda,d2vldlmda2)
      end if
      if (use_nnlmdamap) then
         call sublmdamap (lmda,nnlmdamap,nnlmdaexp,nnlmdainvn,
     &                    nnlmdainveps,nnlmdaapmn,nnlmdaapmrho,
     &                    qntnnlmda0,qntnnlmda1,nnlambda,dnnldlmda,
     &                    d2nnldlmda2)
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine sublmdamap -- map one sublambda from lambda  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "sublmdamap" maps the main lambda "lmda" onto the sublambda of a
c     single term, taking the exponential, inverse power, asymmetric
c     power or quintic taper form named by "map", and returning that
c     sublambda with its first two derivatives with respect to the
c     main lambda
c
c
      subroutine sublmdamap (lmda,map,nexp,invn,inveps,apmn,apmrho,
     &                       qnt0,qnt1,sub,dsub,d2sub)
      implicit none
      integer nexp,invn
      integer apmn
      real*8 lmda,inveps
      real*8 apmrho
      real*8 qnt0,qnt1
      real*8 sub,dsub,d2sub
      real*8 taper,dtaper,d2taper
      character*3 map
c
c
      if (map .eq. 'EXP') then
         call lmdapwr (lmda,dble(nexp),.true.,sub,dsub,d2sub)
      else if (map .eq. 'INV') then
         call sublmdainvpower (lmda,invn,inveps,sub,dsub,d2sub)
      else if (map .eq. 'APM') then
         call sublmdaapm (lmda,apmn,apmrho,sub,dsub,d2sub)
      else
         call quintaper (lmda,qnt0,qnt1,taper,dtaper,d2taper)
         sub = 1.0d0 - taper
         dsub = -dtaper
         d2sub = -d2taper
      end if
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine maprelstage -- staged relative lambda mapping  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "maprelstage" maps the main lambda "lmda" onto the sublambdas of
c     the staged relative schedule, where each declared leg spans its
c     own range of the main lambda:
c
c        LIG2    remove the electrostatic coupling of ligand 2
c        LIGNN2  remove the neural network coupling of ligand 2
c        VDWM    morph van der Waals from ligand 2 onto ligand 1
c        LIG1    restore the electrostatic coupling of ligand 1
c        LIGNN1  restore the neural network coupling of ligand 1
c
c     van der Waals is a morph between the ligands, while the
c     electrostatic and neural network terms are couplings of one
c     ligand at a time that follow the same rule in "relstgcpl"; the
c     main lambda lies on the ligand 2 side of the morph, within it,
c     or on the ligand 1 side, which "relstage" records and which
c     selects the coupled ligand in "grpscale"; each leg walks the map
c     of its term on its own local coordinate, and polarization always
c     carries the electrostatic weight
c
c
      subroutine maprelstage (lmda)
      use dlmda
      use mutant
      implicit none
      real*8 lmda
      real*8 s,ds
c
c
c     find the side of the morph holding the main lambda
c
      call relstgside (lmda,s,ds)
c
c     van der Waals follows its map across the morph and sits at the
c     end of the morph on either side of it
c
      if (relstage .eq. 'VDWM') then
         call sublmdamap (s,vlmdamap,vlmdaexp,vlmdainvn,vlmdainveps,
     &                    vlmdaapmn,vlmdaapmrho,0.0d0,1.0d0,
     &                    vlambda,dvldlmda,d2vldlmda2)
         dvldlmda = dvldlmda * ds
         d2vldlmda2 = d2vldlmda2 * ds * ds
      else
         vlambda = 0.0d0
         if (relstage .eq. 'LIG1')  vlambda = 1.0d0
         dvldlmda = 0.0d0
         d2vldlmda2 = 0.0d0
      end if
c
c     the electrostatic and neural network couplings follow one rule
c
      call relstgcpl (lmda,1,3,elmdamap,elmdaexp,elmdainvn,elmdainveps,
     &                elmdaapmn,elmdaapmrho,elambda,deldlmda,
     &                d2eldlmda2)
      call relstgcpl (lmda,4,5,nnlmdamap,nnlmdaexp,nnlmdainvn,
     &                nnlmdainveps,nnlmdaapmn,nnlmdaapmrho,nnlambda,
     &                dnnldlmda,d2nnldlmda2)
c
c     numerical guard on the map complement of either coupling
c
      elambda = min(1.0d0,max(0.0d0,elambda))
      nnlambda = min(1.0d0,max(0.0d0,nnlambda))
c
c     polarization stages with the multipoles, same state same weight
c
      plambda = elambda
      dpldlmda = deldlmda
      d2pldlmda2 = d2eldlmda2
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine relstgcpl  --  staged coupling of one ligand  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "relstgcpl" sets the coupling "w" of the ligand on the active
c     side of the morph for one coupling term of the staged relative
c     schedule, whose legs are "k2" removing the coupling of ligand 2
c     and "k1" restoring that of ligand 1, with its first and second
c     derivatives with respect to the main lambda; no ligand is coupled
c     within the morph, the leg of the active side walks the map of
c     the term with ligand 2 taking its complement, a side without its
c     leg is uncoupled when the term has its other leg or the run has
c     the morph, and otherwise the coupling is held at its own value
c
c
      subroutine relstgcpl (lmda,k2,k1,map,nexp,invn,inveps,apmn,
     &                      apmrho,w,dw,d2w)
      use dlmda
      implicit none
      integer k2,k1,k,ko
      integer nexp,invn,apmn
      real*8 lmda,inveps,apmrho
      real*8 w,dw,d2w
      real*8 s,ds
      character*3 map
c
c
c     no ligand is coupled while van der Waals morphs
c
      dw = 0.0d0
      d2w = 0.0d0
      if (relstage .eq. 'VDWM') then
         w = 0.0d0
         return
      end if
c
c     pick the leg of the active side and the other leg of the term
c
      k = k1
      ko = k2
      if (relstage .eq. 'LIG2') then
         k = k2
         ko = k1
      end if
c
c     walk the leg of the active side, which removes the coupling of
c     ligand 2 and restores that of ligand 1 as the main lambda rises
c
      if (use_relstg(k)) then
         call relstgpos (k,lmda,s,ds)
         call sublmdamap (s,map,nexp,invn,inveps,apmn,apmrho,
     &                    0.0d0,1.0d0,w,dw,d2w)
         if (k .eq. k2) then
            w = 1.0d0 - w
            dw = -dw
            d2w = -d2w
         end if
         dw = dw * ds
         d2w = d2w * ds * ds
c
c     a side without its leg is uncoupled when the coupling is changed
c     elsewhere in the run, and is otherwise held at its own value
c
      else if (use_relstg(ko) .or. use_relstg(2)) then
         w = 0.0d0
      end if
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine relstgside  --  side of the van der Waals morph  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "relstgside" sets "relstage" to the side of the van der Waals
c     morph holding the main lambda "lmda", LIG2 below it, VDWM within
c     it and LIG1 above it, and returns the local coordinate "s" along
c     the active ligand leg and its derivative "ds"; a run without the
c     morph lies on the side of its legs
c
c
      subroutine relstgside (lmda,s,ds)
      use dlmda
      implicit none
      real*8 lmda,s,ds
c
c
c     find the active ligand leg, which holds the end state of the
c     nearest leg outside every declared range
c
      call relstgloc (lmda,s,ds)
c
c     a main lambda outside the range of the morph lies on one side
c
      if (relstage.eq.'VDWM' .and. use_relstg(2)) then
         if (lmda .lt. relstglo(2))  relstage = 'LIG2'
         if (lmda .gt. relstghi(2))  relstage = 'LIG1'
      end if
c
c     a run holding only neural network legs lies on their side
c
      if (.not.(use_relstg(1) .or. use_relstg(2) .or. use_relstg(3))
     &    .and. (use_relstg(4) .or. use_relstg(5))) then
         relstage = 'LIG1'
         if (use_relstg(4))  relstage = 'LIG2'
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine relstgloc -- active leg and local coordinate  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "relstgloc" finds the declared ligand leg of the staged relative
c     schedule that holds the main lambda "lmda" and makes it the
c     active leg, returning the local coordinate "s" running from zero
c     to one across that leg and its derivative "ds" with respect to
c     the main lambda; a main lambda outside every declared range holds
c     the end state of the adjacent leg, where the derivative is zero
c
c
      subroutine relstgloc (lmda,s,ds)
      use dlmda
      implicit none
      integer i,k
      real*8 lmda,s,ds
      character*4 leg(3)
      data leg  / 'LIG2', 'VDWM', 'LIG1' /
c
c
c     take the last declared leg starting at or below the main lambda,
c     or the first declared leg when the main lambda lies below all
c
      k = 0
      do i = 1, 3
         if (use_relstg(i)) then
            if (k.eq.0 .or. lmda.ge.relstglo(i))  k = i
         end if
      end do
c
c     with no leg declared the active leg is left as it was set, and
c     spans the whole main lambda
c
      s = lmda
      ds = 1.0d0
      if (k .eq. 0)  return
c
c     set the active leg and the local coordinate along it
c
      relstage = leg(k)
      call relstgpos (k,lmda,s,ds)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine relstgpos  --  local coordinate along one leg  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "relstgpos" returns the local coordinate "s" running from zero to
c     one across the staged leg "k" at the main lambda "lmda" and its
c     derivative "ds" with respect to the main lambda, holding an end
c     of the leg with zero derivative outside its range
c
c
      subroutine relstgpos (k,lmda,s,ds)
      use dlmda
      implicit none
      integer k
      real*8 lmda,s,ds
      real*8 lo,hi
c
c
c     scale the main lambda onto the range of the leg
c
      lo = relstglo(k)
      hi = relstghi(k)
      ds = 1.0d0 / (hi-lo)
      s = min(1.0d0,max(0.0d0,(lmda-lo)*ds))
      if (lmda .ge. hi)  s = 1.0d0
      if (lmda.lt.lo .or. lmda.gt.hi)  ds = 0.0d0
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine relstgtab  --  staged relative leg name table  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "relstgtab" returns the name of each leg of the staged relative
c     schedule in storage order; the LIGNN2 and LIGNN1 legs are stored
c     after LIG2, VDWM and LIG1 so those keep the indices Tinker9 reads
c
c
      subroutine relstgtab (name)
      implicit none
      integer i
      character*6 name(5)
      character*6 name0(5)
      data name0  / 'LIG2', 'VDWM', 'LIG1', 'LIGNN2', 'LIGNN1' /
c
c
c     copy the leg names
c
      do i = 1, 5
         name(i) = name0(i)
      end do
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine lmdapwr  --  lambda power and its derivs  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "lmdapwr" evaluates "x" to the power "a" along with its first
c     derivative with respect to "x", and its second derivative only
c     if "do2" is set; a derivative whose coefficient vanishes is set
c     to zero, so that a zero "x" never reaches a negative power in
c     the constant or linear case
c
c
      subroutine lmdapwr (x,a,do2,f,df,d2f)
      implicit none
      real*8 x,a
      real*8 f,df,d2f
      logical do2
c
c
      f = x**a
      df = 0.0d0
      d2f = 0.0d0
      if (a .ne. 0.0d0)  df = a * x**(a-1.0d0)
      if (do2 .and. a.ne.0.0d0 .and. a.ne.1.0d0) then
         d2f = a * (a-1.0d0) * x**(a-2.0d0)
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine lmdapow  --  soft core shift and its derivs  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "lmdapow" evaluates the soft core shift "c" times "x" to the "a"
c     times one minus "x" to the "b", along with "x" times its first
c     derivative and, only if "do2" is set, "x" squared times its
c     second derivative; scaling by powers of "x" keeps both finite at
c     zero for any nonnegative "a", and a term whose coefficient
c     vanishes is skipped, so that neither factor reaches a negative
c     power at an endpoint
c
c
      subroutine lmdapow (x,c,a,b,do2,f,f1,f2)
      implicit none
      real*8 x,c,a,b
      real*8 f,f1,f2
      real*8 omx
      real*8 xa,xa1,xa2
      logical do2
c
c
c     find the shift along with its scaled lambda derivatives
c
      omx = 1.0d0 - x
      xa = c * x**a
      xa1 = xa * x
      xa2 = xa1 * x
      f = xa * omx**b
      f1 = 0.0d0
      if (a .ne. 0.0d0)  f1 = a * xa * omx**b
      if (b .ne. 0.0d0)  f1 = f1 - b*xa1*omx**(b-1.0d0)
      f2 = 0.0d0
      if (do2) then
         if (a .ne. 0.0d0) then
            f2 = a*(a-1.0d0) * xa * omx**b
            if (b .ne. 0.0d0) then
               f2 = f2 - 2.0d0*a*b * xa1 * omx**(b-1.0d0)
            end if
         end if
         if (b.ne.0.0d0 .and. b.ne.1.0d0) then
            f2 = f2 + b*(b-1.0d0) * xa2 * omx**(b-2.0d0)
         end if
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine lmdaprd  --  one term of a lambda product  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "lmdaprd" evaluates "c" times "x" to the "i" times one minus "x"
c     to the "j"; a term whose coefficient vanishes is set to zero, so
c     that a zero "x" or one minus "x" never reaches a negative power
c
c
      subroutine lmdaprd (x,c,i,j,f)
      implicit none
      real*8 x,c,i,j,f
c
c
c     find the term, or zero if its coefficient vanishes
c
      f = 0.0d0
      if (c .ne. 0.0d0)  f = c * x**i * (1.0d0-x)**j
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine relneed -- live dual topology endpoint test  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "relneed" decides which of the two dual topology endpoint states
c     a term has to build, given its interpolation weight "w", the first
c     and second derivatives "dw" and "d2w" of that weight with respect
c     to its sublambda, and the chain rule factors "chain" and "d2chain"
c     carrying the sublambda back to the main lambda; the curvature
c     only matters when second derivatives are requested
c
c
      subroutine relneed (w,dw,d2w,chain,d2chain,need0,need1)
      implicit none
      real*8 w,dw,d2w
      real*8 chain,d2chain
      real*8 c1,c2
      logical need0,need1
      logical slope
      logical lmdadrv
c
c
      c1 = dw * chain
      c2 = d2w*chain*chain + dw*d2chain
      slope = lmdadrv (.true.,c1,c2)
      need1 = (w.ne.0.0d0 .or. slope)
      need0 = (w.ne.1.0d0 .or. slope)
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine quintaper -- quintic taper over a window  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "quintaper" evaluates the quintic switching polynomial and its
c     first two derivatives over an arbitrary window, the taper falling
c     smoothly from one at "cut" to zero at "off"; the polynomial is
c     evaluated in the reduced coordinate (x-cut)/(off-cut) rather than
c     from the coefficients of "switch", which carry 1/(off-cut)**5 and
c     lose most of their precision once the window is narrow
c
c
      subroutine quintaper (x,cut,off,taper,dtaper,d2taper)
      implicit none
      real*8 x,cut,off
      real*8 taper
      real*8 dtaper
      real*8 d2taper
      real*8 rinv,u,u2,v
c
c
c     return if outside the switching window
c
      dtaper = 0.0d0
      d2taper = 0.0d0
      if (x .le. cut) then
         taper = 1.0d0
         return
      else if (x .ge. off) then
         taper = 0.0d0
         return
      end if
c
c     compute the quintic taper and its derivatives
c
      rinv = 1.0d0 / (off-cut)
      u = (x-cut) * rinv
      u2 = u * u
      v = 1.0d0 - u
      taper = 1.0d0 - u2*u*(10.0d0-15.0d0*u+6.0d0*u2)
      dtaper = -30.0d0 * u2 * v * v * rinv
      d2taper = -60.0d0 * u * v * (1.0d0-2.0d0*u) * rinv * rinv
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine sublmdainvpower -- inverse-power mapping  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "sublmdainvpower" maps from main lambda to sublambda using a
c     shifted inverse-power law and returns first and second lambda
c     derivatives
c
c
      subroutine sublmdainvpower (x,n,eps,lmda,dlmda,d2lmda)
      implicit none
      integer n
      real*8 x
      real*8 eps
      real*8 lmda
      real*8 dlmda
      real*8 d2lmda
      real*8 shift
      real*8 power
      real*8 root0
      real*8 denom
      real*8 base
c
c
c     compute map
c
      if (n .le. 1) then
         lmda = x
         dlmda = 1.0d0
         d2lmda = 0.0d0
         return
      end if
c
c     compute normalized shifted inverse-power map
c
      shift = eps
      if (shift .le. 0.0d0)  shift = 0.1d0
      power = 1.0d0 / dble(n)
      root0 = shift**power
      denom = (1.0d0+shift)**power - root0
      base = x + shift
      lmda = (base**power-root0) / denom
      dlmda = power * base**(power-1.0d0) / denom
      d2lmda = power * (power-1.0d0)
     &           * base**(power-2.0d0) / denom
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine sublmdaapm -- asymmetric power law mapping  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "sublmdaapm" maps from main lambda to sublambda using a
c     normalized asymmetric power law and returns first and second
c     lambda derivatives; the map runs from zero to one over the unit
c     interval with a slope of "rho" at the decoupled end and a slope
c     of one at the coupled end, so that "rho" sets how much faster
c     the sublambda leaves the decoupled end than it arrives at the
c     coupled end, while "n" sets how quickly that head start decays
c
c
      subroutine sublmdaapm (x,n,rho,lmda,dlmda,d2lmda)
      implicit none
      integer n
      real*8 x
      real*8 rho
      real*8 lmda
      real*8 dlmda
      real*8 d2lmda
      real*8 omx
      real*8 rn
      real*8 left
      real*8 right
      real*8 denom
c
c
c     a flat slope ratio or a degenerate power gives the identity map,
c     the upper bound holding the normalization off of its pole
c
      if (n.lt.2 .or. rho.le.1.0d0 .or. rho.ge.dble(n)) then
         lmda = x
         dlmda = 1.0d0
         d2lmda = 0.0d0
         return
      end if
c
c     compute the normalized asymmetric power map
c
      rn = dble(n)
      left = rn * (rho-1.0d0) / (rn-rho)
      right = left / rn
      denom = 1.0d0 + right
      omx = 1.0d0 - x
      lmda = (x + left*(1.0d0-omx**(n+1))/(rn+1.0d0)
     &           + right*x**(n+1)/(rn+1.0d0)) / denom
      dlmda = (1.0d0 + left*omx**n + right*x**n) / denom
      d2lmda = rn * (right*x**(n-1)-left*omx**(n-1)) / denom
c
c     the end states map exactly onto themselves, since rounding can
c     put the sublambda an ulp past one, where a soft core power of
c     one minus the sublambda is undefined
c
      if (x .eq. 0.0d0)  lmda = 0.0d0
      if (x .eq. 1.0d0)  lmda = 1.0d0
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine lmdachain -- chain rule for main lambda deriv  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "lmdachain" applies chain rule to the main lambda derivative
c     to compute the global lambda derivative of energy, energy^2,
c     force, and virial
c
c
      subroutine lmdachain
      use atoms
      use dlmda
      use mutant
      implicit none
      integer i,j
c
c
c     apply the chain rule to each term, then sum up to get the total
c     lambda derivatives
c
      call dlchain (dvldlmda,d2vldlmda2,devdl,d2evdl2,dfvdl,devvirdl)
      call dlchain (deldlmda,d2eldlmda2,demdl,d2emdl2,dfmdl,demvirdl)
      call dlchain (dpldlmda,d2pldlmda2,depdl,d2epdl2,dfpdl,depvirdl)
      dedl = devdl + demdl + depdl
      d2edl2 = d2evdl2 + d2emdl2 + d2epdl2
      do i = 1, n
         do j = 1, 3
            dfsumdl(j,i) = dfvdl(j,i) + dfmdl(j,i) + dfpdl(j,i)
         end do
      end do
      do i = 1, 3
         do j = 1, 3
            dvirdl(j,i) = devvirdl(j,i) + demvirdl(j,i)
     &                       + depvirdl(j,i)
         end do
      end do
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine dlchain  --  one term lambda chain rule  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "dlchain" carries the lambda derivatives of one term with
c     respect to its sublambda, the energy derivatives "de" and "d2e",
c     the force "df" and the virial "dvir", to the global lambda by the
c     sublambda derivatives "dl" and "d2l", using the first derivative
c     before its rescale; the second derivative, force and virial are
c     zeroed unless second lambda derivatives are requested
c
c
      subroutine dlchain (dl,d2l,de,d2e,df,dvir)
      use atoms
      use dlmda
      implicit none
      integer i,j
      real*8 dl,d2l
      real*8 de,d2e
      real*8 df(3,*)
      real*8 dvir(3,3)
c
c
      if (use_d2lmda) then
         d2e = d2e*dl*dl + de*d2l
         do i = 1, n
            do j = 1, 3
               df(j,i) = df(j,i) * dl
            end do
         end do
         do i = 1, 3
            do j = 1, 3
               dvir(j,i) = dvir(j,i) * dl
            end do
         end do
      else
         d2e = 0.0d0
         do i = 1, n
            do j = 1, 3
               df(j,i) = 0.0d0
            end do
         end do
         do i = 1, 3
            do j = 1, 3
               dvir(j,i) = 0.0d0
            end do
         end do
      end if
      de = de * dl
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine avgstd -- average and std deviation kernel  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "avgstd" computes the average and population standard deviation
c     of the "count" samples of "list" starting at index "begin"
c
c
      subroutine avgstd (list,begin,count,avg,std)
      implicit none
      integer i
      integer begin
      integer count
      real*8 avg,std
      real*8 delta
      real*8 list(*)
c
c
c     an empty sample range has no average or deviation
c
      if (count .lt. 1) then
         avg = 0.0d0
         std = 0.0d0
         return
      end if
c
c     compute the average from the collected samples
c
      avg = 0.0d0
      do i = begin, begin+count-1
         avg = avg + list(i)
      end do
      avg = avg / dble(count)
c
c     compute the population standard deviation of the samples
c
      std = 0.0d0
      do i = begin, begin+count-1
         delta = list(i) - avg
         std = std + delta*delta
      end do
      std = sqrt(std/dble(count))
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  function depcriteria -- interval sample acceptance  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "depcriteria" decides whether the samples collected over the
c     last interval are converged enough to be added to the lambda
c     bias, by comparing their deviation against a tolerance with
c     both absolute and relative parts; every interval is accepted
c     unless the convergence gate is turned on
c
c
      function depcriteria (avg,std)
      use dlmda
      implicit none
      logical depcriteria
      real*8 avg,std
      real*8 tolerance
c
c
c     accept every interval when the gate is off
c
      depcriteria = .true.
      if (.not. use_lmdacv)  return
c
c     accept only a deviation strictly inside the tolerance
c
      depcriteria = .false.
      tolerance = lmdacvstd + lmdacvrat*abs(avg)
      if (tolerance .gt. 0.0d0) then
         if (std/tolerance .lt. 1.0d0)  depcriteria = .true.
      end if
      return
      end
c
c
c     #########################################################
c     ##                                                     ##
c     ##  subroutine rdbiashead -- input lambda bias header  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "rdbiashead" reads the fixed-size header of a lambda bias history
c     file from an open unit into the scalar histogram and lambda
c     particle state; an abf header holds only the sample and lambda
c     particle state, a metadynamics header holds the gaussian counts,
c     the bin width, the gaussian cutoff and the temperature, while an
c     ost header also sets the flambda grid; the title record is
c     returned so the caller can tell which method wrote the file, and
c     the caller reads the rows
c
c
      subroutine rdbiashead (ihis,histfile,title)
      use bath
      use dlmda
      use iounit
      use mutant
      use ost
      implicit none
      integer ihis
      integer trimtext
      integer lmdastep0,lmdaintv0
      integer nlmda0,nflmda0,fli00
      integer nlmdahist0,sizelmdahist0
      real*8 wlmda0,wflmda0
      real*8 lambda0
      real*8 lmdatheta0,lmdavtheta0
      real*8 lmdamass0,lmdafric0,lmdadt0
      real*8 lmdadeltag0,oststdev0
      real*8 kelvin0,lmdakelvin0
      real*8 state(8)
      logical abfhead
      logical metahdr
      character*240 record
      character*(*) histfile
      character*(*) title
c
c
c     read the title and the integer state label records; an abf
c     history keeps only the sample and lambda particle state
c
      histrewrite = .false.
      read (ihis,10,err=90,end=90)  record
   10 format (a240)
      title = record
      abfhead = (index(title,abftitle(1:trimtext(abftitle))) .gt. 0)
      metahdr = (index(title,metatitle(1:trimtext(metatitle))) .gt. 0)
      read (ihis,10,err=90,end=90)  record
c
c     read the integer state, and the grid state of a metadynamics
c     or an ost history; a metadynamics history stores only the bin
c     width, so recover the bin count that goes with it
c
      read (ihis,10,err=90,end=90)  record
      if (abfhead) then
         read (record,*,err=90,end=90)  lmdastep0,lmdaintv0,
     &      nlmda0,nlmdahist0
         sizelmdahist0 = nlmdahist0
      else if (metahdr) then
         read (record,*,err=90,end=90)  lmdastep0,lmdaintv0,
     &      nlmdahist0,sizelmdahist0
         read (ihis,10,err=90,end=90)  record
         read (ihis,10,err=90,end=90)  record
         read (record,*,err=90,end=90)  wlmda0,oststdev0,kelvin0
         if (.not. (wlmda0 .gt. 0.0d0))  goto 90
         if (.not. (oststdev0 .gt. 0.0d0))  goto 90
         nlmda0 = max(2,nint(1.0d0/wlmda0)+1)
      else
         read (record,*,err=90,end=90)  lmdastep0,lmdaintv0,
     &      nlmda0,nflmda0,fli00,nlmdahist0,sizelmdahist0
         read (ihis,10,err=90,end=90)  record
         read (ihis,10,err=90,end=90)  record
         read (record,*,err=90,end=90)  wlmda0,wflmda0,oststdev0,
     &      kelvin0
      end if
c
c     read the lambda particle state and the history label
c
      read (ihis,10,err=90,end=90)  record
      if (index(record,'Lambda State') .eq. 0)  goto 90
      read (ihis,10,err=90,end=90)  record
      if (abfhead) then
         read (record,*,err=90,end=90)  lambda0,lmdatheta0,lmdavtheta0
      else
         read (record,*,err=90,end=90)  lambda0,lmdatheta0,lmdavtheta0,
     &      lmdamass0,lmdafric0,lmdadt0,lmdadeltag0
c
c     the lambda particle temperature follows the other settings;
c     a history written before it was stored has only seven values,
c     ran at the bath and is rewritten in full when continued, while
c     an eighth value that cannot be read is an error
c
         lmdakelvin0 = kelvin0
         histrewrite = .true.
         read (record,*,err=90,end=5)  state
         lmdakelvin0 = state(8)
         histrewrite = .false.
    5    continue
      end if
      read (ihis,10,err=90,end=90)  record
c
c     validate the stored dimensions
c
      if (nlmda0 .lt. 2)  goto 90
      if (lmdaintv0 .lt. 1)  goto 90
      if (nlmdahist0 .lt. 0)  goto 90
      if (sizelmdahist0 .lt. nlmdahist0)  sizelmdahist0 = nlmdahist0
      if (sizelmdahist0 .lt. 1)  sizelmdahist0 = 1
      if (.not. abfhead) then
         if (kelvin0 .le. 0.0d0)  goto 90
         if (.not. (lmdakelvin0 .gt. 0.0d0))  goto 90
         if (use_ost .and. .not.metahdr) then
            if (nflmda0 .lt. 1)  goto 90
            if (fli00 .lt. 1 .or. fli00 .gt. nflmda0)  goto 90
         end if
      end if
c
c     an abf history derives its bin width from the bin count
c
      if (abfhead)  wlmda0 = 1.0d0 / dble(nlmda0-1)
c
c     set scalar state from the history file
c
      lmdastep = lmdastep0
      lmdaintv = lmdaintv0
      call setlmdaphase
      nlmda = nlmda0
      if (metahdr) then
         nmetahist = nlmdahist0
         sizemetahist = sizelmdahist0
      else
         nlmdahist = nlmdahist0
         sizelmdahist = sizelmdahist0
      end if
      wlmda = wlmda0
      wlmda2 = 0.5d0 * wlmda
      lambda = lambda0
      lmdaavg = 0.0d0
      lmdastd = 0.0d0
      dedlavg = 0.0d0
      dedlstd = 0.0d0
      lmdatheta = lmdatheta0
      lmdavtheta = lmdavtheta0
      if (abfhead)  return
c
c     set the lambda particle dynamics state kept by ost and by
c     metadynamics
c
      lmdamass = lmdamass0
      lmdafric = lmdafric0
      lmdadt = lmdadt0
      lmdadeltag = lmdadeltag0
      kelvin = kelvin0
      lmdakelvin = lmdakelvin0
      if (metahdr) then
         oststdev = oststdev0
         return
      end if
c
c     set the flambda grid and gaussian cutoff used only by ost
c
      if (use_ost) then
         nflmda = nflmda0
         fli0 = fli00
         wflmda = wflmda0
         wflmda2 = 0.5d0 * wflmda
         oststdev = oststdev0
      end if
      return
c
c     malformed history header
c
   90 continue
      close (unit=ihis)
      write (iout,20)  histfile(1:trimtext(histfile))
   20 format (/,' RDBIASHEAD  --  Error while Reading Lambda Bias',
     &           ' History Header',
     &        /,'                File Name :  ',a,
     &        /,'                Remove or Rename the File to Start',
     &           ' a New Bias History')
      call fatal
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine chkbiasset  --  match a stored bias setting  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "chkbiasset" compares one setting of the current run with the
c     value stored in the header of a lambda bias history that is
c     being continued, and stops the run if the two differ; integer
c     settings are passed as real values
c
c
      subroutine chkbiasset (routine,setting,vkey,vfile,histfile)
      use iounit
      implicit none
      integer trimtext
      real*8 vkey,vfile
      real*8 eps
      character*(*) routine
      character*(*) setting
      character*(*) histfile
c
c
c     header values are written to full precision, so the tolerance
c     only absorbs round-off from reading them back
c
      eps = 1.0d-10
      if (abs(vkey-vfile) .le. eps*max(1.0d0,abs(vkey)))  return
      write (iout,10)  routine,setting,vkey,vfile,
     &                 histfile(1:trimtext(histfile))
   10 format (/,1x,a,'  --  Setting Differs from the Bias History',
     &           ' being Continued',
     &        /,5x,'Setting :  ',a,
     &        /,5x,'Current Run :',g24.16,4x,'History File :',g24.16,
     &        /,5x,'File Name :  ',a)
      call fatal
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine fmtbiashead  --  format lambda bias header  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "fmtbiashead" formats the "nrec" records of the fixed-size
c     lambda bias history header under the given title and history
c     label; an abf title keeps only the sample and lambda particle
c     state, a metadynamics title keeps the gaussian counts, the bin
c     width, the gaussian cutoff and the temperature, otherwise the
c     full ost histogram state is formatted
c
c
      subroutine fmtbiashead (title,label,nrec,record)
      use bath
      use dlmda
      use mutant
      use ost
      implicit none
      integer nrec
      integer trimtext
      real*8 lmdatemp
      logical abfhead
      logical metahdr
      character*240 record(*)
      character*(*) title
      character*(*) label
c
c
c     format the title and the scalar histogram state
c
      abfhead = (index(title,abftitle(1:trimtext(abftitle))) .gt. 0)
      metahdr = (index(title,metatitle(1:trimtext(metatitle))) .gt. 0)
      nrec = 1
      write (record(nrec),10)  title
      nrec = nrec + 1
      write (record(nrec),20)
      nrec = nrec + 1
      if (abfhead) then
         write (record(nrec),80)  lmdastep,lmdaintv,nlmda,nlmdahist
      else if (metahdr) then
         write (record(nrec),80)  lmdastep,lmdaintv,nmetahist,
     &                            sizemetahist
         nrec = nrec + 1
         write (record(nrec),40)
         nrec = nrec + 1
         write (record(nrec),100)  wlmda,oststdev,kelvin
      else
         write (record(nrec),30)  lmdastep,lmdaintv,nlmda,nflmda,
     &                            fli0,nlmdahist,sizelmdahist
         nrec = nrec + 1
         write (record(nrec),40)
         nrec = nrec + 1
         write (record(nrec),50)  wlmda,wflmda,oststdev,kelvin
      end if
c
c     format the lambda particle state and the history label
c
      nrec = nrec + 1
      write (record(nrec),60)
      nrec = nrec + 1
      if (abfhead) then
         write (record(nrec),90)  lambda,lmdatheta,lmdavtheta
      else
         write (record(nrec),70)  lambda,lmdatheta,lmdavtheta,
     &                            lmdamass,lmdafric,lmdadt,lmdadeltag,
     &                            lmdatemp()
      end if
      nrec = nrec + 1
      write (record(nrec),10)  label
   10 format (a)
   20 format (' Integer State :')
   30 format (7i12)
   40 format (' Grid State :')
   50 format (4d26.16)
   60 format (' Lambda State :')
   70 format (8d26.16)
   80 format (4i12)
   90 format (3d26.16)
  100 format (3d26.16)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine prtbiashead  --  output lambda bias header  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "prtbiashead" writes the fixed-size lambda bias history header
c     under the given title and history label, as "fmtbiashead"
c     formats it
c
c
      subroutine prtbiashead (ihis,title,label)
      implicit none
      integer i,ihis
      integer nrec
      integer trimtext
      character*240 record(8)
      character*(*) title
      character*(*) label
c
c
c     write the formatted header records
c
      call fmtbiashead (title,label,nrec,record)
      do i = 1, nrec
         write (ihis,10)  record(i)(1:trimtext(record(i)))
   10    format (a)
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine updbiashead  --  update lambda bias header  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "updbiashead" overwrites the fixed-size lambda bias history
c     header in place under the given title and history label, as
c     "fmtbiashead" formats it; unformatted stream output avoids
c     truncating the appended history
c
c
      subroutine updbiashead (ihis,title,label)
      implicit none
      integer i,ihis
      integer ieol
      integer leol
      integer nrec
      integer nsize
      integer trimtext
      character*240 record(8)
      character*2 newline
      character*(*) title
      character*(*) label
c
c
c     preserve the file's existing line-ending convention, reading
c     no further than the end of a short header-only file
c
      inquire (unit=ihis,size=nsize)
      nsize = min(nsize,len(record(1)))
      record(1) = ' '
      if (nsize .gt. 0)  read (ihis,pos=1)  record(1)(1:nsize)
      ieol = index(record(1),achar(10))
      newline = achar(10)//' '
      leol = 1
      if (ieol .gt. 1) then
         if (record(1)(ieol-1:ieol-1) .eq. achar(13)) then
            newline = achar(13)//achar(10)
            leol = 2
         end if
      end if
c
c     write the raw bytes of each formatted header record
c
      call fmtbiashead (title,label,nrec,record)
      write (ihis,pos=1)  record(1)(1:trimtext(record(1))),
     &                    newline(1:leol)
      do i = 2, nrec
         write (ihis)  record(i)(1:trimtext(record(i))),newline(1:leol)
      end do
      return
      end
c
c
c     ####################################################
c     ##                                                ##
c     ##  function lmdabin -- get bin index for lambda  ##
c     ##                                                ##
c     ####################################################
c
c
c     "lmdabin" computes the lambda bin index for a lambda value
c
c
      function lmdabin (lambda)
      use dlmda
      implicit none
      integer lmdabin
      real*8 lambda
c
c
c     set lmdabin value
c
      lmdabin = nint(lambda / wlmda) + 1
      if (lmdabin .lt. 1)  lmdabin = 1
      if (lmdabin .gt. nlmda)  lmdabin = nlmda
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine setlmdaphase -- split the sample interval  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "setlmdaphase" divides the lambda sample interval into the
c     phase that propagates the lambda particle, the phase that
c     equilibrates at the frozen lambda and the phase that averages
c     dU/dlambda at that same fixed lambda, the averaging phase taking
c     whatever the other two leave; when ost or abf samples a moving
c     lambda, the lambda particle propagates and every step is
c     averaged over the whole interval, so the propagation and
c     averaging phases both span it and there is no equilibration
c
c
      subroutine setlmdaphase
      use dlmda
      implicit none
c
c
c     a moving ost or abf interval propagates and averages every step
c
      if (lmdaintv .lt. 1)  lmdaintv = 1
      if ((use_ost .or. use_abf) .and. .not.use_lmdahold) then
         lmdanpa = lmdaintv
         lmdanpb = 0
         lmdanpc = lmdaintv
         return
      end if
c
c     divide a held interval, keeping at least one propagation step
c     and at least two samples to average
c
      lmdanpa = int(lmdaparatio*dble(lmdaintv))
      lmdanpb = int(lmdapbratio*dble(lmdaintv))
      lmdanpa = max(1,min(lmdanpa,lmdaintv-1))
      lmdanpb = max(0,min(lmdanpb,lmdaintv-lmdanpa))
      lmdanpc = lmdaintv - lmdanpa - lmdanpb
      do while (lmdanpc.lt.2 .and. lmdanpb.gt.0)
         lmdanpb = lmdanpb - 1
         lmdanpc = lmdanpc + 1
      end do
      do while (lmdanpc.lt.2 .and. lmdanpa.gt.1)
         lmdanpa = lmdanpa - 1
         lmdanpc = lmdanpc + 1
      end do
c
c     a one-step interval, which only metadynamics allows, averages
c     its single step, which is also its propagation step
c
      if (lmdanpc .lt. 1)  lmdanpc = 1
      return
      end
c
c
c     #######################################################
c     ##                                                   ##
c     ##  subroutine elmdadyn -- adaptive lambda sampling  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "elmdadyn" advances the adaptive lambda bias by one dynamics
c     step for orthogonal space tempering, metadynamics or adaptive
c     biasing force; it builds the effective lambda derivative, saves
c     the interval samples, deposits the interval average at the end
c     of each interval and propagates the lambda particle; when the
c     lambda is moved by Monte Carlo trials the particle is left alone
c     and "lmdamonte" changes the lambda once the step is complete
c
c
      subroutine elmdadyn
      use dlmda
      use mutant
      use ost
      implicit none
      integer isamp
      integer nskip
      logical depcriteria
c
c
c     increment lmdastep step counter
c
      lmdastep = lmdastep + 1
c
c     build the effective lambda derivative from the unbiased value
c     summed by lmdachain and the bias saved this step by eostbias
c     or eabfbias
c
      if (use_ost) then
         ostdgdl = ostbdgdl + ostbdgdfl*d2edl2
         lmdaddgdl = lmdadfdl
         deffdl = dedl + ostdgdl - lmdaddgdl
      else if (use_meta) then
         deffdl = dedl + ostbdgdl
      else if (use_abf) then
         lmdaddgdl = lmdadfdl
         deffdl = dedl - lmdaddgdl
      end if
c
c     save all values in the interval, but average only after the
c     propagation and equilibration phases; only ost and abf keep
c     dU/dlambda, which they average at a fixed lambda when held, or
c     over every step of the interval as lambda moves
c
      isamp = mod(lmdastep-1,lmdaintv) + 1
      lmdallist(isamp) = lambda
      if (use_ost .or. use_abf)  lmdaflist(isamp) = dedl
c
c     deposit the interval average every lmdaintv steps; an ost or
c     abf interval is kept only when its samples are converged
c
      if (isamp .eq. lmdaintv) then
         nskip = lmdaintv - lmdanpc
         call avgstd (lmdallist,nskip+1,lmdanpc,lmdaavg,lmdastd)
         if (use_ost .or. use_abf) then
            call avgstd (lmdaflist,nskip+1,lmdanpc,dedlavg,dedlstd)
            if (depcriteria(dedlavg,dedlstd)) then
               if (use_ost)  call ostdeposit
               if (use_abf)  call abfdeposit
            end if
         else if (use_meta) then
            call metadeposit
         end if
      end if
c
c     propagate the lambda particle; ost and abf hold lambda fixed
c     after the propagation phase, which spans the whole interval
c     when lambda is sampled moving
c
      if (.not. use_lmdamc) then
         if (use_ost .or. use_abf) then
            if (isamp .le. lmdanpa)  call lmdalangevin
         else
            call lmdalangevin
         end if
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine lmdalangevin -- propagate lambda particle  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "lmdalangevin" propagates the auxiliary lambda particle in
c     theta space, where lambda follows the theta map "lmdathmap";
c     it draws the random kick and has "lmdalangstep" take the step
c
c
      subroutine lmdalangevin
      use dlmda
      implicit none
      real*8 gauss
      real*8 normal
      external normal
c
c
c     return if lambda dynamics parameters are invalid
c
      if (lmdadt .le. 0.0d0)  return
      if (lmdamass .le. 0.0d0)  return
c
c     draw the random kick only when the friction puts it to use
c
      gauss = 0.0d0
      if (lmdafric .gt. 0.0d0)  gauss = normal ()
      call lmdalangstep (gauss)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  function lmdatemp  --  lambda particle temperature  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "lmdatemp" returns the temperature at which the lambda particle
c     and the Monte Carlo lambda trials move, set by the keyword
c     LAMBDA-TEMPERATURE or else the bath temperature; the atoms and
c     every free energy estimate stay at the bath temperature, which
c     ost and abf use alone since they average at a held lambda; ost
c     or abf sampling a moving lambda requires the bath temperature
c
c
      function lmdatemp ()
      use bath
      use dlmda
      implicit none
      real*8 lmdatemp
c
c
      lmdatemp = lmdakelvin
      if (lmdatemp .le. 0.0d0)  lmdatemp = kelvin
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine lmdalangstep -- lambda particle time step  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "lmdalangstep" takes one Langevin step of the lambda particle
c     in theta space, with the standard normal deviate "gauss" as
c     its random kick; the force on theta is in kcal/mol, so the
c     mass is in kcal/mol*ps**2 and the size of the kick follows
c     from the thermal energy in kcal/mol
c
c     with friction the step is the leapfrog middle scheme, a full
c     force kick, a half drift, the exact friction and noise update
c     and a second half drift, which samples a harmonic well in theta
c     at the lambda particle temperature for any friction times the
c     time step; above about two over the time step, larger friction
c     no longer slows the motion of theta; without friction the step
c     reduces to plain leapfrog
c
c
      subroutine lmdalangstep (gauss)
      use bath
      use dlmda
      use math
      use mutant
      use units
      implicit none
      real*8 c
      real*8 force
      real*8 gamma
      real*8 gauss
      real*8 sigma
      real*8 dldth
      real*8 ktm
      real*8 lmdatemp
c
c
c     force on theta from dU/dlambda and the theta map derivative
c
      call lmdathetamap (lmdatheta,lambda,dldth)
      force = -deffdl * dldth
c
c     kick the theta velocity with the force over the full step
c
      lmdavtheta = lmdavtheta + lmdadt*force/lmdamass
c
c     drift theta around the exact friction and noise update of its
c     velocity, or over the full step without friction
c
      gamma = max(0.0d0,lmdafric)
      if (gamma .gt. 0.0d0) then
         c = exp(-gamma*lmdadt)
         ktm = gasconst * lmdatemp() / lmdamass
         sigma = sqrt(ktm*(1.0d0-c*c))
         lmdatheta = lmdatheta + 0.5d0*lmdadt*lmdavtheta
         lmdavtheta = c*lmdavtheta + sigma*gauss
         lmdatheta = lmdatheta + 0.5d0*lmdadt*lmdavtheta
      else
         lmdatheta = lmdatheta + lmdadt*lmdavtheta
      end if
c
c     wrap theta into the periodic interval [0,pi)
c
      lmdatheta = lmdatheta - pi*floor(lmdatheta/pi)
      if (lmdatheta .ge. pi)  lmdatheta = 0.0d0
      if (lmdatheta .lt. 0.0d0)  lmdatheta = 0.0d0
c
c     map theta back to the main lambda
c
      call lmdathetamap (lmdatheta,lambda,dldth)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine elmdabias  --  bias that follows lambda alone  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "elmdabias" finds the adaptive bias energy at the current
c     lambda for the methods whose bias depends on lambda alone,
c     adaptive biasing force and metadynamics, from the history as
c     it now stands; "slope" returns the value that each method saves
c     to drive the lambda particle, the bias mean force for abf, the
c     same one "eabfbias" uses, and the bias derivative for
c     metadynamics; no saved value is changed
c
c
      subroutine elmdabias (vbias,slope)
      use dlmda
      use mutant
      implicit none
      real*8 vbias,slope
c
c
      if (use_abfdyn) then
         call efreebias (lambda,vbias,slope)
         vbias = -vbias
      else
         call emetabias (lambda,vbias,slope)
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine lmdamonte  --  Monte Carlo move of lambda  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "lmdamonte" attempts a Monte Carlo change of the main lambda
c     at fixed coordinates, in place of propagating the lambda
c     particle; a trial is made at random, on average once every
c     "lmdamctrial" steps of the propagation phase of the sample
c     interval, by a step drawn uniformly up to "lmdamcmove" in
c     either direction and reflected at the ends of the lambda range
c
c     the trial is accepted by the Metropolis test on the change in
c     the potential energy plus the adaptive bias, both taken at the
c     coordinates, box and bias history in place when the move is
c     tried; "epot" is the energy of the completed step on entry, and
c     is replaced by the energy at the new lambda only when the move
c     is accepted
c
c     the induced dipoles, the lambda dependent parameters and the
c     forces and multipoles read by the saved output are returned
c     to what the step left after a rejected move, while
c     an accepted move keeps those of the trial; prediction of the
c     induced dipoles is assumed to be off, as is enforced for the
c     adaptive bias methods by "predict", so no history is changed
c
c
      subroutine lmdamonte (epot)
      use atoms
      use bath
      use bound
      use deriv
      use dlmda
      use mdstuf
      use mpole
      use mutant
      use ost
      use output
      use polar
      use potent
      use units
      use virial
      implicit none
      integer isamp
      real*8 epot
      real*8 eold,enew
      real*8 de,kt
      real*8 lold,ltrial
      real*8 vbias,slope
      real*8 energy,random
      real*8 lmdatemp
      real*8 dedlold,d2edl2old
      real*8 vbiasold,dfdlold
      real*8 bdgdlold,bdgdflold
      real*8 virsave(3,3)
      real*8, allocatable :: dtrial(:,:)
      real*8, allocatable :: desumold(:,:)
      real*8, allocatable :: rpoleold(:,:)
      real*8, allocatable :: polold(:,:,:)
      real*8, allocatable :: solvold(:,:,:)
      logical accept,stale
      logical deposit
      logical savepol,savesolv
      logical savepole
      external random
c
c
c     ost and abf move lambda only in the propagation phase of the
c     sample interval, which spans the interval when lambda is sampled
c     moving, while metadynamics moves it at any step
c
      isamp = mod(lmdastep-1,lmdaintv) + 1
      if (use_ostdyn .or. use_abfdyn) then
         if (isamp .gt. lmdanpa)  return
      end if
c
c     decide whether to attempt a lambda change at this step
c
      if (random() .ge. 1.0d0/dble(lmdamctrial))  return
c
c     draw the trial lambda and reflect it into the lambda range
c
      kt = gasconst * lmdatemp()
      ltrial = lambda + lmdamcmove*(2.0d0*random()-1.0d0)
      if (ltrial .lt. 0.0d0)  ltrial = -ltrial
      if (ltrial .gt. 1.0d0)  ltrial = 2.0d0 - ltrial
      nlmdamctry = nlmdamctry + 1
c
c     the energy of the step no longer holds once the coordinates or
c     the box have changed since its forces were found, as they have
c     after a scaling barostat or after a rigid body step, which finds
c     its forces before it moves; the ost bias part of it no longer
c     holds once this step has added to the history, which happens at
c     the end of an interval whose lambda is sampled moving
c
      stale = (integrate .eq. 'RIGIDBODY')
      if (isobaric .and. use_bounds) then
         if (barostat.eq.'BERENDSEN' .or. barostat.eq.'BUSSI')
     &      stale = .true.
      end if
      deposit = (use_ostdyn .and. isamp.eq.lmdaintv)
c
c     perform dynamic allocation of some local arrays
c
      savepol = use_polar
      savesolv = (use_polar .and. use_solv .and. allocated(uinds))
      savepole = (allocated(rpole) .and.
     &               (ustcsave .or. uchgsave .or. usyssave))
      if (use_ostdyn) then
         allocate (dtrial(3,n))
         allocate (desumold(3,n))
      end if
      if (savepole)  allocate (rpoleold(maxpole,n))
      if (savepol)  allocate (polold(3,n,4))
      if (savesolv)  allocate (solvold(3,n,4))
c
c     save the native lambda state before any energy is found, so
c     that a rejected move restores just what the step has left
c
      lold = lambda
      dedlold = dedl
      d2edl2old = d2edl2
      vbiasold = lmdavbias
      dfdlold = lmdadfdl
      bdgdlold = ostbdgdl
      bdgdflold = ostbdgdfl
      virsave = vir
      if (use_ostdyn)  desumold = desum
      if (savepole)  rpoleold = rpole
      if (savepol) then
         polold(:,:,1) = uind
         polold(:,:,2) = uinp
         polold(:,:,3) = udir
         polold(:,:,4) = udirp
      end if
      if (savesolv) then
         solvold(:,:,1) = uinds
         solvold(:,:,2) = uinps
         solvold(:,:,3) = udirs
         solvold(:,:,4) = udirps
      end if
c
c     get the old energy at the native lambda, using the energy of
c     the step unless it is stale; a bias that follows lambda alone
c     is taken from the history as it now stands, which may hold a
c     deposit made after the forces of the step were found, and so
c     is the ost bias at the unchanged lambda and dU/dlambda of the
c     step after such a deposit
c
      if (use_ostdyn) then
         eold = epot
         if (stale) then
            call gradient (eold,dtrial)
         else if (deposit) then
            call eostvbias (vbias)
            eold = epot - lmdavbias + vbias
         end if
      else
         if (stale) then
            eold = energy ()
         else
            eold = epot - lmdavbias
         end if
         call elmdabias (vbias,slope)
         eold = eold + vbias
      end if
c
c     get the new energy at the trial lambda; the ost bias follows
c     dU/dlambda, so it is found along with the lambda derivative
c
      lambda = ltrial
      if (use_ostdyn) then
         call gradient (enew,dtrial)
         vbias = lmdavbias
      else
         call elmdabias (vbias,slope)
         enew = energy () + vbias
      end if
c
c     acceptance from the change in potential energy plus bias
c
      de = enew - eold
      accept = (de .le. 0.0d0)
      if (.not.accept .and. kt.gt.0.0d0) then
         if (random() .lt. exp(-de/kt))  accept = .true.
      end if
c
c     accept the step, and keep the lambda particle at the new lambda
c
      if (accept) then
         nlmdamcacc = nlmdamcacc + 1
         epot = enew
         lmdavbias = vbias
         if (use_ostdyn) then
            ostdgdl = ostbdgdl + ostbdgdfl*d2edl2
            lmdaddgdl = lmdadfdl
         else if (use_abfdyn) then
            lmdadfdl = slope
            lmdaddgdl = slope
         else
            ostbdgdl = slope
         end if
         call lmdathetainv (lambda,lmdatheta)
         lmdavtheta = 0.0d0
c
c     reject the step, and restore values prior to the trial change
c
      else
         lambda = lold
         dedl = dedlold
         d2edl2 = d2edl2old
         lmdavbias = vbiasold
         lmdadfdl = dfdlold
         ostbdgdl = bdgdlold
         ostbdgdfl = bdgdflold
         if (savepol) then
            uind = polold(:,:,1)
            uinp = polold(:,:,2)
            udir = polold(:,:,3)
            udirp = polold(:,:,4)
         end if
         if (savesolv) then
            uinds = solvold(:,:,1)
            uinps = solvold(:,:,2)
            udirs = solvold(:,:,3)
            udirps = solvold(:,:,4)
         end if
c
c     reinstall the native lambda dependent parameters, along with
c     the charge flux monopoles and the global frame multipoles
c
         call refreshsublmda
         if (use_mpole .or. use_polar)  call alteprst
c
c     put back the forces of the step, and the global frame
c     multipoles as its last routine left them, which the saved
c     output reads; the multipoles are kept only if they are saved
c
         if (use_ostdyn)  desum = desumold
         if (savepole)  rpole = rpoleold
      end if
c
c     the virial of the completed step is left in place
c
      vir = virsave
c
c     perform deallocation of some local arrays
c
      if (use_ostdyn) then
         deallocate (dtrial)
         deallocate (desumold)
      end if
      if (savepole)  deallocate (rpoleold)
      if (savepol)  deallocate (polold)
      if (savesolv)  deallocate (solvold)
      return
      end
c
c
c     #######################################################
c     ##                                                   ##
c     ##  function lmdanbin  --  odd count of lambda bins  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "lmdanbin" returns the requested number of lambda bins kept to
c     an odd count of at least three, so bins are always centered at
c     lambda values of 0, 0.5 and 1
c
c
      function lmdanbin (n)
      implicit none
      integer n,lmdanbin
c
c
      lmdanbin = max(3,n)
      if (mod(lmdanbin,2) .eq. 0)  lmdanbin = lmdanbin + 1
      return
      end
c
c
c     ########################################################
c     ##                                                    ##
c     ##  subroutine lmdathkey  --  get theta map keywords  ##
c     ##                                                    ##
c     ########################################################
c
c
c     "lmdathkey" sets the theta map of the lambda particle and its
c     sharpness from the keyfile, replacing an unknown map or a
c     sharpness outside (0,1) by the defaults
c
c
      subroutine lmdathkey
      use dlmda
      use keys
      implicit none
      integer i,next
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     set the default smoothed triangle map and its sharpness
c
      lmdathmap = 'TRI'
      lmdathalpha = 0.999999999d0
c
c     search keywords for the theta map options
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:17) .eq. 'LAMBDA-THETA-MAP ') then
            call getword (record,lmdathmap,next)
            call upcase (lmdathmap)
         else if (keyword(1:19) .eq. 'LAMBDA-THETA-ALPHA ') then
            read (string,*,err=10,end=10)  lmdathalpha
         end if
   10    continue
      end do
c
c     validate the theta map of the lambda particle
c
      if (lmdathmap.ne.'SIN' .and. lmdathmap.ne.'TRI') then
         lmdathmap = 'TRI'
      end if
      if (lmdathalpha.le.0.0d0 .or. lmdathalpha.ge.1.0d0) then
         lmdathalpha = 0.999999999d0
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine lmdathetamap  --  map theta onto main lambda  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "lmdathetamap" maps the lambda particle coordinate "theta" onto
c     the main lambda, taking the sine squared or smoothed triangle
c     form named by "lmdathmap", and returns the derivative of lambda
c     with respect to theta
c
c     the smoothed triangle map is lambda = 1/2 - asin(a*cos(2*theta))
c     / (2*asin(a)), which becomes sin(theta)**2 as the sharpness "a"
c     goes to zero and a triangle wave, flat in lambda, as "a" goes to
c     one; both maps have period pi in theta
c
c
      subroutine lmdathetamap (theta,lmda,dldth)
      use dlmda
      implicit none
      real*8 theta,lmda,dldth
      real*8 alpha,asina
      real*8 sinth,costh
c
c
      if (lmdathmap .eq. 'TRI') then
         alpha = lmdathalpha
         asina = asin(alpha)
         costh = cos(2.0d0*theta)
         lmda = 0.5d0 - asin(alpha*costh)/(2.0d0*asina)
         dldth = alpha * sin(2.0d0*theta)
     &              / (asina*sqrt(1.0d0-alpha*alpha*costh*costh))
      else
         sinth = sin(theta)
         lmda = sinth * sinth
         dldth = sin(2.0d0*theta)
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine lmdathetainv  --  map main lambda onto theta  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "lmdathetainv" inverts the theta map named by "lmdathmap",
c     returning the theta in [0,pi/2] that gives the main lambda "lmda"
c
c
      subroutine lmdathetainv (lmda,theta)
      use dlmda
      implicit none
      real*8 lmda,theta
      real*8 lclip,alpha,asina
      real*8 arg
c
c
      lclip = min(1.0d0,max(0.0d0,lmda))
      if (lmdathmap .eq. 'TRI') then
         alpha = lmdathalpha
         asina = asin(alpha)
         arg = sin((1.0d0-2.0d0*lclip)*asina) / alpha
         arg = min(1.0d0,max(-1.0d0,arg))
         theta = 0.5d0 * acos(arg)
      else
         theta = asin(sqrt(lclip))
      end if
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  function lmdathjac  --  smoothed theta map lambda density  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "lmdathjac" returns the factor dtheta/dlambda of the theta map,
c     by which the lambda particle visits each lambda, smoothed by a
c     normalized gaussian of width "sig" centered at lambda "lmda" and
c     cut off at the distance "cut", along with its two images
c     reflected at the lambda end points, as a metadynamics gaussian
c     deposited at "lmda" sees it
c
c     note dtheta/dlambda is infinite at the ends, but written as an
c     integral over theta the smoothed factor is finite, and it is
c     found by Simpson's rule over the theta range of each image
c
c
      function lmdathjac (lmda,sig,cut)
      use math
      implicit none
      integer i,img
      integer nstep
      parameter (nstep=1000)
      real*8 lmdathjac
      real*8 lmda,sig,cut
      real*8 lo,hi
      real*8 th0,th1,h
      real*8 theta,lth,dldth
      real*8 src,delta
      real*8 pref,wt,total
c
c
c     a zero width gaussian gives no smoothed factor
c
      lmdathjac = 0.0d0
      if (sig .le. 0.0d0)  return
      pref = 1.0d0 / (sig*sqrt(2.0d0*pi))
c
c     find the lambda window whose image lies within the cutoff
c
      do img = 1, 3
         if (img .eq. 1) then
            lo = lmda - cut
            hi = lmda + cut
         else if (img .eq. 2) then
            lo = -lmda - cut
            hi = -lmda + cut
         else
            lo = 2.0d0 - lmda - cut
            hi = 2.0d0 - lmda + cut
         end if
         lo = max(0.0d0,lo)
         hi = min(1.0d0,hi)
c
c     integrate the gaussian over the theta range of the window
c
         if (lo .lt. hi) then
            call lmdathetainv (lo,th0)
            call lmdathetainv (hi,th1)
            h = (th1-th0) / dble(nstep)
            total = 0.0d0
            do i = 0, nstep
               theta = th0 + dble(i)*h
               call lmdathetamap (theta,lth,dldth)
               if (img .eq. 1) then
                  src = lth
               else if (img .eq. 2) then
                  src = -lth
               else
                  src = 2.0d0 - lth
               end if
               delta = lmda - src
               wt = 2.0d0
               if (mod(i,2) .eq. 1)  wt = 4.0d0
               if (i.eq.0 .or. i.eq.nstep)  wt = 1.0d0
               total = total + wt*exp(-0.5d0*delta*delta/(sig*sig))
            end do
            lmdathjac = lmdathjac + pref*total*h/3.0d0
         end if
      end do
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine efreelmda -- free energy at current lambda  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "efreelmda" computes the free energy estimate at lambda "lmda"
c     from the sampled mean force of the lambda bins, and also returns
c     its lambda derivative
c
c     note an unsampled bin counts as zero mean force here, since the
c     estimate uses sampled data only; the bias that drives lambda
c     fills those bins instead, via "efreebias"
c
c
      subroutine efreelmda (lmda,eflmda,dfdl)
      use dlmda
      implicit none
      real*8 lmda
      real*8 eflmda,dfdl
c
c
      call efreeprof (lmda,lmdafmean,eflmda,dfdl)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine efreeprof -- free energy from a profile  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "efreeprof" computes the free energy at lambda "lmda" by
c     integrating the mean force profile "fprof" given at the lambda
c     bin centers with linear interpolation, and also returns its
c     lambda derivative
c
c
      subroutine efreeprof (lmda,fprof,eflmda,dfdl)
      use dlmda
      implicit none
      integer ilmda0,ilmda1
      real*8 lmda
      real*8 eflmda,dfdl
      real*8 fl0,fl1
      real*8 lmda0,lmda1
      real*8 slope
      real*8 x
      real*8 fprof(*)
c
c
c     initialize free energy and derivative
c
      eflmda = 0.0d0
      dfdl = 0.0d0
c
c     handle endpoint at lambda = 0
c
      if (lmda .le. 0.0d0) then
         dfdl = fprof(1)
         return
      end if
c
c     integrate over lambda intervals
c
      do ilmda0 = 1, nlmda-1
         ilmda1 = ilmda0 + 1
         lmda0 = dble(ilmda0-1) * wlmda
         lmda1 = dble(ilmda1-1) * wlmda
         fl0 = fprof(ilmda0)
         fl1 = fprof(ilmda1)
         slope = (fl1-fl0) / wlmda
c
c     integrate only to lambda if it lies inside this interval
c
         if (lmda .lt. lmda1) then
            x = lmda - lmda0
            eflmda = eflmda + fl0*x + 0.5d0*slope*x*x
            dfdl = fl0 + slope*x
            return
         end if
c
c     otherwise integrate the full interval
c
         eflmda = eflmda
     &            + 0.5d0*(fl0+fl1)*wlmda
      end do
c
c     handle endpoint at lambda = 1
c
      dfdl = fprof(nlmda)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  function efreetot -- total free energy from mean force  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "efreetot" computes the total free energy change by integrating
c     the mean force of the lambda bins over the whole lambda range,
c     which "efreelmda" does by the trapezoid rule
c
c
      function efreetot ()
      implicit none
      real*8 efreetot
      real*8 dfdl
c
c
      call efreelmda (1.0d0,efreetot,dfdl)
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  function lmdabkeep -- test if the bias drops samples  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "lmdabkeep" tests whether LAMBDA-BIASDROP or LAMBDA-BIASKEEPN
c     limits the samples the bias keeps, so that the bias reads the
c     mean force of the kept samples in place of that of every sample
c
c
      function lmdabkeep ()
      use dlmda
      implicit none
      logical lmdabkeep
c
c
      lmdabkeep = (use_lmdadrop .or. use_lmdakeep)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine efreebias -- free energy for the lambda bias  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "efreebias" computes the free energy at lambda "lmda" that the
c     adaptive bias removes, and its lambda derivative, from the mean
c     force profile that drives lambda, in which the unsampled bins
c     are filled from the sampled ones within the lambda reach given
c     by "lmdafillr" if "use_lmdafill" is set; it is the only route
c     by which filled values reach an energy or force, and no free
c     energy estimate may call it
c
c     note with "use_lmdadrop" or "use_lmdakeep" the profile is the
c     mean force of the samples that LAMBDA-BIASDROP and
c     LAMBDA-BIASKEEPN keep, and a bin holds data when it has a kept
c     sample
c
c
      subroutine efreebias (lmda,eflmda,dfdl)
      use dlmda
      implicit none
      real*8 lmda
      real*8 eflmda,dfdl
      logical lmdabkeep
c
c
c     integrate the kept or the full mean force with its weights
c
      if (lmdabkeep ()) then
         call efreefill (lmda,lmdabmean,lmdabwt,eflmda,dfdl)
      else
         call efreefill (lmda,lmdafmean,lmdafwt,eflmda,dfdl)
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine efreefill -- free energy of a filled profile  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "efreefill" computes the free energy at lambda "lmda" and its
c     lambda derivative from the mean force profile "fprof" whose bin
c     weights are "fwt", after the bins without weight are filled
c     from those with weight within the lambda reach "lmdafillr" if
c     "use_lmdafill" is set; only "efreebias" calls it
c
c
      subroutine efreefill (lmda,fprof,fwt,eflmda,dfdl)
      use dlmda
      implicit none
      integer i
      integer nreach
      real*8 lmda
      real*8 eflmda,dfdl
      real*8 fprof(*)
      real*8 fwt(*)
      real*8, allocatable :: fbias(:)
      logical, allocatable :: sampled(:)
c
c
c     convert the fill reach to a whole number of bins, where the
c     cap at the bin count already reaches across every bin
c
      nreach = int(min(lmdafillr/wlmda+1.0d-6,dble(nlmda)))
c
c     without the fill, or with a reach under one bin, the bias
c     follows the sampled mean force
c
      if (.not.use_lmdafill .or. nreach.eq.0) then
         call efreeprof (lmda,fprof,eflmda,dfdl)
         return
      end if
c
c     fill the bins without weight, then integrate up to lambda
c
      allocate (fbias(nlmda))
      allocate (sampled(nlmda))
      do i = 1, nlmda
         sampled(i) = (fwt(i) .gt. 0.0d0)
      end do
      call lmdafill (nlmda,fprof,sampled,nreach,fbias)
      call efreeprof (lmda,fbias,eflmda,dfdl)
      deallocate (fbias)
      deallocate (sampled)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  function lmdasampled -- test if lambda bin holds data  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "lmdasampled" tests whether the mean force of a lambda bin comes
c     from data, which is any total weight in the bin: an interval
c     sample for the adaptive biasing force, and for orthogonal space
c     tempering a saved gaussian centered in the bin for the sample
c     mean force, or g kernel support along flambda for the kernel
c     mean force, as every gaussian height is positive and both ost
c     kernel builds keep the weight; "efreefill" applies the same test
c     to the weights of the profile it fills, so only the tests call
c     this function, which Tinker9 mirrors as lmdaSampled
c
c
      function lmdasampled (ilmda)
      use dlmda
      implicit none
      integer ilmda
      logical lmdasampled
c
c
      lmdasampled = (lmdafwt(ilmda) .gt. 0.0d0)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine lmdafill -- fill unsampled mean force bins  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "lmdafill" copies the sampled mean force "fsamp" of "nbin" lambda
c     bins into "fbias" and fills the unsampled bins, flagged false in
c     "sampled", from sampled bins no more than "nreach" bins away; a
c     gap between two sampled bins at most 2*nreach bins apart, where
c     every bin is within reach of data, is interpolated linearly, in
c     a wider gap or past either end of the data a bin within reach
c     copies the nearest sampled bin, and any other bin is zero
c
c     note sampled bins are copied unchanged, so a fully sampled
c     profile is reproduced exactly, and "fsamp" is not modified; a
c     reach of at least "nbin" fills every bin, and a reach of zero
c     fills none
c
c
      subroutine lmdafill (nbin,fsamp,sampled,nreach,fbias)
      implicit none
      integer i,k
      integer nbin
      integer nreach
      integer ilo
      real*8 t
      real*8 fsamp(*)
      real*8 fbias(*)
      logical sampled(*)
c
c
c     at each sampled bin, fill the unsampled bins below it back to
c     the previous sampled bin, or to the first bin if there is none
c
      ilo = 0
      do i = 1, nbin
         if (sampled(i)) then
            if (ilo.ne.0 .and. i-ilo.le.2*nreach) then
               do k = ilo+1, i-1
                  t = dble(k-ilo) / dble(i-ilo)
                  fbias(k) = fsamp(ilo) + t*(fsamp(i)-fsamp(ilo))
               end do
            else
               do k = ilo+1, i-1
                  if (ilo.ne.0 .and. k-ilo.le.nreach) then
                     fbias(k) = fsamp(ilo)
                  else if (i-k .le. nreach) then
                     fbias(k) = fsamp(i)
                  else
                     fbias(k) = 0.0d0
                  end if
               end do
            end if
            fbias(i) = fsamp(i)
            ilo = i
         end if
      end do
c
c     bins past the last sampled bin take its mean force within
c     reach, and with no sampled bin the profile is zero
c
      do k = ilo+1, nbin
         if (ilo.ne.0 .and. k-ilo.le.nreach) then
            fbias(k) = fsamp(ilo)
         else
            fbias(k) = 0.0d0
         end if
      end do
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine addlmdabias -- add one kept bias sample  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "addlmdabias" adds saved history entry "ihist", newer than
c     every kept entry, to the mean force of the samples the bias
c     keeps, which drives lambda: it is linked as the newest kept
c     entry of its lambda bin and added to the running total of the
c     newer half of the bin; an abf sample counts once, and an ost
c     sample counts with the weight exp(g/RT) of the sample mean
c     force, where g is the bias saved for it in "ostghist", so with
c     no sample dropped the result equals the mean force of every
c     sample
c
c
      subroutine addlmdabias (ihist)
      use dlmda
      use ost
      implicit none
      integer ihist
      integer ilmda,last
      integer nsize
      integer lmdabin
      real*8 g
c
c
c     grow the links and stored totals along with the history
c
      nsize = size(lmdabnext)
      if (ihist .gt. nsize)  call growlmdabias (max(2*nsize,ihist))
c
c     link the entry after the newest kept entry of its bin, where
c     it starts the newer half if that half is empty
c
      ilmda = lmdabin(lmdalhist(ihist))
      last = lmdablast(ilmda)
      lmdabnext(ihist) = 0
      lmdabprev(ihist) = last
      if (last .eq. 0) then
         lmdabfirst(ilmda) = ihist
      else
         lmdabnext(last) = ihist
      end if
      lmdablast(ilmda) = ihist
      if (lmdabsplit(ilmda) .eq. 0)  lmdabsplit(ilmda) = ihist
c
c     add the sample to the newer half, weighted by its saved bias
c     for ost, and update the total of the bin
c
      g = 0.0d0
      if (use_ost)  g = ostghist(ihist)
      call addaggr (lmdabbs(ilmda),lmdabbw(ilmda),lmdabbg(ilmda),
     &              lmdafhist(ihist),g,use_ost)
      call lmdabintot (ilmda)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine growlmdabias -- enlarge the kept entry lists  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "growlmdabias" enlarges the links and stored totals of the kept
c     history entries to "nsize" entries, keeping the present values
c     and zeroing the rest
c
c
      subroutine growlmdabias (nsize)
      use dlmda
      implicit none
      integer nsize
      integer nold
      integer, allocatable :: itmp(:)
      real*8, allocatable :: rtmp(:)
c
c
c     enlarge each array in turn
c
      nold = size(lmdabnext)
      allocate (itmp(nsize))
      itmp(1:nold) = lmdabnext
      itmp(nold+1:nsize) = 0
      call move_alloc (itmp,lmdabnext)
      allocate (itmp(nsize))
      itmp(1:nold) = lmdabprev
      itmp(nold+1:nsize) = 0
      call move_alloc (itmp,lmdabprev)
      allocate (rtmp(nsize))
      rtmp(1:nold) = lmdabsufs
      rtmp(nold+1:nsize) = 0.0d0
      call move_alloc (rtmp,lmdabsufs)
      allocate (rtmp(nsize))
      rtmp(1:nold) = lmdabsufw
      rtmp(nold+1:nsize) = 0.0d0
      call move_alloc (rtmp,lmdabsufw)
      allocate (rtmp(nsize))
      rtmp(1:nold) = lmdabsufg
      rtmp(nold+1:nsize) = 0.0d0
      call move_alloc (rtmp,lmdabsufg)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine sublmdabias -- remove the oldest kept sample  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "sublmdabias" removes saved history entry "ihist", the oldest
c     kept entry of its lambda bin, from the mean force of the samples
c     the bias keeps; when the older half of the bin is empty, the
c     newer half becomes the older half first, with the total from
c     each of its entries to its newest one stored at that entry, so
c     removing an entry only moves the start of the older half and
c     nothing is ever subtracted
c
c     note each entry is moved into the older half at most once, so
c     the cost per removal does not grow with the history on average
c
c
      subroutine sublmdabias (ihist)
      use dlmda
      use ost
      implicit none
      integer ihist
      integer ilmda
      integer i,j
      integer lmdabin
      real*8 g
c
c
c     when the older half is empty, move the newer half into it,
c     going from the newest entry back to the oldest and storing at
c     each entry the total from it to the newest entry
c
      ilmda = lmdabin(lmdalhist(ihist))
      if (lmdabfirst(ilmda) .eq. lmdabsplit(ilmda)) then
         j = lmdablast(ilmda)
         g = 0.0d0
         if (use_ost)  g = ostghist(j)
         lmdabsufs(j) = lmdafhist(j)
         lmdabsufw(j) = 1.0d0
         lmdabsufg(j) = g
         i = lmdabprev(j)
         do while (i .ne. 0)
            g = 0.0d0
            if (use_ost)  g = ostghist(i)
            call combaggr (lmdafhist(i),1.0d0,g,lmdabsufs(j),
     &                     lmdabsufw(j),lmdabsufg(j),use_ost,
     &                     lmdabsufs(i),lmdabsufw(i),lmdabsufg(i))
            j = i
            i = lmdabprev(j)
         end do
         lmdabsplit(ilmda) = 0
         lmdabbs(ilmda) = 0.0d0
         lmdabbw(ilmda) = 0.0d0
         lmdabbg(ilmda) = 0.0d0
      end if
c
c     unlink the entry from the start of the older half, then update
c     the total of the bin
c
      lmdabfirst(ilmda) = lmdabnext(ihist)
      if (lmdabfirst(ilmda) .eq. 0) then
         lmdablast(ilmda) = 0
         lmdabsplit(ilmda) = 0
      else
         lmdabprev(lmdabfirst(ilmda)) = 0
      end if
      call lmdabintot (ilmda)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine lmdabintot -- total of one bin of kept samples  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "lmdabintot" sets the weight, reference g and mean force of the
c     samples the bias keeps in lambda bin "ilmda" by combining the
c     total stored at the oldest entry of the older half with the
c     running total of the newer half; with the older half empty, the
c     bin total is the newer half total itself
c
c
      subroutine lmdabintot (ilmda)
      use dlmda
      use ost
      implicit none
      integer ilmda
      integer first,split
      real*8 s,w,g
c
c
c     an empty bin has no data
c
      first = lmdabfirst(ilmda)
      split = lmdabsplit(ilmda)
      if (first .eq. 0) then
         lmdabwt(ilmda) = 0.0d0
         lmdabgmax(ilmda) = 0.0d0
         lmdabmean(ilmda) = 0.0d0
         return
      end if
c
c     combine the older half total with the newer half total
c
      if (first .ne. split) then
         if (split .ne. 0) then
            call combaggr (lmdabsufs(first),lmdabsufw(first),
     &                     lmdabsufg(first),lmdabbs(ilmda),
     &                     lmdabbw(ilmda),lmdabbg(ilmda),use_ost,
     &                     s,w,g)
         else
            s = lmdabsufs(first)
            w = lmdabsufw(first)
            g = lmdabsufg(first)
         end if
      else
         s = lmdabbs(ilmda)
         w = lmdabbw(ilmda)
         g = lmdabbg(ilmda)
      end if
      lmdabwt(ilmda) = w
      lmdabgmax(ilmda) = g
      lmdabmean(ilmda) = s / w
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine addbinsample -- add a sample to a lambda bin  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "addbinsample" adds the dU/dlambda sample "f" to the sum "fsum",
c     total weight "fwt" and mean force "fmean" of lambda bin "ilmda";
c     a sample counts once, or if "weighted" is set with the weight
c     exp(g/RT) that undoes the bias "g" it was deposited under, at
c     the bath temperature, since that bias acted on the atoms
c
c     note weighted sums of a bin are kept relative to the largest g
c     they hold, "gmax", as "addaggr" describes
c
c
      subroutine addbinsample (ilmda,f,g,weighted,fsum,fwt,gmax,fmean)
      implicit none
      integer ilmda
      real*8 f,g
      real*8 fsum(*)
      real*8 fwt(*)
      real*8 gmax(*)
      real*8 fmean(*)
      logical weighted
c
c
c     add the sample and update the mean force of the bin
c
      call addaggr (fsum(ilmda),fwt(ilmda),gmax(ilmda),f,g,weighted)
      fmean(ilmda) = fsum(ilmda) / fwt(ilmda)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine addaggr -- add a sample to a weighted total  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "addaggr" adds the dU/dlambda sample "f" to the total with sum
c     "s" and weight "w", once or, if "weighted" is set, with the
c     weight exp(gi/RT) that undoes the bias "gi" it was deposited
c     under, at the bath temperature, since that bias acted on the
c     atoms
c
c     note weighted totals are kept relative to the largest bias they
c     hold, "g", which the first sample sets and a larger bias
c     replaces after the total is rescaled, so no weight exceeds one
c     and the exponential cannot overflow
c
c
      subroutine addaggr (s,w,g,f,gi,weighted)
      use bath
      use units
      implicit none
      real*8 s,w,g
      real*8 f,gi
      real*8 ww,rt
      real*8 scale
      logical weighted
c
c
c     find the weight of the sample, rescaling the total when its
c     bias raises the reference
c
      ww = 1.0d0
      if (weighted) then
         rt = gasconst * kelvin
         if (w .eq. 0.0d0) then
            g = gi
         else if (gi .gt. g) then
            scale = exp((g-gi)/rt)
            s = s * scale
            w = w * scale
            g = gi
         else
            ww = exp((gi-g)/rt)
         end if
      end if
c
c     add the weighted sample
c
      s = s + ww*f
      w = w + ww
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine combaggr -- combine two weighted totals  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "combaggr" combines the totals with sum "s1", weight "w1" and
c     reference bias "g1", and "s2", "w2" and "g2", into "s", "w" and
c     "g"; weighted totals are rescaled to the larger reference, so
c     no weight exceeds one, and only nonnegative weights are added
c
c
      subroutine combaggr (s1,w1,g1,s2,w2,g2,weighted,s,w,g)
      use bath
      use units
      implicit none
      real*8 s1,w1,g1
      real*8 s2,w2,g2
      real*8 s,w,g
      real*8 ts,tw,tg
      real*8 a1,a2,rt
      logical weighted
c
c
c     an empty total leaves the other one, and counted samples add
c
      if (w1 .eq. 0.0d0) then
         ts = s2
         tw = w2
         tg = g2
      else if (w2 .eq. 0.0d0) then
         ts = s1
         tw = w1
         tg = g1
      else if (.not. weighted) then
         ts = s1 + s2
         tw = w1 + w2
         tg = 0.0d0
c
c     weighted totals are rescaled to the larger reference, whose own
c     factor is exactly one
c
      else
         rt = gasconst * kelvin
         if (g1 .ge. g2) then
            tg = g1
            a1 = 1.0d0
            a2 = exp((g2-g1)/rt)
         else
            tg = g2
            a1 = exp((g1-g2)/rt)
            a2 = 1.0d0
         end if
         ts = s1*a1 + s2*a2
         tw = w1*a1 + w2*a2
      end if
      s = ts
      w = tw
      g = tg
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine lmdadropupd -- update the kept bias samples  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "lmdadropupd" updates the mean force of the samples that
c     LAMBDA-BIASDROP and LAMBDA-BIASKEEPN keep after a new history
c     entry is saved, or builds it from the whole history if "full"
c     is set; LAMBDA-BIASDROP leaves out the entries saved at a step
c     no later than the fraction "lmdadropf" of the step of the
c     newest entry, and LAMBDA-BIASKEEPN all but the "lmdakeepn" most
c     recent entries, where an entry counts only if both keep it,
c     and the newest is never left out
c
c     note the entries saved since the last update are added and each
c     entry the cutoff has passed is removed, so the kept entries
c     match the cutoff exactly at an average cost per entry that does
c     not grow with the history; each bin keeps its entries in an
c     older half with stored totals and a newer half with a running
c     total, so no entry is ever subtracted and rounding does not
c     build up over the run
c
c
      subroutine lmdadropupd (full)
      use dlmda
      implicit none
      integer i
      integer ndrop
      real*8 cut
      logical full
      logical lmdabkeep
c
c
c     nothing changes unless the bias drops the oldest samples
c
      if (.not. lmdabkeep ())  return
c
c     count the leading entries saved no later than the cutoff step,
c     where the steps never decrease along the history, so the count
c     moves forward from its last value
c
      ndrop = nlmdadrop
      if (full)  ndrop = 0
      if (use_lmdadrop .and. nlmdahist.gt.0) then
         cut = lmdadropf * dble(lmdaihist(nlmdahist))
         do while (ndrop .lt. nlmdahist-1)
            if (dble(lmdaihist(ndrop+1)) .gt. cut)  exit
            ndrop = ndrop + 1
         end do
      end if
c
c     leave out every entry but the most recent ones that are kept,
c     a count that also only moves forward as the history grows
c
      if (use_lmdakeep)  ndrop = max(ndrop,nlmdahist-lmdakeepn)
c
c     rebuild the kept mean force when asked or before the links
c     exist, and otherwise add every entry saved since the last update
c     and remove the entries the cutoff has passed
c
      if (full .or. .not.allocated(lmdabfirst)) then
         call clearlmdabias
         nlmdadrop = ndrop
         do i = nlmdadrop+1, nlmdahist
            call addlmdabias (i)
         end do
         nlmdabadd = nlmdahist
      else
         do i = nlmdabadd+1, nlmdahist
            call addlmdabias (i)
         end do
         nlmdabadd = nlmdahist
         do i = nlmdadrop+1, ndrop
            call sublmdabias (i)
         end do
         nlmdadrop = ndrop
      end if
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine clearlmdabias -- empty the kept bias samples  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "clearlmdabias" allocates the mean force of the samples the
c     bias keeps at the current number of lambda bins if it is not
c     already, and the links, stored totals and newer half totals of
c     the kept entries when LAMBDA-BIASDROP or LAMBDA-BIASKEEPN is
c     given, and empties them with no entry left out
c
c
      subroutine clearlmdabias
      use dlmda
      implicit none
      integer i
      logical lmdabkeep
c
c
c     allocate the arrays at the lambda bin count
c
      if (allocated(lmdabmean)) then
         if (size(lmdabmean) .ne. nlmda) then
            deallocate (lmdabgmax)
            deallocate (lmdabmean)
            deallocate (lmdabwt)
         end if
      end if
      if (.not. allocated(lmdabmean)) then
         allocate (lmdabgmax(nlmda))
         allocate (lmdabmean(nlmda))
         allocate (lmdabwt(nlmda))
      end if
c
c     the links between kept entries are needed only once samples
c     can be left out, so without LAMBDA-BIASDROP or LAMBDA-BIASKEEPN
c     they are freed
c
      if (allocated(lmdabfirst)) then
         if (size(lmdabfirst).ne.nlmda .or.
     &       .not.lmdabkeep()) then
            deallocate (lmdabfirst)
            deallocate (lmdablast)
            deallocate (lmdabsplit)
            deallocate (lmdabbs)
            deallocate (lmdabbw)
            deallocate (lmdabbg)
         end if
      end if
      if (allocated(lmdabnext)) then
         if (size(lmdabnext).lt.max(sizelmdahist,1) .or.
     &       .not.lmdabkeep()) then
            deallocate (lmdabnext)
            deallocate (lmdabprev)
            deallocate (lmdabsufs)
            deallocate (lmdabsufw)
            deallocate (lmdabsufg)
         end if
      end if
      if (lmdabkeep ()) then
         if (.not. allocated(lmdabfirst)) then
            allocate (lmdabfirst(nlmda))
            allocate (lmdablast(nlmda))
            allocate (lmdabsplit(nlmda))
            allocate (lmdabbs(nlmda))
            allocate (lmdabbw(nlmda))
            allocate (lmdabbg(nlmda))
         end if
         if (.not. allocated(lmdabnext)) then
            allocate (lmdabnext(max(sizelmdahist,1)))
            allocate (lmdabprev(max(sizelmdahist,1)))
            allocate (lmdabsufs(max(sizelmdahist,1)))
            allocate (lmdabsufw(max(sizelmdahist,1)))
            allocate (lmdabsufg(max(sizelmdahist,1)))
         end if
      end if
c
c     empty the kept mean force
c
      nlmdadrop = 0
      nlmdabadd = 0
      do i = 1, nlmda
         lmdabgmax(i) = 0.0d0
         lmdabmean(i) = 0.0d0
         lmdabwt(i) = 0.0d0
      end do
      if (allocated(lmdabfirst)) then
         do i = 1, nlmda
            lmdabfirst(i) = 0
            lmdablast(i) = 0
            lmdabsplit(i) = 0
            lmdabbs(i) = 0.0d0
            lmdabbw(i) = 0.0d0
            lmdabbg(i) = 0.0d0
         end do
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine setlmdasched  --  build the lambda schedule  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "setlmdasched" fills the list of lambda values visited by the
c     sequential lambda windows, either from the explicit
c     "LAMBDA-WINDOW" keyword lines already parsed into "lmdawinlist"
c     or, by default, as the "nlmdawin" evenly spaced values that
c     descend from one to zero; the fraction of the run spent in
c     each window is resolved into "lmdawinfrac" summing to one
c
c
      subroutine setlmdasched (nwin,nwinset)
      use dlmda
      use iounit
      use mutant
      implicit none
      integer i
      integer nwin
      integer nunspec
      real*8 fsum,frem
      real*8, allocatable :: tlist(:)
      logical nwinset
      logical up,down
c
c
c     with no explicit windows, space them evenly over [0,1]
c
      if (nwin .eq. 0) then
         if (nlmdawin .lt. 2) then
            write (iout,10)
   10       format (/,' SETLMDASCHED  --  LAMBDA-NWINDOW must be',
     &                 ' at least 2')
            call fatal
         end if
         if (allocated(lmdawinlist))  deallocate (lmdawinlist)
         if (allocated(lmdawinfrac))  deallocate (lmdawinfrac)
         allocate (lmdawinlist(nlmdawin))
         allocate (lmdawinfrac(nlmdawin))
         do i = 1, nlmdawin
            lmdawinlist(i) = 1.0d0 - dble(i-1)/dble(nlmdawin-1)
            lmdawinfrac(i) = 1.0d0 / dble(nlmdawin)
         end do
         lmdawinlist(nlmdawin) = 0.0d0
      else
c
c     an explicit schedule sets the number of windows itself
c
         if (nwinset) then
            write (iout,20)
   20       format (/,' SETLMDASCHED  --  LAMBDA-NWINDOW and',
     &                 ' LAMBDA-WINDOW cannot both be used')
            call fatal
         end if
         nlmdawin = nwin
c
c     compact the parsed values down to the number of windows
c
         allocate (tlist(nlmdawin))
         tlist = lmdawinlist(1:nlmdawin)
         call move_alloc (tlist,lmdawinlist)
         allocate (tlist(nlmdawin))
         tlist = lmdawinfrac(1:nlmdawin)
         call move_alloc (tlist,lmdawinfrac)
c
c     a time share that was given must be a positive fraction
c
         fsum = 0.0d0
         nunspec = 0
         do i = 1, nlmdawin
            if (lmdawinfrac(i) .lt. 0.0d0) then
               nunspec = nunspec + 1
            else if (lmdawinfrac(i) .gt. 0.0d0) then
               fsum = fsum + lmdawinfrac(i)
            else
               write (iout,30)  i
   30          format (/,' SETLMDASCHED  --  LAMBDA-WINDOW',i5,
     &                    ' was given a time fraction that is',
     &                    ' not positive')
               call fatal
            end if
         end do
c
c     share whatever time is left among the windows that did not
c     ask for a fraction of their own
c
         if (nunspec .gt. 0) then
            frem = 1.0d0 - fsum
            if (frem .le. 0.0d0) then
               write (iout,40)  fsum
   40          format (/,' SETLMDASCHED  --  LAMBDA-WINDOW fractions',
     &                    ' total',f12.6,' leaving no time for the',
     &                 /,'                   windows without an',
     &                    ' explicit value')
               call fatal
            end if
            do i = 1, nlmdawin
               if (lmdawinfrac(i) .lt. 0.0d0) then
                  lmdawinfrac(i) = frem / dble(nunspec)
               end if
            end do
         end if
c
c     rescale the time shares so that they span the whole run
c
         fsum = 0.0d0
         do i = 1, nlmdawin
            fsum = fsum + lmdawinfrac(i)
         end do
         do i = 1, nlmdawin
            lmdawinfrac(i) = lmdawinfrac(i) / fsum
         end do
c
c     each window must sit within the physical lambda range
c
         do i = 1, nlmdawin
            if (.not. (lmdawinlist(i).ge.0.0d0 .and.
     &                 lmdawinlist(i).le.1.0d0)) then
               write (iout,50)  i,lmdawinlist(i)
   50          format (/,' SETLMDASCHED  --  LAMBDA-WINDOW',i5,
     &                    ' value',f12.6,' is outside [0,1]')
               call fatal
            end if
         end do
c
c     the schedule must walk in one direction without repeating
c
         if (nlmdawin .ge. 2) then
            up = .true.
            down = .true.
            do i = 2, nlmdawin
               if (lmdawinlist(i) .le. lmdawinlist(i-1))  up = .false.
               if (lmdawinlist(i) .ge. lmdawinlist(i-1))  down = .false.
            end do
            if (.not.up .and. .not.down) then
               write (iout,60)
   60          format (/,' SETLMDASCHED  --  LAMBDA-WINDOW values must',
     &                    ' increase or decrease monotonically')
               call fatal
            end if
         end if
      end if
c
c     start the schedule at its first window
c
      lmdawin = 1
      lambda = lmdawinlist(1)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine initlmdawin  --  set up lambda window layout  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "initlmdawin" divides a dynamics run of "nstep" steps among the
c     sequential lambda windows according to their requested time
c     fractions, and puts the main lambda at the start of the schedule
c
c
      subroutine initlmdawin (nstep)
      use dlmda
      use iounit
      use mutant
      implicit none
      integer i
      integer nstep
      integer istart
      real*8 cum
c
c
c     give each window the share of the run that it asked for, and
c     pin the last boundary so the whole trajectory is covered
c
      if (allocated(lmdawinend))  deallocate (lmdawinend)
      allocate (lmdawinend(nlmdawin))
      cum = 0.0d0
      do i = 1, nlmdawin
         cum = cum + lmdawinfrac(i)
         lmdawinend(i) = nint(cum*dble(nstep))
      end do
      lmdawinend(nlmdawin) = nstep
c
c     every window must receive at least one dynamics step
c
      istart = 0
      do i = 1, nlmdawin
         if (lmdawinend(i) .le. istart) then
            write (iout,10)  i,lmdawinlist(i)
   10       format (/,' INITLMDAWIN  --  LAMBDA-WINDOW',i5,
     &                 ' at lambda',f12.6,' was given no dynamics',
     &                 ' steps')
            call fatal
         end if
         istart = lmdawinend(i)
      end do
c
c     start the schedule at its first window
c
      lmdawin = 1
      lambda = lmdawinlist(1)
      call lmdawinsize (lmdawin,lmdawinlen,lmdawineq)
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine lmdawinsize  --  size of one lambda window  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "lmdawinsize" finds the number of dynamics steps in one of
c     the lambda windows, and the number of those steps at the start
c     of the window that are discarded as equilibration
c
c
      subroutine lmdawinsize (iwin,nlen,neq)
      use dlmda
      implicit none
      integer iwin
      integer nlen,neq
c
c
c     measure the window against the preceding boundary
c
      nlen = lmdawinend(iwin)
      if (iwin .gt. 1)  nlen = lmdawinend(iwin) - lmdawinend(iwin-1)
      neq = int(dble(nlen) * lmdawinratio)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine lmdawinphase  --  find step in lambda window  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "lmdawinphase" finds the position of a dynamics step within the
c     production portion of the current lambda window; the value is
c     zero while the window is equilibrating, once the schedule has
c     run out, or when the window layout was never set up
c
c
      subroutine lmdawinphase (istep,iprod)
      use dlmda
      implicit none
      integer istep
      integer iprod
      integer istart
c
c
c     no step is in production outside of the window schedule
c
      iprod = 0
      if (.not. allocated(lmdawinend))  return
      if (lmdawin.lt.1 .or. lmdawin.gt.nlmdawin)  return
c
c     count the steps taken since the window finished equilibrating
c
      istart = 0
      if (lmdawin .gt. 1)  istart = lmdawinend(lmdawin-1)
      iprod = max(0,istep-istart-lmdawineq)
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine lmdawindyn  --  end of step lambda work  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "lmdawindyn" takes any sample of the torsional bias energy,
c     advances the adaptive lambda bias and the lambda particle by
c     one dynamics step, takes the sample that a sequential lambda
c     method collects at each step, and attempts the Monte Carlo move
c     of an adaptively biased lambda; it is called by the integrators
c     once the step is complete and before the trajectory is saved,
c     so anything finished on a step is written out on that step;
c     "epot" is the potential energy of the step, which an accepted
c     lambda move replaces
c
c
      subroutine lmdawindyn (istep,epot)
      use dlmda
      implicit none
      integer istep
      real*8 epot
c
c
c     sample the torsional bias energy for its later removal, before
c     a deposit or a move of lambda, so an ost sample keeps the bias
c     that drove this step
c
      call tbiasdyn (istep)
c
c     advance the adaptive lambda bias and the lambda particle, now
c     that the step and any Monte Carlo box change are complete
c
      if (use_ostdyn .or. use_metadyn .or. use_abfdyn)  call elmdadyn
c
c     collect dU/dlambda for thermodynamic integration
c
      if (use_ti)  call etidyn (istep)
c
c     find trial lambda energies for free energy perturbation
c
      if (use_fep)  call efepdyn (istep)
c
c     try a Monte Carlo move of an adaptively biased lambda
c
      if (use_lmdamc) then
         if (use_ostdyn .or. use_metadyn .or. use_abfdyn) then
            call lmdamonte (epot)
         end if
      end if
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine nextlmdawin  --  advance the lambda window  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "nextlmdawin" moves the main lambda to the value of the next
c     window in the schedule; past the final window the lambda is
c     left where it is, and further calls have no effect
c
c     note the accelerations saved by the integrator are not updated
c     for the new lambda, so the first half step of the velocities
c     in a new window still uses forces from the previous window
c
c
      subroutine nextlmdawin
      use dlmda
      use mutant
      implicit none
c
c
c     take the next lambda value
c
      if (lmdawin .gt. nlmdawin)  return
      lmdawin = lmdawin + 1
      if (lmdawin .le. nlmdawin) then
         lambda = lmdawinlist(lmdawin)
         call lmdawinsize (lmdawin,lmdawinlen,lmdawineq)
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine lmdawinstep  --  test for lambda window end  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "lmdawinstep" moves on to the next lambda window once the final
c     dynamics step of the current window has been taken
c
c
      subroutine lmdawinstep (istep)
      use dlmda
      implicit none
      integer istep
c
c
c     nothing is left to advance outside of the window schedule
c
      if (.not. allocated(lmdawinend))  return
      if (lmdawin.lt.1 .or. lmdawin.gt.nlmdawin)  return
c
c     move on to the next lambda window at the window boundary
c
      if (istep .eq. lmdawinend(lmdawin))  call nextlmdawin
      return
      end
