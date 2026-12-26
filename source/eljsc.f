c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine eljsc  --  soft core Lennard-Jones pair  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "eljsc" finds the soft core Lennard-Jones energy "e" and, if
c     "dograd" is set, its derivative "de" with respect to distance
c     for a pair at distance "rik", whose square is "rik2", with
c     minimum energy radius "rv" and well depth "eps", where the pair
c     takes the soft core scale "lsc" and shift "shf" of ligand group
c     "ig"; energy only callers may leave "rik" unset
c
c     the pair energy is eps * lambda^n * T(s) with T = 4*(1-s)/s^2
c     and s = 2*(rik/rv)^6 plus the shift, which is the form of
c     Beutler et al. for the default linear scale and shift
c
c     literature reference:
c
c     T. C. Beutler, A. E. Mark, R. C. van Schaik, P. R. Gerber and
c     W. F. van Gunsteren, "Avoiding Singularities and Numerical
c     Instabilities in Free Energy Calculations Based on Molecular
c     Simulations", Chemical Physics Letters, 222, 529-539 (1994)
c
c
      subroutine eljsc (rik,rik2,rv,eps,ig,lsc,shf,dograd,e,de)
      implicit none
      integer ig
      real*8 rik,rik2,rv,eps
      real*8 e,de
      real*8 p6,sc
      real*8 term,dterm
      real*8 lsc(2)
      real*8 shf(2)
      logical dograd
c
c
c     get the soft core energy and its distance derivative; atoms
c     at the same point have no direction and take zero force
c
      p6 = 2.0d0 * rik2**3 / rv**6
      sc = p6 + shf(ig)
      term = 4.0d0 * lsc(ig) * eps / (sc*sc)
      e = term * (1.0d0-sc)
      de = 0.0d0
      if (dograd .and. rik.ne.0.0d0) then
         dterm = -6.0d0 * p6 * term / rik
         de = dterm * (1.0d0+2.0d0*(1.0d0-sc)/sc)
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine eljsc4  --  soft core LJ pair lambda derivs  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "eljsc4" finds the soft core Lennard-Jones energy "e" and its
c     distance derivative "de" for a pair at distance "rik", whose
c     square is "rik2", with radius "rv" and well depth "eps" in ligand
c     group "ig", along with the first lambda derivative "dlambda" and,
c     if second derivatives are requested, the second lambda derivative
c     "dlambda2" and the lambda derivative "dlde" of the distance
c     derivative
c
c     the pair energy is eps * L * T(s) with scale L, where the shift h
c     adds to s, so each lambda derivative combines T and its
c     derivatives with respect to s through the coefficients "a1" to
c     "c2" from "grpsoft4", which stay finite at zero lambda
c
c
      subroutine eljsc4 (rik,rik2,rv,eps,ig,lsc,shf,a1,b1,a2,b2,c2,
     &                   e,de,dlambda,dlambda2,dlde)
      use dlmda
      implicit none
      integer ig
      real*8 rik,rik2,rv,eps
      real*8 e,de,dlambda
      real*8 dlambda2,dlde
      real*8 p6,sc,sc2
      real*8 dsdr
      real*8 tt,ts,tss
      real*8 lsc(2),shf(2)
      real*8 a1(2),b1(2)
      real*8 a2(2),b2(2),c2(2)
c
c
c     get the soft core energy and its distance derivative, then
c     the soft core variable and its distance derivative
c
      call eljsc (rik,rik2,rv,eps,ig,lsc,shf,.true.,e,de)
      p6 = 2.0d0 * rik2**3 / rv**6
      sc = p6 + shf(ig)
      dsdr = 0.0d0
      if (rik .ne. 0.0d0)  dsdr = 6.0d0 * p6 / rik
c
c     get T and its first two derivatives with respect to s, with s
c     held off zero: an unshifted pair at zero lambda, m > 0, has a
c     zero scale and zero coefficients, but at zero distance its T
c     would be infinite, and a floor only changes the derivatives
c     where they vanish
c
      sc = max(sc,1.0d-8)
      sc2 = sc * sc
      tt = 4.0d0 * (1.0d0-sc) / sc2
      ts = 4.0d0 * (sc-2.0d0) / (sc2*sc)
      tss = 8.0d0 * (3.0d0-sc) / (sc2*sc2)
c
c     get the first lambda derivative of the energy, where "a1" and
c     "b1" already carry the sign of the ligand group
c
      dlambda = eps * (a1(ig)*tt+b1(ig)*ts)
c
c     get the second lambda derivative and the lambda derivative of
c     the distance derivative
c
      dlambda2 = 0.0d0
      dlde = 0.0d0
      if (use_d2lmda) then
         dlambda2 = eps * (a2(ig)*tt+b2(ig)*ts+c2(ig)*tss)
         dlde = eps * (a1(ig)*ts+b1(ig)*tss) * dsdr
      end if
      return
      end
