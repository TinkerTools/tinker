c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine etbias1  --  torsional bias energy & derivs  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "etbias1" calculates the torsional bias energy and first
c     derivatives with respect to Cartesian coordinates using a
c     sum of Fourier terms
c
c
      subroutine etbias1
      use atoms
      use bound
      use deriv
      use energi
      use group
      use iounit
      use tbias
      use torpot
      use usage
      use virial
      use warp
      implicit none
      integer i,k,m
      integer ia,ib,ic,id,ie,ig
      real*8 e,eps,rcb
      real*8 dedphi,fgrp
      real*8 v1,v2,v3,v4,v5,v6
      real*8 c1,c2,c3,c4,c5,c6
      real*8 s1,s2,s3,s4,s5,s6
      real*8 cosine,cosine2
      real*8 cosine3,cosine4
      real*8 cosine5,cosine6
      real*8 sine,sine2,sine3
      real*8 sine4,sine5,sine6
      real*8 phi1,phi2,phi3
      real*8 phi4,phi5,phi6
      real*8 xia,yia,zia
      real*8 xib,yib,zib
      real*8 xic,yic,zic
      real*8 xid,yid,zid
      real*8 xba,yba,zba
      real*8 xdc,ydc,zdc
      real*8 xcb,ycb,zcb
      real*8 xca,yca,zca
      real*8 xdb,ydb,zdb
      real*8 xt,yt,zt,rt2
      real*8 xu,yu,zu,ru2
      real*8 xtu,ytu,ztu,rtru
      real*8 dphi1,dphi2,dphi3
      real*8 dphi4,dphi5,dphi6
      real*8 dedxt,dedyt,dedzt
      real*8 dedxu,dedyu,dedzu
      real*8 dedxia,dedyia,dedzia
      real*8 dedxib,dedyib,dedzib
      real*8 dedxic,dedyic,dedzic
      real*8 dedxid,dedyid,dedzid
      real*8 vxx,vyy,vzz
      real*8 vyx,vzx,vzy
      real*8 angle1,angle2
      real*8 dtg(3,5),vtg(6)
      logical proceed,done,chiral
c
c
c     the bias has no potential smoothing version
c
      if (use_smooth) then
         write (iout,5)
    5    format (/,' ETBIAS1  --  Torsion Bias Is Not Available',
     &              ' with Potential Smoothing')
         call fatal
      end if
c
c     zero out the torsional bias energy and first derivatives
c
      etb = 0.0d0
      do i = 1, n
         detb(1,i) = 0.0d0
         detb(2,i) = 0.0d0
         detb(3,i) = 0.0d0
      end do
      if (ntbias+ntgbias .eq. 0)  return
c
c     set tolerance for minimum distance and angle values
c
      eps = 0.0001d0
c
c     OpenMP directives for the major loop structure
c
!$OMP PARALLEL default(private) shared(ntbias,itbias,tbias1,
!$OMP& tbias2,tbias3,tbias4,tbias5,tbias6,use,x,y,z,torsunit,eps,
!$OMP& use_group,use_polymer)
!$OMP& shared(etb,detb,vir)
!$OMP DO reduction(+:etb,detb,vir)
c
c     calculate the torsional angle energy and first derivatives
c
      do i = 1, ntbias
         ia = itbias(1,i)
         ib = itbias(2,i)
         ic = itbias(3,i)
         id = itbias(4,i)
c
c     decide whether to compute the current interaction
c
         proceed = .true.
         if (use_group)  call groups (proceed,fgrp,ia,ib,ic,id,0,0)
         if (proceed)  proceed = (use(ia) .or. use(ib) .or.
     &                              use(ic) .or. use(id))
c
c     compute the value of the torsional angle
c
         if (proceed) then
            xia = x(ia)
            yia = y(ia)
            zia = z(ia)
            xib = x(ib)
            yib = y(ib)
            zib = z(ib)
            xic = x(ic)
            yic = y(ic)
            zic = z(ic)
            xid = x(id)
            yid = y(id)
            zid = z(id)
            xba = xib - xia
            yba = yib - yia
            zba = zib - zia
            xcb = xic - xib
            ycb = yic - yib
            zcb = zic - zib
            xdc = xid - xic
            ydc = yid - yic
            zdc = zid - zic
            if (use_polymer) then
               call image (xba,yba,zba)
               call image (xcb,ycb,zcb)
               call image (xdc,ydc,zdc)
            end if
            rcb = sqrt(max(xcb*xcb+ycb*ycb+zcb*zcb,eps))
            xt = yba*zcb - ycb*zba
            yt = zba*xcb - zcb*xba
            zt = xba*ycb - xcb*yba
            xu = ycb*zdc - ydc*zcb
            yu = zcb*xdc - zdc*xcb
            zu = xcb*ydc - xdc*ycb
            xtu = yt*zu - yu*zt
            ytu = zt*xu - zu*xt
            ztu = xt*yu - xu*yt
            rt2 = max(xt*xt+yt*yt+zt*zt,eps)
            ru2 = max(xu*xu+yu*yu+zu*zu,eps)
            rtru = sqrt(rt2 * ru2)
            cosine = (xt*xu + yt*yu + zt*zu) / rtru
            sine = (xcb*xtu + ycb*ytu + zcb*ztu) / (rcb*rtru)
c
c     set the torsional parameters for this angle
c
            v1 = tbias1(1,i)
            c1 = tbias1(3,i)
            s1 = tbias1(4,i)
            v2 = tbias2(1,i)
            c2 = tbias2(3,i)
            s2 = tbias2(4,i)
            v3 = tbias3(1,i)
            c3 = tbias3(3,i)
            s3 = tbias3(4,i)
            v4 = tbias4(1,i)
            c4 = tbias4(3,i)
            s4 = tbias4(4,i)
            v5 = tbias5(1,i)
            c5 = tbias5(3,i)
            s5 = tbias5(4,i)
            v6 = tbias6(1,i)
            c6 = tbias6(3,i)
            s6 = tbias6(4,i)
c
c     compute the multiple angle trigonometry and the phase terms
c
            cosine2 = cosine*cosine - sine*sine
            sine2 = 2.0d0 * cosine * sine
            cosine3 = cosine*cosine2 - sine*sine2
            sine3 = cosine*sine2 + sine*cosine2
            cosine4 = cosine*cosine3 - sine*sine3
            sine4 = cosine*sine3 + sine*cosine3
            cosine5 = cosine*cosine4 - sine*sine4
            sine5 = cosine*sine4 + sine*cosine4
            cosine6 = cosine*cosine5 - sine*sine5
            sine6 = cosine*sine5 + sine*cosine5
            phi1 = 1.0d0 + (cosine*c1 + sine*s1)
            phi2 = 1.0d0 + (cosine2*c2 + sine2*s2)
            phi3 = 1.0d0 + (cosine3*c3 + sine3*s3)
            phi4 = 1.0d0 + (cosine4*c4 + sine4*s4)
            phi5 = 1.0d0 + (cosine5*c5 + sine5*s5)
            phi6 = 1.0d0 + (cosine6*c6 + sine6*s6)
            dphi1 = (cosine*s1 - sine*c1)
            dphi2 = 2.0d0 * (cosine2*s2 - sine2*c2)
            dphi3 = 3.0d0 * (cosine3*s3 - sine3*c3)
            dphi4 = 4.0d0 * (cosine4*s4 - sine4*c4)
            dphi5 = 5.0d0 * (cosine5*s5 - sine5*c5)
            dphi6 = 6.0d0 * (cosine6*s6 - sine6*c6)
c
c     calculate torsional energy and master chain rule term
c
            e = torsunit * (v1*phi1 + v2*phi2 + v3*phi3
     &                         + v4*phi4 + v5*phi5 + v6*phi6)
            dedphi = torsunit * (v1*dphi1 + v2*dphi2 + v3*dphi3
     &                              + v4*dphi4 + v5*dphi5 + v6*dphi6)
c
c     scale the interaction based on its group membership
c
            if (use_group) then
               e = e * fgrp
               dedphi = dedphi * fgrp
            end if
c
c     chain rule terms for first derivative components
c
            xca = xic - xia
            yca = yic - yia
            zca = zic - zia
            xdb = xid - xib
            ydb = yid - yib
            zdb = zid - zib
            if (use_polymer) then
               call image (xca,yca,zca)
               call image (xdb,ydb,zdb)
            end if
            dedxt = dedphi * (yt*zcb - ycb*zt) / (rt2*rcb)
            dedyt = dedphi * (zt*xcb - zcb*xt) / (rt2*rcb)
            dedzt = dedphi * (xt*ycb - xcb*yt) / (rt2*rcb)
            dedxu = -dedphi * (yu*zcb - ycb*zu) / (ru2*rcb)
            dedyu = -dedphi * (zu*xcb - zcb*xu) / (ru2*rcb)
            dedzu = -dedphi * (xu*ycb - xcb*yu) / (ru2*rcb)
c
c     compute first derivative components for this angle
c
            dedxia = zcb*dedyt - ycb*dedzt
            dedyia = xcb*dedzt - zcb*dedxt
            dedzia = ycb*dedxt - xcb*dedyt
            dedxib = yca*dedzt - zca*dedyt + zdc*dedyu - ydc*dedzu
            dedyib = zca*dedxt - xca*dedzt + xdc*dedzu - zdc*dedxu
            dedzib = xca*dedyt - yca*dedxt + ydc*dedxu - xdc*dedyu
            dedxic = zba*dedyt - yba*dedzt + ydb*dedzu - zdb*dedyu
            dedyic = xba*dedzt - zba*dedxt + zdb*dedxu - xdb*dedzu
            dedzic = yba*dedxt - xba*dedyt + xdb*dedyu - ydb*dedxu
            dedxid = zcb*dedyu - ycb*dedzu
            dedyid = xcb*dedzu - zcb*dedxu
            dedzid = ycb*dedxu - xcb*dedyu
c
c     increment the total torsional angle energy and gradient
c
            etb = etb + e
            detb(1,ia) = detb(1,ia) + dedxia
            detb(2,ia) = detb(2,ia) + dedyia
            detb(3,ia) = detb(3,ia) + dedzia
            detb(1,ib) = detb(1,ib) + dedxib
            detb(2,ib) = detb(2,ib) + dedyib
            detb(3,ib) = detb(3,ib) + dedzib
            detb(1,ic) = detb(1,ic) + dedxic
            detb(2,ic) = detb(2,ic) + dedyic
            detb(3,ic) = detb(3,ic) + dedzic
            detb(1,id) = detb(1,id) + dedxid
            detb(2,id) = detb(2,id) + dedyid
            detb(3,id) = detb(3,id) + dedzid
c
c     increment the internal virial tensor components
c
            vxx = xcb*(dedxic+dedxid) - xba*dedxia + xdc*dedxid
            vyx = ycb*(dedxic+dedxid) - yba*dedxia + ydc*dedxid
            vzx = zcb*(dedxic+dedxid) - zba*dedxia + zdc*dedxid
            vyy = ycb*(dedyic+dedyid) - yba*dedyia + ydc*dedyid
            vzy = zcb*(dedyic+dedyid) - zba*dedyia + zdc*dedyid
            vzz = zcb*(dedzic+dedzid) - zba*dedzia + zdc*dedzid
            vir(1,1) = vir(1,1) + vxx
            vir(2,1) = vir(2,1) + vyx
            vir(3,1) = vir(3,1) + vzx
            vir(1,2) = vir(1,2) + vyx
            vir(2,2) = vir(2,2) + vyy
            vir(3,2) = vir(3,2) + vzy
            vir(1,3) = vir(1,3) + vzx
            vir(2,3) = vir(2,3) + vzy
            vir(3,3) = vir(3,3) + vzz
         end if
      end do
c
c     OpenMP directives for the major loop structure
c
!$OMP END DO
!$OMP END PARALLEL
c
c     add the energy of each torsion-torsion bias grid
c
      do i = 1, ntgbias
         ia = itgbias(1,i)
         ib = itgbias(2,i)
         ic = itgbias(3,i)
         id = itgbias(4,i)
         ie = itgbias(5,i)
         proceed = .true.
         if (use_group)  call groups (proceed,fgrp,ia,ib,ic,id,ie,0)
         if (proceed)  proceed = (use(ia) .or. use(ib) .or. use(ic)
     &                               .or. use(id) .or. use(ie))
         if (proceed) then
            ig = itgbias(6,i)
            chiral = (itgbias(7,i) .eq. 1)
            call ttbitor (ia,ib,ic,id,ie,chiral,tgnx(ig),tgny(ig),
     &                    tgx(1,ig),tgy(1,ig),tgf(1,ig),tgfx(1,ig),
     &                    tgfy(1,ig),tgfxy(1,ig),e,dtg,vtg,angle1,
     &                    angle2,done)
         else
            done = .false.
         end if
         if (done) then
            if (use_group) then
               e = e * fgrp
               do m = 1, 5
                  dtg(1,m) = dtg(1,m) * fgrp
                  dtg(2,m) = dtg(2,m) * fgrp
                  dtg(3,m) = dtg(3,m) * fgrp
               end do
               do m = 1, 6
                  vtg(m) = vtg(m) * fgrp
               end do
            end if
            etb = etb + e
            do m = 1, 5
               k = itgbias(m,i)
               detb(1,k) = detb(1,k) + dtg(1,m)
               detb(2,k) = detb(2,k) + dtg(2,m)
               detb(3,k) = detb(3,k) + dtg(3,m)
            end do
            vir(1,1) = vir(1,1) + vtg(1)
            vir(2,1) = vir(2,1) + vtg(2)
            vir(3,1) = vir(3,1) + vtg(3)
            vir(1,2) = vir(1,2) + vtg(2)
            vir(2,2) = vir(2,2) + vtg(4)
            vir(3,2) = vir(3,2) + vtg(5)
            vir(1,3) = vir(1,3) + vtg(3)
            vir(2,3) = vir(2,3) + vtg(5)
            vir(3,3) = vir(3,3) + vtg(6)
         end if
      end do
      return
      end
