c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine etbias3  --  torsional bias energy & analysis  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "etbias3" calculates the torsional bias energy using a sum
c     of Fourier terms and partitions the energy among the atoms
c
c
      subroutine etbias3
      use action
      use analyz
      use atomid
      use atoms
      use bound
      use energi
      use group
      use inform
      use iounit
      use math
      use tbias
      use torpot
      use usage
      use warp
      implicit none
      integer i
      integer ia,ib,ic,id,ie,ig
      real*8 e,eps,rcb
      real*8 angle,fgrp
      real*8 xt,yt,zt,rt2
      real*8 xu,yu,zu,ru2
      real*8 xtu,ytu,ztu,rtru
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
      real*8 angle1,angle2
      real*8 dtg(3,5),vtg(6)
      logical proceed,done,chiral
      logical header,huge
      logical headtt
c
c
c     the bias has no potential smoothing version
c
      if (use_smooth) then
         write (iout,5)
    5    format (/,' ETBIAS3  --  Torsion Bias Is Not Available',
     &              ' with Potential Smoothing')
         call fatal
      end if
c
c     zero out the torsional bias energy and partitioning terms
c
      netb = 0
      etb = 0.0d0
      do i = 1, n
         aetb(i) = 0.0d0
      end do
      if (ntbias+ntgbias .eq. 0)  return
c
c     set tolerance for minimum distance and angle values
c
      eps = 0.0001d0
c
c     print header information if debug output was requested
c
      header = .true.
      if (debug .and. ntbias.ne.0) then
         header = .false.
         write (iout,10)
   10    format (/,' Individual Torsion Bias Interactions :',
     &           //,' Type',25x,'Atom Names',21x,'Angle',
     &              6x,'Energy',/)
      end if
c
c     OpenMP directives for the major loop structure
c
!$OMP PARALLEL default(private) shared(ntbias,itbias,tbias1,
!$OMP& tbias2,tbias3,tbias4,tbias5,tbias6,use,x,y,z,torsunit,eps,
!$OMP& use_group,use_polymer,
!$OMP& name,verbose,debug,header,iout)
!$OMP& shared(etb,netb,aetb)
!$OMP DO reduction(+:etb,netb,aetb)
c
c     calculate the torsional angle energy term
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
            cosine = min(1.0d0,max(-1.0d0,cosine))
            angle = radian * acos(cosine)
            if (sine .lt. 0.0d0)  angle = -angle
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
c
c     calculate the torsional energy for this angle
c
            e = torsunit * (v1*phi1 + v2*phi2 + v3*phi3
     &                         + v4*phi4 + v5*phi5 + v6*phi6)
c
c     scale the interaction based on its group membership
c
            if (use_group)  e = e * fgrp
c
c     increment the total torsional angle energy
c
            netb = netb + 1
            etb = etb + e
            aetb(ib) = aetb(ib) + 0.5d0*e
            aetb(ic) = aetb(ic) + 0.5d0*e
c
c     print a message if the energy of this interaction is large
c
            huge = (e .gt. 5.0d0)
            if (debug .or. (verbose.and.huge)) then
               if (header) then
                  header = .false.
                  write (iout,20)
   20             format (/,' Individual Torsion Bias',
     &                       ' Interactions :',
     &                    //,' Type',25x,'Atom Names',21x,'Angle',
     &                       6x,'Energy',/)
               end if
               write (iout,30)  ia,name(ia),ib,name(ib),ic,
     &                          name(ic),id,name(id),angle,e
   30          format (' TorBias',3x,4(i7,'-',a3),f11.4,f12.4)
            end if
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
      headtt = .true.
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
            if (use_group)  e = e * fgrp
            netb = netb + 1
            etb = etb + e
            aetb(ib) = aetb(ib) + e/3.0d0
            aetb(ic) = aetb(ic) + e/3.0d0
            aetb(id) = aetb(id) + e/3.0d0
c
c     print a message if the energy of this interaction is large
c
            huge = (e .gt. 5.0d0)
            if (debug .or. (verbose.and.huge)) then
               if (headtt) then
                  headtt = .false.
                  write (iout,40)
   40             format (/,' Individual Torsion-Torsion Bias',
     &                       ' Interactions :',
     &                    //,' Type',17x,'Atom Numbers',16x,'Angle1',
     &                       4x,'Angle2',6x,'Energy',/)
               end if
               write (iout,50)  ia,ib,ic,id,ie,angle1,angle2,e
   50          format (' TTorBias',5i7,2x,2f10.4,f12.4)
            end if
         end if
      end do
      return
      end
