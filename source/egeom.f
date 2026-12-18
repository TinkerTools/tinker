c
c
c     ###################################################
c     ##  COPYRIGHT (C)  1993  by  Jay William Ponder  ##
c     ##              All Rights Reserved              ##
c     ###################################################
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine egeom  --  geometric restraint energy terms  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "egeom" calculates the energy due to restraints on positions,
c     distances, angles and torsions as well as Gaussian basin and
c     spherical droplet restraints
c
c
      subroutine egeom
      use atoms
      use bound
      use boxes
      use cell
      use energi
      use group
      use math
      use restrn
      use usage
      implicit none
      integer i,k
      integer ia,ib,ic,id
      real*8 e,eps,fgrp
      real*8 dt,dt2
      real*8 xr,yr,zr
      real*8 r,r2,r6,r12
      real*8 angle,target
      real*8 dot,force
      real*8 cosine,sine
      real*8 rab2,rcb2
      real*8 xt,yt,zt
      real*8 xu,yu,zu
      real*8 xtu,ytu,ztu
      real*8 rt2,ru2
      real*8 rtru,rcb
      real*8 xab,yab,zab
      real*8 xba,yba,zba
      real*8 xcb,ycb,zcb
      real*8 xdc,ydc,zdc
      real*8 xad,yad,zad
      real*8 xbd,ybd,zbd
      real*8 xcd,ycd,zcd
      real*8 df1,df2
      real*8 af1,af2
      real*8 tf1,tf2,t1,t2
      real*8 gf1,gf2
      real*8 cf1,cf2,vol
      real*8 c1,c2,c3
      real*8 xi,yi,zi,ri
      real*8 rflat2
      real*8 a,b,buffer,term
      real*8 xorig,xorig2
      real*8 yorig,yorig2
      real*8 zorig,zorig2
      logical proceed,intermol
c
c
c     zero out the geometric restraint energy terms
c
      eg = 0.0d0
c
c     set tolerance for minimum distance and angle values
c
      eps = 0.0001d0
c
c     disable replica mechanism when computing restraint terms
c
      if (use_replica) then
         xorig = xcell
         yorig = ycell
         zorig = zcell
         xorig2 = xcell2
         yorig2 = ycell2
         zorig2 = zcell2
         xcell = xbox
         ycell = ybox
         zcell = zbox
         xcell2 = xbox2
         ycell2 = ybox2
         zcell2 = zbox2
      end if
c
c     compute the energy for position restraint terms
c
      do i = 1, npfix
         ia = ipfix(i)
         proceed = .true.
         if (use_group)  call groups (proceed,fgrp,ia,0,0,0,0,0)
         if (proceed)  proceed = (use(ia))
         if (proceed) then
            xr = 0.0d0
            yr = 0.0d0
            zr = 0.0d0
            if (kpfix(1,i) .ne. 0)  xr = x(ia) - xpfix(i)
            if (kpfix(2,i) .ne. 0)  yr = y(ia) - ypfix(i)
            if (kpfix(3,i) .ne. 0)  zr = z(ia) - zpfix(i)
            if (use_bounds)  call image (xr,yr,zr)
            r = sqrt(xr*xr + yr*yr + zr*zr)
            force = pfix(1,i)
            dt = max(0.0d0,r-pfix(2,i))
            dt2 = dt * dt
            e = force * dt2
            if (use_group)  e = e * fgrp
            eg = eg + e
         end if
      end do
c
c     compute the energy for distance restraint terms
c
      do i = 1, ndfix
         ia = idfix(1,i)
         ib = idfix(2,i)
         proceed = .true.
         if (use_group)  call groups (proceed,fgrp,ia,ib,0,0,0,0)
         if (proceed)  proceed = (use(ia) .or. use(ib))
         if (proceed) then
            call fixvec (ia,ib,xr,yr,zr)
            r = sqrt(xr*xr + yr*yr + zr*zr)
            force = dfix(1,i)
            df1 = dfix(2,i)
            df2 = dfix(3,i)
            target = r
            if (r .lt. df1)  target = df1
            if (r .gt. df2)  target = df2
            dt = r - target
            dt2 = dt * dt
            e = force * dt2
            if (use_group)  e = e * fgrp
            eg = eg + e
         end if
      end do
c
c     compute the energy for angle restraint terms
c
      do i = 1, nafix
         ia = iafix(1,i)
         ib = iafix(2,i)
         ic = iafix(3,i)
         proceed = .true.
         if (use_group)  call groups (proceed,fgrp,ia,ib,ic,0,0,0)
         if (proceed)  proceed = (use(ia) .or. use(ib) .or. use(ic))
         if (proceed) then
            call fixvec (ia,ib,xab,yab,zab)
            call fixvec (ic,ib,xcb,ycb,zcb)
            rab2 = max(xab*xab+yab*yab+zab*zab,eps)
            rcb2 = max(xcb*xcb+ycb*ycb+zcb*zcb,eps)
            dot = xab*xcb + yab*ycb + zab*zcb
            cosine = dot / sqrt(rab2*rcb2)
            cosine = min(1.0d0,max(-1.0d0,cosine))
            angle = radian * acos(cosine)
            force = afix(1,i)
            af1 = afix(2,i)
            af2 = afix(3,i)
            target = angle
            if (angle .lt. af1)  target = af1
            if (angle .gt. af2)  target = af2
            dt = angle - target
            dt = dt / radian
            dt2 = dt * dt
            e = force * dt2
            if (use_group)  e = e * fgrp
            eg = eg + e
         end if
      end do
c
c     compute the energy for torsional restraint terms
c
      do i = 1, ntfix
         ia = itfix(1,i)
         ib = itfix(2,i)
         ic = itfix(3,i)
         id = itfix(4,i)
         proceed = .true.
         if (use_group)  call groups (proceed,fgrp,ia,ib,ic,id,0,0)
         if (proceed)  proceed = (use(ia) .or. use(ib) .or.
     &                              use(ic) .or. use(id))
         if (proceed) then
            call fixvec (ib,ia,xba,yba,zba)
            call fixvec (ic,ib,xcb,ycb,zcb)
            rcb = sqrt(max(xcb*xcb+ycb*ycb+zcb*zcb,eps))
            call fixvec (id,ic,xdc,ydc,zdc)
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
            force = tfix(1,i)
            tf1 = tfix(2,i)
            tf2 = tfix(3,i)
            if (angle.gt.tf1 .and. angle.lt.tf2) then
               target = angle
            else if (angle.gt.tf1 .and. tf1.gt.tf2) then
               target = angle
            else if (angle.lt.tf2 .and. tf1.gt.tf2) then
               target = angle
            else
               t1 = angle - tf1
               t2 = angle - tf2
               if (t1 .gt. 180.0d0) then
                  t1 = t1 - 360.0d0
               else if (t1 .lt. -180.0d0) then
                  t1 = t1 + 360.0d0
               end if
               if (t2 .gt. 180.0d0) then
                  t2 = t2 - 360.0d0
               else if (t2 .lt. -180.0d0) then
                  t2 = t2 + 360.0d0
               end if
               if (abs(t1) .lt. abs(t2)) then
                  target = tf1
               else
                  target = tf2
               end if
            end if
            dt = angle - target
            if (dt .gt. 180.0d0) then
               dt = dt - 360.0d0
            else if (dt .lt. -180.0d0) then
               dt = dt + 360.0d0
            end if
            dt = dt / radian
            dt2 = dt * dt
            e = force * dt2
            if (use_group)  e = e * fgrp
            eg = eg + e
         end if
      end do
c
c     compute the energy for group distance restraint terms
c
      do i = 1, ngfix
         ia = igfix(1,i)
         ib = igfix(2,i)
         call grpvec (ia,ib,xr,yr,zr,intermol)
         r = sqrt(xr*xr + yr*yr + zr*zr)
         force = gfix(1,i)
         gf1 = gfix(2,i)
         gf2 = gfix(3,i)
         target = r
         if (r .lt. gf1)  target = gf1
         if (r .gt. gf2)  target = gf2
         dt = r - target
         dt2 = dt * dt
         e = force * dt2
         eg = eg + e
      end do
c
c     compute the energy for chirality restraint terms
c
      do i = 1, nchir
         ia = ichir(1,i)
         ib = ichir(2,i)
         ic = ichir(3,i)
         id = ichir(4,i)
         proceed = .true.
         if (use_group)  call groups (proceed,fgrp,ia,ib,ic,id,0,0)
         if (proceed)  proceed = (use(ia) .or. use(ib) .or.
     &                              use(ic) .or. use(id))
         if (proceed) then
            xad = x(ia) - x(id)
            yad = y(ia) - y(id)
            zad = z(ia) - z(id)
            xbd = x(ib) - x(id)
            ybd = y(ib) - y(id)
            zbd = z(ib) - z(id)
            xcd = x(ic) - x(id)
            ycd = y(ic) - y(id)
            zcd = z(ic) - z(id)
            c1 = ybd*zcd - zbd*ycd
            c2 = ycd*zad - zcd*yad
            c3 = yad*zbd - zad*ybd
            vol = xad*c1 + xbd*c2 + xcd*c3
            force = chir(1,i)
            cf1 = chir(2,i)
            cf2 = chir(3,i)
            target = vol
            if (vol .lt. min(cf1,cf2))  target = min(cf1,cf2)
            if (vol .gt. max(cf1,cf2))  target = max(cf1,cf2)
            dt = vol - target
            dt2 = dt * dt
            e = force * dt2
            if (use_group)  e = e * fgrp
            eg = eg + e
         end if
      end do
c
c     compute the energy for a Gaussian basin restraint
c
      if (use_basin) then
         rflat2 = rflat * rflat
         do i = 1, n-1
            xi = x(i)
            yi = y(i)
            zi = z(i)
            do k = i+1, n
               proceed = .true.
               if (use_group)  call groups (proceed,fgrp,i,k,0,0,0,0)
               if (proceed)  proceed = (use(i) .or. use(k))
               if (proceed) then
                  xr = xi - x(k)
                  yr = yi - y(k)
                  zr = zi - z(k)
                  r2 = xr*xr + yr*yr + zr*zr
                  r2 = max(0.0d0,r2-rflat2)
                  term = -width * r2
                  e = 0.0d0
                  if (term .gt. -50.0d0)  e = depth * exp(term)
                  e = e - depth
                  if (use_group)  e = e * fgrp
                  eg = eg + e
               end if
            end do
         end do
      end if
c
c     compute the energy for a spherical droplet restraint
c
      if (use_wall) then
         buffer = 2.5d0
         a = 2048.0d0
         b = 64.0d0
         do i = 1, n
            proceed = .true.
            if (use_group)  call groups (proceed,fgrp,i,0,0,0,0,0)
            if (proceed)  proceed = (use(i))
            if (proceed) then
               xi = x(i)
               yi = y(i)
               zi = z(i)
               ri = sqrt(xi**2 + yi**2 + zi**2)
               r = rwall + buffer - ri
               r2 = r * r
               r6 = r2 * r2 * r2
               r12 = r6 * r6
               e = a/r12 - b/r6
               if (use_group)  e = e * fgrp
               eg = eg + e
            end if
         end do
      end if
c
c     reinstate the replica mechanism if it is being used
c
      if (use_replica) then
         xcell = xorig
         ycell = yorig
         zcell = zorig
         xcell2 = xorig2
         ycell2 = yorig2
         zcell2 = zorig2
      end if
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine grpmolc  --  whole-molecule mass center  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "grpmolc" finds the mass-weighted center of all atoms of
c     molecule "m", which is kept whole, so nothing is imaged; a
c     molecule with no mass is placed by its first atom, as its
c     atoms add nothing to a mass-weighted group center
c
c
      subroutine grpmolc (m,xm,ym,zm)
      use atomid
      use atoms
      use molcul
      implicit none
      integer m,i,k
      real*8 xm,ym,zm
      real*8 weigh
c
c
c     sum the mass-weighted positions of the molecule atoms
c
      xm = 0.0d0
      ym = 0.0d0
      zm = 0.0d0
      do i = imol(1,m), imol(2,m)
         k = kmol(i)
         weigh = mass(k)
         xm = xm + x(k)*weigh
         ym = ym + y(k)*weigh
         zm = zm + z(k)*weigh
      end do
      weigh = molmass(m)
      if (weigh .gt. 0.0d0) then
         xm = xm / weigh
         ym = ym / weigh
         zm = zm / weigh
      else
         k = kmol(imol(1,m))
         xm = x(k)
         ym = y(k)
         zm = z(k)
      end if
      return
      end
c
c
c     ############################################################
c     ##                                                        ##
c     ##  subroutine grpcent  --  center of a restrained group  ##
c     ##                                                        ##
c     ############################################################
c
c
c     "grpcent" finds the mass-weighted center of group "ig" with
c     each molecule placed whole; atoms in the molecule of the
c     first atom of the group (the anchor molecule) are offsets
c     from that atom and never imaged; any other molecule is moved
c     by the lattice vector that puts its whole-molecule center
c     at the copy nearest the center of the anchor molecule, so
c     a group spanning molecules is never torn apart
c
c     the copy nearest a center is certain only well within half
c     the box, so a molecule center placed farther than the radius
c     inscribed in the box less 1 Ang is a fatal error
c
c     the center of the whole molecule, not of the group atoms in
c     it, sets the shift, so all groups with one anchor molecule
c     move a molecule by the same lattice vector; "grpvec" relies
c     on this, since it does not image between such groups
c
c
      subroutine grpcent (ig,xc,yc,zc)
      use atomid
      use atoms
      use bound
      use group
      use iounit
      use molcul
      implicit none
      integer ig,j,k,k1
      integer m,ma,mlast
      real*8 xc,yc,zc
      real*8 weigh,r,rlim
      real*8 xr,yr,zr
      real*8 xk,yk,zk
      real*8 xa,ya,za
      real*8 xm,ym,zm
      real*8 xd,yd,zd
      real*8 xt,yt,zt
      real*8 xl,yl,zl
      logical anchor
c
c
c     offsets of the group atoms from its first atom
c
      k1 = kgrp(igrp(1,ig))
      xr = x(k1)
      yr = y(k1)
      zr = z(k1)
      ma = molcule(k1)
      mlast = ma
      anchor = .false.
      xt = 0.0d0
      yt = 0.0d0
      zt = 0.0d0
      xc = 0.0d0
      yc = 0.0d0
      zc = 0.0d0
      do j = igrp(1,ig), igrp(2,ig)
         k = kgrp(j)
         weigh = mass(k)
         xk = x(k) - xr
         yk = y(k) - yr
         zk = z(k) - zr
         m = molcule(k)
c
c     lattice shift that places another molecule whole
c
         if (use_bounds .and. m.ne.ma) then
            if (m .ne. mlast) then
               if (.not. anchor) then
                  call grpmolc (ma,xa,ya,za)
                  call boxlim (xl,yl,zl)
                  rlim = min(xl,yl,zl) - 1.0d0
                  anchor = .true.
               end if
               call grpmolc (m,xm,ym,zm)
               xt = xm - xa
               yt = ym - ya
               zt = zm - za
               xd = xt
               yd = yt
               zd = zt
               call image (xd,yd,zd)
               r = sqrt(xd*xd + yd*yd + zd*zd)
               if (r .gt. rlim) then
                  write (iout,10)  m,kmol(imol(1,m)),ig,r,rlim
   10             format (/,' GRPCENT  --  Molecule',i8,' (Atom',i8,
     &                       ') of Group',i6,' is',f10.4,
     &                    /,' Ang from its Anchor Molecule, Past',
     &                       ' the Group Placement Limit of',
     &                       f10.4,' Ang')
                  call fatal
               end if
               xt = xd - xt
               yt = yd - yt
               zt = zd - zt
               mlast = m
            end if
            xk = xk + xt
            yk = yk + yt
            zk = zk + zt
         end if
         xc = xc + xk*weigh
         yc = yc + yk*weigh
         zc = zc + zk*weigh
      end do
      weigh = max(1.0d0,grpmass(ig))
      xc = xr + xc/weigh
      yc = yr + yc/weigh
      zc = zr + zc/weigh
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine grpvec  --  vector between restrained groups  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "grpvec" finds the vector from the center of group "ib" to
c     that of group "ia" (both from "grpcent"), imaged if the first
c     atoms of the two groups are in different molecules
c
c
      subroutine grpvec (ia,ib,xr,yr,zr,intermol)
      use bound
      use group
      use molcul
      implicit none
      integer ia,ib
      real*8 xr,yr,zr
      real*8 xa,ya,za
      real*8 xb,yb,zb
      logical intermol
c
c
c     difference of the group centers, imaged between molecules
c
      call grpcent (ia,xa,ya,za)
      call grpcent (ib,xb,yb,zb)
      xr = xa - xb
      yr = ya - yb
      zr = za - zb
      intermol = (molcule(kgrp(igrp(1,ia)))
     &               .ne. molcule(kgrp(igrp(1,ib))))
      if (use_bounds .and. intermol)  call image (xr,yr,zr)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine grpchk  --  check restrained group molecules  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "grpchk" checks at setup that every molecule with an atom in
c     a restrained group is whole, with no bond longer than the
c     radius inscribed in the periodic box; the placement limit is
c     checked by "grpcent" each time a group is placed
c
c
      subroutine grpchk
      use atoms
      use bound
      use couple
      use group
      use iounit
      use molcul
      use restrn
      implicit none
      integer i,j,k,l,m
      integer ig,jg,ik,il
      real*8 r,rin
      real*8 xr,yr,zr
      real*8 xl,yl,zl
      logical, allocatable :: done(:)
c
c
c     only needed for group restraints in a periodic box
c
      if (.not.use_bounds .or. ngfix.eq.0)  return
      call boxlim (xl,yl,zl)
      rin = min(xl,yl,zl)
c
c     each molecule of a restrained group must be whole
c
      allocate (done(nmol))
      do m = 1, nmol
         done(m) = .false.
      end do
      do i = 1, ngfix
         do jg = 1, 2
            ig = igfix(jg,i)
            do j = igrp(1,ig), igrp(2,ig)
               m = molcule(kgrp(j))
               if (.not. done(m)) then
                  done(m) = .true.
                  do ik = imol(1,m), imol(2,m)
                     k = kmol(ik)
                     do il = 1, n12(k)
                        l = i12(il,k)
                        if (l .lt. k)  goto 20
                        xr = x(l) - x(k)
                        yr = y(l) - y(k)
                        zr = z(l) - z(k)
                        r = sqrt(xr*xr + yr*yr + zr*zr)
                        if (r .gt. rin) then
                           write (iout,10)  k,l,m,ig,r
   10                      format (/,' GRPCHK  --  Bond',2i8,
     &                                ' of Molecule',i8,
     &                                ' in Group',i6,' is',f10.4,
     &                             /,' Ang; Molecules of',
     &                                ' Restrained Groups',
     &                                ' must be Whole')
                           call fatal
                        end if
   20                   continue
                     end do
                  end do
               end if
            end do
         end do
      end do
      deallocate (done)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine fixvec  --  vector between restrained atoms  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "fixvec" finds the vector from atom "ib" to atom "ia" for a
c     distance, angle or torsional restraint, imaged if the atoms
c     are in different molecules
c
c
      subroutine fixvec (ia,ib,xr,yr,zr)
      use atoms
      use bound
      use molcul
      implicit none
      integer ia,ib
      real*8 xr,yr,zr
c
c
c     difference of the atom positions, imaged between molecules
c
      xr = x(ia) - x(ib)
      yr = y(ia) - y(ib)
      zr = z(ia) - z(ib)
      if (use_bounds) then
         if (molcule(ia) .ne. molcule(ib))  call image (xr,yr,zr)
      end if
      return
      end
c
c
c     #######################################################
c     ##                                                   ##
c     ##  function fixval  --  value of an atom restraint  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "fixval" finds the distance, angle or dihedral angle defined
c     by two to four input atoms as "geometry" does, but with each
c     bond vector from "fixvec", as the restraint terms measure it
c
c
      function fixval (ia,ib,ic,id)
      use math
      implicit none
      integer ia,ib,ic,id
      real*8 xab,yab,zab
      real*8 xba,yba,zba
      real*8 xcb,ycb,zcb
      real*8 xdc,ydc,zdc
      real*8 xt,yt,zt
      real*8 xu,yu,zu
      real*8 rab2,rcb2,rabc
      real*8 rt2,ru2,rtru
      real*8 cosine,sign
      real*8 fixval
c
c
c     set default in case atoms are coincident or colinear
c
      fixval = 0.0d0
c
c     compute the value of the distance in angstroms
c
      if (ic .eq. 0) then
         call fixvec (ia,ib,xab,yab,zab)
         fixval = sqrt(xab*xab + yab*yab + zab*zab)
c
c     compute the value of the angle in degrees
c
      else if (id .eq. 0) then
         call fixvec (ia,ib,xab,yab,zab)
         call fixvec (ic,ib,xcb,ycb,zcb)
         rab2 = max(xab*xab+yab*yab+zab*zab,0.0001d0)
         rcb2 = max(xcb*xcb+ycb*ycb+zcb*zcb,0.0001d0)
         rabc = sqrt(rab2*rcb2)
         cosine = (xab*xcb + yab*ycb + zab*zcb) / rabc
         cosine = min(1.0d0,max(-1.0d0,cosine))
         fixval = radian * acos(cosine)
c
c     compute the value of the dihedral angle in degrees
c
      else
         call fixvec (ib,ia,xba,yba,zba)
         call fixvec (ic,ib,xcb,ycb,zcb)
         call fixvec (id,ic,xdc,ydc,zdc)
         xt = yba*zcb - ycb*zba
         yt = xcb*zba - xba*zcb
         zt = xba*ycb - xcb*yba
         xu = ycb*zdc - ydc*zcb
         yu = xdc*zcb - xcb*zdc
         zu = xcb*ydc - xdc*ycb
         rt2 = max(xt*xt+yt*yt+zt*zt,0.0001d0)
         ru2 = max(xu*xu+yu*yu+zu*zu,0.0001d0)
         rtru = sqrt(rt2*ru2)
         cosine = (xt*xu + yt*yu + zt*zu) / rtru
         cosine = min(1.0d0,max(-1.0d0,cosine))
         fixval = radian * acos(cosine)
         sign = xba*xu + yba*yu + zba*zu
         if (sign .lt. 0.0d0)  fixval = -fixval
      end if
      return
      end
