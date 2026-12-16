c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine ttread  --  read a torsion-torsion grid  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "ttread" reads the "nxy" grid points of a torsion-torsion
c     grid from the lines that follow line "i" of a list of lines,
c     with one to three angle, angle, value triples on each line,
c     never reading past the last point; "last" is the last line
c     read, and "done" is false if a line cannot be read or the
c     list ends first
c
c
      subroutine ttread (nline,line,i,nxy,tx,ty,tf,last,done)
      implicit none
      integer i,j,k,m
      integer nline,nxy,last
      real*8 tx(*)
      real*8 ty(*)
      real*8 tf(*)
      logical done
      character*240 record
      character*240 line(*)
c
c
c     read up to three points from each line that follows
c
      done = .false.
      last = i
      j = 0
      do while (j .lt. nxy)
         if (last .ge. nline)  return
         last = last + 1
         record = line(last)
         do m = min(3,nxy-j), 1, -1
            read (record,*,err=10,end=10)  (tx(j+k),ty(j+k),tf(j+k),
     &                                      k=1,m)
            j = j + m
            goto 20
   10       continue
         end do
         return
   20    continue
      end do
      done = .true.
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine ttsort  --  sort a torsion-torsion grid  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "ttsort" reduces the two angle lists of a torsion-torsion grid
c     to their distinct values in increasing order and, for a regular
c     grid, puts the values in order with both angles increasing and
c     the first changing most rapidly; "regular" is true if each
c     point of the full grid over the distinct angles is given once
c
c
      subroutine ttsort (nxy,tx,ty,tf,nx,ny,regular)
      use ktrtor
      implicit none
      integer k,m,nxy
      integer nx,ny
      integer ix,iy
      real*8 tx(*)
      real*8 ty(*)
      real*8 tf(*)
      real*8 px(maxtgrd2)
      real*8 py(maxtgrd2)
      real*8 pf(maxtgrd2)
      logical regular
      logical seen(maxtgrd2)
c
c
c     keep the points as given, then find the distinct angles
c
      do k = 1, nxy
         px(k) = tx(k)
         py(k) = ty(k)
         pf(k) = tf(k)
      end do
      nx = nxy
      call sort9 (nx,tx)
      ny = nxy
      call sort9 (ny,ty)
c
c     place each value by the grid positions of its two angles,
c     which needs no tie-breaking for any angle spacing
c
      regular = (nx*ny .eq. nxy)
      if (.not. regular)  return
      do k = 1, nxy
         seen(k) = .false.
      end do
      do k = 1, nxy
         call ttfind (nx,tx,px(k),ix)
         call ttfind (ny,ty,py(k),iy)
         m = (iy-1)*nx + ix
         if (seen(m)) then
            regular = .false.
            return
         end if
         seen(m) = .true.
         tf(m) = pf(k)
      end do
      return
      end
c
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine ttfind  --  position of a distinct angle  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "ttfind" finds the position of an angle in a list of distinct
c     angles in increasing order, which must contain it exactly
c
c
      subroutine ttfind (n,list,value,pos)
      implicit none
      integer n,pos
      integer lo,hi,mid
      real*8 value
      real*8 list(*)
c
c
c     binary search for the largest entry not above the value
c
      lo = 1
      hi = n
      do while (lo .lt. hi)
         mid = (lo+hi+1) / 2
         if (list(mid) .gt. value) then
            hi = mid - 1
         else
            lo = mid
         end if
      end do
      pos = lo
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine ttcheck  --  refuse a malformed tortor grid  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "ttcheck" stops the calculation if a sorted torsion-torsion
c     grid is not the regular grid given by the sizes on its keyword
c     line, or, when "span" is set, if either angle does not cover
c     -180 to 180 degrees, so that no angle falls outside the grid
c
c
      subroutine ttcheck (rname,record,nx0,ny0,nx,ny,gx,gy,
     &                    regular,span)
      use iounit
      implicit none
      integer nx0,ny0
      integer nx,ny
      real*8 gx(*)
      real*8 gy(*)
      logical regular,span
      character*(*) rname
      character*240 record
c
c
c     the grid must hold each point of its stated size once
c
      if (.not.regular .or. nx.ne.nx0 .or. ny.ne.ny0) then
         write (iout,10)  rname,record(1:60)
   10    format (/,1x,a,'  --  Torsion-Torsion Grid Is not',
     &              ' Regular or not the Stated Size :  ',a)
         call fatal
      end if
c
c     a bias or atom grid must cover all angle values
c
      if (span) then
         if (gx(1).gt.-180.0d0 .or. gx(nx).lt.180.0d0 .or.
     &       gy(1).gt.-180.0d0 .or. gy(ny).lt.180.0d0) then
            write (iout,20)  rname,record(1:60)
   20       format (/,1x,a,'  --  Torsion-Torsion Grid Does not',
     &                 ' Span -180 to 180 Degrees :  ',a)
            call fatal
         end if
      end if
      return
      end
c
c
c     #########################################################
c     ##                                                     ##
c     ##  subroutine ttfit  --  spline torsion-torsion grid  ##
c     ##                                                     ##
c     #########################################################
c
c
c     "ttfit" checks whether a sorted torsion-torsion grid is
c     periodic and spline fits its derivatives about each torsion
c     and its cross derivatives; unequal values at the edges of a
c     periodic grid are reported under the given routine name
c
c
      subroutine ttfit (rname,nx,ny,gx,gy,gf,gfx,gfy,gfxy)
      use inform
      use iounit
      use ktrtor
      implicit none
      integer j,k,m
      integer nx,ny
      integer mx,my
      real*8 eps
      real*8 gx(*)
      real*8 gy(*)
      real*8 gf(*)
      real*8 gfx(*)
      real*8 gfy(*)
      real*8 gfxy(*)
      real*8 bs(0:maxtgrd)
      real*8 cs(0:maxtgrd)
      real*8 ds(0:maxtgrd)
      real*8 tmp1(0:maxtgrd)
      real*8 tmp2(0:maxtgrd)
      real*8 tmp3(0:maxtgrd)
      real*8 tmp4(0:maxtgrd)
      real*8 tmp5(0:maxtgrd)
      real*8 tmp6(0:maxtgrd)
      real*8 tmp7(0:maxtgrd)
      logical cyclic
      character*(*) rname
c
c
c     check whether the grid is periodic; assumes the values are
c     sorted with both indices in increasing order and the first
c     index changing most rapidly
c
      cyclic = .true.
      eps = 0.000001d0
      mx = nx - 1
      my = ny - 1
      if (abs(abs(gx(1)-gx(nx))-360.0d0) .gt. eps)  cyclic = .false.
      if (abs(abs(gy(1)-gy(ny))-360.0d0) .gt. eps)  cyclic = .false.
      if (cyclic) then
         do j = 1, ny
            k = (j-1)*nx + 1
            if (abs(gf(k)-gf(k+mx)) .gt. eps) then
               write (iout,10)  rname,gf(k),gf(k+mx)
   10          format (/,1x,a,'  --  Warning, Unequal Tor-Tor',
     &                    ' Values',3x,2f12.5)
               abort = .true.
            end if
         end do
         k = my * nx
         do j = 1, nx
            if (abs(gf(j)-gf(j+k)) .gt. eps) then
               write (iout,10)  rname,gf(j),gf(j+k)
               abort = .true.
            end if
         end do
      end if
c
c     spline fit the derivatives about the first torsion
c
      do j = 1, nx
         tmp1(j-1) = gx(j)
      end do
      m = 0
      do j = 1, ny
         do k = 1, nx
            tmp2(k-1) = gf(m+k)
         end do
         if (cyclic) then
            call cspline (mx,tmp1,tmp2,bs,cs,ds,tmp3,
     &                      tmp4,tmp5,tmp6,tmp7)
         else
            call nspline (mx,tmp1,tmp2,bs,cs,tmp3,
     &                      tmp4,tmp5,tmp6,tmp7)
         end if
         do k = 1, nx
            gfx(m+k) = bs(k-1)
         end do
         m = m + nx
      end do
c
c     spline fit the derivatives about the second torsion
c
      do j = 1, ny
         tmp1(j-1) = gy(j)
      end do
      m = 1
      do j = 1, nx
         do k = 1, ny
            tmp2(k-1) = gf(m+(k-1)*nx)
         end do
         if (cyclic) then
            call cspline (my,tmp1,tmp2,bs,cs,ds,tmp3,
     &                      tmp4,tmp5,tmp6,tmp7)
         else
            call nspline (my,tmp1,tmp2,bs,cs,tmp3,
     &                      tmp4,tmp5,tmp6,tmp7)
         end if
         do k = 1, ny
            gfy(m+(k-1)*nx) = bs(k-1)
         end do
         m = m + 1
      end do
c
c     spline fit the cross derivatives about both torsions
c
      m = 1
      do j = 1, nx
         do k = 1, ny
            tmp2(k-1) = gfx(m+(k-1)*nx)
         end do
         if (cyclic) then
            call cspline (my,tmp1,tmp2,bs,cs,ds,tmp3,
     &                      tmp4,tmp5,tmp6,tmp7)
         else
            call nspline (my,tmp1,tmp2,bs,cs,tmp3,
     &                      tmp4,tmp5,tmp6,tmp7)
         end if
         do k = 1, ny
            gfxy(m+(k-1)*nx) = bs(k-1)
         end do
         m = m + 1
      end do
      return
      end
c
c
c     ########################################################
c     ##                                                    ##
c     ##  subroutine ttval  --  torsion-torsion grid value  ##
c     ##                                                    ##
c     ########################################################
c
c
c     "ttval" finds the bicubic spline value of a torsion-torsion
c     grid at a pair of angles in degrees, and its derivatives
c     with respect to the two angles, per degree
c
c
      subroutine ttval (nx,ny,gx,gy,gf,gfx,gfy,gfxy,
     &                  value1,value2,e,dedv1,dedv2)
      implicit none
      integer nx,ny,nt
      integer nlo,nhi
      integer xlo,ylo
      integer pos1,pos2
      real*8 e,dedv1,dedv2
      real*8 value1,value2
      real*8 x1l,x1u,y1l,y1u
      real*8 gx(*)
      real*8 gy(*)
      real*8 gf(*)
      real*8 gfx(*)
      real*8 gfy(*)
      real*8 gfxy(*)
      real*8 ftt(4),ft12(4)
      real*8 ft1(4),ft2(4)
c
c
c     find the grid cell holding the two angles
c
      nlo = 1
      nhi = nx
      do while (nhi-nlo .gt. 1)
         nt = (nhi+nlo) / 2
         if (gx(nt) .gt. value1) then
            nhi = nt
         else
            nlo = nt
         end if
      end do
      xlo = nlo
      nlo = 1
      nhi = ny
      do while (nhi-nlo .gt. 1)
         nt = (nhi+nlo) / 2
         if (gy(nt) .gt. value2) then
            nhi = nt
         else
            nlo = nt
         end if
      end do
      ylo = nlo
c
c     use bicubic interpolation over the cell corners
c
      x1l = gx(xlo)
      x1u = gx(xlo+1)
      y1l = gy(ylo)
      y1u = gy(ylo+1)
      pos2 = ylo*nx + xlo
      pos1 = pos2 - nx
      ftt(1) = gf(pos1)
      ftt(2) = gf(pos1+1)
      ftt(3) = gf(pos2+1)
      ftt(4) = gf(pos2)
      ft1(1) = gfx(pos1)
      ft1(2) = gfx(pos1+1)
      ft1(3) = gfx(pos2+1)
      ft1(4) = gfx(pos2)
      ft2(1) = gfy(pos1)
      ft2(2) = gfy(pos1+1)
      ft2(3) = gfy(pos2+1)
      ft2(4) = gfy(pos2)
      ft12(1) = gfxy(pos1)
      ft12(2) = gfxy(pos1+1)
      ft12(3) = gfxy(pos2+1)
      ft12(4) = gfxy(pos2)
      call bcuint1 (ftt,ft1,ft2,ft12,x1l,x1u,y1l,y1u,
     &              value1,value2,e,dedv1,dedv2)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine ttbitor  --  tortor grid energy of one chain  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "ttbitor" finds the energy of a torsion-torsion grid at the
c     two angles of a chain of five atoms, its first derivatives for
c     the five atoms in order and its internal virial, along with the
c     two angle values; "chiral" checks the chirality at the central
c     atom as for torsion-torsion parameters, and "done" is false
c     when an angle is undefined
c
c
      subroutine ttbitor (ia,ib,ic,id,ie,chiral,nx,ny,gx,gy,gf,
     &                    gfx,gfy,gfxy,e,ded,vt,angle1,angle2,done)
      use atoms
      use bound
      use math
      use torpot
      implicit none
      integer ia,ib,ic,id,ie
      integer nx,ny
      real*8 gx(*)
      real*8 gy(*)
      real*8 gf(*)
      real*8 gfx(*)
      real*8 gfy(*)
      real*8 gfxy(*)
      real*8 e,sign
      real*8 angle1,angle2
      real*8 value1,value2
      real*8 dedang1,dedang2
      real*8 cosine1,cosine2
      real*8 xt,yt,zt,rt2
      real*8 xu,yu,zu,ru2
      real*8 xv,yv,zv,rv2
      real*8 rtru,rurv,rcb,rdc
      real*8 xba,yba,zba
      real*8 xcb,ycb,zcb
      real*8 xdc,ydc,zdc
      real*8 xed,yed,zed
      real*8 xca,yca,zca
      real*8 xdb,ydb,zdb
      real*8 xec,yec,zec
      real*8 dedxt,dedyt,dedzt
      real*8 dedxu,dedyu,dedzu
      real*8 dedxu2,dedyu2,dedzu2
      real*8 dedxv2,dedyv2,dedzv2
      real*8 dxib,dyib,dzib
      real*8 dxic,dyic,dzic
      real*8 dxid,dyid,dzid
      real*8 dxie,dyie,dzie
      real*8 ded(3,5),vt(6)
      logical chiral,done
c
c
c     get the atoms and the bond vectors along the chain
c
      done = .false.
      e = 0.0d0
      xba = x(ib) - x(ia)
      yba = y(ib) - y(ia)
      zba = z(ib) - z(ia)
      xcb = x(ic) - x(ib)
      ycb = y(ic) - y(ib)
      zcb = z(ic) - z(ib)
      xdc = x(id) - x(ic)
      ydc = y(id) - y(ic)
      zdc = z(id) - z(ic)
      xed = x(ie) - x(id)
      yed = y(ie) - y(id)
      zed = z(ie) - z(id)
      if (use_polymer) then
         call image (xba,yba,zba)
         call image (xcb,ycb,zcb)
         call image (xdc,ydc,zdc)
         call image (xed,yed,zed)
      end if
      xca = xcb + xba
      yca = ycb + yba
      zca = zcb + zba
      xdb = xdc + xcb
      ydb = ydc + ycb
      zdb = zdc + zcb
      xec = xed + xdc
      yec = yed + ydc
      zec = zed + zdc
c
c     compute the values of the two torsional angles
c
      xt = yba*zcb - ycb*zba
      yt = zba*xcb - zcb*xba
      zt = xba*ycb - xcb*yba
      xu = ycb*zdc - ydc*zcb
      yu = zcb*xdc - zdc*xcb
      zu = xcb*ydc - xdc*ycb
      xv = ydc*zed - yed*zdc
      yv = zdc*xed - zed*xdc
      zv = xdc*yed - xed*ydc
      rt2 = xt*xt + yt*yt + zt*zt
      ru2 = xu*xu + yu*yu + zu*zu
      rv2 = xv*xv + yv*yv + zv*zv
      rtru = sqrt(rt2 * ru2)
      rurv = sqrt(ru2 * rv2)
      if (rtru.eq.0.0d0 .or. rurv.eq.0.0d0)  return
      done = .true.
      rcb = sqrt(xcb*xcb + ycb*ycb + zcb*zcb)
      rdc = sqrt(xdc*xdc + ydc*ydc + zdc*zdc)
      cosine1 = (xt*xu + yt*yu + zt*zu) / rtru
      cosine1 = min(1.0d0,max(-1.0d0,cosine1))
      angle1 = radian * acos(cosine1)
      if (xba*xu+yba*yu+zba*zu .lt. 0.0d0)  angle1 = -angle1
      cosine2 = (xu*xv + yu*yv + zu*zv) / rurv
      cosine2 = min(1.0d0,max(-1.0d0,cosine2))
      angle2 = radian * acos(cosine2)
      if (xcb*xv+ycb*yv+zcb*zv .lt. 0.0d0)  angle2 = -angle2
      value1 = angle1
      value2 = angle2
c
c     optionally check the chirality at the central atom, then
c     interpolate the grid
c
      sign = 1.0d0
      if (chiral)  call chkttor (ib,ic,id,sign,value1,value2)
      call ttval (nx,ny,gx,gy,gf,gfx,gfy,gfxy,value1,value2,
     &            e,dedang1,dedang2)
      e = ttorunit * e
      dedang1 = sign * ttorunit * radian * dedang1
      dedang2 = sign * ttorunit * radian * dedang2
c
c     chain rule terms for the first angle
c
      dedxt = dedang1 * (yt*zcb - ycb*zt) / (rt2*rcb)
      dedyt = dedang1 * (zt*xcb - zcb*xt) / (rt2*rcb)
      dedzt = dedang1 * (xt*ycb - xcb*yt) / (rt2*rcb)
      dedxu = -dedang1 * (yu*zcb - ycb*zu) / (ru2*rcb)
      dedyu = -dedang1 * (zu*xcb - zcb*xu) / (ru2*rcb)
      dedzu = -dedang1 * (xu*ycb - xcb*yu) / (ru2*rcb)
      ded(1,1) = zcb*dedyt - ycb*dedzt
      ded(2,1) = xcb*dedzt - zcb*dedxt
      ded(3,1) = ycb*dedxt - xcb*dedyt
      ded(1,2) = yca*dedzt - zca*dedyt + zdc*dedyu - ydc*dedzu
      ded(2,2) = zca*dedxt - xca*dedzt + xdc*dedzu - zdc*dedxu
      ded(3,2) = xca*dedyt - yca*dedxt + ydc*dedxu - xdc*dedyu
      ded(1,3) = zba*dedyt - yba*dedzt + ydb*dedzu - zdb*dedyu
      ded(2,3) = xba*dedzt - zba*dedxt + zdb*dedxu - xdb*dedzu
      ded(3,3) = yba*dedxt - xba*dedyt + xdb*dedyu - ydb*dedxu
      ded(1,4) = zcb*dedyu - ycb*dedzu
      ded(2,4) = xcb*dedzu - zcb*dedxu
      ded(3,4) = ycb*dedxu - xcb*dedyu
c
c     virial of the first angle, from the bond vectors
c
      vt(1) = xcb*(ded(1,3)+ded(1,4)) - xba*ded(1,1) + xdc*ded(1,4)
      vt(2) = ycb*(ded(1,3)+ded(1,4)) - yba*ded(1,1) + ydc*ded(1,4)
      vt(3) = zcb*(ded(1,3)+ded(1,4)) - zba*ded(1,1) + zdc*ded(1,4)
      vt(4) = ycb*(ded(2,3)+ded(2,4)) - yba*ded(2,1) + ydc*ded(2,4)
      vt(5) = zcb*(ded(2,3)+ded(2,4)) - zba*ded(2,1) + zdc*ded(2,4)
      vt(6) = zcb*(ded(3,3)+ded(3,4)) - zba*ded(3,1) + zdc*ded(3,4)
c
c     chain rule terms for the second angle
c
      dedxu2 = dedang2 * (yu*zdc - ydc*zu) / (ru2*rdc)
      dedyu2 = dedang2 * (zu*xdc - zdc*xu) / (ru2*rdc)
      dedzu2 = dedang2 * (xu*ydc - xdc*yu) / (ru2*rdc)
      dedxv2 = -dedang2 * (yv*zdc - ydc*zv) / (rv2*rdc)
      dedyv2 = -dedang2 * (zv*xdc - zdc*xv) / (rv2*rdc)
      dedzv2 = -dedang2 * (xv*ydc - xdc*yv) / (rv2*rdc)
c
c     first derivative components for the second angle
c
      dxib = zdc*dedyu2 - ydc*dedzu2
      dyib = xdc*dedzu2 - zdc*dedxu2
      dzib = ydc*dedxu2 - xdc*dedyu2
      dxic = ydb*dedzu2 - zdb*dedyu2 + zed*dedyv2 - yed*dedzv2
      dyic = zdb*dedxu2 - xdb*dedzu2 + xed*dedzv2 - zed*dedxv2
      dzic = xdb*dedyu2 - ydb*dedxu2 + yed*dedxv2 - xed*dedyv2
      dxid = zcb*dedyu2 - ycb*dedzu2 + yec*dedzv2 - zec*dedyv2
      dyid = xcb*dedzu2 - zcb*dedxu2 + zec*dedxv2 - xec*dedzv2
      dzid = ycb*dedxu2 - xcb*dedyu2 + xec*dedyv2 - yec*dedxv2
      dxie = zdc*dedyv2 - ydc*dedzv2
      dyie = xdc*dedzv2 - zdc*dedxv2
      dzie = ydc*dedxv2 - xdc*dedyv2
      ded(1,2) = ded(1,2) + dxib
      ded(2,2) = ded(2,2) + dyib
      ded(3,2) = ded(3,2) + dzib
      ded(1,3) = ded(1,3) + dxic
      ded(2,3) = ded(2,3) + dyic
      ded(3,3) = ded(3,3) + dzic
      ded(1,4) = ded(1,4) + dxid
      ded(2,4) = ded(2,4) + dyid
      ded(3,4) = ded(3,4) + dzid
      ded(1,5) = dxie
      ded(2,5) = dyie
      ded(3,5) = dzie
c
c     virial of the second angle, from the bond vectors
c
      vt(1) = vt(1) + xdc*(dxid+dxie) - xcb*dxib + xed*dxie
      vt(2) = vt(2) + ydc*(dxid+dxie) - ycb*dxib + yed*dxie
      vt(3) = vt(3) + zdc*(dxid+dxie) - zcb*dxib + zed*dxie
      vt(4) = vt(4) + ydc*(dyid+dyie) - ycb*dyib + yed*dyie
      vt(5) = vt(5) + zdc*(dyid+dyie) - zcb*dyib + zed*dyie
      vt(6) = vt(6) + zdc*(dzid+dzie) - zcb*dzib + zed*dzie
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine bitorfind  --  bitorsion of given atoms  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "bitorfind" finds the bitorsion made of five given atoms, in
c     the order given or in reverse; "ibt" is its number, or zero if
c     there is none, and "dir" is 1 for the order of the bitorsion
c     list and -1 for the reverse
c
c
      subroutine bitorfind (iat,ibt,dir)
      use bitor
      implicit none
      integer i,k
      integer ibt,dir
      integer iat(5)
      logical fwd,rev
c
c
c     compare the atoms with each bitorsion in both directions
c
      ibt = 0
      dir = 0
      do i = 1, nbitor
         fwd = .true.
         rev = .true.
         do k = 1, 5
            if (ibitor(k,i) .ne. iat(k))  fwd = .false.
            if (ibitor(6-k,i) .ne. iat(k))  rev = .false.
         end do
         if (fwd .or. rev) then
            ibt = i
            dir = 1
            if (.not. fwd)  dir = -1
            return
         end if
      end do
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine ttsum  --  fingerprint of a tortor grid  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "ttsum" finds the sum of the values of a torsion-torsion grid
c     and a hash of its angles and values, each rounded to 1.0d-6,
c     so that a change to any grid point changes the hash
c
c
      subroutine ttsum (nx,ny,gx,gy,gf,fsum,hash)
      implicit none
      integer k,nx,ny
      integer hash
      integer*8 h,v,p
      real*8 fsum
      real*8 gx(*)
      real*8 gy(*)
      real*8 gf(*)
c
c
c     accumulate a polynomial hash modulo a large prime
c
      p = 2147483647_8
      h = int(nx,8)*1000_8 + int(ny,8)
      do k = 1, nx
         v = modulo(nint(1.0d6*gx(k),8),p)
         h = modulo(h*1000003_8+v,p)
      end do
      do k = 1, ny
         v = modulo(nint(1.0d6*gy(k),8),p)
         h = modulo(h*1000003_8+v,p)
      end do
      fsum = 0.0d0
      do k = 1, nx*ny
         fsum = fsum + gf(k)
         v = modulo(nint(1.0d6*gf(k),8),p)
         h = modulo(h*1000003_8+v,p)
      end do
      hash = int(h)
      return
      end
c
c
c     #######################################################
c     ##                                                   ##
c     ##  subroutine ttkey  --  keys of five atom classes  ##
c     ##                                                   ##
c     #######################################################
c
c
c     "ttkey" forms the key of five atom classes in the order given
c     and in reverse order, as used for torsion-torsion parameters
c
c
      subroutine ttkey (ia,pt1,pt2)
      implicit none
      integer ia(5)
      integer size
      character*4 pa,pb,pc,pd,pe
      character*20 pt1,pt2
c
c
c     form the forward and reverse keys of the five numbers
c
      size = 4
      call numeral (ia(1),pa,size)
      call numeral (ia(2),pb,size)
      call numeral (ia(3),pc,size)
      call numeral (ia(4),pd,size)
      call numeral (ia(5),pe,size)
      pt1 = pa//pb//pc//pd//pe
      pt2 = pe//pd//pc//pb//pa
      return
      end
