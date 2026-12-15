c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ###########################################################
c     ##                                                       ##
c     ##  subroutine pyrgeom  --  site frame and pyramidality  ##
c     ##                                                       ##
c     ###########################################################
c
c
c     "pyrgeom" finds the site frame and the pyramidality u at a
c     pyramid multipole site, and optionally their derivatives with
c     respect to the coordinates of the triple atoms (slots 1-3) and
c     the center atom (slot 4); "mode" is 0 for the frame and u only,
c     1 to add the derivatives of u, and 2 to also add those of the
c     frame axes
c
c     plane frame: z is the unit normal (r2-r1) x (r3-r1) of the
c     triple, x is the center to triple atom 1 vector projected into
c     the plane and normalized, and y = z x x; the columns of "a" are
c     the local x-, y- and z-axes in the global frame
c
c     bond frame, at neighbor sites flagged in "pyrbnd": z is the unit
c     vector from the site (triple atom 1) to the center, y is the
c     plane frame y, and x = y x z, the normalized plane normal less
c     its component along z; this is the plane frame turned about y
c
c     pyramidality: u = q/qref (plus the testing offset), with q the
c     measure V, H or A of the site from "pyrqval", computed from the
c     unit vectors from the center to the triple atoms
c
c     dadr(p,k,q,s) is the derivative of a(p,k) with respect to
c     coordinate q of the atom in slot s, and dudr(q,s) that of u
c
c
      subroutine pyrgeom (i,a,u,mode,dadr,dudr)
      use atoms
      use pyramid
      implicit none
      integer i,k,l,s,q
      integer mode
      integer iat(4)
      real*8 u,qv,dst,nn,xn
      real*8 wn,dotw
      real*8 dotzw,dotz,dotx
      real*8 a(3,3)
      real*8 dadr(3,3,3,4)
      real*8 dudr(3,4)
      real*8 r(3,4)
      real*8 b(3),c(3),w(3)
      real*8 nv(3),xt(3)
      real*8 xa(3),ya(3),za(3)
      real*8 dl(3),e(3,3)
      real*8 g(3,3)
      real*8 db(3),dc(3),dw(3)
      real*8 dn(3),dz(3)
      real*8 dxt(3),dx(3),dy(3)
      real*8 wh(3),zb(3)
      real*8 dzb(3),dxb(3)
c
c
c     get the coordinates of the triple and center atoms
c
      do s = 1, 3
         iat(s) = pyrtri(s,i)
      end do
      iat(4) = pyrcen(i)
      do s = 1, 4
         r(1,s) = x(iat(s))
         r(2,s) = y(iat(s))
         r(3,s) = z(iat(s))
      end do
c
c     z-axis is the unit normal to the plane of the triple
c
      do q = 1, 3
         b(q) = r(q,2) - r(q,1)
         c(q) = r(q,3) - r(q,1)
         w(q) = r(q,1) - r(q,4)
      end do
      nv(1) = b(2)*c(3) - b(3)*c(2)
      nv(2) = b(3)*c(1) - b(1)*c(3)
      nv(3) = b(1)*c(2) - b(2)*c(1)
      nn = sqrt(nv(1)**2 + nv(2)**2 + nv(3)**2)
      do q = 1, 3
         za(q) = nv(q) / nn
      end do
c
c     x-axis is the center to atom 1 vector projected into the plane
c
      dotzw = za(1)*w(1) + za(2)*w(2) + za(3)*w(3)
      do q = 1, 3
         xt(q) = w(q) - dotzw*za(q)
      end do
      xn = sqrt(xt(1)**2 + xt(2)**2 + xt(3)**2)
      do q = 1, 3
         xa(q) = xt(q) / xn
      end do
      ya(1) = za(2)*xa(3) - za(3)*xa(2)
      ya(2) = za(3)*xa(1) - za(1)*xa(3)
      ya(3) = za(1)*xa(2) - za(2)*xa(1)
      do q = 1, 3
         a(q,1) = xa(q)
         a(q,2) = ya(q)
         a(q,3) = za(q)
      end do
c
c     bond frame keeps y and turns x and z about it onto the bond
c
      if (pyrbnd(i)) then
         wn = sqrt(w(1)**2 + w(2)**2 + w(3)**2)
         do q = 1, 3
            wh(q) = w(q) / wn
            zb(q) = -wh(q)
         end do
         a(1,1) = ya(2)*zb(3) - ya(3)*zb(2)
         a(2,1) = ya(3)*zb(1) - ya(1)*zb(3)
         a(3,1) = ya(1)*zb(2) - ya(2)*zb(1)
         do q = 1, 3
            a(q,3) = zb(q)
         end do
      end if
c
c     pyramidality from unit vectors from the center atom
c
      call pyrunit (i,e,dl)
      call pyrqval (pyrmeas(i),e,qv,g,mode.ge.1,dst)
      u = qv/pyrqref(i) + pyrudel(i)
      if (mode .lt. 1)  return
c
c     derivative of u; dq/dr_k = (1 - e_k e_k) (dq/de_k) / |d_k|
c
      do q = 1, 3
         dudr(q,4) = 0.0d0
      end do
      do k = 1, 3
         dotx = e(1,k)*g(1,k) + e(2,k)*g(2,k) + e(3,k)*g(3,k)
         do q = 1, 3
            dudr(q,k) = (g(q,k)-dotx*e(q,k)) / (dl(k)*pyrqref(i))
            dudr(q,4) = dudr(q,4) - dudr(q,k)
         end do
      end do
      if (mode .lt. 2)  return
c
c     derivatives of the frame axes for a unit displacement of
c     coordinate q of the atom in slot s
c
      do s = 1, 4
         do q = 1, 3
            do l = 1, 3
               db(l) = 0.0d0
               dc(l) = 0.0d0
               dw(l) = 0.0d0
            end do
            if (s .eq. 1) then
               db(q) = -1.0d0
               dc(q) = -1.0d0
               dw(q) = 1.0d0
            else if (s .eq. 2) then
               db(q) = 1.0d0
            else if (s .eq. 3) then
               dc(q) = 1.0d0
            else
               dw(q) = -1.0d0
            end if
            dn(1) = db(2)*c(3) - db(3)*c(2) + b(2)*dc(3) - b(3)*dc(2)
            dn(2) = db(3)*c(1) - db(1)*c(3) + b(3)*dc(1) - b(1)*dc(3)
            dn(3) = db(1)*c(2) - db(2)*c(1) + b(1)*dc(2) - b(2)*dc(1)
            dotz = za(1)*dn(1) + za(2)*dn(2) + za(3)*dn(3)
            do l = 1, 3
               dz(l) = (dn(l)-dotz*za(l)) / nn
            end do
            dotz = za(1)*dw(1) + za(2)*dw(2) + za(3)*dw(3)
            dotx = dz(1)*w(1) + dz(2)*w(2) + dz(3)*w(3)
            do l = 1, 3
               dxt(l) = dw(l) - dotz*za(l) - dotzw*dz(l) - dotx*za(l)
            end do
            dotx = xa(1)*dxt(1) + xa(2)*dxt(2) + xa(3)*dxt(3)
            do l = 1, 3
               dx(l) = (dxt(l)-dotx*xa(l)) / xn
            end do
            dy(1) = dz(2)*xa(3) - dz(3)*xa(2)
     &                 + za(2)*dx(3) - za(3)*dx(2)
            dy(2) = dz(3)*xa(1) - dz(1)*xa(3)
     &                 + za(3)*dx(1) - za(1)*dx(3)
            dy(3) = dz(1)*xa(2) - dz(2)*xa(1)
     &                 + za(1)*dx(2) - za(2)*dx(1)
            do l = 1, 3
               dadr(l,1,q,s) = dx(l)
               dadr(l,2,q,s) = dy(l)
               dadr(l,3,q,s) = dz(l)
            end do
c
c     bond frame derivatives of z = -w/|w| and x = y x z
c
            if (pyrbnd(i)) then
               dotw = wh(1)*dw(1) + wh(2)*dw(2) + wh(3)*dw(3)
               do l = 1, 3
                  dzb(l) = -(dw(l)-dotw*wh(l)) / wn
               end do
               dxb(1) = dy(2)*zb(3) - dy(3)*zb(2)
     &                     + ya(2)*dzb(3) - ya(3)*dzb(2)
               dxb(2) = dy(3)*zb(1) - dy(1)*zb(3)
     &                     + ya(3)*dzb(1) - ya(1)*dzb(3)
               dxb(3) = dy(1)*zb(2) - dy(2)*zb(1)
     &                     + ya(1)*dzb(2) - ya(2)*dzb(1)
               do l = 1, 3
                  dadr(l,1,q,s) = dxb(l)
                  dadr(l,3,q,s) = dzb(l)
               end do
            end if
         end do
      end do
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine pyrunit  --  unit vectors from a site center  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "pyrunit" finds the unit vectors e(:,k) from the center atom of
c     a pyramid site to its triple atoms, and their lengths dl(k)
c
c
      subroutine pyrunit (i,e,dl)
      use atoms
      use pyramid
      implicit none
      integer i,k,q,ia,ic
      real*8 e(3,3),dl(3)
c
c
c     vectors from the center to each triple atom, then normalize
c
      ic = pyrcen(i)
      do k = 1, 3
         ia = pyrtri(k,i)
         e(1,k) = x(ia) - x(ic)
         e(2,k) = y(ia) - y(ic)
         e(3,k) = z(ia) - z(ic)
         dl(k) = sqrt(e(1,k)**2 + e(2,k)**2 + e(3,k)**2)
         do q = 1, 3
            e(q,k) = e(q,k) / dl(k)
         end do
      end do
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine pyrchk  --  check pyramid measures are defined  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "pyrchk" stops if the measure of any pyramid site is undefined
c     or about to jump at the current coordinates; it runs serially
c     at setup and from "rotpole" before each multipole rotation, as
c     "pyrgeom" itself is also called inside threaded loops
c
c
      subroutine pyrchk
      use iounit
      use pyramid
      implicit none
      integer i,ii
      real*8 qv,dst
      real*8 e(3,3),g(3,3)
      real*8 dl(3)
c
c
c     the volume measure is defined for every triple, and each
c     neighbor site shares the triple of its center
c
      do ii = 1, npyr
         i = ipyr(ii)
         if (pyrmeas(i).eq.'V' .or. pyrcen(i).ne.i)  cycle
         call pyrunit (i,e,dl)
         call pyrqval (pyrmeas(i),e,qv,g,.false.,dst)
         if (dst .lt. 1.0d-3) then
            write (iout,10)  i,pyrmeas(i)
   10       format (/,' PYRCHK  --  Pyramid Site',i8,' Has a',
     &                 ' Degenerate Triple for Measure ',a1)
            call fatal
         end if
      end do
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine pyrqval  --  pyramidality measure of a triple  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "pyrqval" finds the pyramidality measure q of the unit vectors
c     e(:,k) from a center to its three triple atoms, and if "dog" is
c     set its derivatives g(:,k) with respect to each unit vector
c     taken as free; "meas" is V, H or A as in the pyramid module,
c     and "dst" measures the distance from the triples where q is
c     undefined or jumps, which it reaches at zero
c
c     with cr_k = e_j x e_l for (j,l) the cyclic successors of k:
c
c     V:  q = V = e1.(e2 x e3),  g_k = cr_k
c     H:  N = cr_1 + cr_2 + cr_3,  q = V/|N|,
c         g_k = cr_k/|N| - V ((e_j-e_l) x N)/|N|**3
c     A:  D = 1 + e1.e2 + e2.e3 + e3.e1,  q = (2/3) atan2(V,-D),
c         g_k = (2/3) (V (e_j+e_l) - D cr_k) / (V**2+D**2)
c
c     V is defined everywhere, and dst is one; H is undefined where
c     two bonds are parallel, and dst is |N|; A jumps between +120
c     and -120 degrees at a planar triple with all bonds within a
c     half-plane, where V = 0 and D > 0, and is undefined where also
c     D = 0, at a planar triple with two bonds antiparallel, so dst
c     is |V| for D >= 0 and sqrt(V**2+D**2) for D < 0, continuous at
c     D = 0 and zero exactly on those triples
c
c
      subroutine pyrqval (meas,e,q,g,dog,dst)
      implicit none
      integer j,k,l,p
      real*8 q,dst,v,d,f
      real*8 e(3,3)
      real*8 g(3,3)
      real*8 cr(3,3)
      real*8 nv(3),t(3)
      logical dog
      character*1 meas
c
c
c     cross products of the unit vector pairs and triple product
c
      do k = 1, 3
         j = mod(k,3) + 1
         l = mod(k+1,3) + 1
         cr(1,k) = e(2,j)*e(3,l) - e(3,j)*e(2,l)
         cr(2,k) = e(3,j)*e(1,l) - e(1,j)*e(3,l)
         cr(3,k) = e(1,j)*e(2,l) - e(2,j)*e(1,l)
      end do
      v = e(1,1)*cr(1,1) + e(2,1)*cr(2,1) + e(3,1)*cr(3,1)
c
c     volume measure is the triple product itself
c
      if (meas .eq. 'V') then
         q = v
         dst = 1.0d0
         if (dog) then
            do k = 1, 3
               do p = 1, 3
                  g(p,k) = cr(p,k)
               end do
            end do
         end if
c
c     height measure from the normal to the plane of the tips
c
      else if (meas .eq. 'H') then
         do p = 1, 3
            nv(p) = cr(p,1) + cr(p,2) + cr(p,3)
         end do
         dst = sqrt(nv(1)**2 + nv(2)**2 + nv(3)**2)
         q = v / dst
         if (dog) then
            f = v / dst**3
            do k = 1, 3
               j = mod(k,3) + 1
               l = mod(k+1,3) + 1
               do p = 1, 3
                  t(p) = e(p,j) - e(p,l)
               end do
               g(1,k) = cr(1,k)/dst - f*(t(2)*nv(3)-t(3)*nv(2))
               g(2,k) = cr(2,k)/dst - f*(t(3)*nv(1)-t(1)*nv(3))
               g(3,k) = cr(3,k)/dst - f*(t(1)*nv(2)-t(2)*nv(1))
            end do
         end if
c
c     angle measure as the mean of the three improper torsions
c
      else
         d = 1.0d0
         do p = 1, 3
            d = d + e(p,1)*e(p,2) + e(p,2)*e(p,3) + e(p,3)*e(p,1)
         end do
         if (d .ge. 0.0d0) then
            dst = abs(v)
         else
            dst = sqrt(v*v + d*d)
         end if
         q = (2.0d0/3.0d0) * atan2(v,-d)
         if (dog) then
            f = (2.0d0/3.0d0) / (v*v + d*d)
            do k = 1, 3
               j = mod(k,3) + 1
               l = mod(k+1,3) + 1
               do p = 1, 3
                  g(p,k) = f * (v*(e(p,j)+e(p,l)) - d*cr(p,k))
               end do
            end do
         end if
      end if
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine pyrsite  --  pyramid multipoles to global frame  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "pyrsite" builds the local multipole M(u) = E + u*O + (1-u**2)*C
c     at a pyramid site from the parameter values at u = 1, rotates it
c     to the global frame, and stores the global frame derivative of
c     the multipole with respect to u
c
c     variables and parameters:
c
c     i        atom number of the pyramid site
c     a        rotation matrix of the site frame from "pyrgeom"
c     u        pyramidality of the site from "pyrgeom"
c     inpole   local frame multipoles with values at u = 1
c     sc       scale factor for the even correction C
c     outpole  global frame multipoles at the current u
c     dmpole   global frame derivative of the multipoles with u
c
c
      subroutine pyrsite (i,a,u,inpole,sc,outpole,dmpole)
      use mpole
      use pyramid
      implicit none
      integer i,j
      real*8 u,sc
      real*8 a(3,3)
      real*8 tp(maxpole,1)
      real*8 dp(maxpole,1)
      real*8 op(maxpole,1)
      real*8 inpole(maxpole,*)
      real*8 outpole(maxpole,*)
      real*8 dmpole(maxpole,*)
      logical planar
c
c
c     odd components scale with u, even ones do not; they are dz,
c     Qxz and Qyz in the plane frame, and dx, Qxy and Qxz in the bond
c     frame
c
      do j = 1, maxpole
         tp(j,1) = inpole(j,i) + (1.0d0-u*u)*sc*pyrc(j,i)
         dp(j,1) = -2.0d0 * u * sc * pyrc(j,i)
      end do
      if (pyrbnd(i)) then
         tp(2,1) = u * inpole(2,i)
         tp(6,1) = u * inpole(6,i)
         tp(7,1) = u * inpole(7,i)
         tp(8,1) = u * inpole(8,i)
         tp(11,1) = u * inpole(11,i)
         dp(2,1) = inpole(2,i)
         dp(6,1) = inpole(6,i)
         dp(7,1) = inpole(7,i)
         dp(8,1) = inpole(8,i)
         dp(11,1) = inpole(11,i)
      else
         tp(4,1) = u * inpole(4,i)
         tp(7,1) = u * inpole(7,i)
         tp(10,1) = u * inpole(10,i)
         tp(11,1) = u * inpole(11,i)
         tp(12,1) = u * inpole(12,i)
         dp(4,1) = inpole(4,i)
         dp(7,1) = inpole(7,i)
         dp(10,1) = inpole(10,i)
         dp(11,1) = inpole(11,i)
         dp(12,1) = inpole(12,i)
      end if
c
c     rotate the multipoles and their u derivative to global frame
c
      planar = .false.
      call rotsite (1,a,planar,tp,op)
      do j = 1, maxpole
         outpole(j,i) = op(j,1)
      end do
      call rotsite (1,a,planar,dp,op)
      do j = 1, maxpole
         dmpole(j,i) = op(j,1)
      end do
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine pyrtorq  --  torque to forces at pyramid site  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "pyrtorq" converts the torque on the multipole at a pyramid
c     site into forces on its frame atoms; a rotation of the site
c     frame is dtheta = (x x dx + y x dy + z x dz)/2, and the energy
c     changes by -trq.dtheta; output and conventions are as for the
c     other frame types in "torque"
c
c
      subroutine pyrtorq (i,trq,frcx,frcy,frcz,de)
      use atoms
      use mpole
      use pyramid
      implicit none
      integer i,j,k,s,q
      integer iz,ix,iy
      integer sz,sx,sy
      real*8 u,dot
      real*8 a(3,3)
      real*8 dadr(3,3,3,4)
      real*8 dudr(3,4)
      real*8 dth(3)
      real*8 g(3,4)
      real*8 trq(3),frcx(3)
      real*8 frcy(3),frcz(3)
      real*8 de(3,*)
c
c
c     gradient of the energy for displacement of each frame atom
c
      call pyrgeom (i,a,u,2,dadr,dudr)
      do s = 1, 4
         do q = 1, 3
            do j = 1, 3
               dth(j) = 0.0d0
            end do
            do k = 1, 3
               dth(1) = dth(1) + a(2,k)*dadr(3,k,q,s)
     &                     - a(3,k)*dadr(2,k,q,s)
               dth(2) = dth(2) + a(3,k)*dadr(1,k,q,s)
     &                     - a(1,k)*dadr(3,k,q,s)
               dth(3) = dth(3) + a(1,k)*dadr(2,k,q,s)
     &                     - a(2,k)*dadr(1,k,q,s)
            end do
            dot = trq(1)*dth(1) + trq(2)*dth(2) + trq(3)*dth(3)
            g(q,s) = -0.5d0 * dot
         end do
      end do
c
c     slots of the z-, x- and y-axis atoms of the site
c
      iz = zaxis(i)
      ix = xaxis(i)
      iy = abs(yaxis(i))
      if (pyrcen(i) .eq. i) then
         sz = 1
      else
         sz = 4
      end if
      sx = 2
      sy = 3
      do j = 1, 3
         frcz(j) = g(j,sz)
         frcx(j) = g(j,sx)
         frcy(j) = g(j,sy)
      end do
c
c     increment the gradient of the frame atoms and the site
c
      do j = 1, 3
         de(j,iz) = de(j,iz) + frcz(j)
         de(j,ix) = de(j,ix) + frcx(j)
         de(j,iy) = de(j,iy) + frcy(j)
         de(j,i) = de(j,i) - frcz(j) - frcx(j) - frcy(j)
      end do
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine dpyradd  --  pyramidality chain rule gradient  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "dpyradd" takes the derivative of an energy with respect to the
c     pyramidality u of each pyramid site, and adds the chain rule
c     terms through u to the given gradient and virial; with the
c     testing flag "pyrsave" set, the derivatives are also summed
c     into "pyrdedu"
c
c
      subroutine dpyradd (dedu,de,vir)
      use pyramid
      implicit none
      real*8 dedu(*)
      real*8 de(3,*)
      real*8 vir(3,3)
c
c
      call dpyrsum (dedu,de,vir,pyrsave)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine dpyraddl  --  pyramidality chain rule, lambda  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "dpyraddl" is "dpyradd" for the lambda derivative of an energy,
c     whose chain rule terms go to the lambda derivatives of the
c     gradient and virial and are never summed into "pyrdedu"
c
c
      subroutine dpyraddl (dedu,de,vir)
      implicit none
      real*8 dedu(*)
      real*8 de(3,*)
      real*8 vir(3,3)
c
c
      call dpyrsum (dedu,de,vir,.false.)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine dpyrsum  --  apply the pyramidality chain rule  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "dpyrsum" adds dedu(i) times the derivative of u at each site
c     to the gradient of its triple and center atoms, and the matching
c     virial relative to the site; "dosave" also sums the derivatives
c     into the testing array "pyrdedu"
c
c
      subroutine dpyrsum (dedu,de,vir,dosave)
      use atoms
      use pyramid
      implicit none
      integer i,ii,j,s
      integer iat(4)
      real*8 u,xr,yr,zr
      real*8 frcx,frcy,frcz
      real*8 vxx,vyy,vzz
      real*8 vxy,vxz,vyz
      real*8 a(3,3)
      real*8 dadr(3,3,3,4)
      real*8 dudr(3,4)
      real*8 dedu(*)
      real*8 de(3,*)
      real*8 vir(3,3)
      logical dosave
c
c
c     chain rule terms for the pyramidality of each site
c
      do ii = 1, npyr
         i = ipyr(ii)
         if (dedu(i) .eq. 0.0d0)  goto 10
         if (dosave)  pyrdedu(i) = pyrdedu(i) + dedu(i)
         call pyrgeom (i,a,u,1,dadr,dudr)
         do s = 1, 3
            iat(s) = pyrtri(s,i)
         end do
         iat(4) = pyrcen(i)
         do s = 1, 4
            j = iat(s)
            frcx = dedu(i) * dudr(1,s)
            frcy = dedu(i) * dudr(2,s)
            frcz = dedu(i) * dudr(3,s)
            de(1,j) = de(1,j) + frcx
            de(2,j) = de(2,j) + frcy
            de(3,j) = de(3,j) + frcz
            xr = x(j) - x(i)
            yr = y(j) - y(i)
            zr = z(j) - z(i)
            vxx = xr * frcx
            vxy = 0.5d0 * (yr*frcx+xr*frcy)
            vxz = 0.5d0 * (zr*frcx+xr*frcz)
            vyy = yr * frcy
            vyz = 0.5d0 * (zr*frcy+yr*frcz)
            vzz = zr * frcz
            vir(1,1) = vir(1,1) + vxx
            vir(2,1) = vir(2,1) + vxy
            vir(3,1) = vir(3,1) + vxz
            vir(1,2) = vir(1,2) + vxy
            vir(2,2) = vir(2,2) + vyy
            vir(3,2) = vir(3,2) + vyz
            vir(1,3) = vir(1,3) + vxz
            vir(2,3) = vir(2,3) + vyz
            vir(3,3) = vir(3,3) + vzz
         end do
   10    continue
      end do
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  function pyrdot  --  contract potential derivs with dM/du  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "pyrdot" contracts a set of Cartesian potential derivatives in
c     the "cphi" order (potential, gradient, xx, yy, zz, xy, xz, yz)
c     with a global frame multipole derivative in the 13-component
c     multipole order, giving the derivative of the energy
c
c
      function pyrdot (phi,dm)
      implicit none
      real*8 pyrdot
      real*8 phi(10)
      real*8 dm(13)
c
c
      pyrdot = phi(1)*dm(1) + phi(2)*dm(2) + phi(3)*dm(3)
     &            + phi(4)*dm(4) + phi(5)*dm(5) + phi(6)*dm(9)
     &            + phi(7)*dm(13) + 2.0d0*(phi(8)*dm(6)
     &            + phi(9)*dm(7) + phi(10)*dm(10))
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  function pyrpe  --  pair energy of a multipole derivative  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "pyrpe" finds the multipole pair energy expression with the
c     moments of the first site replaced by a charge-free derivative
c     multipole "pm", interacting with the multipoles "pk" of a second
c     site at separation (xr,yr,zr) from the first
c
c     variables and parameters:
c
c     pm       global derivative multipole at the first site
c     pk       global multipoles at the second site
c     ck       charge, or core charge with charge penetration, of pk
c     vk       zero, or valence charge with charge penetration, of pk
c     rr3c     scaled 1/r**3 for the pm dipole with charge ck
c     rr5c     scaled 3/r**5 for the pm quadrupole with charge ck
c     rr3-rr9  scaled reciprocal distances for all other terms
c
c
      function pyrpe (xr,yr,zr,pm,pk,ck,vk,rr3c,rr5c,rr3,rr5,rr7,rr9)
      implicit none
      real*8 pyrpe
      real*8 xr,yr,zr
      real*8 ck,vk
      real*8 rr3c,rr5c
      real*8 rr3,rr5,rr7,rr9
      real*8 pdr,pqx,pqy,pqz,pqr
      real*8 dkr,qkx,qky,qkz,qkr
      real*8 pdk,pqk,pdqk,dkqp,pqqk
      real*8 pm(13),pk(13)
c
c
c     intermediates involving moments and separation distance
c
      pdr = pm(2)*xr + pm(3)*yr + pm(4)*zr
      pqx = pm(5)*xr + pm(6)*yr + pm(7)*zr
      pqy = pm(6)*xr + pm(9)*yr + pm(10)*zr
      pqz = pm(7)*xr + pm(10)*yr + pm(13)*zr
      pqr = pqx*xr + pqy*yr + pqz*zr
      dkr = pk(2)*xr + pk(3)*yr + pk(4)*zr
      qkx = pk(5)*xr + pk(6)*yr + pk(7)*zr
      qky = pk(6)*xr + pk(9)*yr + pk(10)*zr
      qkz = pk(7)*xr + pk(10)*yr + pk(13)*zr
      qkr = qkx*xr + qky*yr + qkz*zr
      pdk = pm(2)*pk(2) + pm(3)*pk(3) + pm(4)*pk(4)
      pqk = pqx*qkx + pqy*qky + pqz*qkz
      pdqk = pm(2)*qkx + pm(3)*qky + pm(4)*qkz
      dkqp = pk(2)*pqx + pk(3)*pqy + pk(4)*pqz
      pqqk = 2.0d0*(pm(6)*pk(6)+pm(7)*pk(7)+pm(10)*pk(10))
     &          + pm(5)*pk(5) + pm(9)*pk(9) + pm(13)*pk(13)
c
c     pair energy with no charge on the first site
c
      pyrpe = ck*(pdr*rr3c+pqr*rr5c) + (vk*pdr+pdk)*rr3
     &           + (vk*pqr-pdr*dkr+2.0d0*(dkqp-pdqk+pqqk))*rr5
     &           + (pdr*qkr-dkr*pqr-4.0d0*pqk)*rr7 + pqr*qkr*rr9
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine pyrpair  --  pyramidality derivative of a pair  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "pyrpair" adds the derivative of a multipole pair energy with
c     respect to the pyramidality of either site, from the global
c     multipole derivatives in "dm", to "dedu"; the scaled reciprocal
c     distances are those the calling routine used for the energy
c
c     variables and parameters:
c
c     i,k      atom numbers of the two sites, separation x(k)-x(i)
c     fs       overall scale factor (group and self-image)
c     pmi,pmk  global multipoles of the two sites
c     dm       global multipole derivatives with pyramidality
c     ci,ck    charges, or core charges with charge penetration
c     vi,vk    zero, or valence charges with charge penetration
c     rr3i     scaled 1/r**3 for the dipole of i with charge ck
c     rr5i     scaled 3/r**5 for the quadrupole of i with charge ck
c     rr3k     scaled 1/r**3 for the dipole of k with charge ci
c     rr5k     scaled 3/r**5 for the quadrupole of k with charge ci
c     rr3-rr9  scaled reciprocal distances for all other terms
c
c
      subroutine pyrpair (i,k,xr,yr,zr,fs,pmi,pmk,dm,ci,ck,vi,vk,
     &                    rr3i,rr5i,rr3k,rr5k,rr3,rr5,rr7,rr9,dedu)
      implicit none
      integer i,k
      real*8 xr,yr,zr,fs
      real*8 ci,ck,vi,vk
      real*8 rr3i,rr5i
      real*8 rr3k,rr5k
      real*8 rr3,rr5,rr7,rr9
      real*8 pei,pek
      real*8 pmi(13),pmk(13)
      real*8 dm(13,*)
      real*8 dedu(*)
c
c
c     derivative multipole at one site with the other's multipoles
c
      call pyrpe2 (i,k,xr,yr,zr,pmi,pmk,dm,ci,ck,vi,vk,rr3i,rr5i,
     &             rr3k,rr5k,rr3,rr5,rr7,rr9,pei,pek)
      dedu(i) = dedu(i) + fs*pei
      dedu(k) = dedu(k) + fs*pek
      return
      end
c
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine dpyrfld  --  pyramidality chain rule from field  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "dpyrfld" takes the potential gradient "ufld" and the second
c     derivatives "dufld" (in the order xx, 2xy, yy, 2xz, 2yz, zz)
c     used for the induced dipole torques, and adds the chain rule
c     terms through the pyramidality to the gradient and virial
c
c
      subroutine dpyrfld (ufld,dufld,de,vir)
      use atoms
      use pyramid
      implicit none
      integer i,ii
      real*8 pyrdot
      real*8 phi(10)
      real*8 ufld(3,*)
      real*8 dufld(6,*)
      real*8 de(3,*)
      real*8 vir(3,3)
      real*8, allocatable :: dedu(:)
      external pyrdot
c
c
c     contract the field terms with the multipole derivatives
c
      allocate (dedu(n))
      do i = 1, n
         dedu(i) = 0.0d0
      end do
      do ii = 1, npyr
         i = ipyr(ii)
         phi(1) = 0.0d0
         phi(2) = ufld(1,i)
         phi(3) = ufld(2,i)
         phi(4) = ufld(3,i)
         phi(5) = dufld(1,i)
         phi(6) = dufld(3,i)
         phi(7) = dufld(6,i)
         phi(8) = 0.5d0 * dufld(2,i)
         phi(9) = 0.5d0 * dufld(4,i)
         phi(10) = 0.5d0 * dufld(5,i)
         dedu(i) = pyrdot(phi,pyrdm(1,i))
      end do
      call dpyradd (dedu,de,vir)
      deallocate (dedu)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine dpyrphi  --  pyramidality chain rule from phi  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "dpyrphi" takes Cartesian potential derivatives in the "cphi"
c     order at each multipole site, given as the derivative of the
c     energy with respect to the Cartesian multipoles, and adds the
c     chain rule terms through the pyramidality to the gradient and
c     virial; "dm" holds the multipole derivatives with pyramidality
c
c
      subroutine dpyrphi (phi,dm,de,vir)
      use atoms
      use pyramid
      implicit none
      integer i,ii
      real*8 pyrdot
      real*8 phi(10,*)
      real*8 dm(13,*)
      real*8 de(3,*)
      real*8 vir(3,3)
      real*8, allocatable :: dedu(:)
      external pyrdot
c
c
c     contract the potential derivatives with multipole derivatives
c
      allocate (dedu(n))
      do i = 1, n
         dedu(i) = 0.0d0
      end do
      do ii = 1, npyr
         i = ipyr(ii)
         dedu(i) = pyrdot(phi(1,i),dm(1,i))
      end do
      call dpyradd (dedu,de,vir)
      deallocate (dedu)
      return
      end
c
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine pyrpe2  --  raw pyramidality pair derivatives  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "pyrpe2" returns the unscaled derivatives "pei" and "pek" of a
c     multipole pair energy with respect to the pyramidality of the
c     first and second site, zero for sites that are not pyramid
c     sites; arguments are as for "pyrpair"
c
c
      subroutine pyrpe2 (i,k,xr,yr,zr,pmi,pmk,dm,ci,ck,vi,vk,
     &                   rr3i,rr5i,rr3k,rr5k,rr3,rr5,rr7,rr9,pei,pek)
      use pyramid
      implicit none
      integer i,k
      real*8 xr,yr,zr
      real*8 ci,ck,vi,vk
      real*8 rr3i,rr5i
      real*8 rr3k,rr5k
      real*8 rr3,rr5,rr7,rr9
      real*8 pei,pek
      real*8 pyrpe
      real*8 pmi(13),pmk(13)
      real*8 dm(13,*)
      external pyrpe
c
c
c     derivative multipole at one site with the other's multipoles
c
      pei = 0.0d0
      pek = 0.0d0
      if (pyrcen(i) .ne. 0) then
         pei = pyrpe(xr,yr,zr,dm(1,i),pmk,ck,vk,
     &               rr3i,rr5i,rr3,rr5,rr7,rr9)
      end if
      if (pyrcen(k) .ne. 0) then
         pek = pyrpe(-xr,-yr,-zr,dm(1,k),pmi,ci,vi,
     &               rr3k,rr5k,rr3,rr5,rr7,rr9)
      end if
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine dpyradd4  --  lambda scaled pyramidality terms  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "dpyradd4" adds the pyramidality chain rule terms for the
c     lambda derivative routines, where "dedu" and "dldedu" hold the
c     derivative of the energy and of its lambda derivative before
c     the scale "esc" of each site's own group, whose lambda
c     derivative is "desc"; the energy terms go to "de" and "vir",
c     and the lambda derivative terms to "gdl" and "vdl"
c
c
      subroutine dpyradd4 (dedu,dldedu,esc,desc,de,vir,gdl,vdl)
      use atoms
      use dlmda
      use mutant
      use pyramid
      implicit none
      integer i,ii
      real*8 esc(0:2),desc(0:2)
      real*8 dedu(*)
      real*8 dldedu(*)
      real*8 de(3,*)
      real*8 vir(3,3)
      real*8 gdl(3,*)
      real*8 vdl(3,3)
      real*8, allocatable :: g1(:)
      real*8, allocatable :: g2(:)
c
c
c     scale by each site's own group factor and its derivative
c
      allocate (g1(n))
      allocate (g2(n))
      do i = 1, n
         g1(i) = 0.0d0
         g2(i) = 0.0d0
      end do
      do ii = 1, npyr
         i = ipyr(ii)
         g1(i) = esc(mutg(i)) * dedu(i)
         g2(i) = desc(mutg(i))*dedu(i) + esc(mutg(i))*dldedu(i)
      end do
      call dpyradd (g1,de,vir)
      if (use_d2lmda)  call dpyraddl (g2,gdl,vdl)
      deallocate (g1)
      deallocate (g2)
      return
      end
c
c
c     ###############################################################
c     ##                                                           ##
c     ##  subroutine pyrdtsnap  --  save dE/du at a dual topology  ##
c     ##                                                           ##
c     ###############################################################
c
c
c     "pyrdtsnap" copies the testing sum of the derivatives with u
c     into slot k of "pyrdsv", before (k = 1) and after (k = 2) the
c     lambda = 0 state of dual topology polarization, so "pyrdtmix"
c     can weight the two states; it does nothing unless "pyrsave"
c     is set
c
c
      subroutine pyrdtsnap (k)
      use atoms
      use pyramid
      implicit none
      integer i,k
c
c
c     copy the derivatives summed so far
c
      if (.not. use_pyramid)  return
      if (.not. pyrsave)  return
      do i = 1, n
         pyrdsv(i,k) = pyrdedu(i)
      end do
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine pyrdtmix  --  weight dE/du of dual topology  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "pyrdtmix" replaces the unweighted testing sum of derivatives
c     with u from the two dual topology polarization states by the
c     sum weighted as the energy, "weight" times the lambda = 1 state
c     plus one minus "weight" times the lambda = 0 state; it does
c     nothing unless "pyrsave" is set
c
c
      subroutine pyrdtmix (weight)
      use atoms
      use pyramid
      implicit none
      integer i
      real*8 weight
      real*8 d0,d1
c
c
c     weight the contributions of the two states
c
      if (.not. use_pyramid)  return
      if (.not. pyrsave)  return
      do i = 1, n
         d0 = pyrdsv(i,2) - pyrdsv(i,1)
         d1 = pyrdedu(i) - pyrdsv(i,2)
         pyrdedu(i) = pyrdsv(i,1) + weight*d1 + (1.0d0-weight)*d0
      end do
      return
      end
