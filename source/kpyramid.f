c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine kpyramid  --  pyramid multipole site setup  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "kpyramid" reads the "pyramid", "pyramid-even", "pyramid-frame",
c     "pyramid-bond" and "pyramid-plane" keywords and converts the
c     local frames of the matching multipole sites into pyramid site
c     frames
c
c     keywords:
c
c     PYRAMID        [type]  [ref]  [V|H|A]
c     PYRAMID-EVEN   [type]  [DX|DY|DZ|QZZ|QXX-YY|QXY|QYZ]  [amplitude]
c     PYRAMID-FRAME  [BOND|PLANE]
c     PYRAMID-BOND   [type]
c     PYRAMID-PLANE  [type]
c
c     even corrections are for atom types that are pyramid sites;
c     a center is an atom of a "pyramid" type with three neighbors,
c     whose multipole frame is Z-Bisect, 3-Fold or Z-then-X with a
c     y-axis atom and names exactly its three neighbors, which form
c     the triple in the order (z, x, y); a neighbor site is a bonded
c     atom whose Z-Bisect or 3-Fold frame has the center as z-axis
c     atom and the other two neighbors as x- and y-axis atoms, with
c     the triple (itself, x, y); centers use the plane frame, and
c     neighbor sites use the bond frame unless PYRAMID-FRAME PLANE
c     makes the plane frame their default; PYRAMID-BOND and
c     PYRAMID-PLANE set the frame of the neighbor sites of one type;
c     multipole values of all sites are site frame values at u = 1
c
c     the PYRAMID letter selects the pyramidality measure q of the
c     type, V (volume, the default), H (height) or A (angle), defined
c     in the pyramid module, and ref is the value of |q| that gives
c     u = 1, within 0 < V <= 1, 0 < H < 1 or 0 < A < 120 degrees; as
c     multipole values hold at u = 1, ref is |q| at the geometry the
c     multipoles describe; neighbor sites take the measure and ref of
c     their center
c
c     even corrections use keyfile units (e-Bohr, e-Bohr**2), where
c     QZZ adds amp to Qzz and -amp/2 to Qxx and Qyy, QXX-YY adds amp
c     to Qxx and -amp to Qyy, and QXY or QYZ adds amp to both of the
c     off-diagonal pair; plane sites take DX, DY, QZZ, QXX-YY and
c     QXY, and bond sites take DY, DZ, QZZ, QXX-YY and QYZ
c
c     the keywords are read from the parameter file and then from the
c     keyfile, and a later PYRAMID line for a type, PYRAMID-EVEN line
c     for a type and component, PYRAMID-FRAME line, or PYRAMID-BOND
c     or PYRAMID-PLANE line for a type replaces an earlier one; a
c     PYRAMID line replaces both ref and measure, which is V if the
c     letter is omitted, unlike atomic multipoles, where the first
c     definition of a type is kept
c
c     verbose or debug output lists the measure, ref, current q and u
c     of every site, A in degrees, so ref can be read off at a chosen
c     geometry
c
c
      subroutine kpyramid
      use atoms
      use couple
      use inform
      use iounit
      use keys
      use math
      use mpole
      use params
      use potent
      use pyramid
      use repel
      use units
      implicit none
      integer i,j,k,m,ii
      integer it,next,nrec,np
      integer nt,ne,nn,nb
      integer ia,ib,ja,jb
      integer tri(3)
      integer yflip(5)
      integer, allocatable :: ptyp(:)
      integer, allocatable :: etyp(:)
      integer, allocatable :: btyp(:)
      real*8 vr,amp,dterm,qterm
      real*8 tol,big,vmax
      real*8 qv,qr,uv,dst
      real*8 vk(13),ck(13)
      real*8 e(3,3),g(3,3),dl(3)
      real*8, allocatable :: pvr(:)
      real*8, allocatable :: eamp(:)
      logical header,found
      logical axial,yodd,bond
      logical defbnd,isbnd
      logical, allocatable :: bflg(:)
      character*1 meas
      character*1, allocatable :: pmeas(:)
      character*5 fname
      character*8 comp,word
      character*20 need
      character*8, allocatable :: ecomp(:)
      character*20 keyword
      character*240 record
      character*240 string
      data yflip  / 3, 6, 8, 10, 12 /
c
c
c     deallocate any arrays from a previous setup
c
      if (allocated(ipyr))  deallocate (ipyr)
      if (allocated(pyrcen))  deallocate (pyrcen)
      if (allocated(pyrtri))  deallocate (pyrtri)
      if (allocated(pyrsym))  deallocate (pyrsym)
      if (allocated(pyrqref))  deallocate (pyrqref)
      if (allocated(pyrmeas))  deallocate (pyrmeas)
      if (allocated(pyrc))  deallocate (pyrc)
      if (allocated(pyrsc))  deallocate (pyrsc)
      if (allocated(pyrudel))  deallocate (pyrudel)
      if (allocated(pyrdm))  deallocate (pyrdm)
      if (allocated(pyrdmr))  deallocate (pyrdmr)
      if (allocated(pyraxo))  deallocate (pyraxo)
      if (allocated(pyrbnd))  deallocate (pyrbnd)
      if (allocated(pyrdedu))  deallocate (pyrdedu)
      if (allocated(pyrdsv))  deallocate (pyrdsv)
      npyr = 0
      use_pyramid = .false.
      pyrsave = .false.
c
c     read pyramid types, even corrections and site frames from the
c     parameter file and keyfile; a later line for the same type,
c     component or default frame replaces an earlier one
c
      np = 0
      if (allocated(prmline))  np = nprm
      nrec = np + nkey
      allocate (ptyp(max(1,nrec)))
      allocate (pvr(max(1,nrec)))
      allocate (pmeas(max(1,nrec)))
      allocate (etyp(max(1,nrec)))
      allocate (eamp(max(1,nrec)))
      allocate (ecomp(max(1,nrec)))
      allocate (btyp(max(1,nrec)))
      allocate (bflg(max(1,nrec)))
      nt = 0
      ne = 0
      nb = 0
      defbnd = .true.
      need = ' '
      do i = 1, nrec
         next = 1
         if (i .le. np) then
            record = prmline(i)
         else
            record = keyline(i-np)
         end if
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:8) .eq. 'PYRAMID ') then
            it = 0
            vr = 0.0d0
            string = ' '
            call gettext (record,string,next)
            if (scan(string,',/') .eq. 0)
     &         read (string,*,err=10,end=10)  it
            string = ' '
            call gettext (record,string,next)
            if (scan(string,',/') .eq. 0)
     &         read (string,*,err=10,end=10)  vr
   10       continue
            word = ' '
            call gettext (record,word,next)
            call upcase (word)
            meas = word(1:1)
            if (word .eq. ' ')  meas = 'V'
            string = ' '
            call gettext (record,string,next)
            if (it.le.0 .or. vr.eq.0.0d0) then
               write (iout,20)  record(1:60)
   20          format (/,' KPYRAMID  --  PYRAMID Needs an Atom Type',
     &                    ' and a Reference Value :  ',a)
               call fatal
            end if
            if (word(2:2).ne.' ' .or. (meas.ne.'V' .and. meas.ne.'H'
     &             .and. meas.ne.'A')) then
               write (iout,21)  record(1:60)
   21          format (/,' KPYRAMID  --  PYRAMID Measure Must Be',
     &                    ' V, H or A :  ',a)
               call fatal
            end if
            if (string .ne. ' ') then
               write (iout,22)  record(1:60)
   22          format (/,' KPYRAMID  --  PYRAMID Has Text after',
     &                    ' the Measure :  ',a)
               call fatal
            end if
            vmax = 1.0d0
            if (meas .eq. 'A')  vmax = 120.0d0
            if (vr.le.0.0d0 .or. vr.gt.vmax .or. (vr.eq.vmax
     &             .and. meas.ne.'V')) then
               write (iout,23)  record(1:60)
   23          format (/,' KPYRAMID  --  PYRAMID Reference Outside',
     &                    ' 0 < V <= 1, 0 < H < 1 or',
     &                 /,' 0 < A < 120 :  ',a)
               call fatal
            end if
            if (meas .eq. 'A')  vr = vr / radian
            found = .false.
            do j = 1, nt
               if (ptyp(j) .eq. it) then
                  pvr(j) = vr
                  pmeas(j) = meas
                  found = .true.
               end if
            end do
            if (.not. found) then
               nt = nt + 1
               ptyp(nt) = it
               pvr(nt) = vr
               pmeas(nt) = meas
            end if
         else if (keyword(1:13) .eq. 'PYRAMID-EVEN ') then
            if (need .eq. ' ')  need = keyword
            it = 0
            comp = ' '
            amp = 0.0d0
            read (string,*,err=30,end=30)  it,comp,amp
   30       continue
            call upcase (comp)
            if (it.le.0 .or. (comp.ne.'DX' .and. comp.ne.'DY'
     &             .and. comp.ne.'DZ' .and. comp.ne.'QZZ'
     &             .and. comp.ne.'QXX-YY' .and. comp.ne.'QXY'
     &             .and. comp.ne.'QYZ')) then
               write (iout,40)  record(1:60)
   40          format (/,' KPYRAMID  --  PYRAMID-EVEN Needs a Type',
     &                    ' and DX, DY, DZ, QZZ, QXX-YY,',
     &                 /,' QXY or QYZ :  ',a)
               call fatal
            end if
            found = .false.
            do j = 1, ne
               if (etyp(j).eq.it .and. ecomp(j).eq.comp) then
                  eamp(j) = amp
                  found = .true.
               end if
            end do
            if (.not. found) then
               ne = ne + 1
               etyp(ne) = it
               ecomp(ne) = comp
               eamp(ne) = amp
            end if
         else if (keyword(1:14) .eq. 'PYRAMID-FRAME ') then
            if (need .eq. ' ')  need = keyword
            word = ' '
            call gettext (record,word,next)
            call upcase (word)
            if (word .eq. 'BOND') then
               defbnd = .true.
            else if (word .eq. 'PLANE') then
               defbnd = .false.
            else
               write (iout,41)  record(1:60)
   41          format (/,' KPYRAMID  --  PYRAMID-FRAME Needs BOND',
     &                    ' or PLANE :  ',a)
               call fatal
            end if
         else if (keyword(1:13).eq.'PYRAMID-BOND ' .or.
     &            keyword(1:14).eq.'PYRAMID-PLANE ') then
            if (need .eq. ' ')  need = keyword
            it = 0
            read (string,*,err=42,end=42)  it
   42       continue
            if (it .le. 0) then
               write (iout,44)  trim(keyword),record(1:60)
   44          format (/,' KPYRAMID  --  ',a,' Needs an Atom',
     &                    ' Type :  ',a)
               call fatal
            end if
            isbnd = (keyword(1:13) .eq. 'PYRAMID-BOND ')
            found = .false.
            do j = 1, nb
               if (btyp(j) .eq. it) then
                  bflg(j) = isbnd
                  found = .true.
               end if
            end do
            if (.not. found) then
               nb = nb + 1
               btyp(nb) = it
               bflg(nb) = isbnd
            end if
         end if
      end do
c
c     quit if there are no pyramid types, which the other pyramid
c     keywords require; the first of them read is named
c
      if (nt .eq. 0) then
         if (need .ne. ' ') then
            write (iout,50)  trim(need)
   50       format (/,' KPYRAMID  --  ',a,' Requires PYRAMID',
     &                 ' Keywords')
            call fatal
         end if
         goto 230
      end if
c
c     nothing to do if no term uses the atomic multipoles; pollist
c     may then be empty, and the pyramid keywords are ignored
c
      if (.not. (use_mpole .or. use_polar .or. use_repel
     &              .or. use_solv)) then
         goto 230
      end if
c
c     pyramid sites need atomic multipoles
c
      if (.not. allocated(pollist)) then
         write (iout,60)
   60    format (/,' KPYRAMID  --  PYRAMID Requires Atomic',
     &              ' Multipoles')
         call fatal
      end if
c
c     perform dynamic allocation of some global arrays
c
      allocate (pyrcen(n))
      allocate (pyrtri(3,n))
      allocate (pyrsym(n))
      allocate (pyrqref(n))
      allocate (pyrmeas(n))
      allocate (pyrc(maxpole,n))
      allocate (pyrsc(n))
      allocate (pyrudel(n))
      allocate (pyrdm(maxpole,n))
      allocate (pyrdmr(maxpole,n))
      allocate (pyraxo(n))
      allocate (pyrbnd(n))
      allocate (pyrdedu(n))
      allocate (pyrdsv(n,2))
      do i = 1, n
         pyrcen(i) = 0
         pyrsym(i) = 0
         do j = 1, 3
            pyrtri(j,i) = 0
         end do
         pyrqref(i) = 0.0d0
         pyrmeas(i) = 'V'
         pyrsc(i) = 1.0d0
         pyrudel(i) = 0.0d0
         do j = 1, maxpole
            pyrc(j,i) = 0.0d0
            pyrdm(j,i) = 0.0d0
            pyrdmr(j,i) = 0.0d0
         end do
         pyraxo(i) = '        '
         pyrbnd(i) = .false.
         pyrdedu(i) = 0.0d0
         pyrdsv(i,1) = 0.0d0
         pyrdsv(i,2) = 0.0d0
      end do
c
c     find the pyramid centers and check their frames
c
      do i = 1, n
         vr = 0.0d0
         meas = 'V'
         do j = 1, nt
            if (type(i) .eq. ptyp(j)) then
               vr = pvr(j)
               meas = pmeas(j)
            end if
         end do
         if (vr .eq. 0.0d0)  goto 90
         if (n12(i).ne.3 .or. pollist(i).eq.0) then
            write (iout,70)  i,type(i)
   70       format (/,' KPYRAMID  --  Pyramid Center',i8,' of Type',
     &                 i6,' Needs Three Neighbors and a Multipole')
            call fatal
         end if
         tri(1) = zaxis(i)
         tri(2) = xaxis(i)
         tri(3) = abs(yaxis(i))
         nn = 0
         do k = 1, 3
            do j = 1, 3
               if (tri(k) .eq. i12(j,i))  nn = nn + 1
            end do
         end do
         found = (polaxe(i).eq.'Z-Bisect' .or. polaxe(i).eq.'3-Fold'
     &               .or. (polaxe(i).eq.'Z-then-X' .and. tri(3).ne.0))
         if (.not.found .or. nn.ne.3 .or. tri(1).eq.tri(2)
     &          .or. tri(1).eq.tri(3) .or. tri(2).eq.tri(3)) then
            write (iout,80)  i,polaxe(i)
   80       format (/,' KPYRAMID  --  Pyramid Center',i8,' Has a ',a8,
     &                 ' Frame;  Need Z-Bisect, 3-Fold or Z-then-X',
     &              /,' with a Y-Axis Atom, Naming its Three',
     &                 ' Neighbors')
            call fatal
         end if
         pyrcen(i) = i
         do k = 1, 3
            pyrtri(k,i) = tri(k)
         end do
         pyrqref(i) = vr
         pyrmeas(i) = meas
   90    continue
      end do
c
c     find the neighbor sites framed on each center
c
      do i = 1, n
         if (pyrcen(i) .ne. i)  goto 130
         do k = 1, 3
            j = i12(k,i)
            if (pollist(j) .eq. 0)  goto 120
            if (zaxis(j) .ne. i)  goto 120
            ia = i12(mod(k,3)+1,i)
            ib = i12(mod(k+1,3)+1,i)
            ja = xaxis(j)
            jb = abs(yaxis(j))
            if (.not. ((ja.eq.ia .and. jb.eq.ib)
     &               .or. (ja.eq.ib .and. jb.eq.ia)))  goto 120
            if (polaxe(j).eq.'Z-Bisect' .or. polaxe(j).eq.'3-Fold') then
               if (pyrcen(j) .ne. 0) then
                  write (iout,100)  j
  100             format (/,' KPYRAMID  --  Atom',i8,' Is Both a',
     &                       ' Pyramid Center and a Neighbor Site')
                  call fatal
               end if
               pyrcen(j) = i
               pyrtri(1,j) = j
               pyrtri(2,j) = ja
               pyrtri(3,j) = jb
               pyrqref(j) = pyrqref(i)
               pyrmeas(j) = pyrmeas(i)
            else if (polaxe(j) .eq. 'Z-then-X') then
               write (iout,110)  j,i
  110          format (/,' KPYRAMID  --  Chiral Frame at Atom',i8,
     &                    ' Inverts with Pyramid Center',i8)
               call fatal
            end if
  120       continue
         end do
  130    continue
      end do
c
c     neighbor sites take the default frame, then that of their type
c
      do i = 1, n
         if (pyrcen(i).ne.0 .and. pyrcen(i).ne.i)  pyrbnd(i) = defbnd
      end do
      do j = 1, nb
         do i = 1, n
            if (type(i) .ne. btyp(j))  goto 135
            if (pyrcen(i).eq.0 .or. pyrcen(i).eq.i) then
               word = 'PLANE'
               if (bflg(j))  word = 'BOND'
               write (iout,132)  trim(word),btyp(j),i
  132          format (/,' KPYRAMID  --  PYRAMID-',a,' Type',i6,
     &                    ' at Atom',i8,' Is Not a Pyramid',
     &                 /,' Neighbor Site')
               call fatal
            end if
            pyrbnd(i) = bflg(j)
  135       continue
         end do
      end do
c
c     convert the frames, undoing any chirality inversion; kmpole
c     stores a positive y-axis atom (the parameter sign is dropped),
c     and the chkpole call at the end of kmpole, kpolar or kchgtrn
c     flips the y-axis sign and the y components together, so one
c     flip restores the parameter values; chkpole then skips the
c     site, whose frame is "Pyramid"
c
      dterm = 1.0d0 / bohr
      qterm = 3.0d0 / bohr**2
      tol = 1.0d-6
      do i = 1, n
         if (pyrcen(i) .eq. 0)  goto 180
         npyr = npyr + 1
         if (polaxe(i).eq.'Z-then-X' .and. yaxis(i).lt.0) then
            yaxis(i) = -yaxis(i)
            do k = 1, 5
               m = yflip(k)
               pole(m,i) = -pole(m,i)
               if (allocated(replist)) then
                  if (replist(i) .ne. 0)  repole(m,i) = -repole(m,i)
               end if
            end do
         end if
         pyraxo(i) = polaxe(i)
         polaxe(i) = 'Pyramid'
c
c     build the even correction in internal units; components odd
c     in the site frame are refused
c
         bond = pyrbnd(i)
         fname = 'Plane'
         if (bond)  fname = 'Bond'
         do j = 1, maxpole
            ck(j) = 0.0d0
         end do
         do j = 1, ne
            if (etyp(j) .ne. type(i))  goto 140
            if ((bond .and. (ecomp(j).eq.'DX' .or. ecomp(j).eq.'QXY'))
     &          .or. (.not.bond .and. (ecomp(j).eq.'DZ'
     &                                 .or. ecomp(j).eq.'QYZ'))) then
               write (iout,138)  trim(ecomp(j)),type(i),trim(fname),i
  138          format (/,' KPYRAMID  --  PYRAMID-EVEN ',a,' of Type',
     &                    i6,' Is Odd in the ',a,' Frame',
     &                 /,' of Pyramid Site',i8)
               if (pyrcen(i) .ne. i) then
                  word = 'BOND'
                  if (bond)  word = 'PLANE'
                  write (iout,139)  trim(word),trim(word)
  139             format (/,' Use PYRAMID-',a,' for this Type, or',
     &                       ' PYRAMID-FRAME ',a,' for All',
     &                    /,' Neighbor Sites, if its Values Are in',
     &                       ' that Frame')
               end if
               call fatal
            end if
            amp = eamp(j)
            if (ecomp(j) .eq. 'DX') then
               ck(2) = ck(2) + amp*bohr
            else if (ecomp(j) .eq. 'DY') then
               ck(3) = ck(3) + amp*bohr
            else if (ecomp(j) .eq. 'DZ') then
               ck(4) = ck(4) + amp*bohr
            else if (ecomp(j) .eq. 'QZZ') then
               ck(13) = ck(13) + amp*bohr**2/3.0d0
               ck(5) = ck(5) - 0.5d0*amp*bohr**2/3.0d0
               ck(9) = ck(9) - 0.5d0*amp*bohr**2/3.0d0
            else if (ecomp(j) .eq. 'QXX-YY') then
               ck(5) = ck(5) + amp*bohr**2/3.0d0
               ck(9) = ck(9) - amp*bohr**2/3.0d0
            else if (ecomp(j) .eq. 'QXY') then
               ck(6) = ck(6) + amp*bohr**2/3.0d0
               ck(8) = ck(8) + amp*bohr**2/3.0d0
            else if (ecomp(j) .eq. 'QYZ') then
               ck(10) = ck(10) + amp*bohr**2/3.0d0
               ck(12) = ck(12) + amp*bohr**2/3.0d0
            end if
  140       continue
         end do
         do j = 1, maxpole
            pyrc(j,i) = ck(j)
         end do
c
c     check the multipoles against the symmetry of the triple
c
         axial = .false.
         yodd = .false.
         ia = type(pyrtri(1,i))
         ja = type(pyrtri(2,i))
         jb = type(pyrtri(3,i))
         if (pyrcen(i).eq.i .and. (ia.eq.ja .or. ia.eq.jb)) then
            axial = .true.
         else if (ja .eq. jb) then
            yodd = .true.
         end if
         if (yodd)  pyrsym(i) = 1
         if (axial)  pyrsym(i) = 2
         do j = 1, maxpole
            vk(j) = pole(j,i)
         end do
         do m = 1, 2
            big = 0.0d0
            if (yodd) then
               big = max(abs(vk(3))*dterm,abs(vk(6))*qterm,
     &                   abs(vk(10))*qterm)
            else if (axial) then
               big = max(abs(vk(2))*dterm,abs(vk(3))*dterm,
     &                   abs(vk(6))*qterm,abs(vk(7))*qterm,
     &                   abs(vk(10))*qterm,abs(vk(5)-vk(9))*qterm)
            end if
            if (big .gt. tol) then
               if (m .eq. 1) then
                  write (iout,150)  i,type(i)
  150             format (/,' KPYRAMID  --  Multipole at Pyramid Site',
     &                       i8,' of Type',i6,' Breaks the Symmetry',
     &                    /,' of its Equivalent Frame Atoms')
               else
                  write (iout,160)  i,type(i)
  160             format (/,' KPYRAMID  --  PYRAMID-EVEN at Site',
     &                       i8,' of Type',i6,' Breaks the Symmetry',
     &                    /,' of its Equivalent Frame Atoms')
               end if
               if (yodd) then
                  write (iout,165)
  165             format (/,' The X- and Y-Axis Atoms Share a Type,',
     &                       ' so dy, Qxy and Qyz Must Be Zero')
               else
                  write (iout,175)
  175             format (/,' The Z-Axis Atom Shares a Type with',
     &                       ' Another Frame Atom, so Only q, dz',
     &                    /,' and Qzz (with Qxx = Qyy) Are Allowed;',
     &                       ' Use the Unique Neighbor as Z-Axis',
     &                       ' Atom')
               end if
               call fatal
            end if
            do j = 1, maxpole
               vk(j) = ck(j)
            end do
         end do
  180    continue
      end do
c
c     even corrections apply only to atoms that are pyramid sites
c
      do j = 1, ne
         do i = 1, n
            if (type(i).eq.etyp(j) .and. pyrcen(i).eq.0) then
               write (iout,190)  etyp(j),i
  190          format (/,' KPYRAMID  --  PYRAMID-EVEN Type',i6,
     &                    ' at Atom',i8,' Is Not a Pyramid Site')
               call fatal
            end if
         end do
      end do
c
c     set the list of pyramid sites
c
      allocate (ipyr(max(1,npyr)))
      ii = 0
      do i = 1, n
         if (pyrcen(i) .ne. 0) then
            ii = ii + 1
            ipyr(ii) = i
         end if
      end do
      if (npyr .ne. 0)  use_pyramid = .true.
c
c     print the pyramid sites
c
      header = .true.
      do ii = 1, npyr
         i = ipyr(ii)
         if (debug .or. verbose) then
            if (header) then
               header = .false.
               write (iout,210)
  210          format (/,' Pyramid Multipole Sites :',
     &                 //,6x,'Atom',4x,'Center',6x,'Triple Atoms',
     &                    10x,'Frame',5x,'Measure',4x,'Kind',/)
            end if
            fname = 'Plane'
            if (pyrbnd(i))  fname = 'Bond'
            write (iout,220)  i,pyrcen(i),(pyrtri(k,i),k=1,3),
     &                        pyraxo(i),pyrmeas(i),fname
  220       format (2i10,3i8,4x,a8,6x,a1,6x,a5)
         end if
      end do
c
c     list the reference, current value and u, A in degrees
c
      header = .true.
      do ii = 1, npyr
         i = ipyr(ii)
         if (debug .or. verbose) then
            call pyrunit (i,e,dl)
            call pyrqval (pyrmeas(i),e,qv,g,.false.,dst)
            if (header) then
               header = .false.
               write (iout,250)
  250          format (/,' Pyramid Site Measures :',
     &                 //,6x,'Atom',4x,'Measure',3x,'Reference',
     &                    10x,'Value',14x,'u',/)
            end if
            qr = pyrqref(i)
            uv = qv / qr
            if (pyrmeas(i) .eq. 'A') then
               qr = qr * radian
               qv = qv * radian
            end if
            write (iout,260)  i,pyrmeas(i),qr,qv,uv
  260       format (i10,7x,a1,3f15.8)
         end if
      end do
c
c     check that each site measure is defined at the input geometry
c
      if (npyr .ne. 0)  call pyrchk
c
c     perform deallocation of some local arrays
c
  230 continue
      deallocate (ptyp)
      deallocate (pvr)
      deallocate (pmeas)
      deallocate (etyp)
      deallocate (eamp)
      deallocate (ecomp)
      deallocate (btyp)
      deallocate (bflg)
      return
      end
c
c
c     #################################################################
c     ##                                                             ##
c     ##  subroutine chkpyramid  --  check terms with pyramid sites  ##
c     ##                                                             ##
c     #################################################################
c
c
c     "chkpyramid" stops if pyramid multipole sites are combined with
c     potential energy terms that do not support them; it is called
c     once all the term flags have been set
c
c
      subroutine chkpyramid
      use iounit
      use potent
      use pyramid
      implicit none
c
c
c     refuse potential terms not set up for pyramid sites
c
      if (use_pyramid .and. (use_solv.or.use_rxnfld)) then
         write (iout,10)
   10    format (/,' CHKPYRAMID  --  Pyramid Sites Are Not Available',
     &              ' with Solvation',
     &           /,' or Reaction Field Terms')
         call fatal
      end if
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine nopyramid  --  refuse pyramid keyword input  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "nopyramid" stops a program that does not handle pyramid sites
c     if the parameter file or keyfile has any pyramid keyword, since
c     multipoles of those sites hold site frame values
c
c
      subroutine nopyramid (program)
      use iounit
      use keys
      use params
      implicit none
      integer i,np
      logical pyrkey
      character*(*) program
c
c
c     search parameter file and keyfile for any pyramid keyword
c
      np = 0
      if (allocated(prmline))  np = nprm
      do i = 1, np+nkey
         if (i .le. np) then
            if (.not. pyrkey(prmline(i)))  cycle
         else
            if (.not. pyrkey(keyline(i-np)))  cycle
         end if
         write (iout,10)  program
   10    format (/,1x,a,'  --  Pyramid Multipole Sites Are Not',
     &              ' Supported by this Program')
         call fatal
      end do
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine pyrfitkey  --  keep pyramid keys in fitting  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "pyrfitkey" appends the pyramid keyword lines of the keyfile to
c     the stored parameter file lines, so that "kpyramid" still finds
c     them after a program hides the keyfile by zeroing its length, as
c     electrostatic potential fitting does; the parameter file lines
c     are read only by "kpyramid" once "getprm" has parsed them, and
c     any copy of a line also read from the keyfile repeats the same
c     value
c
c
      subroutine pyrfitkey
      use keys
      use params
      implicit none
      integer i,np,nold
      logical pyrkey
      character*240, allocatable :: tmp(:)
c
c
c     copy the parameter file lines followed by the pyramid lines
c
      nold = 0
      if (allocated(prmline))  nold = nprm
      allocate (tmp(nold+nkey))
      do i = 1, nold
         tmp(i) = prmline(i)
      end do
      np = nold
      do i = 1, nkey
         if (pyrkey(keyline(i))) then
            np = np + 1
            tmp(np) = keyline(i)
         end if
      end do
c
c     store the longer list only if the keyfile had pyramid lines
c
      if (np .gt. nold) then
         if (allocated(prmline))  deallocate (prmline)
         allocate (prmline(np))
         do i = 1, np
            prmline(i) = tmp(i)
         end do
         nprm = np
      end if
      deallocate (tmp)
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  function pyrkey  --  test for a pyramid keyword record  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "pyrkey" tests whether a parameter file or keyfile record holds
c     a PYRAMID, PYRAMID-EVEN, PYRAMID-FRAME, PYRAMID-BOND or
c     PYRAMID-PLANE keyword
c
c
      function pyrkey (record)
      implicit none
      integer next
      logical pyrkey
      character*20 keyword
      character*240 record
c
c
c     get the upper case keyword that starts the record
c
      next = 1
      call gettext (record,keyword,next)
      call upcase (keyword)
      pyrkey = (keyword(1:8).eq.'PYRAMID ' .or.
     &          keyword(1:13).eq.'PYRAMID-EVEN ' .or.
     &          keyword(1:14).eq.'PYRAMID-FRAME ' .or.
     &          keyword(1:13).eq.'PYRAMID-BOND ' .or.
     &          keyword(1:14).eq.'PYRAMID-PLANE ')
      return
      end
