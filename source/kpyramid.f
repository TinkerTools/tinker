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
c     "kpyramid" reads the "pyramid", "pyramid-even" and "pyramid-bond"
c     keywords and converts the local frames of the matching multipole
c     sites into pyramid site frames
c
c     keywords:
c
c     PYRAMID       [type]  [Vref]
c     PYRAMID-EVEN  [type]  [DX|DY|DZ|QZZ|QXX-YY|QXY|QYZ]  [amplitude]
c     PYRAMID-BOND  [type]
c
c     even corrections are for atom types that are pyramid sites;
c     a center is an atom of a "pyramid" type with three neighbors,
c     whose multipole frame is Z-Bisect, 3-Fold or Z-then-X with a
c     y-axis atom and names exactly its three neighbors, which form
c     the triple in the order (z, x, y); a neighbor site is a bonded
c     atom whose Z-Bisect or 3-Fold frame has the center as z-axis
c     atom and the other two neighbors as x- and y-axis atoms, with
c     the triple (itself, x, y); sites use the plane frame, except
c     that neighbor sites of a PYRAMID-BOND type use the bond frame;
c     multipole values of all sites are site frame values at u = 1
c
c     even corrections use keyfile units (e-Bohr, e-Bohr**2), where
c     QZZ adds amp to Qzz and -amp/2 to Qxx and Qyy, QXX-YY adds amp
c     to Qxx and -amp to Qyy, and QXY or QYZ adds amp to both of the
c     off-diagonal pair; plane sites take DX, DY, QZZ, QXX-YY and
c     QXY, and bond sites take DY, DZ, QZZ, QXX-YY and QYZ
c
c     the keywords are read from the parameter file and then from the
c     keyfile, and a later PYRAMID line for a type, or PYRAMID-EVEN
c     line for a type and component, replaces an earlier one; each
c     PYRAMID-BOND line adds its type, and none can be removed later
c
c
      subroutine kpyramid
      use atoms
      use couple
      use inform
      use iounit
      use keys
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
      real*8 tol,big
      real*8 vk(13),ck(13)
      real*8, allocatable :: pvr(:)
      real*8, allocatable :: eamp(:)
      logical header,found
      logical axial,yodd,bond
      character*5 fname
      character*8 comp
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
      if (allocated(pyrvref))  deallocate (pyrvref)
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
c     read pyramid types, even corrections and bond frame types from
c     parameter file and keyfile; later PYRAMID and PYRAMID-EVEN lines
c     replace earlier ones, and PYRAMID-BOND lines only add types
c
      np = 0
      if (allocated(prmline))  np = nprm
      nrec = np + nkey
      allocate (ptyp(max(1,nrec)))
      allocate (pvr(max(1,nrec)))
      allocate (etyp(max(1,nrec)))
      allocate (eamp(max(1,nrec)))
      allocate (ecomp(max(1,nrec)))
      allocate (btyp(max(1,nrec)))
      nt = 0
      ne = 0
      nb = 0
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
            read (string,*,err=10,end=10)  it,vr
   10       continue
            if (it.le.0 .or. vr.le.0.0d0) then
               write (iout,20)  record(1:60)
   20          format (/,' KPYRAMID  --  PYRAMID Needs an Atom Type',
     &                    ' and Vref > 0 :  ',a)
               call fatal
            end if
            found = .false.
            do j = 1, nt
               if (ptyp(j) .eq. it) then
                  pvr(j) = vr
                  found = .true.
               end if
            end do
            if (.not. found) then
               nt = nt + 1
               ptyp(nt) = it
               pvr(nt) = vr
            end if
         else if (keyword(1:13) .eq. 'PYRAMID-EVEN ') then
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
         else if (keyword(1:13) .eq. 'PYRAMID-BOND ') then
            it = 0
            read (string,*,err=42,end=42)  it
   42       continue
            if (it .le. 0) then
               write (iout,44)  record(1:60)
   44          format (/,' KPYRAMID  --  PYRAMID-BOND Needs an Atom',
     &                    ' Type :  ',a)
               call fatal
            end if
            nb = nb + 1
            btyp(nb) = it
         end if
      end do
c
c     quit if there are no pyramid types
c
      if (nt .eq. 0) then
         if (ne .ne. 0) then
            write (iout,50)
   50       format (/,' KPYRAMID  --  PYRAMID-EVEN Requires',
     &                 ' PYRAMID Keywords')
            call fatal
         end if
         if (nb .ne. 0) then
            write (iout,55)
   55       format (/,' KPYRAMID  --  PYRAMID-BOND Requires',
     &                 ' PYRAMID Keywords')
            call fatal
         end if
         deallocate (ptyp)
         deallocate (pvr)
         deallocate (etyp)
         deallocate (eamp)
         deallocate (ecomp)
         deallocate (btyp)
         return
      end if
c
c     nothing to do if no term uses the atomic multipoles; pollist
c     may then be empty, and the pyramid keywords are ignored
c
      if (.not. (use_mpole .or. use_polar .or. use_repel
     &              .or. use_solv)) then
         deallocate (ptyp)
         deallocate (pvr)
         deallocate (etyp)
         deallocate (eamp)
         deallocate (ecomp)
         deallocate (btyp)
         return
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
      allocate (pyrvref(n))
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
         pyrvref(i) = 0.0d0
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
         do j = 1, nt
            if (type(i) .eq. ptyp(j))  vr = pvr(j)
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
         pyrvref(i) = vr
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
               pyrvref(j) = pyrvref(i)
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
c     neighbor sites of bond frame types use the bond frame
c
      do j = 1, nb
         do i = 1, n
            if (type(i) .ne. btyp(j))  goto 135
            if (pyrcen(i).eq.0 .or. pyrcen(i).eq.i) then
               write (iout,132)  btyp(j),i
  132          format (/,' KPYRAMID  --  PYRAMID-BOND Type',i6,
     &                    ' at Atom',i8,' Is Not a Pyramid',
     &                 /,' Neighbor Site')
               call fatal
            end if
            pyrbnd(i) = .true.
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
         if (debug .or. (verbose.and.header)) then
            if (header) then
               header = .false.
               write (iout,210)
  210          format (/,' Pyramid Multipole Sites :',
     &                 //,6x,'Atom',4x,'Center',6x,'Triple Atoms',
     &                    10x,'Frame',9x,'Vref',5x,'Kind',/)
            end if
            fname = 'Plane'
            if (pyrbnd(i))  fname = 'Bond'
            write (iout,220)  i,pyrcen(i),(pyrtri(k,i),k=1,3),
     &                        pyraxo(i),pyrvref(i),fname
  220       format (2i10,3i8,4x,a8,f12.6,3x,a5)
         end if
      end do
c
c     perform deallocation of some local arrays
c
      deallocate (ptyp)
      deallocate (pvr)
      deallocate (etyp)
      deallocate (eamp)
      deallocate (ecomp)
      deallocate (btyp)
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
c     if the parameter file or keyfile has a PYRAMID, PYRAMID-EVEN or
c     PYRAMID-BOND keyword, since multipoles of those sites hold site
c     frame values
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
c     "pyrfitkey" appends the PYRAMID, PYRAMID-EVEN and PYRAMID-BOND
c     lines of the keyfile to the stored parameter file lines, so that
c     "kpyramid" still finds them after a program hides the keyfile by
c     zeroing its length, as electrostatic potential fitting does; the
c     parameter file lines are read only by "kpyramid" once "getprm"
c     has parsed them, and any copy of a line also read from the
c     keyfile repeats the same value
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
c     a PYRAMID, PYRAMID-EVEN or PYRAMID-BOND keyword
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
     &          keyword(1:13).eq.'PYRAMID-BOND ')
      return
      end
