c
c
c     #############################################################
c     ##  COPYRIGHT (C) 2003 by Pengyu Ren & Jay William Ponder  ##
c     ##                   All Rights Reserved                   ##
c     #############################################################
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine ktortor  --  tors-tors parameter assignment  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "ktortor" assigns torsion-torsion parameters to adjacent
c     torsion pairs and processes any new or changed values
c
c     five negative numbers on a keyfile "tortors" line give the
c     atoms of one bitorsion, in either order; the grid replaces
c     any class parameter on that bitorsion, or adds one, and is
c     used with the angles as written, without the chirality check
c     at the central atom, so "itt(3)" is 2 or -2 for such a grid
c
c
      subroutine ktortor
      use atomid
      use atoms
      use bitor
      use inform
      use iounit
      use keys
      use ktrtor
      use potent
      use tortor
      implicit none
      integer i,j,k,m
      integer ia,ib,ic,id,ie
      integer next,ntt
      integer nx,ny,nxy,natm
      integer nx0,ny0,last
      integer imin,imax,nline
      integer iat(5)
      integer, allocatable :: tatm(:,:)
      real*8 tx(maxtgrd2)
      real*8 ty(maxtgrd2)
      real*8 tf(maxtgrd2)
      logical header,isatom
      logical done,regular
      character*3 ttag
      character*20 blank,pt
      character*20 pt1,pt2
      character*20 keyword
      character*240 record
      character*240 string
c
c
c     process keywords containing torsion-torsion parameters
c
      nline = 0
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:8) .eq. 'TORTORS ')  nline = nline + 1
      end do
      allocate (tatm(6,max(1,nline)))
      blank = '                    '
      header = .true.
      natm = 0
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:8) .eq. 'TORTORS ') then
            ia = 0
            ib = 0
            ic = 0
            id = 0
            ie = 0
            nx = 0
            ny = 0
            nxy = 0
            ttag = '   '
            isatom = .false.
            do j = 1, maxtgrd2
               tx(j) = 0.0d0
               ty(j) = 0.0d0
               tf(j) = 0.0d0
            end do
            string = record(next:240)
            read (string,*,err=10,end=10)  ia,ib,ic,id,ie,nx,ny
            call getword (record,ttag,next)
   10       continue
c
c     five negative numbers give the atoms of one bitorsion
c
            imin = min(ia,ib,ic,id,ie)
            imax = max(ia,ib,ic,id,ie)
            isatom = (imin .lt. 0)
            if ((imin.le.0 .and. imax.ge.0) .or. nx.lt.2 .or.
     &          ny.lt.2 .or. nx.gt.maxtgrd .or. ny.gt.maxtgrd) then
               write (iout,20)  record(1:60)
   20          format (/,' KTORTOR  --  TORTORS Needs Five Atom',
     &                    ' Classes or Five Negative Atom Numbers',
     &                    ' and a Grid Size :  ',a)
               call fatal
            end if
            if (isatom)  ttag = 'Atm'
            nx0 = nx
            ny0 = ny
            nxy = nx * ny
            call ttread (nkey,keyline,i,nxy,tx,ty,tf,last,done)
            if (.not. done) then
               write (iout,30)  record(1:60)
   30          format (/,' KTORTOR  --  Incomplete TORTORS Grid :  ',a)
               call fatal
            end if
            call ttsort (nxy,tx,ty,tf,nx,ny,regular)
            call ttcheck ('KTORTOR',record,nx0,ny0,nx,ny,tx,ty,
     &                    regular,isatom)
            if (.not.silent .and. .not.isatom) then
               if (header) then
                  header = .false.
                  write (iout,50)
   50             format (/,' Additional Torsion-Torsion Parameters :',
     &                    //,5x,'Atom Classes',12x,'Grid-1',
     &                       6x,'Grid-2',6x,'Tier',/)
               end if
               write (iout,60)  ia,ib,ic,id,ie,nx0,ny0,ttag
   60          format (1x,5i4,5x,i8,4x,i8,8x,a3)
            end if
            if (isatom) then
               ia = -ia
               ib = -ib
               ic = -ic
               id = -id
               ie = -ie
               do j = 1, natm
                  if ((ia.eq.tatm(1,j) .and. ib.eq.tatm(2,j) .and.
     &                 ic.eq.tatm(3,j) .and. id.eq.tatm(4,j) .and.
     &                 ie.eq.tatm(5,j)) .or.
     &                (ie.eq.tatm(1,j) .and. id.eq.tatm(2,j) .and.
     &                 ic.eq.tatm(3,j) .and. ib.eq.tatm(4,j) .and.
     &                 ia.eq.tatm(5,j))) then
                     write (iout,65)  record(1:60)
   65                format (/,' KTORTOR  --  More than One TORTORS',
     &                          ' Line for :  ',a)
                     call fatal
                  end if
               end do
               natm = natm + 1
               tatm(1,natm) = ia
               tatm(2,natm) = ib
               tatm(3,natm) = ic
               tatm(4,natm) = id
               tatm(5,natm) = ie
               write (pt,70)  natm
   70          format ('ATOM',i16)
            else
               iat(1) = ia
               iat(2) = ib
               iat(3) = ic
               iat(4) = id
               iat(5) = ie
               call ttkey (iat,pt,pt2)
            end if
            do j = 1, maxntt
               if (ktt(j).eq.blank .or. ktt(j).eq.pt) then
                  ktt(j) = pt
                  ttier(j) = ttag
                  do k = 1, nxy
                     tbf(k,j) = tf(k)
                  end do
                  tnx(j) = nx
                  do k = 1, nx
                     ttx(k,j) = tx(k)
                  end do
                  tny(j) = ny
                  do k = 1, ny
                     tty(k,j) = ty(k)
                  end do
                  if (isatom)  tatm(6,natm) = j
                  goto 80
               end if
            end do
            write (iout,78)
   78       format (/,' KTORTOR  --  Too many Torsion-Torsion',
     &                 ' Parameters')
            if (isatom)  call fatal
            abort = .true.
   80       continue
         end if
      end do
c
c     print the keyfile lines that give atoms
c
      if (.not.silent .and. natm.gt.0) then
         write (iout,85)
   85    format (/,' Additional Torsion-Torsion Specific Parameters :',
     &           //,14x,'Atoms',20x,'Grid-1',6x,'Grid-2',/)
         do j = 1, natm
            k = tatm(6,j)
            write (iout,90)  (tatm(m,j),m=1,5),tnx(k),tny(k)
   90       format (1x,5i6,i8,4x,i8)
         end do
      end if
c
c     determine the total number of forcefield parameters
c
      ntt = maxntt
      do i = maxntt, 1, -1
         if (ktt(i) .eq. blank)  ntt = i - 1
      end do
c
c     perform dynamic allocation of some global arrays
c
      if (allocated(itt))  deallocate (itt)
      allocate (itt(3,nbitor))
c
c     check whether each torsion-torsion parameter is periodic,
c     then spline fit its derivatives
c
      do i = 1, ntt
         call ttfit ('KTORTOR',tnx(i),tny(i),ttx(1,i),tty(1,i),
     &               tbf(1,i),tbx(1,i),tby(1,i),tbxy(1,i))
      end do
c
c     assign torsion-torsion parameters for each bitorsion
c
      ntortor = 0
      do i = 1, nbitor
         ic = ibitor(3,i)
         do m = 1, 5
            iat(m) = class(ibitor(m,i))
         end do
         call ttkey (iat,pt1,pt2)
c
c     assign tier-specific parameters for this torsion-torsion
c
         do j = 1, ntt
            if (ttier(j) .eq. tier(ic)) then
               if (ktt(j) .eq. pt1) then
                  ntortor = ntortor + 1
                  itt(1,ntortor) = i
                  itt(2,ntortor) = j
                  itt(3,ntortor) = 1
                  goto 110
               else if (ktt(j) .eq. pt2) then
                  ntortor = ntortor + 1
                  itt(1,ntortor) = i
                  itt(2,ntortor) = j
                  itt(3,ntortor) = -1
                  goto 110
               end if
            end if
         end do
c
c     assign nonspecific parameters for this torsion-torsion
c
         do j = 1, ntt
            if (ttier(j) .eq. '   ') then
               if (ktt(j) .eq. pt1) then
                  ntortor = ntortor + 1
                  itt(1,ntortor) = i
                  itt(2,ntortor) = j
                  itt(3,ntortor) = 1
                  goto 110
               else if (ktt(j) .eq. pt2) then
                  ntortor = ntortor + 1
                  itt(1,ntortor) = i
                  itt(2,ntortor) = j
                  itt(3,ntortor) = -1
                  goto 110
               end if
            end if
         end do
  110    continue
      end do
c
c     a line giving the atoms of a bitorsion replaces any class
c     parameter on that bitorsion, or adds one, and uses the angles
c     as written, without the chirality check
c
      do j = 1, natm
         call bitorfind (tatm(1,j),i,m)
         if (i .eq. 0) then
            write (iout,120)  (-tatm(k,j),k=1,5)
  120       format (/,' KTORTOR  --  TORTORS Atoms Match no',
     &                 ' Bitorsion :',5i7)
            call fatal
         end if
         do k = 1, ntortor
            if (itt(1,k) .eq. i)  goto 130
         end do
         ntortor = ntortor + 1
         k = ntortor
  130    continue
         itt(1,k) = i
         itt(2,k) = tatm(6,j)
         itt(3,k) = 2 * m
      end do
      deallocate (tatm)
c
c     turn off the torsion-torsion potential if it is not used
c
      if (ntortor .eq. 0)  use_tortor = .false.
      return
      end
