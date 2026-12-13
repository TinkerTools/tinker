c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine ktbias  --  torsional bias term assignment  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "ktbias" reads the "torsion-bias" keywords and assigns a bias
c     to each torsional angle whose atom classes match a line, or
c     whose atoms a line gives, along with the number of dynamics
c     steps between samples of the bias
c
c     keywords:
c
c     TORSION-BIAS   [cla]  [clb]  [clc]  [cld]  [V1  ph1  n1  ...]
c     TORSION-BIAS   [-ia]  [-ib]  [-ic]  [-id]  [V1  ph1  n1  ...]
c     TORSION-BIAS-INTERVAL  [steps]
c
c     a bias has the form and units of a "torsion" parameter, with up
c     to six Fourier terms, and is added on top of the torsional
c     potential; atom classes are matched exactly, in either order,
c     and two lines for the same classes are refused; four negative
c     numbers give the atoms of one torsional angle, in either order,
c     only in the keyfile, and replace any bias from atom classes on
c     that angle, so zero amplitudes remove it; the bias is never
c     scaled by lambda, so a bias on mutated atoms holds at every
c     lambda value; keyfile lines are listed, with a warning for a
c     class line that matches no torsional angle
c
c
      subroutine ktbias
      use atomid
      use inform
      use iounit
      use keys
      use math
      use params
      use potent
      use tbias
      use tors
      implicit none
      integer i,j,k,m
      integer ia,ib,ic,id
      integer next,nrec,np,nl
      integer ft(6)
      integer, allocatable :: lmat(:)
      integer, allocatable :: lmap(:)
      integer, allocatable :: latm(:,:)
      real*8 angle
      real*8 vt(6),st(6)
      real*8, allocatable :: lv(:,:)
      real*8, allocatable :: ls(:,:)
      logical header,isatom
      logical, allocatable :: lkf(:)
      logical, allocatable :: lhit(:)
      logical, allocatable :: latom(:)
      character*16 pt
      character*16, allocatable :: lkey(:)
      character*240 term
      character*24 keyword
      character*240 record
      character*240 string
      character*240, allocatable :: lrec(:)
c
c
c     deallocate any arrays from a previous setup
c
      if (allocated(itbias))  deallocate (itbias)
      if (allocated(tbias1))  deallocate (tbias1)
      if (allocated(tbias2))  deallocate (tbias2)
      if (allocated(tbias3))  deallocate (tbias3)
      if (allocated(tbias4))  deallocate (tbias4)
      if (allocated(tbias5))  deallocate (tbias5)
      if (allocated(tbias6))  deallocate (tbias6)
      if (allocated(tbterm))  deallocate (tbterm)
      ntbias = 0
      ntbterm = 0
      tbiasrun = .false.
      tbiasint = 100
c
c     nothing is assigned when the torsional bias term is off
c
      if (.not. use_tbias)  return
c
c     get the number of dynamics steps between bias samples
c
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:22) .eq. 'TORSION-BIAS-INTERVAL ') then
            read (string,*,err=10,end=10)  tbiasint
   10       continue
            tbiasint = max(1,tbiasint)
         end if
      end do
c
c     read the bias lines from the parameter file and keyfile
c
      np = 0
      if (allocated(prmline))  np = nprm
      nrec = np + nkey
      allocate (lkey(max(1,nrec)))
      allocate (lrec(max(1,nrec)))
      allocate (lv(6,max(1,nrec)))
      allocate (ls(6,max(1,nrec)))
      allocate (lmat(max(1,nrec)))
      allocate (lkf(max(1,nrec)))
      allocate (lhit(max(1,nrec)))
      allocate (latom(max(1,nrec)))
      allocate (latm(4,max(1,nrec)))
      nl = 0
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
         if (keyword(1:13) .eq. 'TORSION-BIAS ') then
            ia = 0
            ib = 0
            ic = 0
            id = 0
            do j = 1, 6
               vt(j) = 0.0d0
               st(j) = 0.0d0
               ft(j) = 0
            end do
            read (string,*,err=20,end=20)  ia,ib,ic,id,
     &                                     (vt(j),st(j),ft(j),j=1,6)
   20       continue
            if ((min(ia,ib,ic,id).le.0 .and. max(ia,ib,ic,id).ge.0)
     &             .or. ft(1).lt.1 .or. ft(1).gt.6) then
               write (iout,30)  record(1:60)
   30          format (/,' KTBIAS  --  TORSION-BIAS Needs Four Atom',
     &                    ' Classes or Four Negative Atom Numbers',
     &                    ' and a Term :  ',a)
               call fatal
            end if
c
c     each term that is given needs its own fold from 1 to 6
c
            do j = 2, 6
               if (ft(j).ne.0 .or. vt(j).ne.0.0d0) then
                  if (ft(j).lt.1 .or. ft(j).gt.6)  goto 32
                  do k = 1, j-1
                     if (ft(k) .eq. ft(j))  goto 32
                  end do
               end if
            end do
            goto 34
   32       continue
            write (iout,33)  record(1:60)
   33       format (/,' KTBIAS  --  TORSION-BIAS Terms Need',
     &                 ' Different Folds from 1 to 6 :  ',a)
            call fatal
   34       continue
c
c     four negative numbers give the atoms of a torsional angle;
c     atoms and classes are both kept in order by the central pair
c
            isatom = (ia .lt. 0)
            if (isatom) then
               if (i .le. np) then
                  write (iout,35)  record(1:60)
   35             format (/,' KTBIAS  --  Atom-Specific TORSION-BIAS',
     &                       ' Only in the Keyfile :  ',a)
                  call fatal
               end if
               ia = -ia
               ib = -ib
               ic = -ic
               id = -id
               if (ib.gt.ic .or. (ib.eq.ic .and. ia.gt.id)) then
                  k = ia
                  ia = id
                  id = k
                  k = ib
                  ib = ic
                  ic = k
               end if
               pt = ' '
            else
               call tbiaskey (ia,ib,ic,id,pt)
               read (pt,'(4i4)')  ia,ib,ic,id
            end if
            do j = 1, nl
               if (isatom .neqv. latom(j))  goto 45
               if (isatom) then
                  if (ia.ne.latm(1,j) .or. ib.ne.latm(2,j) .or.
     &                ic.ne.latm(3,j) .or. id.ne.latm(4,j))  goto 45
               else if (lkey(j) .ne. pt) then
                  goto 45
               end if
               write (iout,40)  record(1:60)
   40          format (/,' KTBIAS  --  More than One TORSION-BIAS',
     &                    ' Line for :  ',a)
               call fatal
   45          continue
            end do
            call torphase (ft,vt,st)
            nl = nl + 1
            lkey(nl) = pt
            lrec(nl) = record
            lmat(nl) = 0
            lhit(nl) = .false.
            lkf(nl) = (i .gt. np)
            latom(nl) = isatom
            latm(1,nl) = ia
            latm(2,nl) = ib
            latm(3,nl) = ic
            latm(4,nl) = id
            do j = 1, 6
               lv(j,nl) = vt(j)
               ls(j,nl) = st(j)
            end do
         end if
      end do
c
c     find the line whose atom classes match each torsional angle
c
      allocate (lmap(max(1,ntors)))
      do i = 1, ntors
         lmap(i) = 0
         ia = class(itors(1,i))
         ib = class(itors(2,i))
         ic = class(itors(3,i))
         id = class(itors(4,i))
         call tbiaskey (ia,ib,ic,id,pt)
         do j = 1, nl
            if (.not.latom(j) .and. lkey(j).eq.pt) then
               lmap(i) = j
               lmat(j) = lmat(j) + 1
               lhit(j) = .true.
               exit
            end if
         end do
      end do
c
c     a line giving the atoms of a torsional angle replaces any
c     line matching its atom classes, which then no longer counts
c     that angle, and must match an angle
c
      do j = 1, nl
         if (latom(j)) then
            do i = 1, ntors
               ia = itors(1,i)
               ib = itors(2,i)
               ic = itors(3,i)
               id = itors(4,i)
               if ((ia.eq.latm(1,j) .and. ib.eq.latm(2,j) .and.
     &              ic.eq.latm(3,j) .and. id.eq.latm(4,j)) .or.
     &             (id.eq.latm(1,j) .and. ic.eq.latm(2,j) .and.
     &              ib.eq.latm(3,j) .and. ia.eq.latm(4,j))) then
                  if (lmap(i) .gt. 0)  lmat(lmap(i)) = lmat(lmap(i)) - 1
                  lmap(i) = j
                  lmat(j) = lmat(j) + 1
                  goto 50
               end if
            end do
            write (iout,48)  lrec(j)(1:60)
   48       format (/,' KTBIAS  --  TORSION-BIAS Atoms Match no',
     &                 ' Torsion :  ',a)
            call fatal
   50       continue
         end if
      end do
c
c     perform dynamic allocation of some global arrays
c
      allocate (itbias(4,max(1,ntors)))
      allocate (tbias1(4,max(1,ntors)))
      allocate (tbias2(4,max(1,ntors)))
      allocate (tbias3(4,max(1,ntors)))
      allocate (tbias4(4,max(1,ntors)))
      allocate (tbias5(4,max(1,ntors)))
      allocate (tbias6(4,max(1,ntors)))
c
c     assign the bias of its line to each torsional angle, leaving
c     out any line whose amplitudes are all zero
c
      do i = 1, ntors
         j = lmap(i)
         if (j .eq. 0)  goto 55
         if (lv(1,j).eq.0.0d0 .and. lv(2,j).eq.0.0d0 .and.
     &       lv(3,j).eq.0.0d0 .and. lv(4,j).eq.0.0d0 .and.
     &       lv(5,j).eq.0.0d0 .and. lv(6,j).eq.0.0d0)  goto 55
         ntbias = ntbias + 1
         k = ntbias
         do m = 1, 4
            itbias(m,k) = itors(m,i)
         end do
         tbias1(1,k) = lv(1,j)
         tbias1(2,k) = ls(1,j)
         tbias2(1,k) = lv(2,j)
         tbias2(2,k) = ls(2,j)
         tbias3(1,k) = lv(3,j)
         tbias3(2,k) = ls(3,j)
         tbias4(1,k) = lv(4,j)
         tbias4(2,k) = ls(4,j)
         tbias5(1,k) = lv(5,j)
         tbias5(2,k) = ls(5,j)
         tbias6(1,k) = lv(6,j)
         tbias6(2,k) = ls(6,j)
   55    continue
      end do
c
c     print keyfile class lines and warn of any that match nothing
c
      header = .true.
      do j = 1, nl
         if (.not.lkf(j) .or. latom(j))  goto 90
         if (.not. silent) then
            if (header) then
               header = .false.
               write (iout,60)
   60          format (/,' Additional Torsion Bias Parameters :',
     &                 //,5x,'Atom Classes',5x,'1-Fold',4x,'2-Fold',
     &                    4x,'3-Fold',4x,'4-Fold',4x,'5-Fold',
     &                    4x,'6-Fold',/)
            end if
            write (iout,70)  (latm(k,j),k=1,4),
     &                       (lv(k,j),nint(ls(k,j)),k=1,6)
   70       format (2x,4i4,1x,6(f6.2,i4))
         end if
         if (.not. lhit(j)) then
            write (iout,80)  lrec(j)(1:60)
   80       format (/,' KTBIAS  --  Warning, TORSION-BIAS Line',
     &                 ' Matches no Torsion :  ',a)
         end if
   90    continue
      end do
c
c     print the keyfile lines that give atoms
c
      header = .true.
      do j = 1, nl
         if (latom(j) .and. .not.silent) then
            if (header) then
               header = .false.
               write (iout,92)
   92          format (/,' Additional Torsion Bias Specific',
     &                    ' Parameters :',
     &                 //,11x,'Atoms',14x,'1-Fold',4x,'2-Fold',
     &                    4x,'3-Fold',4x,'4-Fold',4x,'5-Fold',
     &                    4x,'6-Fold',/)
            end if
            write (iout,94)  (latm(k,j),k=1,4),
     &                       (lv(k,j),nint(ls(k,j)),k=1,6)
   94       format (2x,4i6,1x,6(f6.2,i4))
         end if
      end do
c
c     keep each line that sets the bias of a torsion as it is written
c     in the header of a bias file, with atoms as negative numbers,
c     in order
c
      allocate (tbterm(max(1,nl)))
      do j = 1, nl
         if (lmat(j) .gt. 0) then
            m = 1
            if (latom(j))  m = -1
            write (term,100)  (m*latm(k,j),k=1,4),
     &                        (lv(k,j),ls(k,j),k=1,6)
  100       format (' Torsion Bias Term',4i7,6(f9.4,f7.1))
            k = ntbterm
            do while (k .ge. 1)
               if (tbterm(k) .le. term)  exit
               tbterm(k+1) = tbterm(k)
               k = k - 1
            end do
            tbterm(k+1) = term
            ntbterm = ntbterm + 1
         end if
      end do
c
c     perform deallocation of some local arrays
c
      deallocate (lkey)
      deallocate (lrec)
      deallocate (lv)
      deallocate (ls)
      deallocate (lmat)
      deallocate (lkf)
      deallocate (lhit)
      deallocate (latom)
      deallocate (latm)
      deallocate (lmap)
c
c     find the cosine and sine of phase angle for each bias
c
      do i = 1, ntbias
         angle = tbias1(2,i) / radian
         tbias1(3,i) = cos(angle)
         tbias1(4,i) = sin(angle)
         angle = tbias2(2,i) / radian
         tbias2(3,i) = cos(angle)
         tbias2(4,i) = sin(angle)
         angle = tbias3(2,i) / radian
         tbias3(3,i) = cos(angle)
         tbias3(4,i) = sin(angle)
         angle = tbias4(2,i) / radian
         tbias4(3,i) = cos(angle)
         tbias4(4,i) = sin(angle)
         angle = tbias5(2,i) / radian
         tbias5(3,i) = cos(angle)
         tbias5(4,i) = sin(angle)
         angle = tbias6(2,i) / radian
         tbias6(3,i) = cos(angle)
         tbias6(4,i) = sin(angle)
      end do
c
c     turn off the torsional bias term if it is not used
c
      if (ntbias .eq. 0)  use_tbias = .false.
      return
      end
c
c
c     ##############################################################
c     ##                                                          ##
c     ##  subroutine tbiaskey  --  class key of a torsional bias  ##
c     ##                                                          ##
c     ##############################################################
c
c
c     "tbiaskey" forms the key of the four atom classes of a torsion
c     in the canonical order used for torsion parameters, so that a
c     torsion and its reverse give the same key
c
c
      subroutine tbiaskey (ia,ib,ic,id,pt)
      implicit none
      integer ia,ib,ic,id
      integer size
      character*4 pa,pb,pc,pd
      character*16 pt
c
c
c     put the classes in order by the central pair, then the ends
c
      size = 4
      call numeral (ia,pa,size)
      call numeral (ib,pb,size)
      call numeral (ic,pc,size)
      call numeral (id,pd,size)
      if (ib .lt. ic) then
         pt = pa//pb//pc//pd
      else if (ic .lt. ib) then
         pt = pd//pc//pb//pa
      else if (ia .le. id) then
         pt = pa//pb//pc//pd
      else
         pt = pd//pc//pb//pa
      end if
      return
      end
