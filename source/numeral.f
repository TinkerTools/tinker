c
c
c     ###################################################
c     ##  COPYRIGHT (C)  1992  by  Jay William Ponder  ##
c     ##              All Rights Reserved              ##
c     ###################################################
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine numeral  --  convert number to text string  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "numeral" converts an input integer number into the
c     corresponding right- or left-justified text numeral
c
c     number  integer value of the number to be transformed
c     string  text string to be filled with corresponding numeral
c     size    on input, the minimal acceptable numeral length, if
c               zero then output will be right justified, if
c               nonzero then numeral is left-justified and padded
c               with leading zeros as necessary; upon output, the
c               number of non-blank characters in the numeral
c
c
      subroutine numeral (number,string,size)
      implicit none
      integer i,j
      integer number,size
      integer multi,pos,len
      integer length,minsize
      integer hunmill,tenmill
      integer million,hunthou
      integer tenthou,thousand
      integer hundred,tens,ones
      logical right,negative
      character*1 digit(0:9)
      character*(*) string
      data digit  / '0','1','2','3','4','5','6','7','8','9' /
c
c
c     set justification and size bounds for numeral string
c
      if (size .eq. 0) then
         right = .true.
         size = 1
      else
         right = .false.
      end if
      minsize = size
      length = len(string)
c
c     test the sign of the original number
c
      if (number .ge. 0) then
         negative = .false.
      else
         negative = .true.
         number = -number
      end if
c
c     use modulo arithmetic to find place-holding digits
c
      hunmill = number / 100000000
      multi = 100000000 * hunmill
      tenmill = (number-multi) / 10000000
      multi = multi + 10000000*tenmill
      million = (number-multi) / 1000000
      multi = multi + 1000000*million
      hunthou = (number-multi) / 100000
      multi = multi + 100000*hunthou
      tenthou = (number-multi) / 10000
      multi = multi + 10000*tenthou
      thousand = (number-multi) / 1000
      multi = multi + 1000*thousand
      hundred = (number-multi) / 100
      multi = multi + 100*hundred
      tens = (number-multi) / 10
      multi = multi + 10*tens
      ones = number - multi
c
c     find the correct length to be used for the numeral
c
      if (hunmill .ne. 0) then
         size = 9
      else if (tenmill .ne. 0) then
         size = 8
      else if (million .ne. 0) then
         size = 7
      else if (hunthou .ne. 0) then
         size = 6
      else if (tenthou .ne. 0) then
         size = 5
      else if (thousand .ne. 0) then
         size = 4
      else if (hundred .ne. 0) then
         size = 3
      else if (tens .ne. 0) then
         size = 2
      else
         size = 1
      end if
      size = min(size,length)
      size = max(size,minsize)
c
c     convert individual digits to a string of numerals
c
      if (size .eq. 9) then
         string(1:1) = digit(hunmill)
         string(2:2) = digit(tenmill)
         string(3:3) = digit(million)
         string(4:4) = digit(hunthou)
         string(5:5) = digit(tenthou)
         string(6:6) = digit(thousand)
         string(7:7) = digit(hundred)
         string(8:8) = digit(tens)
         string(9:9) = digit(ones)
      else if (size .eq. 8) then
         string(1:1) = digit(tenmill)
         string(2:2) = digit(million)
         string(3:3) = digit(hunthou)
         string(4:4) = digit(tenthou)
         string(5:5) = digit(thousand)
         string(6:6) = digit(hundred)
         string(7:7) = digit(tens)
         string(8:8) = digit(ones)
      else if (size .eq. 7) then
         string(1:1) = digit(million)
         string(2:2) = digit(hunthou)
         string(3:3) = digit(tenthou)
         string(4:4) = digit(thousand)
         string(5:5) = digit(hundred)
         string(6:6) = digit(tens)
         string(7:7) = digit(ones)
      else if (size .eq. 6) then
         string(1:1) = digit(hunthou)
         string(2:2) = digit(tenthou)
         string(3:3) = digit(thousand)
         string(4:4) = digit(hundred)
         string(5:5) = digit(tens)
         string(6:6) = digit(ones)
      else if (size .eq. 5) then
         string(1:1) = digit(tenthou)
         string(2:2) = digit(thousand)
         string(3:3) = digit(hundred)
         string(4:4) = digit(tens)
         string(5:5) = digit(ones)
      else if (size .eq. 4) then
         string(1:1) = digit(thousand)
         string(2:2) = digit(hundred)
         string(3:3) = digit(tens)
         string(4:4) = digit(ones)
      else if (size .eq. 3) then
         string(1:1) = digit(hundred)
         string(2:2) = digit(tens)
         string(3:3) = digit(ones)
      else if (size .eq. 2) then
         string(1:1) = digit(tens)
         string(2:2) = digit(ones)
      else
         string(1:1) = digit(ones)
      end if
c
c     right- or left-justify as desired, with padding
c
      if (right) then
         do i = size, 1, -1
            pos = length - size + i
            string(pos:pos) = string(i:i)
         end do
         do i = 1, length-size
            string(i:i) = ' '
         end do
      else
         do i = size+1, length
            string(i:i) = ' '
         end do
      end if
c
c     handle negative numbers, if possible to do so
c
      if (negative) then
         number = -number
         if (right) then
            pos = length - size
            if (pos .ne. 0) then
               string(pos:pos) = '-'
               size = min(size,length)
            end if
         else
            do i = 1, size
               if (string(i:i) .ne. '0') then
                  if (i .eq. 1) then
                     if (size .lt. length) then
                        do j = size, 1, -1
                           string(j+1:j+1) = string(j:j)
                        end do
                        string(1:1) = '-'
                     end if
                     size = size + 1
                  else
                     string(i-1:i-1) = '-'
                  end if
                  goto 10
               end if
            end do
   10       continue
         end if
      end if
      return
      end
c
c
c     #############################################################
c     ##                                                         ##
c     ##  subroutine numexp  --  fast exponential number format  ##
c     ##                                                         ##
c     #############################################################
c
c
c     "numexp" writes a number with "ndec" decimal places, from 1 to
c     12, right-justified in a string of at least ndec+7 characters,
c     exactly as the format 1p,dw.d does, but several times faster
c
c     note the number is scaled to an integer with all of its digits,
c     by one operation with an exact power of ten, so the rounding
c     error is known; a fraction too close to one half to be sure how
c     it rounds and a number out of range are left to the format
c
c
      subroutine numexp (value,ndec,string)
      implicit none
      integer i,j,k,n
      integer ndec,last
      integer*8 m,mnext
      real*8 value,a,frac
      real*8 big
      real*8 p10(0:22)
      logical minus
      character*12 form
      character*(*) string
      save p10
      data p10  / 1.0d0, 1.0d1, 1.0d2, 1.0d3, 1.0d4, 1.0d5, 1.0d6,
     &            1.0d7, 1.0d8, 1.0d9, 1.0d10, 1.0d11, 1.0d12, 1.0d13,
     &            1.0d14, 1.0d15, 1.0d16, 1.0d17, 1.0d18, 1.0d19,
     &            1.0d20, 1.0d21, 1.0d22 /
c
c
c     find the power of ten, as a guess from the binary exponent that
c     may be one too low, and scale the number to "ndec"+1 digits
c
      a = abs(value)
      big = p10(ndec+1)
      if (a .eq. 0.0d0) then
         n = 0
         m = 0
         goto 20
      end if
      if (.not. (a.ge.1.0d-10 .and. a.lt.big))  goto 30
      n = floor(0.30103d0*dble(exponent(a)-1))
   10 continue
      k = ndec - n
      if (k .gt. 22)  goto 30
      a = abs(value) * p10(k)
      if (a .ge. big) then
         n = n + 1
         goto 10
      end if
c
c     round to the nearest integer unless that is uncertain
c
      m = int(a,8)
      frac = a - dble(m)
      if (abs(frac-0.5d0) .lt. 1.0d-15*big)  goto 30
      if (frac .gt. 0.5d0)  m = m + 1
      if (dble(m).lt.p10(ndec) .or. dble(m).ge.big)  goto 30
c
c     write the exponent, then the digits from the last to the first
c
   20 continue
      minus = (sign(1.0d0,value) .lt. 0.0d0)
      last = len(string)
      string = ' '
      string(last-3:last) = 'D+00'
      if (n .lt. 0)  string(last-2:last-2) = '-'
      n = abs(n)
      string(last-1:last-1) = char(48+n/10)
      string(last:last) = char(48+mod(n,10))
      j = last - 4
      do i = 1, ndec
         mnext = m / 10
         string(j:j) = char(48+int(m-10*mnext))
         m = mnext
         j = j - 1
      end do
      string(j:j) = '.'
      string(j-1:j-1) = char(48+int(m))
      if (minus)  string(j-2:j-2) = '-'
      return
c
c     use the format for any other number
c
   30 continue
      write (form,40)  len(string),ndec
   40 format ('(1p,d',i2.2,'.',i2.2,')')
      write (string,form)  value
      return
      end
