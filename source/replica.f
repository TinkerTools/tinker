c
c
c     ###################################################
c     ##  COPYRIGHT (C)  2000  by  Jay William Ponder  ##
c     ##              All Rights Reserved              ##
c     ###################################################
c
c     ################################################################
c     ##                                                            ##
c     ##  subroutine replica  --  periodicity via cell replication  ##
c     ##                                                            ##
c     ################################################################
c
c
c     "replica" decides between images and replicates for generation
c     of periodic boundary conditions, and sets the cell replicate
c     list if the replicates method is to be used
c
c
      subroutine replica (cutoff)
      use bound
      use boxes
      use cell
      use inform
      use iounit
      implicit none
      integer i,j,k
      integer nx,ny,nz
      real*8 cutoff,maximage
      real*8 xlimit,ylimit,zlimit
c
c
c     only necessary if periodic boundaries are in use
c
      ncell = 1
      if (.not. use_bounds)  return
c
c     find the maximum sphere radius inscribed in periodic box
c
      call boxlim (xlimit,ylimit,zlimit)
      maximage = min(xlimit,ylimit,zlimit)
c
c     use replicate method to handle cutoffs too large for images
c
      if (cutoff .le. maximage) then
         use_replica = .false.
      else
         use_replica = .true.
      end if
c
c     non-prism periodic cells cannot use the replicates method
c
      if (use_replica) then
         if (nonprism) then
            write (iout,10)
   10       format (/,' REPLICA  --  Non-Parallelepiped Cells',
     &                 ' cannot be Replicated')
            call fatal
         end if
      end if
c
c     find the number of replicates needed based on cutoff
c
      nx = int(cutoff/xlimit)
      ny = int(cutoff/ylimit)
      nz = int(cutoff/zlimit)
      if (cutoff .gt. dble(nx)*xlimit)  nx = nx + 1
      if (cutoff .gt. dble(ny)*ylimit)  ny = ny + 1
      if (cutoff .gt. dble(nz)*zlimit)  nz = nz + 1
      if (nx .lt. 1)  nx = 1
      if (ny .lt. 1)  ny = 1
      if (nz .lt. 1)  nz = 1
c
c     set the replicated cell length and the half width
c
      xcell = dble(nx) * xbox
      ycell = dble(ny) * ybox
      zcell = dble(nz) * zbox
      xcell2 = 0.5d0 * xcell
      ycell2 = 0.5d0 * ycell
      zcell2 = 0.5d0 * zcell
c
c     perform dynamic allocation of some global arrays
c
      ncell = nx*ny*nz
      if (allocated(icell)) then
         if (size(icell) .lt. 3*ncell) then
            deallocate (icell)
            allocate (icell(3,ncell))
         end if
      else
         allocate (icell(3,ncell))
      end if
c
c     assign indices to the required cell replicates
c
      ncell = 0
      do k = 0, nz-1
         do j = 0, ny-1
            do i = 0, nx-1
               ncell = ncell + 1
               icell(1,ncell) = i
               icell(2,ncell) = j
               icell(3,ncell) = k
            end do
         end do
      end do
c
c     print a message indicating the number of replicates used
c
      if (debug .and. ncell.gt.1) then
         if (max(nx,ny,nz) .lt. 10) then
            write (iout,20)  nx,ny,nz
   20       format (/,' REPLICA  --  Period Boundaries via',i2,' x',
     &                 i2,' x',i2,' Cell Replicate Set')
         else if (max(nx,ny,nz) .lt. 100) then
            write (iout,30)  nx,ny,nz
   30       format (/,' REPLICA  --  Period Boundaries via',i3,' x',
     &                 i3,' x',i3,' Cell Replicate Set')
         else
            write (iout,40)  nx,ny,nz
   40       format (/,' REPLICA  --  Period Boundaries via',i4,' x',
     &                 i4,' x',i4,' Cell Replicate Set')
         end if
      end if
      return
      end
c
c
c     ##########################################################
c     ##                                                      ##
c     ##  subroutine boxlim  --  half widths of periodic box  ##
c     ##                                                      ##
c     ##########################################################
c
c
c     "boxlim" finds half the distance between each pair of opposite
c     faces of the periodic box, along the a-, b- and c-axes; the
c     smallest is the radius of the sphere inscribed in the box, the
c     largest distance whose nearest image is certain
c
c
      subroutine boxlim (xlimit,ylimit,zlimit)
      use boxes
      use math
      implicit none
      real*8 xlimit,ylimit,zlimit
c
c
c     half widths for each type of periodic box
c
      if (orthogonal) then
         xlimit = xbox2
         ylimit = ybox2
         zlimit = zbox2
      else if (monoclinic) then
         xlimit = xbox2 * beta_sin
         ylimit = ybox2
         zlimit = zbox2 * beta_sin
      else if (triclinic) then
         xlimit = volbox / (2.0d0*ybox*zbox*alpha_sin)
         ylimit = volbox / (2.0d0*xbox*zbox*beta_sin)
         zlimit = volbox / (2.0d0*xbox*ybox*gamma_sin)
      else if (octahedron) then
         xlimit = 0.5d0 * root3 * xbox2
         ylimit = xlimit
         zlimit = xlimit
      else if (dodecadron) then
         xlimit = xbox2
         ylimit = xlimit
         zlimit = xlimit
      end if
      return
      end
