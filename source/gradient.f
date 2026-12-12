c
c
c     ###################################################
c     ##  COPYRIGHT (C)  1990  by  Jay William Ponder  ##
c     ##              All Rights Reserved              ##
c     ###################################################
c
c     ##################################################################
c     ##                                                              ##
c     ##  subroutine gradient  --  find energy & gradient components  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     "gradient" calls subroutines to calculate the potential energy
c     and first derivatives with respect to Cartesian coordinates
c
c
      subroutine gradient (energy,derivs)
      use atoms
      use couple
      use deriv
      use dlmda
      use energi
      use inform
      use inter
      use iounit
      use limits
      use potent
      use vdwpot
      use virial
      implicit none
      integer i,j
      real*8 energy,cutoff
      real*8 derivs(3,*)
      logical edrv,pdrv
      logical lmdadrv
c
c
c     refresh sublambdas from the active main lambda
c
      call refreshsublmda
c
c     a term takes its lambda derivative routine only while its map
c     has slope, or curvature with second derivatives, as "lmdadrv"
c     decides; a flat map, such as a quintic taper away from its
c     window, zeroes the chain rule and the plain routine gives the
c     same energy and gradient for less work; the van der Waals,
c     repulsion, dispersion and charge transfer routines make the
c     same test internally
c
      edrv = lmdadrv (use_edlmda,deldlmda,d2eldlmda2)
      pdrv = lmdadrv (use_pdlmda,dpldlmda,d2pldlmda2)
c
c     zero out each of the potential energy components
c
      esum = 0.0d0
      eb = 0.0d0
      ea = 0.0d0
      eba = 0.0d0
      eub = 0.0d0
      eaa = 0.0d0
      eopb = 0.0d0
      eopd = 0.0d0
      eid = 0.0d0
      eit = 0.0d0
      et = 0.0d0
      ept = 0.0d0
      ebt = 0.0d0
      eat = 0.0d0
      ett = 0.0d0
      etb = 0.0d0
      ev = 0.0d0
      er = 0.0d0
      edsp = 0.0d0
      ec = 0.0d0
      ecd = 0.0d0
      ed = 0.0d0
      em = 0.0d0
      ep = 0.0d0
      ect = 0.0d0
      erxf = 0.0d0
      es = 0.0d0
      elf = 0.0d0
      eg = 0.0d0
      ex = 0.0d0
c
c     zero out lambda derivative components
c
      dedl = 0.0d0
      devdl = 0.0d0
      demdl = 0.0d0
      depdl = 0.0d0
      d2edl2 = 0.0d0
      d2evdl2 = 0.0d0
      d2emdl2 = 0.0d0
      d2epdl2 = 0.0d0
      do i = 1, 3
         do j = 1, 3
            dvirdl(j,i) = 0.0d0
            devvirdl(j,i) = 0.0d0
            demvirdl(j,i) = 0.0d0
            depvirdl(j,i) = 0.0d0
         end do
      end do
c
c     perform dynamic allocation of some global arrays
c
      if (allocated(desum)) then
         if (size(desum) .lt. 3*n) then
            deallocate (desum)
            deallocate (deb)
            deallocate (dea)
            deallocate (deba)
            deallocate (deub)
            deallocate (deaa)
            deallocate (deopb)
            deallocate (deopd)
            deallocate (deid)
            deallocate (deit)
            deallocate (det)
            deallocate (dept)
            deallocate (debt)
            deallocate (deat)
            deallocate (dett)
            deallocate (detb)
            deallocate (dev)
            deallocate (der)
            deallocate (dedsp)
            deallocate (dec)
            deallocate (decd)
            deallocate (ded)
            deallocate (dem)
            deallocate (dep)
            deallocate (dect)
            deallocate (derxf)
            deallocate (des)
            deallocate (delf)
            deallocate (deg)
            deallocate (dex)
         end if
      end if
      if (.not. allocated(desum)) then
         allocate (desum(3,n))
         allocate (deb(3,n))
         allocate (dea(3,n))
         allocate (deba(3,n))
         allocate (deub(3,n))
         allocate (deaa(3,n))
         allocate (deopb(3,n))
         allocate (deopd(3,n))
         allocate (deid(3,n))
         allocate (deit(3,n))
         allocate (det(3,n))
         allocate (dept(3,n))
         allocate (debt(3,n))
         allocate (deat(3,n))
         allocate (dett(3,n))
         allocate (detb(3,n))
         allocate (dev(3,n))
         allocate (der(3,n))
         allocate (dedsp(3,n))
         allocate (dec(3,n))
         allocate (decd(3,n))
         allocate (ded(3,n))
         allocate (dem(3,n))
         allocate (dep(3,n))
         allocate (dect(3,n))
         allocate (derxf(3,n))
         allocate (des(3,n))
         allocate (delf(3,n))
         allocate (deg(3,n))
         allocate (dex(3,n))
      end if
      if (allocated(dfsumdl)) then
         if (size(dfsumdl) .lt. 3*n) then
            deallocate (dfsumdl)
            deallocate (dfvdl)
            deallocate (dfmdl)
            deallocate (dfpdl)
         end if
      end if
      if (.not. allocated(dfsumdl)) then
         allocate (dfsumdl(3,n))
         allocate (dfvdl(3,n))
         allocate (dfmdl(3,n))
         allocate (dfpdl(3,n))
      end if
c
c     zero out each of the first derivative components
c
      do i = 1, n
         do j = 1, 3
            derivs(j,i) = 0.0d0
            desum(j,i) = 0.0d0
            deb(j,i) = 0.0d0
            dea(j,i) = 0.0d0
            deba(j,i) = 0.0d0
            deub(j,i) = 0.0d0
            deaa(j,i) = 0.0d0
            deopb(j,i) = 0.0d0
            deopd(j,i) = 0.0d0
            deid(j,i) = 0.0d0
            deit(j,i) = 0.0d0
            det(j,i) = 0.0d0
            dept(j,i) = 0.0d0
            debt(j,i) = 0.0d0
            deat(j,i) = 0.0d0
            dett(j,i) = 0.0d0
            detb(j,i) = 0.0d0
            dev(j,i) = 0.0d0
            der(j,i) = 0.0d0
            dedsp(j,i) = 0.0d0
            dec(j,i) = 0.0d0
            decd(j,i) = 0.0d0
            ded(j,i) = 0.0d0
            dem(j,i) = 0.0d0
            dep(j,i) = 0.0d0
            dect(j,i) = 0.0d0
            derxf(j,i) = 0.0d0
            des(j,i) = 0.0d0
            delf(j,i) = 0.0d0
            deg(j,i) = 0.0d0
            dex(j,i) = 0.0d0
         end do
      end do
      do i = 1, n
         do j = 1, 3
            dfsumdl(j,i) = 0.0d0
            dfvdl(j,i) = 0.0d0
            dfmdl(j,i) = 0.0d0
            dfpdl(j,i) = 0.0d0
         end do
      end do
c
c     zero out the virial and the intermolecular energy
c
      do i = 1, 3
         do j = 1, 3
            vir(j,i) = 0.0d0
            epvir(j,i) = 0.0d0
            ecvir(j,i) = 0.0d0
            emvir(j,i) = 0.0d0
            evvir(j,i) = 0.0d0
            ectvir(j,i) = 0.0d0
            ervir(j,i) = 0.0d0
            edspvir(j,i) = 0.0d0
         end do
      end do
      einter = 0.0d0
c
c     skip gradient calculation when using GPU coprocessor
c
      if (gpucard .ne. 0)  return
c
c     update the pairwise interaction neighbor lists
c
      if (use_list)  call nblist
c
c     remove any previous use of the replicates method
c
      cutoff = 0.0d0
      call replica (cutoff)
c
c     many implicit solvation models require Born radii
c
      if (use_born)  call born
c
c     alter partial charges and multipoles for charge flux
c
      if (use_chgflx)  call alterchg
c
c     modify bond and torsion constants for pisystem
c
      if (use_orbit)  call picalc
c
c     call the local geometry energy and gradient routines
c
      if (use_bond)  call ebond1
      if (use_angle)  call eangle1
      if (use_strbnd)  call estrbnd1
      if (use_urey)  call eurey1
      if (use_angang)  call eangang1
      if (use_opbend)  call eopbend1
      if (use_opdist)  call eopdist1
      if (use_improp)  call eimprop1
      if (use_imptor)  call eimptor1
      if (use_tors)  call etors1
      if (use_pitors)  call epitors1
      if (use_strtor)  call estrtor1
      if (use_angtor)  call eangtor1
      if (use_tortor)  call etortor1
      if (use_tbias)  call etbias1
c
c     call the electrostatic energy and gradient routines
c
      if (use_charge)  call echarge1
      if (use_chgdpl)  call echgdpl1
      if (use_dipole)  call edipole1
      if (use_mpole) then
         if (edrv) then
            call empole4
         else
            call empole1
         end if
      end if
      if (use_polar) then
         if (pdrv) then
            call epolar4
         else
            call epolar1
         end if
      end if
      if (use_chgtrn)  call echgtrn1
      if (use_rxnfld)  call erxnfld1
c
c     call the van der Waals energy and gradient routines
c
      if (use_vdw) then
         if (vdwtyp .eq. 'LENNARD-JONES')  call elj1
         if (vdwtyp .eq. 'BUCKINGHAM')  call ebuck1
         if (vdwtyp .eq. 'MM3-HBOND')  call emm3hb1
         if (vdwtyp .eq. 'BUFFERED-14-7')  call ehal1
         if (vdwtyp .eq. 'GAUSSIAN')  call egauss1
      end if
      if (use_repel)  call erepel1
      if (use_disp)  call edisp1
c
c     call any miscellaneous energy and gradient routines
c
      if (use_solv)  call esolv1
      if (use_metal)  call emetal1
      if (use_geom)  call egeom1
      if (use_extra)  call extra1
c
c     sum up to get the total energy and first derivatives
c
      esum = eb + ea + eba + eub + eaa + eopb + eopd + eid + eit
     &          + et + ept + ebt + eat + ett + etb + ev + er + edsp
     &          + ec+ ecd + ed + em + ep + ect + erxf + es + elf
     &          + eg + ex
      energy = esum
      do i = 1, n
         do j = 1, 3
            desum(j,i) = deb(j,i) + dea(j,i) + deba(j,i)
     &                      + deub(j,i) + deaa(j,i) + deopb(j,i)
     &                      + deopd(j,i) + deid(j,i) + deit(j,i)
     &                      + det(j,i) + dept(j,i) + debt(j,i)
     &                      + deat(j,i) + dett(j,i) + dev(j,i)
     &                      + der(j,i) + dedsp(j,i) + dec(j,i)
     &                      + decd(j,i) + ded(j,i) + dem(j,i)
     &                      + dep(j,i) + dect(j,i) + derxf(j,i)
     &                      + des(j,i) + delf(j,i) + detb(j,i)
     &                      + deg(j,i) + dex(j,i)
            derivs(j,i) = desum(j,i)
         end do
      end do
c
c     sum up to get the total lambda derivative
c
      if (use_dlmda) then
         call lmdachain
         if (use_ostdyn .or. use_metadyn .or. use_abfdyn) then
            if (use_abfdyn) then
               call eabfbias
            else
               call eostbias
            end if
            energy = esum
            do i = 1, n
               do j = 1, 3
                  derivs(j,i) = desum(j,i)
               end do
            end do
         end if
      end if
c
c     distribute gradient on four-site water extra centers, along
c     with the lambda derivatives of the force
c
      call watfour2 (desum)
      call watfour2 (derivs)
      if (use_dlmda .and. use_d2lmda) then
         call watfour2 (dfsumdl)
         call watfour2 (dfvdl)
         call watfour2 (dfmdl)
         call watfour2 (dfpdl)
      end if
c
c     check for an illegal value for the total energy
c
c     if (isnan(esum)) then
      if (esum .ne. esum) then
         write (iout,10)
   10    format (/,' GRADIENT  --  Illegal Value for the Total',
     &              ' Potential Energy')
         call fatal
      end if
      return
      end
