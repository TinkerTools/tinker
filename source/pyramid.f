c
c
c     ##################################################################
c     ##  COPYRIGHT (C) 2026 by  Moses K. J. Chung and Jay W. Ponder  ##
c     ##                     All Rights Reserved                      ##
c     ##################################################################
c
c     ##################################################################
c     ##                                                              ##
c     ##  module pyramid  --  multipoles through pyramidal inversion  ##
c     ##                                                              ##
c     ##################################################################
c
c
c     a "pyramid" site carries a local multipole that varies with
c     the pyramidality u = V/Vref of a three-coordinate center, where
c     V = e1.(e2 x e3) with unit vectors from the center to the three
c     triple atoms; in the site frame the multipole is
c     M(u) = E + u*O + (1-u**2)*C, with E and O the even and odd parts
c     of the parameter value at u = 1, and C the optional even
c     correction from "pyramid-even" keywords
c
c     the plane frame has z normal to the plane of the triple and
c     odd parts dz, Qxz and Qyz; the bond frame has z along the bond
c     to the center and x along the plane normal less its bond
c     component, and odd parts dx, Qxy and Qxz; centers use the plane
c     frame, and neighbor sites the bond frame unless "pyramid-frame"
c     or "pyramid-plane" selects the plane frame
c
c     npyr      total number of pyramid multipole sites
c     ipyr      atom number of each pyramid multipole site
c     pyrcen    center atom of the site at each atom (0 = not a site)
c     pyrtri    ordered triple atoms whose plane defines the frame
c     pyrvref   reference V value giving u = 1 at each site
c     pyrc      even correction multipoles at each site (local frame)
c     pyrbnd    flag for a neighbor site using the bond frame
c     pyrsc     scale factor for the even correction (mutation)
c     pyrudel   offset added to u at each site (testing only)
c     pyrdm     global frame du derivative of the multipole sites
c     pyrdmr    global frame du derivative of repulsion multipoles
c     pyrsym    frame symmetry of each site (0 none, 1 y-odd zero,
c               2 axial)
c     pyraxo    local frame type of each site before conversion
c     pyrdedu   summed derivative of the energy with u (testing only)
c     pyrdsv    pyrdedu before and after the lambda = 0 dual topology
c               polarization state (testing only)
c     pyrsave   flag to sum the derivatives with u into pyrdedu
c     use_pyramid  logical flag for the presence of pyramid sites
c
c     the arrays are allocated only when use_pyramid is set, and
c     Fortran need not short-circuit ".and.", so callers test
c     use_pyramid in a separate statement before indexing pyrcen
c
c
      module pyramid
      implicit none
      integer npyr
      integer, allocatable :: ipyr(:)
      integer, allocatable :: pyrcen(:)
      integer, allocatable :: pyrtri(:,:)
      integer, allocatable :: pyrsym(:)
      real*8, allocatable :: pyrvref(:)
      real*8, allocatable :: pyrc(:,:)
      real*8, allocatable :: pyrsc(:)
      real*8, allocatable :: pyrudel(:)
      real*8, allocatable :: pyrdm(:,:)
      real*8, allocatable :: pyrdmr(:,:)
      real*8, allocatable :: pyrdedu(:)
      real*8, allocatable :: pyrdsv(:,:)
      character*8, allocatable :: pyraxo(:)
      logical, allocatable :: pyrbnd(:)
      logical pyrsave
      logical use_pyramid
      save
      end
