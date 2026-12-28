! Copyright (c) 2026, The University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.com/license.html
!

!-----------------------------------------------------------------------
!  module mpas_atm_3dtke
!
!> \brief MPAS host layer of the 3D-TKE turbulence option (config_les_model = 'mynn3dtke')
!> \details
!>  The column/point physics are shared with WRF (km_opt = 6) through the
!>  MYNN-EDMF submodule (module_bl_mynnedmf_3dtke.F90). This module evaluates them
!>  on the MPAS mesh and supplies the MPAS-specific metrics and flux divergences.
!>
!>  Two modes are selected with config_mynn_3dtke:
!>   0 : stand-alone scale-adaptive 3D-TKE (modified but originating from SMS-3DTKE, Zhang et al.
!>       2018 ), a prognostic TKE scalar ('tke') with implicit vertical mixing of u, w,
!>       theta_m, the scalars and TKE (no PBL scheme).
!>   1 : coupled with the MYNN-EDMF PBL scheme. The dynamics return the
!>       horizontal deformation squared (def_2) and the horizontal TKE
!>       transport (def_3) to MYNN-EDMF, and use the MYNN horizontal
!>       diffusivities (dku3d_h, dku3d_e) for horizontal mixing. Vertical
!>       mixing is left to MYNN-EDMF.
!>
!>  Vertical solves are done in physical height with the physical dry density
!>  rho = rho_zz*zz, following the WRF implicit solver. Tendencies are returned
!>  as rho_zz-weighted (coupled) tendencies as elsewhere in the dynamics.
!>  The 3D-TKE path has not been ported to OpenACC.
!
!-----------------------------------------------------------------------
module mpas_atm_3dtke

   use mpas_kind_types, only : RKIND
   use mpas_constants, only : cp, rvord, gravity
   use mpas_log, only : mpas_log_write
   use mpas_derived_types, only : MPAS_LOG_CRIT
   use mpas_atm_dissipation_models, only : LES_SURFACE_NONE, LES_SURFACE_SPECIFIED, LES_SURFACE_VARYING
#ifdef DO_PHYSICS
   use module_bl_mynnedmf_3dtke
#endif

   implicit none

   private
   public :: tke3d_type, tke3d_compute_k, tke3d_implicit_u, tke3d_implicit_w, tke3d_scalars

   ! WRF defaults for the 3D-TKE option (c_s, c_k, prandtl, mix_upper_bound)
   real (kind=RKIND), parameter :: c_s_3dtke = 0.25_RKIND
   real (kind=RKIND), parameter :: c_k_3dtke = 0.15_RKIND
   real (kind=RKIND), parameter :: prandtl_3dtke = 1.0_RKIND/3.0_RKIND
   real (kind=RKIND), parameter :: mix_upper_bound = 0.1_RKIND
   real (kind=RKIND), parameter :: wspd_min = 0.1_RKIND
   real (kind=RKIND), parameter :: eps_wind = 1.0e-6_RKIND

   type tke3d_type
      logical :: coupled = .false.            ! config_mynn_3dtke > 0
      integer :: surface_opt = LES_SURFACE_NONE
      integer :: index_tke = -1               ! stand-alone prognostic TKE
      integer :: index_qke_adv = -1           ! advected MYNN qke (coupled, bl_mynn_tkeadvect)
      real (kind=RKIND) :: dt_dyn = 0.0_RKIND ! time step of the u, w and theta_m tendencies
      real (kind=RKIND) :: heat_flux = 0.0_RKIND, moisture_flux = 0.0_RKIND, drag_coef = 0.0_RKIND
      real (kind=RKIND), dimension(:,:), pointer :: eddy_diff_horz => null(), eddy_diff_vert => null()
      real (kind=RKIND), dimension(:,:), pointer :: eddy_visc_meso => null(), diss_length => null()
      real (kind=RKIND), dimension(:,:), pointer :: nl_heat_flux => null()
      real (kind=RKIND), dimension(:),   pointer :: gamu => null(), gamv => null(), hpbl => null()
      real (kind=RKIND), dimension(:,:), pointer :: def_2 => null(), def_3 => null()
      real (kind=RKIND), dimension(:,:), pointer :: dku3d_h => null(), dku3d_e => null(), qke => null()
      real (kind=RKIND), dimension(:),   pointer :: hfx => null(), qfx => null(), ust => null()
      real (kind=RKIND), dimension(:),   pointer :: br => null(), wspd => null(), rmol => null()
      real (kind=RKIND), dimension(:),   pointer :: meshDensity => null()
   end type tke3d_type


contains


#ifdef DO_PHYSICS
   !-----------------------------------------------------------------------
   !  Surface fluxes for a column. hfx (W m-2), qfx (kg m-2 s-1), ust (m s-1),
   !  bulk Richardson number br, wind speed wspd (m s-1), inverse Obukhov length
   !  rmol (m-1).
   !-----------------------------------------------------------------------
   subroutine surface_fluxes(t3d, iCell, rho1, qv1, u1, v1, hfx, qfx, ust, br, wspd, rmol)

      implicit none

      type (tke3d_type), intent(in) :: t3d
      integer, intent(in) :: iCell
      real (kind=RKIND), intent(in) :: rho1, qv1, u1, v1
      real (kind=RKIND), intent(out) :: hfx, qfx, ust, br, wspd, rmol

      real (kind=RKIND) :: speed

      speed = sqrt(u1*u1 + v1*v1)
      if (t3d % surface_opt == LES_SURFACE_VARYING) then
         hfx  = t3d % hfx(iCell)
         qfx  = t3d % qfx(iCell)
         ust  = t3d % ust(iCell)
         br   = t3d % br(iCell)
         wspd = max(t3d % wspd(iCell), wspd_min)
         rmol = t3d % rmol(iCell)
      else if (t3d % surface_opt == LES_SURFACE_SPECIFIED) then
         hfx  = t3d % heat_flux * cp * (1.0_RKIND + 0.8_RKIND*qv1) * rho1
         qfx  = t3d % moisture_flux * rho1
         ust  = sqrt(max(t3d % drag_coef, 0.0_RKIND)) * speed
         br   = 0.0_RKIND
         wspd = max(speed, wspd_min)
         rmol = 0.0_RKIND
      else
         hfx  = 0.0_RKIND
         qfx  = 0.0_RKIND
         ust  = 0.0_RKIND
         br   = 0.0_RKIND
         wspd = max(speed, wspd_min)
         rmol = 0.0_RKIND
      end if

   end subroutine surface_fluxes
#endif


   !-----------------------------------------------------------------------
   !  routine tke3d_compute_k
   !
   !> \brief Eddy diffusivities of the 3D-TKE option, and the TKE production
   !> \details
   !>  Replaces les_models for config_les_model = 'mynn3dtke'. Computed on all
   !>  cells in cellStart:cellEnd (halo cells included), at the first RK step.
   !>  Stand-alone: 3DTKE diffusivities, nonlocal fluxes and dissipation
   !>  length; the shear and buoyancy production of TKE is stored in
   !>  tend_scalars at the first dynamics substep.
   !>  Coupled: horizontal diffusivities from MYNN-EDMF (dku3d_h, dku3d_e) and
   !>  the horizontal deformation squared def_2 for MYNN-EDMF.
   !-----------------------------------------------------------------------
   subroutine tke3d_compute_k(t3d, dynamics_substep, dt, config_len_disp, config_visc4_2dsmag,  &
                              u, v, uCell, vCell, w, theta_m, scalars, index_qv, bn2,           &
                              zgrid, rho_zz, zz,                                                &
                              deformation_coef_c2, deformation_coef_s2, deformation_coef_cs,    &
                              deformation_coef_c, deformation_coef_s,                           &
                              nEdgesOnCell, edgesOnCell, cellsOnEdge,                           &
                              eddy_visc_horz, eddy_visc_vert, tend_scalars,                     &
                              h_mom_eddy_visc4, h_theta_eddy_visc4,                             &
                              cellStart, cellEnd, nCells, nEdges)

      use mpas_atm_dimensions, only : nVertLevels, maxEdges, num_scalars

      implicit none

      type (tke3d_type), intent(in) :: t3d
      integer, intent(in) :: dynamics_substep, index_qv
      integer, intent(in) :: cellStart, cellEnd, nCells, nEdges
      real (kind=RKIND), intent(in) :: dt, config_len_disp, config_visc4_2dsmag
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(in) :: u, v
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: uCell, vCell
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :: w, zgrid
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: theta_m, bn2, rho_zz, zz
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(inout) :: scalars
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(inout) :: tend_scalars
      real (kind=RKIND), dimension(maxEdges,nCells+1), intent(in) :: deformation_coef_c2, deformation_coef_s2, &
                                                                     deformation_coef_cs, deformation_coef_c,  &
                                                                     deformation_coef_s
      integer, dimension(nCells+1), intent(in) :: nEdgesOnCell
      integer, dimension(maxEdges,nCells+1), intent(in) :: edgesOnCell
      integer, dimension(2,nEdges+1), intent(in) :: cellsOnEdge
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(out) :: eddy_visc_horz, eddy_visc_vert
      real (kind=RKIND), intent(out) :: h_mom_eddy_visc4, h_theta_eddy_visc4

#ifdef DO_PHYSICS
      integer :: iCell, iEdge, ie, cell1, cell2, k, nz, kpbl, index_tke
      real (kind=RKIND), dimension(nVertLevels) :: dudx, dudy, dvdx, dvdy, dudz, dvdz, dwdz
      real (kind=RKIND), dimension(nVertLevels) :: d11, d22, d33, d12, d13, d23, dzdx, dzdy
      real (kind=RKIND), dimension(nVertLevels+1) :: dwdx, dwdy
      real (kind=RKIND), dimension(nVertLevels) :: dzw, dzm, th, qv, tke, rho, dthrdn, elmin, dlk, nlflux
      real (kind=RKIND), dimension(nVertLevels) :: xkmh, xkhh, xkmv, xkhv, xkmv_meso, l_diss, alpha
      real (kind=RKIND) :: dx, wk, zk, rdz, hfx, qfx, ust, br, wspd, rmol, cpm, sflux, hflux
      real (kind=RKIND) :: gamu, gamv, hpbl, pth1, pu1, thsfc, thtop, deltas, l_scale, sqrt_tke
      real (kind=RKIND) :: shear, buoy, ep1

      nz = nVertLevels
      ep1 = rvord - 1.0_RKIND
      index_tke = t3d % index_tke

      ! 4th-order horizontal background filter, as for the other LES models
      h_mom_eddy_visc4   = config_visc4_2dsmag * config_len_disp**3
      h_theta_eddy_visc4 = h_mom_eddy_visc4

      do iCell = cellStart, cellEnd

         dx = config_len_disp / t3d % meshDensity(iCell)**0.25_RKIND

         do k = 1, nz
            dzw(k) = zgrid(k+1,iCell) - zgrid(k,iCell)
         end do
         dzm(1) = 0.5_RKIND * dzw(1)
         do k = 2, nz
            dzm(k) = 0.5_RKIND * (dzw(k) + dzw(k-1))
         end do

         !
         ! Velocity gradients at cell centers (as in les_models) and the slope of
         ! the coordinate surfaces
         !
         dudx(:) = 0.0_RKIND
         dudy(:) = 0.0_RKIND
         dvdx(:) = 0.0_RKIND
         dvdy(:) = 0.0_RKIND
         dwdx(:) = 0.0_RKIND
         dwdy(:) = 0.0_RKIND
         dzdx(:) = 0.0_RKIND
         dzdy(:) = 0.0_RKIND

         do iEdge = 1, nEdgesOnCell(iCell)
            ie = edgesOnCell(iEdge,iCell)
            cell1 = cellsOnEdge(1,ie)
            cell2 = cellsOnEdge(2,ie)
            do k = 1, nz
               dudx(k) = dudx(k) + deformation_coef_c2(iEdge,iCell)*u(k,ie) - deformation_coef_cs(iEdge,iCell)*v(k,ie)
               dudy(k) = dudy(k) + deformation_coef_cs(iEdge,iCell)*u(k,ie) - deformation_coef_s2(iEdge,iCell)*v(k,ie)
               dvdx(k) = dvdx(k) + deformation_coef_cs(iEdge,iCell)*u(k,ie) + deformation_coef_c2(iEdge,iCell)*v(k,ie)
               dvdy(k) = dvdy(k) + deformation_coef_s2(iEdge,iCell)*u(k,ie) + deformation_coef_cs(iEdge,iCell)*v(k,ie)
               zk = 0.25_RKIND*(zgrid(k,cell1) + zgrid(k+1,cell1) + zgrid(k,cell2) + zgrid(k+1,cell2))
               dzdx(k) = dzdx(k) + deformation_coef_c(iEdge,iCell)*zk
               dzdy(k) = dzdy(k) + deformation_coef_s(iEdge,iCell)*zk
            end do
            do k = 1, nz+1
               wk = 0.5_RKIND*(w(k,cell1) + w(k,cell2))
               dwdx(k) = dwdx(k) + deformation_coef_c(iEdge,iCell)*wk
               dwdy(k) = dwdy(k) + deformation_coef_s(iEdge,iCell)*wk
            end do
         end do

         do k = 1, nz
            dwdz(k) = (w(k+1,iCell) - w(k,iCell)) / dzw(k)
         end do
         do k = 2, nz-1
            rdz = 1.0_RKIND / (zgrid(k+2,iCell) + zgrid(k+1,iCell) - zgrid(k,iCell) - zgrid(k-1,iCell))
            dudz(k) = (uCell(k+1,iCell) - uCell(k-1,iCell)) * rdz
            dvdz(k) = (vCell(k+1,iCell) - vCell(k-1,iCell)) * rdz
         end do
         dudz(1)  = (uCell(2,iCell) - uCell(1,iCell)) / dzw(1)
         dvdz(1)  = (vCell(2,iCell) - vCell(1,iCell)) / dzw(1)
         dudz(nz) = (uCell(nz,iCell) - uCell(nz-1,iCell)) / dzw(nz-1)
         dvdz(nz) = (vCell(nz,iCell) - vCell(nz-1,iCell)) / dzw(nz-1)

         do k = 1, nz
            d11(k) = 2.0_RKIND * dudx(k)
            d22(k) = 2.0_RKIND * dvdy(k)
            d33(k) = 2.0_RKIND * dwdz(k)
            d12(k) = dudy(k) + dvdx(k)
            d13(k) = 0.5_RKIND*(dwdx(k) + dwdx(k+1)) + dudz(k)
            d23(k) = 0.5_RKIND*(dwdy(k) + dwdy(k+1)) + dvdz(k)
            alpha(k) = terrain_slope_factor(dzdx(k)*dx/dzw(k), dzdy(k)*dx/dzw(k))
         end do

         if (t3d % coupled) then

            !
            ! MYNN-EDMF coupled: horizontal diffusivities from MYNN-EDMF, vertical
            ! mixing in MYNN-EDMF
            !
            do k = 1, nz
               call mynn_horizontal_k(t3d % dku3d_h(k,iCell), t3d % dku3d_e(k,iCell), dx, dx, alpha(k), dt, &
                                      mix_upper_bound, eddy_visc_horz(k,iCell), t3d % eddy_diff_horz(k,iCell))
               eddy_visc_vert(k,iCell) = 0.0_RKIND
               t3d % eddy_diff_vert(k,iCell) = 0.0_RKIND
               t3d % def_2(k,iCell) = horizontal_deformation_sq(d11(k), d22(k), d12(k)**2)
            end do

         else

            !
            ! Stand-alone 3DTKE
            !
            do k = 1, nz
               scalars(index_tke,k,iCell) = max(0.0_RKIND, scalars(index_tke,k,iCell))
               tke(k) = scalars(index_tke,k,iCell)
               qv(k)  = scalars(index_qv,k,iCell)
               th(k)  = theta_m(k,iCell) / (1.0_RKIND + rvord * qv(k))
               rho(k) = rho_zz(k,iCell) * zz(k,iCell)
            end do

            call surface_fluxes(t3d, iCell, rho(1), qv(1), uCell(1,iCell), vCell(1,iCell), &
                                hfx, qfx, ust, br, wspd, rmol)
            cpm   = cp * (1.0_RKIND + 0.8_RKIND * qv(1))
            sflux = (hfx / cpm) / rho(1)

            call mynn_nonlocal_flux(nz, dx, dzw, uCell(:,iCell), vCell(:,iCell), th, qv, ep1, ust, sflux, &
                                    br, wspd, nlflux, gamu, gamv, hpbl, kpbl)

            ! theta at the surface and model top, extrapolated linearly from the lowest
            ! and highest two levels
            thsfc = th(1) - (th(2) - th(1)) * 0.5_RKIND * dzw(1) / dzm(2)
            thtop = th(nz) + (th(nz) - th(nz-1)) * 0.5_RKIND * dzw(nz) / dzm(nz)
            call mynn_dthdz_column(nz, dzw, dzm, th, thsfc, thtop, dthrdn)

            call mynn_free_atmos_length(nz, dzw, tke, th, elmin)
            call mynn_meso_length_scale(nz, dzw, tke, dthrdn, hpbl, elmin, rmol, sflux, dlk)

            pth1 = mynn_pthl(dx, hpbl)
            pu1  = mynn_pu(dx, hpbl)

            do k = 1, nz
               sqrt_tke = sqrt(tke(k))
               call mynn_sa_horizontal_k(d11(k), d22(k), d12(k), dx, alpha(k), sqrt_tke, &
                                         c_s_3dtke, c_k_3dtke, prandtl_3dtke, pth1, xkmh(k), xkhh(k))
               ! bound the explicit horizontal diffusion number for stability on the MPAS mesh
               xkmh(k) = min(xkmh(k), mix_upper_bound * dx * dx / dt / (alpha(k)*alpha(k)))
               xkhh(k) = min(xkhh(k), mix_upper_bound * dx * dx / dt / (alpha(k)*alpha(k)))
               call mynn_vertical_k(sqrt_tke, dzw(k), dthrdn(k), th(k), dlk(k), c_k_3dtke, pth1, pu1, &
                                    xkmv(k), xkhv(k), xkmv_meso(k))
               deltas  = (dx * dx * dzw(k))**(1.0_RKIND/3.0_RKIND)
               l_scale = mynn_l_scale(tke(k), bn2(k,iCell), deltas)
               l_diss(k) = mynn_dissipation_length(l_scale, deltas, dlk(k), pu1, c_k_3dtke, &
                                                  (k == 1 .or. k == nz))
            end do

            do k = 1, nz
               eddy_visc_horz(k,iCell)        = xkmh(k)
               eddy_visc_vert(k,iCell)        = xkmv(k)
               t3d % eddy_diff_horz(k,iCell)  = xkhh(k)
               t3d % eddy_diff_vert(k,iCell)  = xkhv(k)
               t3d % eddy_visc_meso(k,iCell)  = xkmv_meso(k)
               t3d % diss_length(k,iCell)     = l_diss(k)
               ! the nonlocal heat flux is used with the WRF indexing (flux of layer k at level k)
               t3d % nl_heat_flux(k,iCell)    = nlflux(k)
            end do
            t3d % nl_heat_flux(nz+1,iCell) = 0.0_RKIND
            t3d % gamu(iCell) = gamu
            t3d % gamv(iCell) = gamv
            t3d % hpbl(iCell) = hpbl

            !
            ! Shear and buoyancy production of TKE; the dissipation is implicit in
            ! tke3d_scalars. tend_scalars is applied once per time step.
            !
            if (dynamics_substep == 1) then
               do k = 1, nz
                  shear = 0.5_RKIND * xkmh(k) * (d11(k)**2 + d22(k)**2) + xkmh(k) * d12(k)**2  &
                        + 0.5_RKIND * xkmv(k) * d33(k)**2 + xkmv(k) * (d13(k)**2 + d23(k)**2)
                  if (k == 1) then
                     ! surface stress (WRF tke_shear, Cd = ust**2/|U|**2)
                     shear = shear + ust*ust/wspd * (uCell(1,iCell) * (uCell(2,iCell) - uCell(1,iCell))   &
                                                   + vCell(1,iCell) * (vCell(2,iCell) - vCell(1,iCell))) / dzm(2)
                     hflux = (hfx / cpm) / rho(1)
                     buoy  = -0.5_RKIND * (xkhv(1) * bn2(1,iCell) - gravity / th(1) * hflux)
                  else
                     buoy  = -mynn_buoyancy(xkhv(k), bn2(k,iCell), t3d % nl_heat_flux(k+1,iCell), &
                                           t3d % nl_heat_flux(k,iCell), th(k))
                  end if
                  tend_scalars(index_tke,k,iCell) = rho_zz(k,iCell) * (shear + buoy)
               end do
            end if

         end if

      end do
#else
      call mpas_log_write('config_les_model = ''mynn3dtke'' requires MPAS physics (DO_PHYSICS)', messageType=MPAS_LOG_CRIT)
#endif

   end subroutine tke3d_compute_k


   !-----------------------------------------------------------------------
   !  routine tke3d_implicit_u
   !
   !> \brief Implicit vertical diffusion of the normal velocity (stand-alone)
   !> \details
   !>  Follows the u/v solve of the WRF vertical_diffusion_implicit routine
   !>  with edge-averaged diffusivities, the surface drag ust**2/|V| and the
   !>  nonlocal momentum flux (gamu, gamv) projected on the edge normal.
   !>  Adds rho_edge*(u_new - u)/dt_dyn to tend_u_euler.
   !-----------------------------------------------------------------------
   subroutine tke3d_implicit_u(t3d, u, v, uCell, vCell, scalars, index_qv, rho_zz, zz, rho_edge, zgrid, &
                               fzm, fzp, eddy_visc_vert, angleEdge, cellsOnEdge, tend_u_euler,         &
                               edgeSolveStart, edgeSolveEnd, nCells, nEdges)

      use mpas_atm_dimensions, only : nVertLevels, num_scalars

      implicit none

      type (tke3d_type), intent(in) :: t3d
      integer, intent(in) :: index_qv, edgeSolveStart, edgeSolveEnd, nCells, nEdges
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(in) :: u, v, rho_edge
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: uCell, vCell, rho_zz, zz, eddy_visc_vert
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(in) :: scalars
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :: zgrid
      real (kind=RKIND), dimension(nVertLevels), intent(in) :: fzm, fzp
      real (kind=RKIND), dimension(nEdges+1), intent(in) :: angleEdge
      integer, dimension(2,nEdges+1), intent(in) :: cellsOnEdge
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: tend_u_euler

#ifdef DO_PHYSICS
      integer :: iEdge, cell1, cell2, k, nz
      real (kind=RKIND), dimension(nVertLevels) :: a, b, c, d, rho, dzw
      real (kind=RKIND), dimension(nVertLevels+1) :: rdzm, kface_s, kface_m
      real (kind=RKIND) :: rhoavg, rdz_w, tao, gam, ust1, ust2, hfx, qfx, br, wspd, rmol, v0, dt

      nz = nVertLevels
      dt = t3d % dt_dyn

      do iEdge = edgeSolveStart, edgeSolveEnd
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)

         do k = 1, nz
            rho(k) = 0.5_RKIND * (rho_zz(k,cell1)*zz(k,cell1) + rho_zz(k,cell2)*zz(k,cell2))
            dzw(k) = 0.5_RKIND * (zgrid(k+1,cell1) - zgrid(k,cell1) + zgrid(k+1,cell2) - zgrid(k,cell2))
         end do
         rdzm(1) = 0.0_RKIND
         rdzm(nz+1) = 0.0_RKIND
         kface_s(1) = 0.0_RKIND
         kface_s(nz+1) = 0.0_RKIND
         kface_m(1) = 0.0_RKIND
         kface_m(nz+1) = 0.0_RKIND
         do k = 2, nz
            rdzm(k) = 2.0_RKIND / (0.5_RKIND*(zgrid(k+1,cell1) - zgrid(k-1,cell1))  &
                                 + 0.5_RKIND*(zgrid(k+1,cell2) - zgrid(k-1,cell2)))
            rhoavg = fzm(k) * rho(k) + fzp(k) * rho(k-1)
            kface_s(k) = 0.5_RKIND * rhoavg * (fzm(k) * (eddy_visc_vert(k,cell1) + eddy_visc_vert(k,cell2))       &
                                             + fzp(k) * (eddy_visc_vert(k-1,cell1) + eddy_visc_vert(k-1,cell2)))
            kface_m(k) = 0.5_RKIND * rhoavg * (fzm(k) * (t3d % eddy_visc_meso(k,cell1) + t3d % eddy_visc_meso(k,cell2)) &
                                             + fzp(k) * (t3d % eddy_visc_meso(k-1,cell1) + t3d % eddy_visc_meso(k-1,cell2)))
         end do

         call surface_fluxes(t3d, cell1, rho_zz(1,cell1)*zz(1,cell1), scalars(index_qv,1,cell1), &
                             uCell(1,cell1), vCell(1,cell1), hfx, qfx, ust1, br, wspd, rmol)
         call surface_fluxes(t3d, cell2, rho_zz(1,cell2)*zz(1,cell2), scalars(index_qv,1,cell2), &
                             uCell(1,cell2), vCell(1,cell2), hfx, qfx, ust2, br, wspd, rmol)
         v0  = sqrt(u(1,iEdge)**2 + v(1,iEdge)**2) + eps_wind
         tao = (0.5_RKIND*(ust1 + ust2))**2 * rho(1) / v0

         gam = 0.5_RKIND * ((t3d % gamu(cell1) + t3d % gamu(cell2)) * cos(angleEdge(iEdge))  &
                          + (t3d % gamv(cell1) + t3d % gamv(cell2)) * sin(angleEdge(iEdge)))

         k = 1
         rdz_w = 1.0_RKIND / (rho(k) * dzw(k))
         a(k) = 0.0_RKIND
         b(k) = 1.0_RKIND + rdz_w * (rdzm(k+1) * kface_s(k+1) + tao) * dt
         c(k) = -rdz_w * rdzm(k+1) * kface_s(k+1) * dt
         d(k) = u(k,iEdge)
         do k = 2, nz-1
            rdz_w = 1.0_RKIND / (rho(k) * dzw(k))
            a(k) = -rdz_w * rdzm(k) * kface_s(k) * dt
            b(k) = 1.0_RKIND + rdz_w * (rdzm(k+1) * kface_s(k+1) + rdzm(k) * kface_s(k)) * dt
            c(k) = -rdz_w * rdzm(k+1) * kface_s(k+1) * dt
            d(k) = -rdz_w * (kface_m(k+1) - kface_m(k)) * dt * gam + u(k,iEdge)
         end do
         a(nz) = 0.0_RKIND
         b(nz) = 1.0_RKIND
         c(nz) = 0.0_RKIND
         d(nz) = u(nz,iEdge)

         call tridiag(nz, a, b, c, d)

         do k = 1, nz
            tend_u_euler(k,iEdge) = tend_u_euler(k,iEdge) + rho_edge(k,iEdge) * (d(k) - u(k,iEdge)) / dt
         end do
      end do
#endif

   end subroutine tke3d_implicit_u


   !-----------------------------------------------------------------------
   !  routine tke3d_implicit_w
   !
   !> \brief Implicit vertical diffusion of w (stand-alone)
   !> \details
   !>  Follows the w solve of the WRF vertical_diffusion_implicit routine,
   !>  which uses the horizontal eddy viscosity; w = 0 is assumed at the
   !>  lowest and highest w levels. Adds the rho_zz-weighted increment over
   !>  dt_dyn to tend_w_euler.
   !-----------------------------------------------------------------------
   subroutine tke3d_implicit_w(t3d, w, rho_zz, zz, zgrid, fzm, fzp, eddy_visc_horz, tend_w_euler, &
                               cellSolveStart, cellSolveEnd, nCells)

      use mpas_atm_dimensions, only : nVertLevels

      implicit none

      type (tke3d_type), intent(in) :: t3d
      integer, intent(in) :: cellSolveStart, cellSolveEnd, nCells
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :: w, zgrid
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: rho_zz, zz, eddy_visc_horz
      real (kind=RKIND), dimension(nVertLevels), intent(in) :: fzm, fzp
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout) :: tend_w_euler

#ifdef DO_PHYSICS
      integer :: iCell, k, nz, nw
      real (kind=RKIND), dimension(nVertLevels) :: a, b, c, d, kmass, rdzw
      real (kind=RKIND) :: rdz_z, rho_face, dt

      nz = nVertLevels
      nw = nz - 1
      dt = t3d % dt_dyn

      do iCell = cellSolveStart, cellSolveEnd
         do k = 1, nz
            kmass(k) = eddy_visc_horz(k,iCell) * rho_zz(k,iCell) * zz(k,iCell)
            rdzw(k) = 1.0_RKIND / (zgrid(k+1,iCell) - zgrid(k,iCell))
         end do
         do k = 2, nz
            rho_face = fzm(k) * rho_zz(k,iCell) * zz(k,iCell) + fzp(k) * rho_zz(k-1,iCell) * zz(k-1,iCell)
            rdz_z = 2.0_RKIND / (rho_face * (zgrid(k+1,iCell) - zgrid(k-1,iCell)))
            a(k-1) = -rdz_z * rdzw(k-1) * kmass(k-1) * dt
            b(k-1) = 1.0_RKIND + rdz_z * (rdzw(k) * kmass(k) + rdzw(k-1) * kmass(k-1)) * dt
            c(k-1) = -rdz_z * rdzw(k) * kmass(k) * dt
            d(k-1) = w(k,iCell)
         end do

         call tridiag(nw, a(1:nw), b(1:nw), c(1:nw), d(1:nw))

         do k = 2, nz
            tend_w_euler(k,iCell) = tend_w_euler(k,iCell) &
                                  + (fzm(k) * rho_zz(k,iCell) + fzp(k) * rho_zz(k-1,iCell)) * (d(k-1) - w(k,iCell)) / dt
         end do
      end do
#endif

   end subroutine tke3d_implicit_w


   !-----------------------------------------------------------------------
   !  routine tke3d_scalars
   !
   !> \brief theta_m, scalar and TKE mixing of the 3D-TKE option
   !> \details
   !>  Coupled: def_3, the horizontal transport of the MYNN TKE (qke/2) with
   !>  the horizontal diffusivity, for MYNN-EDMF (m2 s-3).
   !>  Stand-alone: implicit vertical diffusion of theta_m (every dynamics
   !>  substep, over dt_dyn) with the nonlocal heat flux and surface fluxes; at
   !>  the first dynamics substep (over dt), horizontal diffusion of TKE with
   !>  2*Km, and implicit vertical diffusion of the moist species (qv with the
   !>  surface moisture flux), of the other scalars when mix_scalars is set,
   !>  and of TKE with implicit dissipation.
   !-----------------------------------------------------------------------
   subroutine tke3d_scalars(t3d, dynamics_substep, dt, mix_scalars, moist_start, moist_end, index_qv, &
                            theta_m, scalars, uCell, vCell, rho_zz, zz, zgrid, fzm, fzp, rho_edge,   &
                            eddy_visc_horz, eddy_visc_vert,                                          &
                            nEdgesOnCell, edgesOnCell, cellsOnEdge, edgesOnCell_sign,                &
                            invAreaCell, invDcEdge, dvEdge, meshScalingDel2,                         &
                            tend_theta_euler, tend_scalars,                                          &
                            cellSolveStart, cellSolveEnd, nCells, nEdges)

      use mpas_atm_dimensions, only : nVertLevels, maxEdges, num_scalars

      implicit none

      type (tke3d_type), intent(in) :: t3d
      integer, intent(in) :: dynamics_substep, moist_start, moist_end, index_qv
      integer, intent(in) :: cellSolveStart, cellSolveEnd, nCells, nEdges
      real (kind=RKIND), intent(in) :: dt
      logical, intent(in) :: mix_scalars
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: theta_m, uCell, vCell, rho_zz, zz
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: eddy_visc_horz, eddy_visc_vert
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(in) :: scalars
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :: zgrid
      real (kind=RKIND), dimension(nVertLevels), intent(in) :: fzm, fzp
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(in) :: rho_edge
      integer, dimension(nCells+1), intent(in) :: nEdgesOnCell
      integer, dimension(maxEdges,nCells+1), intent(in) :: edgesOnCell
      integer, dimension(2,nEdges+1), intent(in) :: cellsOnEdge
      real (kind=RKIND), dimension(maxEdges,nCells+1), intent(in) :: edgesOnCell_sign
      real (kind=RKIND), dimension(nCells+1), intent(in) :: invAreaCell
      real (kind=RKIND), dimension(nEdges+1), intent(in) :: invDcEdge, dvEdge, meshScalingDel2
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: tend_theta_euler
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(inout) :: tend_scalars

#ifdef DO_PHYSICS
      integer :: iCell, i, iEdge, cell1, cell2, k, nz, iScalar, index_tke
      real (kind=RKIND), dimension(nVertLevels) :: a, b, c, d, rho, dzw, var, flux
      real (kind=RKIND), dimension(nVertLevels+1) :: rdzm, kface, nlrho
      real (kind=RKIND) :: edge_sign, rdz_w, qfac, cpm, hfx, qfx, ust, br, wspd, rmol, beta, tke1, tke2
      real (kind=RKIND) :: dt_dyn

      nz = nVertLevels
      dt_dyn = t3d % dt_dyn

      if (t3d % coupled) then

         !
         ! def_3: horizontal transport of the MYNN TKE, divided by rho_zz
         !
         do iCell = cellSolveStart, cellSolveEnd
            flux(:) = 0.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
               edge_sign = invAreaCell(iCell) * edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * invDcEdge(iEdge) &
                         * meshScalingDel2(iEdge)
               do k = 1, nz
                  if (t3d % index_qke_adv > 0) then
                     tke1 = mynn_tke(scalars(t3d % index_qke_adv,k,cell1))
                     tke2 = mynn_tke(scalars(t3d % index_qke_adv,k,cell2))
                  else
                     tke1 = mynn_tke(t3d % qke(k,cell1))
                     tke2 = mynn_tke(t3d % qke(k,cell2))
                  end if
                  flux(k) = flux(k) + edge_sign * rho_edge(k,iEdge) * (tke2 - tke1)                    &
                                    * 0.5_RKIND * (t3d % eddy_diff_horz(k,cell1) + t3d % eddy_diff_horz(k,cell2))
               end do
            end do
            do k = 1, nz
               t3d % def_3(k,iCell) = flux(k) / rho_zz(k,iCell)
            end do
         end do

         return

      end if

      index_tke = t3d % index_tke

      do iCell = cellSolveStart, cellSolveEnd

         do k = 1, nz
            rho(k) = rho_zz(k,iCell) * zz(k,iCell)
            dzw(k) = zgrid(k+1,iCell) - zgrid(k,iCell)
         end do
         rdzm(1) = 0.0_RKIND
         rdzm(nz+1) = 0.0_RKIND
         do k = 2, nz
            rdzm(k) = 2.0_RKIND / (zgrid(k+1,iCell) - zgrid(k-1,iCell))
         end do

         call surface_fluxes(t3d, iCell, rho(1), scalars(index_qv,1,iCell), uCell(1,iCell), vCell(1,iCell), &
                             hfx, qfx, ust, br, wspd, rmol)
         cpm = cp * (1.0_RKIND + 0.8_RKIND * scalars(index_qv,1,iCell))

         !
         ! diffusivity for heat and scalars at w levels
         !
         kface(1) = 0.0_RKIND
         kface(nz+1) = 0.0_RKIND
         nlrho(1) = 0.0_RKIND
         nlrho(nz+1) = 0.0_RKIND
         do k = 2, nz
            kface(k) = (fzm(k) * t3d % eddy_diff_vert(k,iCell) + fzp(k) * t3d % eddy_diff_vert(k-1,iCell)) &
                     * (fzm(k) * rho(k) + fzp(k) * rho(k-1))
            nlrho(k) = t3d % nl_heat_flux(k,iCell) * (fzm(k) * rho(k) + fzp(k) * rho(k-1))
         end do

         !
         ! theta_m, with the nonlocal heat flux and the surface heat and moisture fluxes
         !
         do k = 1, nz
            var(k) = theta_m(k,iCell)
         end do
         call diffusion_coefs(nz, dt_dyn, rho, dzw, rdzm, kface, a, b, c)
         qfac = 1.0_RKIND + rvord * scalars(index_qv,1,iCell)
         rdz_w = 1.0_RKIND / (rho(1) * dzw(1))
         d(1) = var(1) - dt_dyn * rdz_w * nlrho(2) * qfac                                          &
              + dt_dyn * rdz_w * (qfac * hfx / cpm + rvord * theta_m(1,iCell) / qfac * qfx)
         do k = 2, nz-1
            qfac = 1.0_RKIND + rvord * scalars(index_qv,k,iCell)
            rdz_w = 1.0_RKIND / (rho(k) * dzw(k))
            d(k) = -rdz_w * (nlrho(k+1) - nlrho(k)) * qfac * dt_dyn + var(k)
         end do
         d(nz) = var(nz)
         call tridiag(nz, a, b, c, d)
         do k = 1, nz
            tend_theta_euler(k,iCell) = tend_theta_euler(k,iCell) + rho_zz(k,iCell) * (d(k) - var(k)) / dt_dyn
         end do

         if (dynamics_substep /= 1) cycle

         !
         ! moist species, and the other scalars when scalar mixing is requested
         !
         call diffusion_coefs(nz, dt, rho, dzw, rdzm, kface, a, b, c)
         do iScalar = 1, num_scalars
            if (iScalar == index_tke) cycle
            if (.not. mix_scalars .and. (iScalar < moist_start .or. iScalar > moist_end)) cycle
            do k = 1, nz
               var(k) = scalars(iScalar,k,iCell)
               d(k) = var(k)
            end do
            if (iScalar == index_qv) d(1) = d(1) + dt * qfx / (rho(1) * dzw(1))
            flux(:) = c(:)
            call tridiag(nz, a, b, flux, d)
            do k = 1, nz
               tend_scalars(iScalar,k,iCell) = tend_scalars(iScalar,k,iCell) + rho_zz(k,iCell) * (d(k) - var(k)) / dt
            end do
         end do

         !
         ! horizontal diffusion of TKE with 2*Km
         !
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            edge_sign = invAreaCell(iCell) * edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * invDcEdge(iEdge) &
                      * meshScalingDel2(iEdge)
            do k = 1, nz
               tend_scalars(index_tke,k,iCell) = tend_scalars(index_tke,k,iCell)                                 &
                    + edge_sign * rho_edge(k,iEdge) * (scalars(index_tke,k,cell2) - scalars(index_tke,k,cell1))  &
                    * (eddy_visc_horz(k,cell1) + eddy_visc_horz(k,cell2))
            end do
         end do

         !
         ! TKE: vertical diffusion with 2*Km and implicit dissipation (as in WRF)
         !
         kface(1) = 0.0_RKIND
         kface(nz+1) = 0.0_RKIND
         do k = 2, nz
            kface(k) = (fzm(k) * 2.0_RKIND * eddy_visc_vert(k,iCell) + fzp(k) * 2.0_RKIND * eddy_visc_vert(k-1,iCell)) &
                     * (fzm(k) * rho(k) + fzp(k) * rho(k-1))
         end do
         do k = 1, nz-1
            var(k) = scalars(index_tke,k,iCell)
            rdz_w = 1.0_RKIND / (rho(k) * dzw(k))
            beta = 0.0_RKIND
            if (t3d % diss_length(k,iCell) /= 0.0_RKIND) beta = 1.5_RKIND * sqrt(var(k)) / t3d % diss_length(k,iCell)
            a(k) = -2.0_RKIND * kface(k) * dt * rdz_w * rdzm(k)
            b(k) = 1.0_RKIND + 2.0_RKIND * dt * rdz_w * (rdzm(k) * kface(k) + rdzm(k+1) * kface(k+1)) + dt * beta
            c(k) = -2.0_RKIND * kface(k+1) * dt * rdzm(k+1) * rdz_w
            d(k) = var(k)
            if (t3d % diss_length(k,iCell) /= 0.0_RKIND) &
               d(k) = d(k) + 0.5_RKIND * dt * var(k)**1.5_RKIND / t3d % diss_length(k,iCell)
         end do
         var(nz) = scalars(index_tke,nz,iCell)
         a(nz) = 0.0_RKIND
         b(nz) = 1.0_RKIND
         c(nz) = 0.0_RKIND
         d(nz) = 0.0_RKIND
         call tridiag(nz, a, b, c, d)
         do k = 1, nz
            tend_scalars(index_tke,k,iCell) = tend_scalars(index_tke,k,iCell) + rho_zz(k,iCell) * (d(k) - var(k)) / dt
         end do

      end do
#endif

   end subroutine tke3d_scalars


#ifdef DO_PHYSICS
   !-----------------------------------------------------------------------
   !  Tridiagonal coefficients of the WRF implicit diffusion of a mass-level
   !  variable, kface being rho*K at the w levels (zero at the surface and
   !  top). The highest level is not mixed.
   !-----------------------------------------------------------------------
   pure subroutine diffusion_coefs(nz, dt, rho, dzw, rdzm, kface, a, b, c)

      implicit none

      integer, intent(in) :: nz
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), dimension(nz), intent(in) :: rho, dzw
      real (kind=RKIND), dimension(nz+1), intent(in) :: rdzm, kface
      real (kind=RKIND), dimension(nz), intent(out) :: a, b, c

      integer :: k
      real (kind=RKIND) :: rdz_w

      do k = 1, nz-1
         rdz_w = 1.0_RKIND / (rho(k) * dzw(k))
         a(k) = -rdz_w * rdzm(k) * kface(k) * dt
         b(k) = 1.0_RKIND + rdz_w * (rdzm(k+1) * kface(k+1) + rdzm(k) * kface(k)) * dt
         c(k) = -rdz_w * rdzm(k+1) * kface(k+1) * dt
      end do
      a(1)  = 0.0_RKIND
      a(nz) = 0.0_RKIND
      b(nz) = 1.0_RKIND
      c(nz) = 0.0_RKIND

   end subroutine diffusion_coefs
#endif

end module mpas_atm_3dtke
