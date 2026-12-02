!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
! Some of the content of this file has been produced with the assistance of
! Anthropic Claude Opus 5.5 (Claude Code).
!-----------------------------------------------------------------------------
!> @brief Sedimentation of one Venus cloud mode.
!>
!> @details Droplets fall at the Stokes speed with the Kasten (1968) slip
!!          correction (Karyu et al. 2023, Eq. 5), using the mode's
!!          effective radius and droplet density, the dynamic viscosity of
!!          CO2 and its kinetic mean free path at each level.
!!
!!          The fall is a first-order upwind flux in flux form between the
!!          control volumes of the Wtheta levels (venus_cloud_constants_mod,
!!          wtheta_air_mass). Each level's flux through the W3 point below
!!          it uses that level's fall speed and mixing ratio. Nothing falls
!!          through the bottom of the model or enters through the top, so
!!          the column mass is conserved. The flux out of a level is limited
!!          to the level's content, which keeps the scheme positive at any
!!          timestep.
module venus_cloud_sedimentation_kernel_mod

  use argument_mod,      only : arg_type,                              &
                                GH_FIELD, GH_SCALAR,                   &
                                GH_REAL, GH_INTEGER, GH_LOGICAL,       &
                                GH_READ, GH_READWRITE,                 &
                                CELL_COLUMN
  use constants_mod,     only : r_def, i_def, l_def
  use fs_continuity_mod, only : W3, Wtheta
  use kernel_mod,        only : kernel_type

  implicit none

  private

  !---------------------------------------------------------------------------
  ! Public types
  !---------------------------------------------------------------------------
  !> The type declaration for the kernel. Contains the metadata needed by the
  !> Psy layer.
  type, public, extends(kernel_type) :: venus_cloud_sedimentation_kernel_type
    private
    type(arg_type) :: meta_args(11) = (/                                     &
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! cloud_mode
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! pressure_in_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! temperature_in_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! rho_in_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! height_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      W3),                  & ! height_w3
         arg_type(GH_SCALAR, GH_INTEGER, GH_READ),                           & ! mode
         arg_type(GH_SCALAR, GH_REAL,    GH_READ),                           & ! gravity
         arg_type(GH_SCALAR, GH_REAL,    GH_READ),                           & ! planet_radius
         arg_type(GH_SCALAR, GH_LOGICAL, GH_READ),                           & ! shallow
         arg_type(GH_SCALAR, GH_REAL,    GH_READ)                            & ! dt
         /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: venus_cloud_sedimentation_code
  end type

  !---------------------------------------------------------------------------
  ! Contained functions/subroutines
  !---------------------------------------------------------------------------
  public :: venus_cloud_sedimentation_code

contains

  !> @brief Sediment one cloud mode in one column.
  !> @param[in]     nlayers        Number of layers
  !> @param[in,out] cloud_mode     Acid mass mixing ratio of the mode
  !> @param[in]     pressure       Pressure at Wtheta points (Pa)
  !> @param[in]     temperature    Temperature at Wtheta points (K)
  !> @param[in]     rho_in_wth     Air density at Wtheta points (kg m-3)
  !> @param[in]     height_wth     Height of Wtheta points above the
  !!                               planet's mean radius (m)
  !> @param[in]     height_w3      Height of W3 points above the planet's
  !!                               mean radius (m)
  !> @param[in]     mode           Mode index: 1, 2, 3 or 4 for modes 1, 2,
  !!                               2', 3
  !> @param[in]     gravity        Gravitational acceleration (m s-2)
  !> @param[in]     planet_radius  Mean radius of the planet (m)
  !> @param[in]     shallow        True for the shallow-atmosphere geometry
  !> @param[in]     dt             Timestep (s)
  !> @param[in]     ndf_wth        Number of DOFs per cell for Wtheta
  !> @param[in]     undf_wth       Number of unique DOFs for Wtheta
  !> @param[in]     map_wth        Dofmap for the cell at the base of the
  !!                               column for Wtheta
  !> @param[in]     ndf_w3         Number of DOFs per cell for W3
  !> @param[in]     undf_w3        Number of unique DOFs for W3
  !> @param[in]     map_w3         Dofmap for the cell at the base of the
  !!                               column for W3
  subroutine venus_cloud_sedimentation_code( nlayers,                      &
                                             cloud_mode,                   &
                                             pressure, temperature,        &
                                             rho_in_wth,                   &
                                             height_wth, height_w3,        &
                                             mode, gravity,                &
                                             planet_radius, shallow, dt,   &
                                             ndf_wth, undf_wth, map_wth,   &
                                             ndf_w3, undf_w3, map_w3 )

    use venus_cloud_config_mod,    only : mode_median_radius, mode_sigma,  &
                                          mode_density
    use venus_cloud_constants_mod, only : co2_viscosity,                   &
                                          co2_mean_free_path,              &
                                          fall_speed, effective_radius,    &
                                          shell_area_factor,               &
                                          wtheta_air_mass

    implicit none

    ! Arguments
    integer(kind=i_def), intent(in) :: nlayers
    integer(kind=i_def), intent(in) :: ndf_wth, undf_wth
    integer(kind=i_def), intent(in) :: ndf_w3, undf_w3
    integer(kind=i_def), intent(in) :: map_wth(ndf_wth)
    integer(kind=i_def), intent(in) :: map_w3(ndf_w3)

    real(kind=r_def), dimension(undf_wth), intent(inout) :: cloud_mode
    real(kind=r_def), dimension(undf_wth), intent(in)    :: pressure,      &
                                                            temperature,   &
                                                            rho_in_wth,    &
                                                            height_wth
    real(kind=r_def), dimension(undf_w3),  intent(in)    :: height_w3
    integer(kind=i_def),                   intent(in)    :: mode
    real(kind=r_def),                      intent(in)    :: gravity
    real(kind=r_def),                      intent(in)    :: planet_radius
    logical(kind=l_def),                   intent(in)    :: shallow
    real(kind=r_def),                      intent(in)    :: dt

    ! Internal variables
    integer(kind=i_def) :: k, idx
    real(kind=r_def)    :: r_eff, eta, speed, swept
    real(kind=r_def)    :: q(0:nlayers), air_mass(0:nlayers)
    real(kind=r_def)    :: z_wth(0:nlayers), rho(0:nlayers)
    real(kind=r_def)    :: z_w3(0:nlayers-1)
    ! Acid mass per unit area falling through the W3 point of each layer
    real(kind=r_def)    :: flux(0:nlayers-1)

    do k = 0, nlayers
      idx = map_wth(1) + k
      q(k)     = cloud_mode(idx)
      z_wth(k) = height_wth(idx)
      rho(k)   = rho_in_wth(idx)
    end do
    do k = 0, nlayers - 1
      z_w3(k) = height_w3(map_w3(1) + k)
    end do

    call wtheta_air_mass( nlayers, rho, z_wth, z_w3, planet_radius, &
                          shallow, air_mass )

    r_eff = effective_radius( mode_median_radius(mode), mode_sigma(mode) )

    ! Flux through layer k comes from the Wtheta level above it, k + 1
    do k = 0, nlayers - 1
      idx = map_wth(1) + k + 1
      eta   = co2_viscosity( temperature(idx) )
      speed = fall_speed( r_eff, mode_density(mode), eta,                  &
                          co2_mean_free_path( eta, pressure(idx),          &
                                              temperature(idx) ),          &
                          gravity )
      swept = rho(k+1) * speed * dt                                         &
              * shell_area_factor( z_w3(k), planet_radius, shallow )
      flux(k) = min( swept, air_mass(k+1) ) * q(k+1)
    end do

    do k = 0, nlayers
      if ( k < nlayers ) q(k) = q(k) + flux(k)   / air_mass(k)
      if ( k > 0 )       q(k) = q(k) - flux(k-1) / air_mass(k)
    end do

    do k = 0, nlayers
      cloud_mode(map_wth(1) + k) = max( q(k), 0.0_r_def )
    end do

  end subroutine venus_cloud_sedimentation_code

end module venus_cloud_sedimentation_kernel_mod
