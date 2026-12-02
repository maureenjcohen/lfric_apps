!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
! Some of the content of this file has been produced with the assistance of
! Anthropic Claude Opus 5.5 (Claude Code).
!-----------------------------------------------------------------------------
!> @brief Vertical eddy diffusion of one Venus cloud tracer.
!>
!> @details Diffusion of a mass mixing ratio q with the eddy diffusivity of
!!          Karyu et al. (2023) Fig. 1a: kz_lower at and below kz_z_lower,
!!          kz_upper at and above kz_z_upper, log-linear in height between.
!!
!!          Flux form between the control volumes of the Wtheta levels
!!          (venus_cloud_constants_mod, wtheta_air_mass). The flux through
!!          the W3 point of each layer is rho K dq/dz there, with rho the W3
!!          density and dq/dz the difference across the layer. The step is
!!          backward Euler, solved as a tridiagonal system, so it is stable
!!          at any timestep and keeps q positive. No flux passes through the
!!          bottom or top of the model, so the column mass is conserved and
!!          a uniform profile is unchanged.
module venus_cloud_diffusion_kernel_mod

  use argument_mod,      only : arg_type,                              &
                                GH_FIELD, GH_SCALAR,                   &
                                GH_REAL, GH_LOGICAL,                   &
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
  type, public, extends(kernel_type) :: venus_cloud_diffusion_kernel_type
    private
    type(arg_type) :: meta_args(8) = (/                                      &
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! tracer
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! rho_in_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      W3),                  & ! rho
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! height_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      W3),                  & ! height_w3
         arg_type(GH_SCALAR, GH_REAL,    GH_READ),                           & ! planet_radius
         arg_type(GH_SCALAR, GH_LOGICAL, GH_READ),                           & ! shallow
         arg_type(GH_SCALAR, GH_REAL,    GH_READ)                            & ! dt
         /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: venus_cloud_diffusion_code
  end type

  !---------------------------------------------------------------------------
  ! Contained functions/subroutines
  !---------------------------------------------------------------------------
  public :: venus_cloud_diffusion_code
  public :: eddy_diffusivity

contains

  !> @brief Diffuse one tracer in one column.
  !> @param[in]     nlayers        Number of layers
  !> @param[in,out] tracer         Mass mixing ratio of the tracer
  !> @param[in]     rho_in_wth     Air density at Wtheta points (kg m-3)
  !> @param[in]     rho            Air density at W3 points (kg m-3)
  !> @param[in]     height_wth     Height of Wtheta points above the
  !!                               planet's mean radius (m)
  !> @param[in]     height_w3      Height of W3 points above the planet's
  !!                               mean radius (m)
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
  subroutine venus_cloud_diffusion_code( nlayers,                          &
                                         tracer,                           &
                                         rho_in_wth, rho,                  &
                                         height_wth, height_w3,            &
                                         planet_radius, shallow, dt,       &
                                         ndf_wth, undf_wth, map_wth,       &
                                         ndf_w3, undf_w3, map_w3 )

    use venus_cloud_constants_mod, only : shell_area_factor, wtheta_air_mass

    implicit none

    ! Arguments
    integer(kind=i_def), intent(in) :: nlayers
    integer(kind=i_def), intent(in) :: ndf_wth, undf_wth
    integer(kind=i_def), intent(in) :: ndf_w3, undf_w3
    integer(kind=i_def), intent(in) :: map_wth(ndf_wth)
    integer(kind=i_def), intent(in) :: map_w3(ndf_w3)

    real(kind=r_def), dimension(undf_wth), intent(inout) :: tracer
    real(kind=r_def), dimension(undf_wth), intent(in)    :: rho_in_wth,    &
                                                            height_wth
    real(kind=r_def), dimension(undf_w3),  intent(in)    :: rho, height_w3
    real(kind=r_def),                      intent(in)    :: planet_radius
    logical(kind=l_def),                   intent(in)    :: shallow
    real(kind=r_def),                      intent(in)    :: dt

    ! Internal variables
    integer(kind=i_def) :: k
    real(kind=r_def)    :: q(0:nlayers), air_mass(0:nlayers)
    real(kind=r_def)    :: z_wth(0:nlayers), rho_wth(0:nlayers)
    real(kind=r_def)    :: z_w3(0:nlayers-1)
    ! dt times the exchange coefficient across each layer (kg m-2)
    real(kind=r_def)    :: exchange(0:nlayers-1)
    ! Tridiagonal system: sub-, main and super-diagonal, right-hand side
    real(kind=r_def)    :: lower(0:nlayers), diag(0:nlayers)
    real(kind=r_def)    :: upper(0:nlayers), rhs(0:nlayers)
    real(kind=r_def)    :: factor

    do k = 0, nlayers
      q(k)       = tracer(map_wth(1) + k)
      z_wth(k)   = height_wth(map_wth(1) + k)
      rho_wth(k) = rho_in_wth(map_wth(1) + k)
    end do
    do k = 0, nlayers - 1
      z_w3(k) = height_w3(map_w3(1) + k)
    end do

    call wtheta_air_mass( nlayers, rho_wth, z_wth, z_w3, planet_radius, &
                          shallow, air_mass )

    do k = 0, nlayers - 1
      exchange(k) = dt * rho(map_w3(1) + k) * eddy_diffusivity( z_w3(k) ) &
                    * shell_area_factor( z_w3(k), planet_radius, shallow )  &
                    / ( z_wth(k+1) - z_wth(k) )
    end do

    do k = 0, nlayers
      lower(k) = 0.0_r_def
      upper(k) = 0.0_r_def
      diag(k)  = air_mass(k)
      if ( k > 0 ) then
        lower(k) = -exchange(k-1)
        diag(k)  = diag(k) + exchange(k-1)
      end if
      if ( k < nlayers ) then
        upper(k) = -exchange(k)
        diag(k)  = diag(k) + exchange(k)
      end if
      rhs(k) = air_mass(k) * q(k)
    end do

    ! Thomas algorithm: forward elimination, then back substitution
    do k = 1, nlayers
      factor  = lower(k) / diag(k-1)
      diag(k) = diag(k) - factor * upper(k-1)
      rhs(k)  = rhs(k)  - factor * rhs(k-1)
    end do
    q(nlayers) = rhs(nlayers) / diag(nlayers)
    do k = nlayers - 1, 0, -1
      q(k) = ( rhs(k) - upper(k) * q(k+1) ) / diag(k)
    end do

    do k = 0, nlayers
      tracer(map_wth(1) + k) = q(k)
    end do

  end subroutine venus_cloud_diffusion_code

  !> @brief Eddy diffusivity at a height (Karyu et al. 2023, Fig. 1a).
  !> @param[in] height  Height above the planet's mean radius (m)
  !> @return    kz      Eddy diffusivity (m2 s-1)
  function eddy_diffusivity( height ) result( kz )

    use venus_cloud_config_mod, only : kz_lower, kz_upper, &
                                       kz_z_lower, kz_z_upper

    implicit none

    real(kind=r_def), intent(in) :: height
    real(kind=r_def)             :: kz

    if ( height <= kz_z_lower ) then
      kz = kz_lower
    else if ( height >= kz_z_upper ) then
      kz = kz_upper
    else
      kz = exp( log( kz_lower ) + ( height - kz_z_lower )               &
                / ( kz_z_upper - kz_z_lower )                           &
                * ( log( kz_upper ) - log( kz_lower ) ) )
    end if

  end function eddy_diffusivity

end module venus_cloud_diffusion_kernel_mod
