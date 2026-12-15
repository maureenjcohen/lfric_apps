!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
! Some of the content of this file has been produced with the assistance of
! Anthropic Claude Opus 5.5 (Claude Code).
!-----------------------------------------------------------------------------
!> @brief Sulphur chemistry and SO2 relaxation of the Venus cloud scheme.
!>
!> @details Reactions of Karyu et al. (2023) Table 3:
!!            R1  SO2 + O + M   -> SO3 + M
!!            R2  SO3 + 2 H2O   -> H2SO4 + H2O
!!            R3  H2SO4 + H2O   -> SO3 + 2 H2O
!!            R4  SO3 + CO      -> SO2 + CO2
!!          O and CO are prescribed: O is a profile at solar zenith angle 0
!!          scaled by the cosine of the zenith angle, zero on the night side;
!!          CO is a fixed profile. H2O, CO and T are held fixed over the step,
!!          so every reaction is first order in the sulphur species.
!!
!!          R1 is applied first, as exact first-order decay of SO2. R2-R4
!!          then form a linear system in SO3 and H2SO4, solved exactly over
!!          the step: R2 and R3 are faster than the timestep over much of the
!!          atmosphere, and the exact solution is stable at any timestep.
!!          Sulphur lost from SO3 and H2SO4 goes to SO2, so sulphur is
!!          conserved. H2O changes by one molecule per H2SO4 formed or
!!          destroyed, and the H2SO4 formed in a step is limited to the H2O
!!          present, so hydrogen is conserved too. Finally SO2 relaxes
!!          towards its reference profile with time scale so2_relax_time
!!          (Karyu Eq. 6, with the sign that makes it a relaxation).
!!
!!          The reactions see only the non-negative part of SO2, SO3 and
!!          H2SO4, and each species changes by the reaction increments, so a
!!          negative input drives no reaction and S and H stay conserved.
!!
!!          Fields are mass mixing ratios (kg per kg of air), on lowest-order
!!          Wtheta.
module venus_cloud_chemistry_kernel_mod

  use argument_mod,      only : arg_type,                      &
                                GH_FIELD, GH_SCALAR, GH_REAL,  &
                                GH_READ, GH_READWRITE,         &
                                ANY_DISCONTINUOUS_SPACE_1,     &
                                CELL_COLUMN
  use constants_mod,     only : r_def, i_def, rmdi
  use fs_continuity_mod, only : Wtheta
  use kernel_mod,        only : kernel_type

  implicit none

  private

  !---------------------------------------------------------------------------
  ! Public types
  !---------------------------------------------------------------------------
  !> The type declaration for the kernel. Contains the metadata needed by the
  !> Psy layer.
  type, public, extends(kernel_type) :: venus_cloud_chemistry_kernel_type
    private
    type(arg_type) :: meta_args(9) = (/                                      &
         arg_type(GH_FIELD,  GH_REAL, GH_READWRITE, Wtheta),                 & ! so2
         arg_type(GH_FIELD,  GH_REAL, GH_READWRITE, Wtheta),                 & ! so3
         arg_type(GH_FIELD,  GH_REAL, GH_READWRITE, Wtheta),                 & ! h2so4
         arg_type(GH_FIELD,  GH_REAL, GH_READWRITE, Wtheta),                 & ! h2o
         arg_type(GH_FIELD,  GH_REAL, GH_READ,      Wtheta),                 & ! pressure_in_wth
         arg_type(GH_FIELD,  GH_REAL, GH_READ,      Wtheta),                 & ! temperature_in_wth
         arg_type(GH_FIELD,  GH_REAL, GH_READ,      Wtheta),                 & ! height_wth
         arg_type(GH_FIELD,  GH_REAL, GH_READ,      ANY_DISCONTINUOUS_SPACE_1), & ! cos_zenith_angle
         arg_type(GH_SCALAR, GH_REAL, GH_READ)                               & ! dt
         /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: venus_cloud_chemistry_code
  end type

  !---------------------------------------------------------------------------
  ! Contained functions/subroutines
  !---------------------------------------------------------------------------
  public :: venus_cloud_chemistry_code
  public :: so3_h2so4_exact

contains

  !> @brief Apply the chemistry and SO2 relaxation to one column.
  !> @param[in]     nlayers          Number of layers
  !> @param[in,out] so2              SO2 mass mixing ratio
  !> @param[in,out] so3              SO3 mass mixing ratio
  !> @param[in,out] h2so4            H2SO4 vapour mass mixing ratio
  !> @param[in,out] h2o              H2O vapour mass mixing ratio
  !> @param[in]     pressure         Pressure at Wtheta points (Pa)
  !> @param[in]     temperature      Temperature at Wtheta points (K)
  !> @param[in]     height_wth       Height of Wtheta points above the
  !!                                 planet's mean radius (m)
  !> @param[in]     cos_zenith_angle Cosine of the solar zenith angle
  !> @param[in]     dt               Timestep (s)
  !> @param[in]     ndf_wth          Number of DOFs per cell for Wtheta
  !> @param[in]     undf_wth         Number of unique DOFs for Wtheta
  !> @param[in]     map_wth          Dofmap for the cell at the base of the
  !!                                 column for Wtheta
  !> @param[in]     ndf_2d           Number of DOFs per cell for the 2D field
  !> @param[in]     undf_2d          Number of unique DOFs for the 2D field
  !> @param[in]     map_2d           Dofmap for the cell for the 2D field
  subroutine venus_cloud_chemistry_code( nlayers,                       &
                                         so2, so3, h2so4, h2o,          &
                                         pressure, temperature,         &
                                         height_wth, cos_zenith_angle,  &
                                         dt,                            &
                                         ndf_wth, undf_wth, map_wth,    &
                                         ndf_2d, undf_2d, map_2d )

    use venus_cloud_config_mod,    only : so2_relax_time,                  &
                                          o_ref_height, o_ref_log10_vmr,   &
                                          co_height, co_log10_vmr,         &
                                          so2_ref_height, so2_ref_log10_vmr
    use venus_cloud_constants_mod, only : k_boltzmann, molar_mass_co2,     &
                                          molar_mass_so2, molar_mass_so3,  &
                                          molar_mass_h2so4, molar_mass_h2o,&
                                          profile_value,                   &
                                          rate_so2_o_m, rate_so3_h2o,      &
                                          rate_h2so4_h2o, rate_so3_co

    implicit none

    ! Arguments
    integer(kind=i_def), intent(in) :: nlayers
    integer(kind=i_def), intent(in) :: ndf_wth, undf_wth
    integer(kind=i_def), intent(in) :: ndf_2d, undf_2d
    integer(kind=i_def), intent(in) :: map_wth(ndf_wth)
    integer(kind=i_def), intent(in) :: map_2d(ndf_2d)

    real(kind=r_def), dimension(undf_wth), intent(inout) :: so2, so3, h2so4, h2o
    real(kind=r_def), dimension(undf_wth), intent(in)    :: pressure,        &
                                                            temperature,     &
                                                            height_wth
    real(kind=r_def), dimension(undf_2d),  intent(in)    :: cos_zenith_angle
    real(kind=r_def),                      intent(in)    :: dt

    ! Internal variables
    integer(kind=i_def) :: k, idx, n_o, n_co, n_so2
    real(kind=r_def)    :: n_air, sun
    real(kind=r_def)    :: v_so2, v_so3, v_h2so4, v_h2o, v_so2_ref
    real(kind=r_def)    :: n_o_atoms, n_co_molecules, n_h2o_molecules
    real(kind=r_def)    :: loss_so2, so3_pos, h2so4_pos
    real(kind=r_def)    :: d_so3, d_h2so4, excess
    real(kind=r_def)    :: a2, a3, a4

    ! Profiles read from the namelist hold missing data beyond their length
    n_o   = count( o_ref_height   /= rmdi )
    n_co  = count( co_height      /= rmdi )
    n_so2 = count( so2_ref_height /= rmdi )

    sun = max( cos_zenith_angle(map_2d(1)), 0.0_r_def )

    do k = 0, nlayers
      idx = map_wth(1) + k

      ! Air number density (m-3) and volume mixing ratios (mol mol-1)
      n_air   = pressure(idx) / ( k_boltzmann * temperature(idx) )
      v_so2   = so2(idx)   * molar_mass_co2 / molar_mass_so2
      v_so3   = so3(idx)   * molar_mass_co2 / molar_mass_so3
      v_h2so4 = h2so4(idx) * molar_mass_co2 / molar_mass_h2so4
      v_h2o   = h2o(idx)   * molar_mass_co2 / molar_mass_h2o

      ! The reactions see only the non-negative part of each sulphur species,
      ! and their increments are added to the input values, so a negative
      ! input (a transport undershoot) never drives a reaction and is never
      ! read as a reaction product.

      ! R1: exact first-order loss of SO2 to SO3
      n_o_atoms = sun * n_air                                                &
                  * profile_value( height_wth(idx), o_ref_height(1:n_o),     &
                                   o_ref_log10_vmr(1:n_o) )
      loss_so2 = max( v_so2, 0.0_r_def )                                     &
                 * ( 1.0_r_def - exp( -rate_so2_o_m(temperature(idx))        &
                                      * n_o_atoms * n_air * dt ) )
      v_so2 = v_so2 - loss_so2
      v_so3 = v_so3 + loss_so2

      ! R2-R4: exact solution for SO3 and H2SO4. A negative H2O input (a
      ! transport undershoot) is treated as no water.
      n_h2o_molecules = max( v_h2o, 0.0_r_def ) * n_air
      n_co_molecules  = n_air                                                &
                        * profile_value( height_wth(idx), co_height(1:n_co), &
                                         co_log10_vmr(1:n_co) )
      a2 = rate_so3_h2o( temperature(idx) )   * n_h2o_molecules**2
      a3 = rate_h2so4_h2o( temperature(idx) ) * n_h2o_molecules
      a4 = rate_so3_co( temperature(idx) )    * n_co_molecules

      so3_pos   = max( v_so3,   0.0_r_def )
      h2so4_pos = max( v_h2so4, 0.0_r_def )
      d_so3     = so3_pos
      d_h2so4   = h2so4_pos
      call so3_h2so4_exact( d_so3, d_h2so4, a2, a3, a4, dt )
      d_so3   = d_so3   - so3_pos
      d_h2so4 = d_h2so4 - h2so4_pos
      ! Sulphur lost from the SO3-H2SO4 pair goes to SO2
      v_so2 = v_so2 - ( d_so3 + d_h2so4 )
      ! Without water R2 and R3 do not act, so a negative H2O is left as it is.
      ! R2 uses one H2O per H2SO4 formed, but its rate holds H2O at the
      ! start-of-step value, so the net H2SO4 formed is capped at the water
      ! present; the sulphur beyond the cap stays as SO3.
      if ( v_h2o > 0.0_r_def ) then
        if ( d_h2so4 > v_h2o ) then
          excess  = d_h2so4 - v_h2o
          d_so3   = d_so3 + excess
          d_h2so4 = v_h2o
          v_h2o   = 0.0_r_def
        else
          v_h2o = v_h2o - d_h2so4
        end if
      end if
      v_so3   = v_so3   + d_so3
      v_h2so4 = v_h2so4 + d_h2so4

      ! SO2 relaxation towards the reference profile
      v_so2_ref = profile_value( height_wth(idx), so2_ref_height(1:n_so2),   &
                                 so2_ref_log10_vmr(1:n_so2) )
      v_so2 = v_so2_ref + ( v_so2 - v_so2_ref ) * exp( -dt / so2_relax_time )

      so2(idx)   = v_so2   * molar_mass_so2   / molar_mass_co2
      so3(idx)   = v_so3   * molar_mass_so3   / molar_mass_co2
      h2so4(idx) = v_h2so4 * molar_mass_h2so4 / molar_mass_co2
      h2o(idx)   = v_h2o   * molar_mass_h2o   / molar_mass_co2
    end do

  end subroutine venus_cloud_chemistry_code

  !> @brief Exact solution over one step of the linear system
  !!          dx/dt = -(a2 + a4) x + a3 y
  !!          dy/dt =  a2 x         - a3 y
  !!        for x = SO3 and y = H2SO4, with non-negative rates.
  !> @details The solution is exp(M dt) applied to (x, y), M the matrix of
  !!          the system. M has real eigenvalues lambda_2 <= lambda_1 <= 0,
  !!          separated by d = lambda_1 - lambda_2 = sqrt(b**2 + 4 a2 a3),
  !!          b = a2 + a4 - a3. With e_i = exp(lambda_i dt),
  !!            exp(M dt) = [ (c1 e1 + c2 e2) / d    a3 g                 ]
  !!                        [ a2 g                   (c2 e1 + c1 e2) / d  ]
  !!          where
  !!          c1 = a3 + lambda_1 and c2 = -a3 - lambda_2 are non-negative
  !!          (the eigenvalues bracket the diagonal of M), c1 c2 = a2 a3, and
  !!          g = (e1 - e2) / d. Every entry is then a sum of non-negative
  !!          terms, each computed without subtracting nearly equal numbers,
  !!          so both species keep full relative precision however far apart
  !!          the rates are. Where d dt is small the diagonal is taken from
  !!          exp(M dt) = e1 I + g (M - lambda_1 I) instead, which is exact in
  !!          that limit.
  !> @param[in,out] x   SO3 amount
  !> @param[in,out] y   H2SO4 amount
  !> @param[in]     a2  Rate of SO3 -> H2SO4 (s-1)
  !> @param[in]     a3  Rate of H2SO4 -> SO3 (s-1)
  !> @param[in]     a4  Rate of SO3 -> SO2 (s-1)
  !> @param[in]     dt  Timestep (s)
  subroutine so3_h2so4_exact( x, y, a2, a3, a4, dt )

    implicit none

    real(kind=r_def), intent(inout) :: x, y
    real(kind=r_def), intent(in)    :: a2, a3, a4, dt

    real(kind=r_def) :: s, b, d, lambda_1, lambda_2, c1, c2
    real(kind=r_def) :: u, phi, e1, e2, g
    real(kind=r_def) :: x_new, y_new

    s = a2 + a3 + a4
    b = a2 + a4 - a3
    d = sqrt( b**2 + 4.0_r_def * a2 * a3 )

    if ( s + d <= 0.0_r_def ) return

    lambda_2 = -0.5_r_def * ( s + d )
    lambda_1 = -2.0_r_def * a3 * a4 / ( s + d )

    ! phi(u) = (1 - exp(-u)) / u, with its series where u is small
    u = d * dt
    if ( u < 1.0e-4_r_def ) then
      phi = 1.0_r_def - 0.5_r_def * u + u**2 / 6.0_r_def
    else
      phi = ( 1.0_r_def - exp( -u ) ) / u
    end if

    e1 = exp( lambda_1 * dt )
    g  = e1 * dt * phi

    if ( u < 1.0e-4_r_def ) then
      x_new = e1 * x + g * ( ( lambda_2 + a3 ) * x + a3 * y )
      y_new = e1 * y + g * ( a2 * x + ( -a3 - lambda_1 ) * y )
    else
      ! c1 = (d - b)/2 and c2 = (d + b)/2; the one without cancellation is
      ! computed directly and the other from c1 c2 = a2 a3
      if ( b >= 0.0_r_def ) then
        c2 = 0.5_r_def * ( d + b )
        c1 = a2 * a3 / c2
      else
        c1 = 0.5_r_def * ( d - b )
        c2 = a2 * a3 / c1
      end if
      e2 = exp( lambda_2 * dt )
      x_new = ( c1 * e1 + c2 * e2 ) / d * x + a3 * g * y
      y_new = a2 * g * x + ( c2 * e1 + c1 * e2 ) / d * y
    end if

    x = max( x_new, 0.0_r_def )
    y = max( y_new, 0.0_r_def )

  end subroutine so3_h2so4_exact

end module venus_cloud_chemistry_kernel_mod
