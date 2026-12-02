!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
! Some of the content of this file has been produced with the assistance of
! Anthropic Claude Opus 5.5 (Claude Code).
!-----------------------------------------------------------------------------
!> @brief Condensation and evaporation of the Venus cloud by saturation
!!        adjustment.
!>
!> @details Karyu et al. (2023) Eqs. 1-4. Each cloud field holds the H2SO4
!!          mass in the droplets of one mode, per kg of air; the droplets of
!!          mode j are a solution of fixed H2SO4 mass fraction w_j, so they
!!          carry (1 - w_j)/w_j kg of water per kg of acid. After the
!!          adjustment the vapour is min(total H2SO4, q_sat), q_sat the
!!          saturation mass mixing ratio over pure acid (Eq. 4).
!!
!!          Supersaturated: the excess condenses. Mode j takes the fraction
!!          f_j of it, f_j proportional to N_j m_j w_j in the Haus et al.
!!          (2015) cloud at the level's height (N_j number density, m_j mean
!!          droplet mass), so that new droplet mass follows the Haus mass
!!          distribution. The split is held at its value at
!!          split_fixed_above above that height. The water comes from the
!!          vapour; if there is too little, condensation is limited to what
!!          the vapour can supply.
!!
!!          Subsaturated with cloud present: acid evaporates until the vapour
!!          is saturated or the cloud is gone. Every mode loses the same
!!          fraction of its acid and returns its own water to the vapour.
!!
!!          Total H2SO4 (vapour and droplets) and total H2O (vapour and
!!          droplet water) are conserved. The latent heat of the H2SO4 and
!!          of the water that condense, net of what evaporates, heats the
!!          air; it is returned as a potential temperature increment. The
!!          heat of dilution of the acid by the droplet water is not
!!          included. Temperature is not updated within the adjustment.
!!
!!          Fields are on lowest-order Wtheta.
module venus_cloud_condensation_kernel_mod

  use argument_mod,      only : arg_type,                              &
                                GH_FIELD, GH_SCALAR,                   &
                                GH_REAL, GH_LOGICAL,                   &
                                GH_READ, GH_WRITE, GH_READWRITE,       &
                                CELL_COLUMN
  use constants_mod,     only : r_def, i_def, l_def
  use fs_continuity_mod, only : Wtheta
  use kernel_mod,        only : kernel_type

  implicit none

  private

  !---------------------------------------------------------------------------
  ! Public types
  !---------------------------------------------------------------------------
  !> The type declaration for the kernel. Contains the metadata needed by the
  !> Psy layer.
  type, public, extends(kernel_type) :: venus_cloud_condensation_kernel_type
    private
    type(arg_type) :: meta_args(13) = (/                                     &
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! h2so4
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! h2o
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! cloud_mode_1
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! cloud_mode_2
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! cloud_mode_2p
         arg_type(GH_FIELD,  GH_REAL,    GH_READWRITE, Wtheta),              & ! cloud_mode_3
         arg_type(GH_FIELD,  GH_REAL,    GH_WRITE,     Wtheta),              & ! dtheta_cloud
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! pressure_in_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! temperature_in_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! exner_in_wth
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,      Wtheta),              & ! height_wth
         arg_type(GH_SCALAR, GH_REAL,    GH_READ),                           & ! cp
         arg_type(GH_SCALAR, GH_LOGICAL, GH_READ)                            & ! variable_cp
         /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: venus_cloud_condensation_code
  end type

  !---------------------------------------------------------------------------
  ! Contained functions/subroutines
  !---------------------------------------------------------------------------
  public :: venus_cloud_condensation_code
  public :: mode_split

contains

  !> @brief Saturation adjustment of one column.
  !> @param[in]     nlayers        Number of layers
  !> @param[in,out] h2so4          H2SO4 vapour mass mixing ratio
  !> @param[in,out] h2o            H2O vapour mass mixing ratio
  !> @param[in,out] cloud_mode_1   Acid mass mixing ratio in mode 1 droplets
  !> @param[in,out] cloud_mode_2   Acid mass mixing ratio in mode 2 droplets
  !> @param[in,out] cloud_mode_2p  Acid mass mixing ratio in mode 2' droplets
  !> @param[in,out] cloud_mode_3   Acid mass mixing ratio in mode 3 droplets
  !> @param[in,out] dtheta_cloud   Potential temperature increment (K)
  !> @param[in]     pressure       Pressure at Wtheta points (Pa)
  !> @param[in]     temperature    Temperature at Wtheta points (K)
  !> @param[in]     exner_in_wth   Exner pressure at Wtheta points
  !> @param[in]     height_wth     Height of Wtheta points above the
  !!                               planet's mean radius (m)
  !> @param[in]     cp             Heat capacity at constant pressure
  !!                               (J kg-1 K-1), used without variable_cp
  !> @param[in]     variable_cp    Heat capacity follows c_p(T)
  !> @param[in]     ndf_wth        Number of DOFs per cell for Wtheta
  !> @param[in]     undf_wth       Number of unique DOFs for Wtheta
  !> @param[in]     map_wth        Dofmap for the cell at the base of the
  !!                               column for Wtheta
  subroutine venus_cloud_condensation_code( nlayers,                       &
                                            h2so4, h2o,                    &
                                            cloud_mode_1, cloud_mode_2,    &
                                            cloud_mode_2p, cloud_mode_3,   &
                                            dtheta_cloud,                  &
                                            pressure, temperature,         &
                                            exner_in_wth, height_wth,      &
                                            cp, variable_cp,               &
                                            ndf_wth, undf_wth, map_wth )

    use venus_cloud_config_mod,    only : venus_cloud_latent_heat,         &
                                          mode_acid_fraction,              &
                                          h2so4_ln_p0
    use venus_cloud_constants_mod, only : n_cloud_modes,                   &
                                          h2so4_saturation_mmr,            &
                                          h2so4_latent_heat,               &
                                          water_latent_heat
    use variable_cp_mod,           only : cp_law, venus_cp_law_ref,        &
                                          venus_cp_law_t0,                 &
                                          venus_cp_law_exponent

    implicit none

    ! Arguments
    integer(kind=i_def), intent(in) :: nlayers
    integer(kind=i_def), intent(in) :: ndf_wth, undf_wth
    integer(kind=i_def), intent(in) :: map_wth(ndf_wth)

    real(kind=r_def), dimension(undf_wth), intent(inout) :: h2so4, h2o
    real(kind=r_def), dimension(undf_wth), intent(inout) :: cloud_mode_1,  &
                                                            cloud_mode_2,  &
                                                            cloud_mode_2p, &
                                                            cloud_mode_3
    real(kind=r_def), dimension(undf_wth), intent(inout) :: dtheta_cloud
    real(kind=r_def), dimension(undf_wth), intent(in)    :: pressure,      &
                                                            temperature,   &
                                                            exner_in_wth,  &
                                                            height_wth
    real(kind=r_def),                      intent(in)    :: cp
    logical(kind=l_def),                   intent(in)    :: variable_cp

    ! Internal variables
    integer(kind=i_def) :: k, idx
    real(kind=r_def)    :: acid(n_cloud_modes), split(n_cloud_modes)
    real(kind=r_def)    :: water_per_acid(n_cloud_modes)
    real(kind=r_def)    :: q_sat, excess, acid_total, condensed
    real(kind=r_def)    :: water_needed, water_available, fraction
    real(kind=r_def)    :: water_condensed, heat_capacity

    water_per_acid(:) = ( 1.0_r_def - mode_acid_fraction(:) ) &
                        / mode_acid_fraction(:)

    do k = 0, nlayers
      idx = map_wth(1) + k

      acid = (/ cloud_mode_1(idx), cloud_mode_2(idx), &
                cloud_mode_2p(idx), cloud_mode_3(idx) /)
      acid_total = sum( acid )

      q_sat  = h2so4_saturation_mmr( pressure(idx), temperature(idx), &
                                     h2so4_ln_p0 )
      excess = h2so4(idx) - q_sat
      condensed       = 0.0_r_def
      water_condensed = 0.0_r_def

      if ( excess > 0.0_r_def ) then
        ! Condensation, limited by the water available. A negative H2O input
        ! (a transport undershoot) supplies no water and is left as it is.
        call mode_split( height_wth(idx), split )
        water_needed    = sum( split(:) * water_per_acid(:) )
        water_available = max( h2o(idx), 0.0_r_def )
        condensed = excess
        if ( water_needed > 0.0_r_def .and. &
             condensed * water_needed > water_available ) then
          condensed       = water_available / water_needed
          water_condensed = water_available
        else
          water_condensed = condensed * water_needed
        end if
        h2o(idx)   = h2o(idx) - water_condensed
        acid(:)    = acid(:) + split(:) * condensed
        h2so4(idx) = h2so4(idx) - condensed

      else if ( excess < 0.0_r_def .and. acid_total > 0.0_r_def ) then
        ! Evaporation, the same fraction from every mode
        condensed = -min( -excess, acid_total )
        fraction  = -condensed / acid_total
        water_condensed = -fraction * sum( acid(:) * water_per_acid(:) )
        h2o(idx)   = h2o(idx) - water_condensed
        h2so4(idx) = h2so4(idx) - condensed
        acid(:)    = acid(:) * ( 1.0_r_def - fraction )
      end if

      cloud_mode_1(idx)  = acid(1)
      cloud_mode_2(idx)  = acid(2)
      cloud_mode_2p(idx) = acid(3)
      cloud_mode_3(idx)  = acid(4)

      if ( venus_cloud_latent_heat ) then
        if ( variable_cp ) then
          heat_capacity = cp_law( temperature(idx), venus_cp_law_ref, &
                                  venus_cp_law_t0, venus_cp_law_exponent )
        else
          heat_capacity = cp
        end if
        dtheta_cloud(idx) = ( h2so4_latent_heat( temperature(idx) ) * condensed  &
                              + water_latent_heat( temperature(idx) )          &
                                * water_condensed )                           &
                            / ( heat_capacity * exner_in_wth(idx) )
      else
        dtheta_cloud(idx) = 0.0_r_def
      end if
    end do

  end subroutine venus_cloud_condensation_code

  !> @brief Fraction of newly condensed H2SO4 going to each mode.
  !> @details f_j is proportional to N_j m_j w_j in the Haus et al. (2015)
  !!          cloud, evaluated at the given height or at split_fixed_above,
  !!          whichever is lower. If every N_j underflows to zero the modes
  !!          share equally.
  !> @param[in]  height  Height above the planet's mean radius (m)
  !> @param[out] split   Fractions for modes 1, 2, 2', 3; they sum to one
  subroutine mode_split( height, split )

    use venus_cloud_config_mod,    only : mode_median_radius, mode_sigma,  &
                                          mode_acid_fraction, mode_density,&
                                          haus_z_base, haus_z_depth,       &
                                          haus_h_upper, haus_h_lower,      &
                                          haus_n0, split_fixed_above
    use venus_cloud_constants_mod, only : n_cloud_modes,                   &
                                          haus_number_density,             &
                                          mean_droplet_mass

    implicit none

    real(kind=r_def), intent(in)  :: height
    real(kind=r_def), intent(out) :: split(n_cloud_modes)

    integer(kind=i_def) :: j
    real(kind=r_def)    :: z, total

    z = min( height, split_fixed_above )

    do j = 1, n_cloud_modes
      split(j) = haus_number_density( z, j, haus_z_base(j), haus_z_depth(j), &
                                      haus_h_upper(j), haus_h_lower(j),     &
                                      haus_n0(j) )                          &
                 * mean_droplet_mass( mode_median_radius(j), mode_sigma(j), &
                                      mode_density(j) )                     &
                 * mode_acid_fraction(j)
    end do

    total = sum( split )
    if ( total > 0.0_r_def ) then
      split(:) = split(:) / total
    else
      split(:) = 1.0_r_def / real( n_cloud_modes, r_def )
    end if

  end subroutine mode_split

end module venus_cloud_condensation_kernel_mod
