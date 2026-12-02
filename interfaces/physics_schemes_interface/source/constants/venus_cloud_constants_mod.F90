!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
! Some of the content of this file has been produced with the assistance of
! Anthropic Claude Opus 5.5 (Claude Code).
!-----------------------------------------------------------------------------
!> @brief Constants and pure functions shared by the Venus cloud scheme
!!        kernels.
!>
!> @details The scheme is the non-microphysical H2SO4-H2O cloud of
!!          Karyu et al. (2023), Vertical-wind-induced cloud opacity
!!          variation in low latitudes simulated by a Venus GCM,
!!          J. Geophys. Res. Planets, 128, e2022JE007595: four cloud modes
!!          of fixed size and acid fraction, labelled 1, 2, 2' and 3 and held
!!          here in that order.
!!
!!          The air is treated as CO2 wherever a molar mass of air is needed
!!          (mass to volume mixing ratio, saturation mixing ratio, mean free
!!          path), as in Karyu et al. Eq. 4. Number densities follow from p and
!!          T alone.
!!
!!          The functions and subroutines are pure and hold no state, so
!!          they are safe to call from kernels.
module venus_cloud_constants_mod

  use constants_mod, only : r_def, i_def, l_def, PI

  implicit none

  private

  !> Number of cloud modes
  integer(kind=i_def), parameter, public :: n_cloud_modes = 4_i_def

  !> Molar gas constant (J mol-1 K-1)
  real(kind=r_def), parameter, public :: r_molar = 8.314462618_r_def
  !> Boltzmann constant (J K-1)
  real(kind=r_def), parameter, public :: k_boltzmann = 1.380649e-23_r_def

  !> Molar masses (kg mol-1)
  real(kind=r_def), parameter, public :: molar_mass_co2   = 44.0095e-3_r_def
  real(kind=r_def), parameter, public :: molar_mass_h2o   = 18.0153e-3_r_def
  real(kind=r_def), parameter, public :: molar_mass_so2   = 64.066e-3_r_def
  real(kind=r_def), parameter, public :: molar_mass_so3   = 80.066e-3_r_def
  real(kind=r_def), parameter, public :: molar_mass_h2so4 = 98.079e-3_r_def

  !> One standard atmosphere (Pa)
  real(kind=r_def), parameter :: p_atm = 101325.0_r_def

  ! H2SO4 vapour pressure over pure acid (Karyu Eq. 4; Vehkamaki et al.
  ! 2002, Eq. 8): reference temperature (K), temperature coefficient (K) and
  ! the heat-capacity term's coefficient (K-1).
  real(kind=r_def), parameter :: sat_t0    = 360.15_r_def
  real(kind=r_def), parameter :: sat_coeff = 10156.0_r_def
  real(kind=r_def), parameter :: sat_cp    = 0.38_r_def / 545.0_r_def

  ! Latent heat of vaporisation of water at 273.15 K (J kg-1) and its
  ! temperature derivative (J kg-1 K-1), the difference of the vapour and
  ! liquid heat capacities
  real(kind=r_def), parameter :: lv_t0    = 273.15_r_def
  real(kind=r_def), parameter :: lv_ref   = 2.501e6_r_def
  real(kind=r_def), parameter :: lv_slope = -2370.0_r_def

  ! Slip-correction constants of Kasten (1968), J. Appl. Meteor. 7, 944,
  ! valid with the kinetic mean free path.
  real(kind=r_def), parameter :: kasten_a = 1.249_r_def
  real(kind=r_def), parameter :: kasten_b = 0.42_r_def
  real(kind=r_def), parameter :: kasten_c = 0.87_r_def

  ! Zero-density viscosity of CO2, Laesecke & Muzny (2017), J. Phys. Chem.
  ! Ref. Data 46, 013107, Eq. 4 and Table 2.
  real(kind=r_def), parameter :: lm_a(0:6) = (/ 1749.354893188350_r_def,    &
                                                -369.069300007128_r_def,    &
                                                5423856.34887691_r_def,     &
                                                -2.21283852168356_r_def,    &
                                                -269503.247933569_r_def,    &
                                                73145.021531826_r_def,      &
                                                5.34368649509278_r_def /)

  ! Haus et al. (2015, Planet. Space Sci. 117, 262) Table 1 footnotes: modes
  ! 1 and 2 fall off with a 2 km scale height above 80 km, and mode 1 with
  ! 5 km below 45 km (the lower haze).
  real(kind=r_def), parameter :: haus_z_upper_tail = 80.0e3_r_def
  real(kind=r_def), parameter :: haus_h_upper_tail = 2.0e3_r_def
  real(kind=r_def), parameter :: haus_z_lower_tail = 45.0e3_r_def
  real(kind=r_def), parameter :: haus_h_lower_tail = 5.0e3_r_def

  ! Conversions of rate coefficients from cm3 to m3 and cm6 to m6
  real(kind=r_def), parameter :: cm3_to_m3 = 1.0e-6_r_def
  real(kind=r_def), parameter :: cm6_to_m6 = 1.0e-12_r_def

  public :: h2so4_saturation_mmr
  public :: h2so4_latent_heat
  public :: water_latent_heat
  public :: co2_viscosity
  public :: co2_mean_free_path
  public :: fall_speed
  public :: effective_radius
  public :: mean_droplet_mass
  public :: haus_number_density
  public :: profile_value
  public :: rate_so2_o_m, rate_so3_h2o, rate_h2so4_h2o, rate_so3_co
  public :: shell_area_factor
  public :: wtheta_air_mass

contains

  !> @brief Area of a spherical shell at a height, relative to the area at
  !!        the planet's mean radius; one in a shallow atmosphere.
  !> @param[in] height         Height above the mean radius (m)
  !> @param[in] planet_radius  Mean radius of the planet (m)
  !> @param[in] shallow        True for the shallow-atmosphere geometry
  !> @return    factor         Relative area
  elemental function shell_area_factor( height, planet_radius, shallow ) &
                                        result( factor )

    implicit none

    real(kind=r_def), intent(in) :: height, planet_radius
    logical(kind=l_def), intent(in) :: shallow
    real(kind=r_def)             :: factor

    if ( shallow ) then
      factor = 1.0_r_def
    else
      factor = ( ( planet_radius + height ) / planet_radius )**2
    end if

  end function shell_area_factor

  !> @brief Air mass of the control volume around each Wtheta level of a
  !!        column, per unit area at the mean radius.
  !> @details The control volume of an interior level extends between the
  !!          W3 points either side of it; that of the bottom (top) level
  !!          from the surface (model top) to the nearest W3 point. Each is
  !!          given the density and shell area of its own level.
  !> @param[in]  nlayers        Number of layers
  !> @param[in]  rho_wth        Air density at Wtheta levels 0:nlayers
  !!                            (kg m-3)
  !> @param[in]  height_wth     Height of Wtheta levels 0:nlayers (m)
  !> @param[in]  height_w3      Height of W3 levels 0:nlayers-1 (m)
  !> @param[in]  planet_radius  Mean radius of the planet (m)
  !> @param[in]  shallow        True for the shallow-atmosphere geometry
  !> @param[out] air_mass       Air mass of each control volume (kg m-2)
  pure subroutine wtheta_air_mass( nlayers, rho_wth, height_wth, height_w3, &
                                   planet_radius, shallow, air_mass )

    implicit none

    integer(kind=i_def), intent(in)  :: nlayers
    real(kind=r_def),    intent(in)  :: rho_wth(0:nlayers)
    real(kind=r_def),    intent(in)  :: height_wth(0:nlayers)
    real(kind=r_def),    intent(in)  :: height_w3(0:nlayers-1)
    real(kind=r_def),    intent(in)  :: planet_radius
    logical(kind=l_def), intent(in)  :: shallow
    real(kind=r_def),    intent(out) :: air_mass(0:nlayers)

    integer(kind=i_def) :: k
    real(kind=r_def)    :: depth

    do k = 0, nlayers
      if ( k == 0 ) then
        depth = height_w3(0) - height_wth(0)
      else if ( k == nlayers ) then
        depth = height_wth(nlayers) - height_w3(nlayers-1)
      else
        depth = height_w3(k) - height_w3(k-1)
      end if
      air_mass(k) = rho_wth(k) * depth                                      &
                    * shell_area_factor( height_wth(k), planet_radius, shallow )
    end do

  end subroutine wtheta_air_mass

  !> @brief Saturation mass mixing ratio of H2SO4 vapour over pure acid
  !!        (Karyu Eq. 4).
  !> @param[in] pressure     Pressure (Pa)
  !> @param[in] temperature  Temperature (K)
  !> @param[in] ln_p0        Natural log of the vapour pressure in atm at
  !!                         360.15 K
  !> @return    q_sat        Saturation mass mixing ratio (kg kg-1)
  elemental function h2so4_saturation_mmr( pressure, temperature, ln_p0 ) &
                                           result( q_sat )

    implicit none

    real(kind=r_def), intent(in) :: pressure, temperature, ln_p0
    real(kind=r_def)             :: q_sat

    real(kind=r_def) :: ln_p_atm

    ln_p_atm = ln_p0 + sat_coeff * ( 1.0_r_def / sat_t0                     &
               - 1.0_r_def / temperature                                     &
               + sat_cp * ( 1.0_r_def + log( sat_t0 / temperature )          &
                            - sat_t0 / temperature ) )

    q_sat = p_atm * molar_mass_h2so4 / ( pressure * molar_mass_co2 )        &
            * exp( ln_p_atm )

  end function h2so4_saturation_mmr

  !> @brief Latent heat of condensation of H2SO4 per kg of acid, from the
  !!        temperature dependence of Eq. 4 (Clausius-Clapeyron).
  !> @param[in] temperature  Temperature (K)
  !> @return    latent_heat  Latent heat (J kg-1)
  elemental function h2so4_latent_heat( temperature ) result( latent_heat )

    implicit none

    real(kind=r_def), intent(in) :: temperature
    real(kind=r_def)             :: latent_heat

    latent_heat = r_molar * sat_coeff                                       &
                  * ( 1.0_r_def + sat_cp * ( sat_t0 - temperature ) )       &
                  / molar_mass_h2so4

  end function h2so4_latent_heat

  !> @brief Latent heat of vaporisation of water per kg of water, linear in
  !!        temperature (Kirchhoff's law with constant heat capacities).
  !> @param[in] temperature  Temperature (K)
  !> @return    latent_heat  Latent heat (J kg-1)
  elemental function water_latent_heat( temperature ) result( latent_heat )

    implicit none

    real(kind=r_def), intent(in) :: temperature
    real(kind=r_def)             :: latent_heat

    latent_heat = lv_ref + lv_slope * ( temperature - lv_t0 )

  end function water_latent_heat

  !> @brief Zero-density dynamic viscosity of CO2 (Laesecke & Muzny 2017,
  !!        Eq. 4).
  !> @param[in] temperature  Temperature (K)
  !> @return    eta          Dynamic viscosity (Pa s)
  elemental function co2_viscosity( temperature ) result( eta )

    implicit none

    real(kind=r_def), intent(in) :: temperature
    real(kind=r_def)             :: eta

    real(kind=r_def) :: t_third, denominator

    t_third = temperature**( 1.0_r_def / 3.0_r_def )
    denominator = lm_a(0)                                                   &
                  + lm_a(1) * temperature**( 1.0_r_def / 6.0_r_def )        &
                  + lm_a(2) * exp( lm_a(3) * t_third )                      &
                  + ( lm_a(4) + lm_a(5) * t_third ) / exp( t_third )        &
                  + lm_a(6) * sqrt( temperature )

    eta = 1.0055e-3_r_def * sqrt( temperature ) / denominator

  end function co2_viscosity

  !> @brief Kinetic mean free path of CO2 molecules.
  !> @param[in] eta          Dynamic viscosity (Pa s)
  !> @param[in] pressure     Pressure (Pa)
  !> @param[in] temperature  Temperature (K)
  !> @return    mfp          Mean free path (m)
  elemental function co2_mean_free_path( eta, pressure, temperature ) &
                                         result( mfp )

    implicit none

    real(kind=r_def), intent(in) :: eta, pressure, temperature
    real(kind=r_def)             :: mfp

    mfp = eta / pressure                                                    &
          * sqrt( PI * r_molar * temperature / ( 2.0_r_def * molar_mass_co2 ) )

  end function co2_mean_free_path

  !> @brief Fall speed of a droplet: Stokes speed with the Kasten slip
  !!        correction (Karyu Eq. 5).
  !> @param[in] radius         Droplet radius (m)
  !> @param[in] droplet_density Droplet density (kg m-3)
  !> @param[in] eta            Dynamic viscosity of the air (Pa s)
  !> @param[in] mfp            Mean free path of the air (m)
  !> @param[in] gravity        Gravitational acceleration (m s-2)
  !> @return    speed          Fall speed, positive downward (m s-1)
  elemental function fall_speed( radius, droplet_density, eta, mfp, gravity ) &
                                 result( speed )

    implicit none

    real(kind=r_def), intent(in) :: radius, droplet_density, eta, mfp, gravity
    real(kind=r_def)             :: speed

    real(kind=r_def) :: slip

    slip = 1.0_r_def + mfp / radius                                         &
           * ( kasten_a + kasten_b * exp( -kasten_c * radius / mfp ) )

    speed = 2.0_r_def * droplet_density * gravity * radius**2               &
            / ( 9.0_r_def * eta ) * slip

  end function fall_speed

  !> @brief Effective radius of a log-normal size distribution.
  !> @param[in] median_radius  Median radius (m)
  !> @param[in] sigma          Geometric standard deviation
  !> @return    r_eff          Effective radius (m)
  elemental function effective_radius( median_radius, sigma ) result( r_eff )

    implicit none

    real(kind=r_def), intent(in) :: median_radius, sigma
    real(kind=r_def)             :: r_eff

    r_eff = median_radius * exp( 2.5_r_def * log( sigma )**2 )

  end function effective_radius

  !> @brief Mean droplet mass of a log-normal size distribution.
  !> @param[in] median_radius   Median radius (m)
  !> @param[in] sigma           Geometric standard deviation
  !> @param[in] droplet_density Droplet density (kg m-3)
  !> @return    mass            Mean droplet mass (kg)
  elemental function mean_droplet_mass( median_radius, sigma, &
                                        droplet_density ) result( mass )

    implicit none

    real(kind=r_def), intent(in) :: median_radius, sigma, droplet_density
    real(kind=r_def)             :: mass

    mass = droplet_density * 4.0_r_def / 3.0_r_def * PI * median_radius**3  &
           * exp( 4.5_r_def * log( sigma )**2 )

  end function mean_droplet_mass

  !> @brief Number density of one cloud mode in the Haus et al. (2015)
  !!        cloud (Eq. T1 with the Table 1 footnotes).
  !> @details Constant n0 from z_base to z_base + z_depth, falling off
  !!          exponentially with scale height h_upper above and h_lower
  !!          below. Only the shape matters to the scheme, so n0 may be in
  !!          any unit.
  !> @param[in] height   Height above the surface (m)
  !> @param[in] mode     Mode index: 1, 2, 3 or 4 for modes 1, 2, 2', 3
  !> @param[in] z_base   Base of the constant layer (m)
  !> @param[in] z_depth  Depth of the constant layer (m)
  !> @param[in] h_upper  Scale height above the layer (m)
  !> @param[in] h_lower  Scale height below the layer (m)
  !> @param[in] n0       Number density in the layer
  !> @return    n        Number density, in the unit of n0
  elemental function haus_number_density( height, mode, z_base, z_depth,    &
                                          h_upper, h_lower, n0 ) result( n )

    implicit none

    real(kind=r_def),    intent(in) :: height
    integer(kind=i_def), intent(in) :: mode
    real(kind=r_def),    intent(in) :: z_base, z_depth, h_upper, h_lower, n0
    real(kind=r_def)                :: n

    real(kind=r_def) :: z_top

    z_top = z_base + z_depth

    if ( height > z_top ) then
      if ( mode <= 2_i_def .and. height > haus_z_upper_tail ) then
        n = n0 * exp( -( haus_z_upper_tail - z_top ) / h_upper               &
                      - ( height - haus_z_upper_tail ) / haus_h_upper_tail )
      else
        n = n0 * exp( -( height - z_top ) / h_upper )
      end if
    else if ( height >= z_base ) then
      n = n0
    else if ( mode == 1_i_def .and. height < haus_z_lower_tail ) then
      n = n0 * exp( -( z_base - haus_z_lower_tail ) / h_lower                &
                    - ( haus_z_lower_tail - height ) / haus_h_lower_tail )
    else
      n = n0 * exp( -( z_base - height ) / h_lower )
    end if

  end function haus_number_density

  !> @brief Value of a prescribed profile at a height, interpolated
  !!        linearly in height between points given as log10 values.
  !> @details Heights must increase. Outside the profile the end value is
  !!          used.
  !> @param[in] height       Height at which the value is wanted (m)
  !> @param[in] heights      Heights of the profile points (m)
  !> @param[in] log10_values log10 of the values at the profile points
  !> @return    value        Interpolated value
  pure function profile_value( height, heights, log10_values ) result( value )

    implicit none

    real(kind=r_def), intent(in) :: height
    real(kind=r_def), intent(in) :: heights(:)
    real(kind=r_def), intent(in) :: log10_values(:)
    real(kind=r_def)             :: value

    integer(kind=i_def) :: n, i
    real(kind=r_def)    :: weight

    n = size( heights )

    if ( height <= heights(1) ) then
      value = 10.0_r_def**log10_values(1)
    else if ( height >= heights(n) ) then
      value = 10.0_r_def**log10_values(n)
    else
      i = 1_i_def
      do while ( heights(i+1) < height )
        i = i + 1_i_def
      end do
      weight = ( height - heights(i) ) / ( heights(i+1) - heights(i) )
      value = 10.0_r_def**( log10_values(i)                                 &
                            + weight * ( log10_values(i+1) - log10_values(i) ) )
    end if

  end function profile_value

  !> @brief R1, SO2 + O + M -> SO3 + M (Karyu Table 3).
  !> @param[in] temperature  Temperature (K)
  !> @return    k            Rate coefficient (m6 s-1)
  elemental function rate_so2_o_m( temperature ) result( k )
    implicit none
    real(kind=r_def), intent(in) :: temperature
    real(kind=r_def)             :: k
    k = 5.0e-22_r_def * temperature**( -3 ) * exp( -2400.0_r_def / temperature ) &
        * cm6_to_m6
  end function rate_so2_o_m

  !> @brief R2, SO3 + 2 H2O -> H2SO4 + H2O (Karyu Table 3).
  !> @param[in] temperature  Temperature (K)
  !> @return    k            Rate coefficient (m6 s-1)
  elemental function rate_so3_h2o( temperature ) result( k )
    implicit none
    real(kind=r_def), intent(in) :: temperature
    real(kind=r_def)             :: k
    k = 2.3e-43_r_def * temperature * exp( 6540.0_r_def / temperature )     &
        * cm6_to_m6
  end function rate_so3_h2o

  !> @brief R3, H2SO4 + H2O -> SO3 + 2 H2O (Karyu Table 3).
  !> @param[in] temperature  Temperature (K)
  !> @return    k            Rate coefficient (m3 s-1)
  elemental function rate_h2so4_h2o( temperature ) result( k )
    implicit none
    real(kind=r_def), intent(in) :: temperature
    real(kind=r_def)             :: k
    k = 7.0e-14_r_def * exp( -5170.0_r_def / temperature ) * cm3_to_m3
  end function rate_h2so4_h2o

  !> @brief R4, SO3 + CO -> SO2 + CO2 (Karyu Table 3).
  !> @param[in] temperature  Temperature (K)
  !> @return    k            Rate coefficient (m3 s-1)
  elemental function rate_so3_co( temperature ) result( k )
    implicit none
    real(kind=r_def), intent(in) :: temperature
    real(kind=r_def)             :: k
    k = 1.0e-11_r_def * exp( -13000.0_r_def / temperature ) * cm3_to_m3
  end function rate_so3_co

end module venus_cloud_constants_mod
