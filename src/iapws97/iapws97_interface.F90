module module_iapws97
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: module_iapws, only: abst_iapws_gibbs, abst_iapws_helmholtz, &
                              type_iapws_gibbs_coefficient, type_iapws_helmholtz_property, type_iapws_property
    implicit none (type, external)
    private

    public :: type_iapws97

    type :: type_iapws97_auxiliary
        private
        real(real64) :: T_star
        real(real64) :: p_star
        logical :: is_initialized = .false.
    contains
        procedure, pass(self), public :: initialize => initialize_type_iapws97_auxiliary
        procedure, pass(self), public :: calc_p_boundary => calc_p_boundary_iapws97_region23
        procedure, pass(self), public :: calc_T_boundary => calc_T_boundary_iapws97_region23
    end type type_iapws97_auxiliary

    interface
        module pure elemental subroutine initialize_type_iapws97_auxiliary(self)
            implicit none
            class(type_iapws97_auxiliary), intent(inout) :: self
        end subroutine initialize_type_iapws97_auxiliary

        module pure elemental function calc_p_boundary_iapws97_region23(self, temperature) result(pressure)
            implicit none
            class(type_iapws97_auxiliary), intent(in) :: self
            real(real64), intent(in) :: temperature
            real(real64) :: pressure

        end function calc_p_boundary_iapws97_region23

        module pure elemental function calc_T_boundary_iapws97_region23(self, pressure) result(temperature)
            implicit none
            class(type_iapws97_auxiliary), intent(in) :: self
            real(real64), intent(in) :: pressure
            real(real64) :: temperature

        end function calc_T_boundary_iapws97_region23
    end interface

    type, extends(abst_iapws_gibbs) :: type_iapws97_region1
    contains
        procedure, pass(self), public :: initialize => initialize_type_iapws97_region1
        procedure, pass(self), public :: calc_gamma => calc_gamma_iapws97_region1
        procedure, pass(self), public :: calc_gamma_batch => calc_gamma_batch_iapws97_region1
        procedure, pass(self), public :: calc_cp_derivatives => calc_cp_derivatives_iapws97_region1
        procedure, pass(self), public :: calc_gamma_cp => calc_gamma_cp_iapws97_region1
    end type type_iapws97_region1

    interface
        !> Initialize the IAPWS-97 Region 1 object.
        module pure elemental subroutine calc_gamma_cp_iapws97_region1(self, T_in, P_in, coef, dcp_dT, dcp_dp)
            implicit none
            class(type_iapws97_region1), intent(in) :: self
            real(real64), intent(in) :: T_in, P_in
            type(type_iapws_gibbs_coefficient), intent(inout) :: coef
            real(real64), intent(out) :: dcp_dT, dcp_dp
        end subroutine calc_gamma_cp_iapws97_region1

        module pure recursive subroutine calc_gamma_batch_iapws97_region1(self, T_in, P_in, coef)
            implicit none
            class(type_iapws97_region1), intent(in) :: self
            real(real64), intent(in) :: T_in(:), P_in(:)
            real(real64), intent(out) :: coef(:, :)
        end subroutine

        module pure elemental subroutine calc_cp_derivatives_iapws97_region1(self, T_in, p_in, dcp_dT, dcp_dp)
            implicit none
            class(type_iapws97_region1), intent(in) :: self
            real(real64), intent(in) :: T_in, p_in
            real(real64), intent(out) :: dcp_dT, dcp_dp
        end subroutine calc_cp_derivatives_iapws97_region1

        module pure elemental subroutine initialize_type_iapws97_region1(self)
            implicit none
            !> Initialize the IAPWS-97 Region 1 object.
            class(type_iapws97_region1), intent(inout) :: self
        end subroutine initialize_type_iapws97_region1

        !> Calculate the dimensionless Gibbs free energy \(\gamma\) for Region 1.
        module pure elemental subroutine calc_gamma_iapws97_region1(self, T_in, P_in, coef)
            implicit none
            class(type_iapws97_region1), intent(in) :: self
            !> Inverse reduced temperature Tc/T, [-]
            !> Temperature, T [K].
            real(real64), intent(in) :: T_in
            !> Pressure, p [Pa].
            real(real64), intent(in) :: P_in
            !> IAPWS Gibbs coefficients
            type(type_iapws_gibbs_coefficient), intent(inout) :: coef
        end subroutine calc_gamma_iapws97_region1
    end interface

    type, extends(abst_iapws_gibbs) :: type_iapws97_region2
    contains
        procedure, pass(self), public :: initialize => initialize_type_iapws97_region2
        procedure, pass(self), public :: calc_gamma => calc_gamma_iapws97_region2
        procedure, pass(self), public :: calc_gamma_metastable => calc_gamma_metastable_region2
        procedure, pass(self), public :: calc_gamma_batch => calc_gamma_batch_iapws97_region2
        procedure, pass(self), public :: calc_cp_derivatives => calc_cp_derivatives_iapws97_region2
        procedure, pass(self), public :: calc_gamma_cp => calc_gamma_cp_iapws97_region2
    end type type_iapws97_region2

    interface
        !> Initialize the IAPWS-97 Region 2 object.
        module pure elemental subroutine calc_gamma_metastable_region2(self, T, p, coef)
            implicit none
            class(type_iapws97_region2), intent(in) :: self
            real(real64), intent(in) :: T, p
            type(type_iapws_gibbs_coefficient), intent(out) :: coef
        end subroutine calc_gamma_metastable_region2

        module pure elemental subroutine calc_gamma_cp_iapws97_region2(self, T_in, P_in, coef, dcp_dT, dcp_dp)
            implicit none
            class(type_iapws97_region2), intent(in) :: self
            real(real64), intent(in) :: T_in, P_in
            type(type_iapws_gibbs_coefficient), intent(inout) :: coef
            real(real64), intent(out) :: dcp_dT, dcp_dp
        end subroutine calc_gamma_cp_iapws97_region2

        module pure recursive subroutine calc_gamma_batch_iapws97_region2(self, T_in, P_in, coef)
            implicit none
            class(type_iapws97_region2), intent(in) :: self
            real(real64), intent(in) :: T_in(:), P_in(:)
            real(real64), intent(out) :: coef(:, :)
        end subroutine

        module pure elemental subroutine calc_cp_derivatives_iapws97_region2(self, T_in, p_in, dcp_dT, dcp_dp)
            implicit none
            class(type_iapws97_region2), intent(in) :: self
            real(real64), intent(in) :: T_in, p_in
            real(real64), intent(out) :: dcp_dT, dcp_dp
        end subroutine calc_cp_derivatives_iapws97_region2

        module pure elemental subroutine initialize_type_iapws97_region2(self)
            implicit none
            !> IAPWS-97 Region 2 object.
            class(type_iapws97_region2), intent(inout) :: self
        end subroutine initialize_type_iapws97_region2

        !> Calculate the Gibbs free energy \(\gamma\) for Region 2.
        module pure elemental subroutine calc_gamma_iapws97_region2(self, T_in, P_in, coef)
            implicit none
            !> IAPWS-97 Region 2 object.
            class(type_iapws97_region2), intent(in) :: self
            !> Temperature, T [K].
            real(real64), intent(in) :: T_in
            !> Pressure, p [Pa].
            real(real64), intent(in) :: P_in
            !> IAPWS Gibbs coefficients
            type(type_iapws_gibbs_coefficient), intent(inout) :: coef
        end subroutine calc_gamma_iapws97_region2
    end interface

    type, extends(abst_iapws_helmholtz) :: type_iapws97_region3
    contains
        procedure, pass(self), public :: initialize => initialize_type_iapws97_region3
        procedure, pass(self), public :: calc_phi => calc_phi_iapws97_region3
        procedure, pass(self), public :: calc_cp_derivatives => calc_cp_derivatives_iapws97_region3
        procedure, pass(self), public :: calc_pressure_pair => calc_pressure_pair_iapws97_region3
    end type type_iapws97_region3

    interface
        pure module subroutine prepare_region3_pressure(tau, coef)
            implicit none
            real(real64), intent(in) :: tau
            real(real64), intent(out) :: coef(0:11)
        end subroutine prepare_region3_pressure

        module pure elemental subroutine calc_pressure_pair_iapws97_region3(self, T_in, rho_in, p, p_rho)
            implicit none
            class(type_iapws97_region3), intent(in) :: self
            real(real64), intent(in) :: T_in, rho_in
            real(real64), intent(out) :: p, p_rho
        end subroutine calc_pressure_pair_iapws97_region3

        module pure elemental subroutine calc_cp_derivatives_iapws97_region3(self, T_in, rho_in, dcp_dT, dcp_dp, prop_in)
            implicit none
            class(type_iapws97_region3), intent(in) :: self
            real(real64), intent(in) :: T_in, rho_in
            real(real64), intent(out) :: dcp_dT, dcp_dp
            type(type_iapws_helmholtz_property), intent(in), optional :: prop_in
        end subroutine calc_cp_derivatives_iapws97_region3

        module pure elemental subroutine initialize_type_iapws97_region3(self)
            implicit none
            !> IAPWS-95 model instance
            class(type_iapws97_region3), intent(inout) :: self
        end subroutine initialize_type_iapws97_region3

        module pure elemental subroutine calc_phi_iapws97_region3(self, tau, delta, property)
            implicit none
            !> IAPWS-95 model instance
            class(type_iapws97_region3), intent(in) :: self
            !> Inverse reduced temperature Tc/T, [-]
            real(real64), intent(in) :: tau
            !> Reduced density ρ/rho_c, [-]
            real(real64), intent(in) :: delta
            !> IAPWS-95 helmholtz properties
            type(type_iapws_helmholtz_property), intent(inout) :: property
        end subroutine calc_phi_iapws97_region3
    end interface

    type :: type_iapws97_region4
        private
        real(real64) :: T_star
        real(real64) :: p_star
        logical :: is_initialized = .false.
    contains
        procedure, pass(self), public :: initialize => initialize_type_iapws97_region4
        procedure, pass(self), public :: calc_psat => calc_psat_iapws97_region4
        procedure, pass(self), public :: calc_tsat => calc_tsat_iapws97_region4
        procedure, pass(self), public :: calc_dpsat_dT => calc_dpsat_dT_iapws97_region4
    end type type_iapws97_region4

    interface
        module pure elemental function calc_dpsat_dT_iapws97_region4(self, temperature) result(slope)
            implicit none
            class(type_iapws97_region4), intent(in) :: self
            real(real64), intent(in) :: temperature
            real(real64) :: slope
        end function calc_dpsat_dT_iapws97_region4

        module pure elemental subroutine initialize_type_iapws97_region4(self)
            implicit none
            class(type_iapws97_region4), intent(inout) :: self

        end subroutine initialize_type_iapws97_region4

        module pure elemental function calc_psat_iapws97_region4(self, temperature) result(P_sat)
            implicit none
            class(type_iapws97_region4), intent(in) :: self
            real(real64), intent(in) :: temperature
            real(real64) :: P_sat

        end function calc_psat_iapws97_region4

        module pure elemental function calc_tsat_iapws97_region4(self, pressure) result(T_sat)
            implicit none
            class(type_iapws97_region4), intent(in) :: self
            real(real64), intent(in) :: pressure
            real(real64) :: T_sat

        end function calc_tsat_iapws97_region4
    end interface

    type, extends(abst_iapws_gibbs) :: type_iapws97_region5
    contains
        procedure, pass(self), public :: initialize => initialize_type_iapws97_region5
        procedure, pass(self), public :: calc_gamma => calc_gamma_iapws97_region5
        procedure, pass(self), public :: calc_gamma_batch => calc_gamma_batch_iapws97_region5
        procedure, pass(self), public :: calc_cp_derivatives => calc_cp_derivatives_iapws97_region5
    end type type_iapws97_region5

    interface
        !> Initialize the IAPWS-97 Region 5 object.
        module pure recursive subroutine calc_gamma_batch_iapws97_region5(self, T_in, P_in, coef)
            implicit none
            class(type_iapws97_region5), intent(in) :: self
            real(real64), intent(in) :: T_in(:), P_in(:)
            real(real64), intent(out) :: coef(:, :)
        end subroutine

        module pure elemental subroutine calc_cp_derivatives_iapws97_region5(self, T_in, p_in, dcp_dT, dcp_dp)
            implicit none
            class(type_iapws97_region5), intent(in) :: self
            real(real64), intent(in) :: T_in, p_in
            real(real64), intent(out) :: dcp_dT, dcp_dp
        end subroutine calc_cp_derivatives_iapws97_region5

        module pure elemental subroutine initialize_type_iapws97_region5(self)
            implicit none
            !> IAPWS-97 Region 5 object.
            class(type_iapws97_region5), intent(inout) :: self
        end subroutine initialize_type_iapws97_region5

        !> Calculate the dimensionless Gibbs free energy \(\gamma\) for Region 5.
        module pure elemental subroutine calc_gamma_iapws97_region5(self, T_in, P_in, coef)
            implicit none
            !> IAPWS-97 Region 5 object.
            class(type_iapws97_region5), intent(in) :: self
            !> Temperature, T [K].
            real(real64), intent(in) :: T_in
            !> Pressure, p [Pa].
            real(real64), intent(in) :: P_in
            !> IAPWS Gibbs coefficients
            type(type_iapws_gibbs_coefficient), intent(inout) :: coef
        end subroutine calc_gamma_iapws97_region5
    end interface

    type :: type_iapws97
        private
        type(type_iapws97_auxiliary) :: auxiliary
        type(type_iapws97_region1) :: region1
        type(type_iapws97_region2) :: region2
        type(type_iapws97_region3) :: region3
        type(type_iapws97_region4) :: region4
        type(type_iapws97_region5) :: region5
    contains
        procedure, pass(self), public :: initialize => initialize_type_iapws97
        procedure, pass(self), public :: metastable_vapor => metastable_vapor_iapws97
        procedure, pass(self), public :: backward_volume => backward_volume_iapws97
        procedure, pass(self), public :: backward_temperature => backward_temperature_iapws97
        procedure, pass(self), public :: saturation_endpoints => saturation_endpoints_iapws97
        procedure, pass(self), public :: saturation_slope => saturation_slope_iapws97
        procedure, pass(self), public :: saturation_pressure => saturation_pressure_iapws97
        procedure, pass(self), public :: saturation_temperature => saturation_temperature_iapws97
        procedure, pass(self), public :: get_region => get_region_iapws97
        procedure, pass(self), public :: calc_properties_batch => calc_properties_batch_iapws97
        procedure, pass(self), public :: calc_properties => calc_properties_iapws97
        procedure, pass(self), public :: evaluate_state => evaluate_state_iapws97
        procedure, pass(self), public :: calc_nu => calc_nu_iapws97
        procedure, pass(self), public :: calc_rho => calc_rho_iapws97
        procedure, pass(self), public :: calc_drho_dT => calc_drho_dT_iapws97
        procedure, pass(self), public :: calc_drho_dp => calc_drho_dp_iapws97
        procedure, pass(self), public :: calc_u => calc_u_iapws97
        procedure, pass(self), public :: calc_h => calc_h_iapws97
        procedure, pass(self), public :: calc_s => calc_s_iapws97
        procedure, pass(self), public :: calc_cp => calc_cp_iapws97
        procedure, pass(self), public :: calc_cv => calc_cv_iapws97
        procedure, pass(self), public :: calc_w => calc_w_iapws97
        procedure, pass(self), public :: calc_saturation_properties_batch => calc_saturation_properties_batch_iapws97
        procedure, pass(self), public :: calc_saturation_properties => calc_saturation_properties_iapws97
        procedure, pass(self), public :: calc_cp_derivatives => calc_cp_derivatives_iapws97
        procedure, pass(self), public :: calc_latent_heat => calc_latent_heat_iapws97
        procedure, pass(self), public :: calc_saturation_density => calc_saturation_density_iapws97
        procedure, pass(self), public :: calc_saturation_cp => calc_saturation_cp_iapws97
        procedure, pass(self), public :: calc_saturation_drho_dT => calc_saturation_drho_dT_iapws97
        procedure, pass(self), public :: calc_saturation_drho_dP => calc_saturation_drho_dP_iapws97
        procedure, pass(self), public :: calc_dcp_dT => calc_dcp_dT_iapws97
        procedure, pass(self), public :: calc_dcp_dp => calc_dcp_dp_iapws97
        procedure, pass(self), public :: calc_saturation_dcp_dT => calc_saturation_dcp_dT_iapws97
        procedure, pass(self), public :: calc_saturation_density_dT => calc_saturation_density_dT_iapws97
        procedure, pass(self), public :: calc_latent_heat_dT => calc_latent_heat_dT_iapws97
    end type type_iapws97

    interface
        module pure elemental subroutine metastable_vapor_iapws97(self, T, p, property, valid)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T, p
            type(type_iapws_property), intent(inout) :: property
            logical, intent(out) :: valid
        end subroutine metastable_vapor_iapws97

        module pure elemental function backward_volume_iapws97(self, T, p) result(v)
            implicit none
            real(real64) :: v
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T, p
        end function backward_volume_iapws97

        module pure elemental function backward_temperature_iapws97(self, p, input, region, entropy) result(T)
            implicit none
            real(real64) :: T
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: p, input
            integer, intent(in) :: region
            logical, intent(in), optional :: entropy
        end function backward_temperature_iapws97

        module pure elemental subroutine saturation_endpoints_iapws97(self, T, liquid, vapor, valid)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T
            type(type_iapws_property), intent(out) :: liquid, vapor
            logical, intent(out) :: valid
        end subroutine saturation_endpoints_iapws97

        module pure elemental function saturation_slope_iapws97(self, T) result(slope)
            implicit none
            real(real64) :: slope
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T
        end function saturation_slope_iapws97

        module pure elemental function saturation_pressure_iapws97(self, T) result(p_sat)
            implicit none
            real(real64) :: p_sat
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T
        end function saturation_pressure_iapws97

        module pure elemental function saturation_temperature_iapws97(self, p) result(T_sat)
            implicit none
            real(real64) :: T_sat
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: p
        end function saturation_temperature_iapws97

        module pure elemental subroutine calc_saturation_properties_iapws97(self, T_in, rho_vap, rho_liq, &
                                                                            cp_vap, cp_liq, drho_dT_vap, drho_dT_liq, &
                                                                            drho_dP_vap, drho_dP_liq, density_dT_vap, &
                                                                            density_dT_liq, dcp_dT_vap, dcp_dT_liq, &
                                                                            latent_heat, dlatent_heat_dT)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(out), optional :: rho_vap, rho_liq, cp_vap, cp_liq, drho_dT_vap, drho_dT_liq, &
                                                   drho_dP_vap, drho_dP_liq, density_dT_vap, density_dT_liq, &
                                                   dcp_dT_vap, dcp_dT_liq, latent_heat, dlatent_heat_dT
        end subroutine

        module pure elemental subroutine calc_cp_derivatives_iapws97(self, T_in, p_in, dcp_dT, dcp_dp)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in, p_in
            real(real64), intent(out) :: dcp_dT, dcp_dp
        end subroutine

        module pure elemental subroutine calc_dcp_dT_iapws97(self, T_in, p_in, dcp_dT)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in, p_in
            real(real64), intent(out) :: dcp_dT
        end subroutine calc_dcp_dT_iapws97

        module pure elemental subroutine calc_dcp_dp_iapws97(self, T_in, p_in, dcp_dp)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in, p_in
            real(real64), intent(out) :: dcp_dp
        end subroutine calc_dcp_dp_iapws97

        module pure elemental subroutine calc_saturation_dcp_dT_iapws97(self, T_in, dcp_dT_vap, dcp_dT_liq)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(out), optional :: dcp_dT_vap, dcp_dT_liq
        end subroutine calc_saturation_dcp_dT_iapws97

        module pure elemental subroutine calc_saturation_density_dT_iapws97(self, T_in, drho_dT_vap, drho_dT_liq)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(out), optional :: drho_dT_vap, drho_dT_liq
        end subroutine calc_saturation_density_dT_iapws97

        module pure elemental subroutine calc_latent_heat_dT_iapws97(self, T_in, dlatent_heat_dT)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(out) :: dlatent_heat_dT
        end subroutine calc_latent_heat_dT_iapws97

        module pure elemental subroutine initialize_type_iapws97(self)
            implicit none
            class(type_iapws97), intent(inout) :: self
        end subroutine initialize_type_iapws97

        module pure elemental function get_region_iapws97(self, T_in, p_in) result(region_id)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            integer(int32) :: region_id

        end function get_region_iapws97

        module pure elemental subroutine evaluate_state_iapws97(self, T_in, p_in, property, guess_rho)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in, p_in
            type(type_iapws_property), intent(inout) :: property
            real(real64), intent(in), optional :: guess_rho
        end subroutine evaluate_state_iapws97

        module pure elemental subroutine calc_properties_iapws97(self, T_in, p_in, property)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            type(type_iapws_property), intent(inout) :: property

        end subroutine calc_properties_iapws97

        module pure elemental subroutine calc_nu_iapws97(self, T_in, p_in, nu)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: nu

        end subroutine calc_nu_iapws97

        module pure elemental subroutine calc_rho_iapws97(self, T_in, p_in, rho)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: rho

        end subroutine calc_rho_iapws97

        module pure elemental subroutine calc_drho_dT_iapws97(self, T_in, p_in, drho_dT)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: drho_dT

        end subroutine calc_drho_dT_iapws97

        module pure elemental subroutine calc_drho_dp_iapws97(self, T_in, p_in, drho_dp)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: drho_dp

        end subroutine calc_drho_dp_iapws97

        module pure elemental subroutine calc_u_iapws97(self, T_in, p_in, u)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: u

        end subroutine calc_u_iapws97

        module pure elemental subroutine calc_h_iapws97(self, T_in, p_in, h)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: h

        end subroutine calc_h_iapws97

        module pure elemental subroutine calc_s_iapws97(self, T_in, p_in, s)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: s

        end subroutine calc_s_iapws97

        module pure elemental subroutine calc_cp_iapws97(self, T_in, p_in, cp)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: cp

        end subroutine calc_cp_iapws97

        module pure elemental subroutine calc_cv_iapws97(self, T_in, p_in, cv)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: cv

        end subroutine calc_cv_iapws97

        module pure elemental subroutine calc_w_iapws97(self, T_in, p_in, w)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(in) :: p_in
            real(real64), intent(inout) :: w

        end subroutine calc_w_iapws97

        !> Calculate Latent Heat of Vaporization [J/kg]
        !> User must provide EITHER T_in [K] OR p_in [Pa].
        module pure elemental subroutine calc_latent_heat_iapws97(self, latent_heat, T_in, p_in)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(inout) :: latent_heat
            real(real64), intent(in), optional :: T_in
            real(real64), intent(in), optional :: p_in
        end subroutine calc_latent_heat_iapws97

        !> 飽和蒸気密度と飽和液体密度を計算 (T入力)
        module pure elemental subroutine calc_saturation_density_iapws97(self, T_in, rho_vap, rho_liq)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(inout), optional :: rho_vap ! 飽和蒸気密度 rho''
            real(real64), intent(inout), optional :: rho_liq ! 飽和液体密度 rho'

        end subroutine calc_saturation_density_iapws97

        module pure elemental subroutine calc_saturation_cp_iapws97(self, T_in, cp_vap, cp_liq)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            real(real64), intent(inout), optional :: cp_vap ! 飽和蒸気比熱 cp''
            real(real64), intent(inout), optional :: cp_liq ! 飽和液体比熱 cp'

        end subroutine calc_saturation_cp_iapws97

        ! --- [追加] 飽和状態の密度温度微分 (drho/dT)_P ---
        module pure elemental subroutine calc_saturation_drho_dT_iapws97(self, T_in, drho_dT_vap, drho_dT_liq)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            !> 飽和蒸気 (Region 2) の (d_rho/d_T)_P
            real(real64), intent(inout), optional :: drho_dT_vap
            !> 飽和液体 (Region 1) の (d_rho/d_T)_P
            real(real64), intent(inout), optional :: drho_dT_liq
        end subroutine calc_saturation_drho_dT_iapws97

        ! --- [追加] 飽和状態の密度圧力微分 (drho/dP)_T ---
        module pure elemental subroutine calc_saturation_drho_dP_iapws97(self, T_in, drho_dP_vap, drho_dP_liq)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in
            !> 飽和蒸気 (Region 2) の (d_rho/d_P)_T
            real(real64), intent(inout), optional :: drho_dP_vap
            !> 飽和液体 (Region 1) の (d_rho/d_P)_T
            real(real64), intent(inout), optional :: drho_dP_liq
        end subroutine calc_saturation_drho_dP_iapws97

    end interface

    interface
        module pure recursive subroutine calc_properties_batch_iapws97(self, T_in, P_in, rho, drho_dT, drho_dP, &
                                                                       cp, cv, w, u, s, h, nu, p, status, region_id)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in(:), P_in(:)
            real(real64), intent(out), optional :: rho(:), drho_dT(:), drho_dP(:), cp(:), cv(:), w(:), u(:), s(:), &
                                                   h(:), nu(:), p(:)
            integer, intent(out), optional :: status(:), region_id(:)
        end subroutine
    end interface

    interface
        module pure recursive subroutine calc_saturation_properties_batch_iapws97(self, T_in, rho_vap, rho_liq, &
                                                                                  cp_vap, cp_liq, drho_dT_vap, drho_dT_liq, &
                                                                                  drho_dP_vap, drho_dP_liq, density_dT_vap, &
                                                                                  density_dT_liq, dcp_dT_vap, dcp_dT_liq, &
                                                                                  latent_heat, dlatent_heat_dT, status)
            implicit none
            class(type_iapws97), intent(in) :: self
            real(real64), intent(in) :: T_in(:)
            real(real64), intent(out), optional :: rho_vap(:), rho_liq(:), cp_vap(:), cp_liq(:), &
                                                   drho_dT_vap(:), drho_dT_liq(:), drho_dP_vap(:), drho_dP_liq(:), &
                                                   density_dT_vap(:), density_dT_liq(:), dcp_dT_vap(:), dcp_dT_liq(:), &
                                                   latent_heat(:), dlatent_heat_dT(:)
            integer, intent(out), optional :: status(:)
        end subroutine
    end interface

end module module_iapws97
