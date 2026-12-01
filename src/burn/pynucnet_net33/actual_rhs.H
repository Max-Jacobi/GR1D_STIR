#ifndef ACTUAL_RHS_H
#define ACTUAL_RHS_H

#include <amrex_bridge.H>

#include <actual_network.H>
#include <burn_type.H>
#include <screen.H>
#include <rate_type.H>
#include <approximate_rates.H>
#include <modified_rates.H>
#include <branched_rates.H>
#include <beta_limited_rates.H>
#include <reaclib_rates.H>
#include <derived_rates.H>
#include <table_rates.H>
#include <tabular_weak_rates.H>
#include <fill_rates.H>

template<class T>
inline
void ener_gener_rate(T const& dydt, Real& enuc)
{

    // Computes the instantaneous energy generation rate (from the nuclei)

    // This is basically e = m c**2

    enuc = 0.0_rt;

    for (int n = 1; n <= NumSpec; ++n) {
        enuc += dydt(n) * network::mion(n);
    }

    enuc *= C::enuc_conv2;
}


#ifdef SCREENING
template <int do_T_derivatives, typename T>
inline
void evaluate_screening(const burn_t& state,
                        const Array1D<Real, 1, NumSpec>& Y,
                        T& rate_eval) {

    using namespace Rates;
    using namespace Species;

    // Evaluating screening factors

    plasma_state_t pstate{};
    fill_plasma_state(pstate, state.T, state.rho, Y);

    Real log_scor;

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 2.0_rt, 1.0_rt, 3.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_d_t) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 2.0_rt, 2.0_rt, 4.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He2_He4) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 6.0_rt, 12.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_C12) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 3.0_rt, 2.0_rt, 3.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He3_He3) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 8.0_rt, 16.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_O16) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 7.0_rt, 14.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_N14) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 27.0_rt, 57.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Co57) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 19.0_rt, 39.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_K39) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 20.0_rt, 40.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Ca40) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 18.0_rt, 36.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Ar36) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 21.0_rt, 43.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Sc43) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 26.0_rt, 56.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Fe56) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 9.0_rt, 18.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_F18) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 6.0_rt, 12.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_C12) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 1.0_rt, 1.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_p) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 22.0_rt, 44.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Ti44) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 3.0_rt, 2.0_rt, 3.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_t_He3) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 12.0_rt, 24.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Mg24) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(6.0_rt, 12.0_rt, 8.0_rt, 16.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_C12_O16) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 23.0_rt, 47.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_V47) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 1.0_rt, 2.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_d) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 10.0_rt, 21.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Ne21) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 2.0_rt, 3.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_He3) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 24.0_rt, 48.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Cr48) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 27.0_rt, 55.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Co55) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(6.0_rt, 12.0_rt, 6.0_rt, 12.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_C12_C12) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 2.0_rt, 1.0_rt, 2.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_d_d) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 2.0_rt, 2.0_rt, 3.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_d_He3) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 2.0_rt, 4.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_He4) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 10.0_rt, 20.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Ne20) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 13.0_rt, 27.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Al27) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 25.0_rt, 51.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Mn51) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 11.0_rt, 23.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Na23) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 27.0_rt, 56.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Co56) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 26.0_rt, 54.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Fe54) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 2.0_rt, 2.0_rt, 4.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_d_He4) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 26.0_rt, 52.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Fe52) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 10.0_rt, 21.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Ne21) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 16.0_rt, 32.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_S32) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 3.0_rt, 1.0_rt, 3.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_t_t) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 25.0_rt, 51.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Mn51) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 27.0_rt, 55.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Co55) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 15.0_rt, 31.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_P31) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 2.0_rt, 4.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_He4) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 11.0_rt, 23.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Na23) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 13.0_rt, 27.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Al27) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 28.0_rt, 58.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Ni58) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 8.0_rt, 16.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_O16) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 1.0_rt, 3.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_t) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 14.0_rt, 28.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Si28) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(6.0_rt, 12.0_rt, 10.0_rt, 20.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_C12_Ne20) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 26.0_rt, 54.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Fe54) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 17.0_rt, 35.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_p_Cl35) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(8.0_rt, 16.0_rt, 8.0_rt, 16.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_O16_O16) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 4.0_rt, 8.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_Be8) = log_scor;
    }

    {
        auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 7.0_rt, 13.0_rt);
        actual_log_screen(pstate, scn_fac, log_scor);
        rate_eval.log_screen(k_He4_N13) = log_scor;
    }

}
#endif


template <int do_T_derivatives, typename T>
inline
void evaluate_rates(const burn_t& state, T& rate_eval) {

    using namespace Rates;

    // create molar fractions

    Array1D<Real, 1, NumSpec> Y;
    for (int n = 1; n <= NumSpec; ++n) {
        Y(n) = state.xn[n-1] * aion_inv[n-1];
    }

    assert(state.y_e != 0.0);

    [[maybe_unused]] Real rhoy = state.rho * state.y_e;
    [[maybe_unused]] Real temp = state.T;

    // Precompute screening terms

#ifdef SCREENING
    evaluate_screening<do_T_derivatives, T>(state, Y, rate_eval);
#endif

    const tf_t tfactors = evaluate_tfactors(state.T);

    // Fill in different rates

    rate_util::fill_rates(tfactors, state.T, state.rho, rhoy, Y, rate_eval);

}

inline
void rhs_nuc(const burn_t& state,
             Array1D<Real, 1, NumSpec>& ydot_nuc,
             const Array1D<Real, 1, NumSpec>& Y,
             const Array1D<Real, 1, Rates::NumRates>& screened_rates) {

    using namespace Rates;
    using namespace Species;

    ydot_nuc(N) =
        (-screened_rates(k_p_n_to_d_reaclib)*Y(N)*Y(H1)*state.rho + screened_rates(k_d_to_n_p_reaclib)*Y(H2)) +
        (-screened_rates(k_d_n_to_t_reaclib)*Y(H2)*Y(N)*state.rho + screened_rates(k_t_to_n_d_reaclib)*Y(H3)) +
        (-screened_rates(k_He3_n_to_He4_reaclib)*Y(He3)*Y(N)*state.rho + screened_rates(k_He4_to_n_He3_reaclib)*Y(He4)) +
        (-screened_rates(k_N13_n_to_N14_reaclib)*Y(N13)*Y(N)*state.rho + screened_rates(k_N14_to_n_N13_reaclib)*Y(N14)) +
        (-screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(Ne20)*Y(N)*state.rho + screened_rates(k_Ne21_to_n_Ne20_reaclib)*Y(Ne21)) +
        (-screened_rates(k_Na22_n_to_Na23_reaclib)*Y(Na22)*Y(N)*state.rho + screened_rates(k_Na23_to_n_Na22_reaclib)*Y(Na23)) +
        (0.5*screened_rates(k_d_d_to_n_He3_reaclib)*std::pow(Y(H2), 2)*state.rho + -screened_rates(k_He3_n_to_d_d_reaclib)*Y(He3)*Y(N)*state.rho) +
        (screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*Y(H3)*state.rho + -screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*Y(N)*state.rho) +
        (-screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*Y(N)*state.rho + screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*Y(H3)*state.rho) +
        (screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*Y(Ne21)*state.rho + -screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*Y(N)*state.rho) +
        (screened_rates(k_t_t_to_n_n_He4_reaclib)*std::pow(Y(H3), 2)*state.rho + -screened_rates(k_He4_n_n_to_t_t_reaclib)*Y(He4)*std::pow(Y(N), 2)*std::pow(state.rho, 2)) +
        (screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*Y(H3)*state.rho + -screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*Y(H1)*std::pow(state.rho, 2)) +
        (-0.5*screened_rates(k_p_p_n_to_p_d_reaclib)*Y(N)*std::pow(Y(H1), 2)*std::pow(state.rho, 2) + screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H2)*Y(H1)*state.rho) +
        (-screened_rates(k_Co55_n_to_Co56_reaclib)*Y(Co55)*Y(N)*state.rho + screened_rates(k_Co56_to_n_Co55_reaclib)*Y(Co56)) +
        (-screened_rates(k_Co56_n_to_Co57_reaclib)*Y(Co56)*Y(N)*state.rho + screened_rates(k_Co57_to_n_Co56_reaclib)*Y(Co57)) +
        (-screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*Y(N)*state.rho + screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*Y(H1)*state.rho) +
        (-screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*Y(N)*state.rho + screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*Y(H1)*state.rho) +
        (-screened_rates(k_Fe52_n_n_to_Fe54_approx)*Y(Fe52)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + 2.0*screened_rates(k_Fe54_to_Fe52_n_n_approx)*Y(Fe54)) +
        (-screened_rates(k_Fe54_n_n_to_Fe56_approx)*Y(Fe54)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + 2.0*screened_rates(k_Fe56_to_Fe54_n_n_approx)*Y(Fe56)) +
        (-screened_rates(k_Ni56_n_n_to_Ni58_approx)*Y(Ni56)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + 2.0*screened_rates(k_Ni58_to_Ni56_n_n_approx)*Y(Ni58)) +
        (-screened_rates(k_n_to_p_beta_neg_weaktab)*Y(N) + screened_rates(k_p_to_n_electron_capture_weaktab)*Y(H1));

    ydot_nuc(H1) =
        (-screened_rates(k_p_n_to_d_reaclib)*Y(N)*Y(H1)*state.rho + screened_rates(k_d_to_n_p_reaclib)*Y(H2)) +
        -screened_rates(k_p_p_to_d_beta_pos_reaclib)*std::pow(Y(H1), 2)*state.rho +
        -screened_rates(k_p_p_to_d_electron_capture_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)*state.y_e +
        (-screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho + screened_rates(k_He3_to_p_d_reaclib)*Y(He3)) +
        (-screened_rates(k_t_p_to_He4_reaclib)*Y(H1)*Y(H3)*state.rho + screened_rates(k_He4_to_p_t_reaclib)*Y(He4)) +
        -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho +
        (-screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho + screened_rates(k_N13_to_p_C12_reaclib)*Y(N13)) +
        (-screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(Ne21)*Y(H1)*state.rho + screened_rates(k_Na22_to_p_Ne21_reaclib)*Y(Na22)) +
        (-screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(Na23)*Y(H1)*state.rho + screened_rates(k_Mg24_to_p_Na23_reaclib)*Y(Mg24)) +
        (-screened_rates(k_Al27_p_to_Si28_reaclib)*Y(Al27)*Y(H1)*state.rho + screened_rates(k_Si28_to_p_Al27_reaclib)*Y(Si28)) +
        (-screened_rates(k_P31_p_to_S32_reaclib)*Y(P31)*Y(H1)*state.rho + screened_rates(k_S32_to_p_P31_reaclib)*Y(S32)) +
        (-screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(Mn51)*Y(H1)*state.rho + screened_rates(k_Fe52_to_p_Mn51_reaclib)*Y(Fe52)) +
        (-screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(Co55)*Y(H1)*state.rho + screened_rates(k_Ni56_to_p_Co55_reaclib)*Y(Ni56)) +
        (0.5*screened_rates(k_d_d_to_p_t_reaclib)*std::pow(Y(H2), 2)*state.rho + -screened_rates(k_t_p_to_d_d_reaclib)*Y(H1)*Y(H3)*state.rho) +
        (screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*Y(N)*state.rho + -screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*Y(H3)*state.rho) +
        (screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho + -screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*Y(H1)*state.rho) +
        (0.5*screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(Na23)*Y(H1)*state.rho) +
        (screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho + -screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*Y(H1)*state.rho) +
        (screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*Y(O16)*state.rho + -screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*Y(H1)*state.rho) +
        (0.5*screened_rates(k_O16_O16_to_p_P31_reaclib)*std::pow(Y(O16), 2)*state.rho + -screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(P31)*Y(H1)*state.rho) +
        (screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho + -screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*Y(H1)*state.rho) +
        (screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*Y(Ne20)*state.rho + -screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*Y(H1)*state.rho) +
        (-screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*Y(H1)*state.rho + screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*Y(Ne20)*state.rho) +
        (-screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*Y(H1)*state.rho + screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*Y(Mg24)*state.rho) +
        (-screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*Y(H1)*state.rho + screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*Y(He4)*state.rho + -screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*Y(H1)*state.rho) +
        (screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*Y(He4)*state.rho + -screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*Y(H1)*state.rho) +
        (screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*Y(H3)*state.rho + -screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*Y(H1)*std::pow(state.rho, 2)) +
        (screened_rates(k_He3_He3_to_p_p_He4_reaclib)*std::pow(Y(He3), 2)*state.rho + -screened_rates(k_He4_p_p_to_He3_He3_reaclib)*Y(He4)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)) +
        (-0.5*screened_rates(k_p_p_n_to_p_d_reaclib)*Y(N)*std::pow(Y(H1), 2)*std::pow(state.rho, 2) + screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H2)*Y(H1)*state.rho) +
        (-screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(Fe54)*Y(H1)*state.rho + screened_rates(k_Co55_to_p_Fe54_reaclib)*Y(Co55)) +
        (-screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(Fe56)*Y(H1)*state.rho + screened_rates(k_Co57_to_p_Fe56_reaclib)*Y(Co57)) +
        (-screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(Co57)*Y(H1)*state.rho + screened_rates(k_Ni58_to_p_Co57_reaclib)*Y(Ni58)) +
        (screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*Y(Mn51)*state.rho + -screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*Y(H1)*state.rho) +
        (screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*Y(He4)*state.rho + -screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*Y(H1)*state.rho) +
        (screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*Y(N)*state.rho + -screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*Y(H1)*state.rho) +
        (-screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*Y(H1)*state.rho + screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*Y(He4)*state.rho) +
        (screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*Y(N)*state.rho + -screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*Y(H1)*state.rho) +
        (screened_rates(k_n_to_p_beta_neg_weaktab)*Y(N) + -screened_rates(k_p_to_n_electron_capture_weaktab)*Y(H1));

    ydot_nuc(H2) =
        (screened_rates(k_p_n_to_d_reaclib)*Y(N)*Y(H1)*state.rho + -screened_rates(k_d_to_n_p_reaclib)*Y(H2)) +
        0.5*screened_rates(k_p_p_to_d_beta_pos_reaclib)*std::pow(Y(H1), 2)*state.rho +
        0.5*screened_rates(k_p_p_to_d_electron_capture_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)*state.y_e +
        (-screened_rates(k_d_n_to_t_reaclib)*Y(H2)*Y(N)*state.rho + screened_rates(k_t_to_n_d_reaclib)*Y(H3)) +
        (-screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho + screened_rates(k_He3_to_p_d_reaclib)*Y(He3)) +
        (-screened_rates(k_d_d_to_He4_reaclib)*std::pow(Y(H2), 2)*state.rho + 2.0*screened_rates(k_He4_to_d_d_reaclib)*Y(He4)) +
        (-screened_rates(k_d_d_to_n_He3_reaclib)*std::pow(Y(H2), 2)*state.rho + 2.0*screened_rates(k_He3_n_to_d_d_reaclib)*Y(He3)*Y(N)*state.rho) +
        (-screened_rates(k_d_d_to_p_t_reaclib)*std::pow(Y(H2), 2)*state.rho + 2.0*screened_rates(k_t_p_to_d_d_reaclib)*Y(H1)*Y(H3)*state.rho) +
        (-screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*Y(H3)*state.rho + screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*Y(N)*state.rho) +
        (-screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho + screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*Y(H1)*state.rho) +
        (screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*Y(H3)*state.rho + -screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*Y(H2)*state.rho) +
        (0.5*screened_rates(k_p_p_n_to_p_d_reaclib)*Y(N)*std::pow(Y(H1), 2)*std::pow(state.rho, 2) + -screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H2)*Y(H1)*state.rho);

    ydot_nuc(H3) =
        (-screened_rates(k_t_to_He3_beta_neg_reaclib)*Y(H3) + screened_rates(k_He3_to_t_electron_capture_reaclib)*Y(He3)*state.rho*state.y_e) +
        (screened_rates(k_d_n_to_t_reaclib)*Y(H2)*Y(N)*state.rho + -screened_rates(k_t_to_n_d_reaclib)*Y(H3)) +
        (-screened_rates(k_t_p_to_He4_reaclib)*Y(H1)*Y(H3)*state.rho + screened_rates(k_He4_to_p_t_reaclib)*Y(He4)) +
        (0.5*screened_rates(k_d_d_to_p_t_reaclib)*std::pow(Y(H2), 2)*state.rho + -screened_rates(k_t_p_to_d_d_reaclib)*Y(H1)*Y(H3)*state.rho) +
        (-screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*Y(H3)*state.rho + screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*Y(N)*state.rho) +
        (screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*Y(N)*state.rho + -screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*Y(H3)*state.rho) +
        (-screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*Y(H3)*state.rho + screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*Y(H2)*state.rho) +
        (-screened_rates(k_t_t_to_n_n_He4_reaclib)*std::pow(Y(H3), 2)*state.rho + screened_rates(k_He4_n_n_to_t_t_reaclib)*Y(He4)*std::pow(Y(N), 2)*std::pow(state.rho, 2)) +
        (-screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*Y(H3)*state.rho + screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*Y(H1)*std::pow(state.rho, 2));

    ydot_nuc(He3) =
        (screened_rates(k_t_to_He3_beta_neg_reaclib)*Y(H3) + -screened_rates(k_He3_to_t_electron_capture_reaclib)*Y(He3)*state.rho*state.y_e) +
        (screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho + -screened_rates(k_He3_to_p_d_reaclib)*Y(He3)) +
        (-screened_rates(k_He3_n_to_He4_reaclib)*Y(He3)*Y(N)*state.rho + screened_rates(k_He4_to_n_He3_reaclib)*Y(He4)) +
        -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho +
        (0.5*screened_rates(k_d_d_to_n_He3_reaclib)*std::pow(Y(H2), 2)*state.rho + -screened_rates(k_He3_n_to_d_d_reaclib)*Y(He3)*Y(N)*state.rho) +
        (-screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*Y(N)*state.rho + screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*Y(H3)*state.rho) +
        (-screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho + screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*Y(H1)*state.rho) +
        (-screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*Y(H3)*state.rho + screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*Y(H2)*state.rho) +
        (-screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*Y(H3)*state.rho + screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*Y(H1)*std::pow(state.rho, 2)) +
        (-screened_rates(k_He3_He3_to_p_p_He4_reaclib)*std::pow(Y(He3), 2)*state.rho + screened_rates(k_He4_p_p_to_He3_He3_reaclib)*Y(He4)*std::pow(Y(H1), 2)*std::pow(state.rho, 2));

    ydot_nuc(He4) =
        (0.5*screened_rates(k_d_d_to_He4_reaclib)*std::pow(Y(H2), 2)*state.rho + -screened_rates(k_He4_to_d_d_reaclib)*Y(He4)) +
        (screened_rates(k_t_p_to_He4_reaclib)*Y(H1)*Y(H3)*state.rho + -screened_rates(k_He4_to_p_t_reaclib)*Y(He4)) +
        (screened_rates(k_He3_n_to_He4_reaclib)*Y(He3)*Y(N)*state.rho + -screened_rates(k_He4_to_n_He3_reaclib)*Y(He4)) +
        screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho +
        (-screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho + screened_rates(k_O16_to_He4_C12_reaclib)*Y(O16)) +
        (-screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho + screened_rates(k_F18_to_He4_N14_reaclib)*Y(F18)) +
        (-screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho + screened_rates(k_Ne20_to_He4_O16_reaclib)*Y(Ne20)) +
        (-screened_rates(k_F18_He4_to_Na22_reaclib)*Y(F18)*Y(He4)*state.rho + screened_rates(k_Na22_to_He4_F18_reaclib)*Y(Na22)) +
        (-screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho + screened_rates(k_Mg24_to_He4_Ne20_reaclib)*Y(Mg24)) +
        (-screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(He4)*Y(Na23)*state.rho + screened_rates(k_Al27_to_He4_Na23_reaclib)*Y(Al27)) +
        (-screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(He4)*Y(Mg24)*state.rho + screened_rates(k_Si28_to_He4_Mg24_reaclib)*Y(Si28)) +
        (-screened_rates(k_Al27_He4_to_P31_reaclib)*Y(Al27)*Y(He4)*state.rho + screened_rates(k_P31_to_He4_Al27_reaclib)*Y(P31)) +
        (-screened_rates(k_Si28_He4_to_S32_reaclib)*Y(He4)*Y(Si28)*state.rho + screened_rates(k_S32_to_He4_Si28_reaclib)*Y(S32)) +
        (-screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(Cr48)*Y(He4)*state.rho + screened_rates(k_Fe52_to_He4_Cr48_reaclib)*Y(Fe52)) +
        (-screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(He4)*Y(Mn51)*state.rho + screened_rates(k_Co55_to_He4_Mn51_reaclib)*Y(Co55)) +
        (-screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(Fe52)*Y(He4)*state.rho + screened_rates(k_Ni56_to_He4_Fe52_reaclib)*Y(Ni56)) +
        (screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*Y(H3)*state.rho + -screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*Y(N)*state.rho) +
        (screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho + -screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*Y(H1)*state.rho) +
        (screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*Y(H3)*state.rho + -screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*Y(H2)*state.rho) +
        (0.5*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(He4)*Y(Ne20)*state.rho) +
        (-screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho + screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*Y(H1)*state.rho) +
        (screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*Y(O16)*state.rho + -screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*Y(Mg24)*state.rho) +
        (0.5*screened_rates(k_O16_O16_to_He4_Si28_reaclib)*std::pow(Y(O16), 2)*state.rho + -screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (-screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho + screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*Y(H1)*state.rho) +
        (screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*Y(Ne20)*state.rho + -screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (-screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*Y(Ne21)*state.rho + screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*Y(N)*state.rho) +
        (screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*Y(H1)*state.rho + -screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*Y(Ne20)*state.rho) +
        (screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*Y(H1)*state.rho + -screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*Y(Mg24)*state.rho) +
        (screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*Y(H1)*state.rho + -screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (-screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*Y(He4)*state.rho + screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*Y(H1)*state.rho) +
        (-screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*Y(He4)*state.rho + screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*Y(H1)*state.rho) +
        (0.5*screened_rates(k_t_t_to_n_n_He4_reaclib)*std::pow(Y(H3), 2)*state.rho + -0.5*screened_rates(k_He4_n_n_to_t_t_reaclib)*Y(He4)*std::pow(Y(N), 2)*std::pow(state.rho, 2)) +
        (screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*Y(H3)*state.rho + -screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*Y(H1)*std::pow(state.rho, 2)) +
        (0.5*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*std::pow(Y(He3), 2)*state.rho + -0.5*screened_rates(k_He4_p_p_to_He3_He3_reaclib)*Y(He4)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)) +
        (-0.5*screened_rates(k_He4_He4_He4_to_C12_reaclib)*std::pow(Y(He4), 3)*std::pow(state.rho, 2) + 3.0*screened_rates(k_C12_to_3He4_reaclib)*Y(C12)) +
        (-screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(Fe54)*Y(He4)*state.rho + screened_rates(k_Ni58_to_He4_Fe54_reaclib)*Y(Ni58)) +
        (-screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*Y(Mn51)*state.rho + screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*Y(H1)*state.rho) +
        (-screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*Y(He4)*state.rho + screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*Y(H1)*state.rho) +
        (screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*Y(H1)*state.rho + -screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*Y(He4)*state.rho) +
        (-screened_rates(k_S32_He4_to_Ar36_approx)*Y(He4)*Y(S32)*state.rho + screened_rates(k_Ar36_to_S32_He4_approx)*Y(Ar36)) +
        (-screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(Ar36)*Y(He4)*state.rho + screened_rates(k_Ca40_to_Ar36_He4_approx)*Y(Ca40)) +
        (-screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(Ca40)*Y(He4)*state.rho + screened_rates(k_Ti44_to_Ca40_He4_approx)*Y(Ti44)) +
        (-screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(He4)*Y(Ti44)*state.rho + screened_rates(k_Cr48_to_Ti44_He4_approx)*Y(Cr48));

    ydot_nuc(C12) =
        (-screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho + screened_rates(k_N13_to_p_C12_reaclib)*Y(N13)) +
        (-screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho + screened_rates(k_O16_to_He4_C12_reaclib)*Y(O16)) +
        (-screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho + 2.0*screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(Na23)*Y(H1)*state.rho) +
        (-screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho + 2.0*screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(He4)*Y(Ne20)*state.rho) +
        (-screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*Y(O16)*state.rho + screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*Y(H1)*state.rho) +
        (-screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*Y(O16)*state.rho + screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*Y(Mg24)*state.rho) +
        (-screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*Y(Ne20)*state.rho + screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*Y(H1)*state.rho) +
        (-screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*Y(Ne20)*state.rho + screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (0.16666666666666667*screened_rates(k_He4_He4_He4_to_C12_reaclib)*std::pow(Y(He4), 3)*std::pow(state.rho, 2) + -screened_rates(k_C12_to_3He4_reaclib)*Y(C12)) +
        -screened_rates(k_C12_C12_to_Mg24_modified)*std::pow(Y(C12), 2)*state.rho +
        -screened_rates(k_O16_C12_to_Si28_modified)*Y(C12)*Y(O16)*state.rho;

    ydot_nuc(N13) =
        (screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho + -screened_rates(k_N13_to_p_C12_reaclib)*Y(N13)) +
        (-screened_rates(k_N13_n_to_N14_reaclib)*Y(N13)*Y(N)*state.rho + screened_rates(k_N14_to_n_N13_reaclib)*Y(N14)) +
        (-screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho + screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*Y(H1)*state.rho);

    ydot_nuc(N14) =
        (screened_rates(k_N13_n_to_N14_reaclib)*Y(N13)*Y(N)*state.rho + -screened_rates(k_N14_to_n_N13_reaclib)*Y(N14)) +
        (-screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho + screened_rates(k_F18_to_He4_N14_reaclib)*Y(F18));

    ydot_nuc(O16) =
        (screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho + -screened_rates(k_O16_to_He4_C12_reaclib)*Y(O16)) +
        (-screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho + screened_rates(k_Ne20_to_He4_O16_reaclib)*Y(Ne20)) +
        (screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho + -screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*Y(H1)*state.rho) +
        (-screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*Y(O16)*state.rho + screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*Y(H1)*state.rho) +
        (-screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*Y(O16)*state.rho + screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*Y(Mg24)*state.rho) +
        (-screened_rates(k_O16_O16_to_p_P31_reaclib)*std::pow(Y(O16), 2)*state.rho + 2.0*screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(P31)*Y(H1)*state.rho) +
        (-screened_rates(k_O16_O16_to_He4_Si28_reaclib)*std::pow(Y(O16), 2)*state.rho + 2.0*screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        -screened_rates(k_O16_O16_to_S32_modified)*std::pow(Y(O16), 2)*state.rho +
        -screened_rates(k_O16_C12_to_Si28_modified)*Y(C12)*Y(O16)*state.rho;

    ydot_nuc(F18) =
        (screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho + -screened_rates(k_F18_to_He4_N14_reaclib)*Y(F18)) +
        (-screened_rates(k_F18_He4_to_Na22_reaclib)*Y(F18)*Y(He4)*state.rho + screened_rates(k_Na22_to_He4_F18_reaclib)*Y(Na22)) +
        (-screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho + screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*Y(H1)*state.rho);

    ydot_nuc(Ne20) =
        (screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho + -screened_rates(k_Ne20_to_He4_O16_reaclib)*Y(Ne20)) +
        (-screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(Ne20)*Y(N)*state.rho + screened_rates(k_Ne21_to_n_Ne20_reaclib)*Y(Ne21)) +
        (-screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho + screened_rates(k_Mg24_to_He4_Ne20_reaclib)*Y(Mg24)) +
        (0.5*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(He4)*Y(Ne20)*state.rho) +
        (-screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*Y(Ne20)*state.rho + screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*Y(H1)*state.rho) +
        (-screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*Y(Ne20)*state.rho + screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*Y(H1)*state.rho + -screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*Y(Ne20)*state.rho);

    ydot_nuc(Ne21) =
        (screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(Ne20)*Y(N)*state.rho + -screened_rates(k_Ne21_to_n_Ne20_reaclib)*Y(Ne21)) +
        (-screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(Ne21)*Y(H1)*state.rho + screened_rates(k_Na22_to_p_Ne21_reaclib)*Y(Na22)) +
        (screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho + -screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*Y(H1)*state.rho) +
        (-screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*Y(Ne21)*state.rho + screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*Y(N)*state.rho);

    ydot_nuc(Na22) =
        (screened_rates(k_F18_He4_to_Na22_reaclib)*Y(F18)*Y(He4)*state.rho + -screened_rates(k_Na22_to_He4_F18_reaclib)*Y(Na22)) +
        (screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(Ne21)*Y(H1)*state.rho + -screened_rates(k_Na22_to_p_Ne21_reaclib)*Y(Na22)) +
        (-screened_rates(k_Na22_n_to_Na23_reaclib)*Y(Na22)*Y(N)*state.rho + screened_rates(k_Na23_to_n_Na22_reaclib)*Y(Na23));

    ydot_nuc(Na23) =
        (screened_rates(k_Na22_n_to_Na23_reaclib)*Y(Na22)*Y(N)*state.rho + -screened_rates(k_Na23_to_n_Na22_reaclib)*Y(Na23)) +
        (-screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(Na23)*Y(H1)*state.rho + screened_rates(k_Mg24_to_p_Na23_reaclib)*Y(Mg24)) +
        (-screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(He4)*Y(Na23)*state.rho + screened_rates(k_Al27_to_He4_Na23_reaclib)*Y(Al27)) +
        (0.5*screened_rates(k_C12_C12_to_p_Na23_reaclib)*std::pow(Y(C12), 2)*state.rho + -screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(Na23)*Y(H1)*state.rho) +
        (-screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*Y(H1)*state.rho + screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*Y(Ne20)*state.rho);

    ydot_nuc(Mg24) =
        (screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*Y(Ne20)*state.rho + -screened_rates(k_Mg24_to_He4_Ne20_reaclib)*Y(Mg24)) +
        (screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(Na23)*Y(H1)*state.rho + -screened_rates(k_Mg24_to_p_Na23_reaclib)*Y(Mg24)) +
        (-screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(He4)*Y(Mg24)*state.rho + screened_rates(k_Si28_to_He4_Mg24_reaclib)*Y(Si28)) +
        (screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*Y(O16)*state.rho + -screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*Y(Mg24)*state.rho) +
        (screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*Y(Ne21)*state.rho + -screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*Y(N)*state.rho) +
        (screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*Y(H1)*state.rho + -screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*Y(Mg24)*state.rho) +
        0.5*screened_rates(k_C12_C12_to_Mg24_modified)*std::pow(Y(C12), 2)*state.rho;

    ydot_nuc(Al27) =
        (screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(He4)*Y(Na23)*state.rho + -screened_rates(k_Al27_to_He4_Na23_reaclib)*Y(Al27)) +
        (-screened_rates(k_Al27_p_to_Si28_reaclib)*Y(Al27)*Y(H1)*state.rho + screened_rates(k_Si28_to_p_Al27_reaclib)*Y(Si28)) +
        (-screened_rates(k_Al27_He4_to_P31_reaclib)*Y(Al27)*Y(He4)*state.rho + screened_rates(k_P31_to_He4_Al27_reaclib)*Y(P31)) +
        (screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*Y(O16)*state.rho + -screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*Y(H1)*state.rho) +
        (-screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*Y(H1)*state.rho + screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*Y(Mg24)*state.rho);

    ydot_nuc(Si28) =
        (screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(He4)*Y(Mg24)*state.rho + -screened_rates(k_Si28_to_He4_Mg24_reaclib)*Y(Si28)) +
        (screened_rates(k_Al27_p_to_Si28_reaclib)*Y(Al27)*Y(H1)*state.rho + -screened_rates(k_Si28_to_p_Al27_reaclib)*Y(Si28)) +
        (-screened_rates(k_Si28_He4_to_S32_reaclib)*Y(He4)*Y(Si28)*state.rho + screened_rates(k_S32_to_He4_Si28_reaclib)*Y(S32)) +
        (0.5*screened_rates(k_O16_O16_to_He4_Si28_reaclib)*std::pow(Y(O16), 2)*state.rho + -screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*Y(Ne20)*state.rho + -screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        (screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*Y(H1)*state.rho + -screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*Y(Si28)*state.rho) +
        screened_rates(k_O16_C12_to_Si28_modified)*Y(C12)*Y(O16)*state.rho;

    ydot_nuc(P31) =
        (screened_rates(k_Al27_He4_to_P31_reaclib)*Y(Al27)*Y(He4)*state.rho + -screened_rates(k_P31_to_He4_Al27_reaclib)*Y(P31)) +
        (-screened_rates(k_P31_p_to_S32_reaclib)*Y(P31)*Y(H1)*state.rho + screened_rates(k_S32_to_p_P31_reaclib)*Y(S32)) +
        (0.5*screened_rates(k_O16_O16_to_p_P31_reaclib)*std::pow(Y(O16), 2)*state.rho + -screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(P31)*Y(H1)*state.rho) +
        (screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*Y(Ne20)*state.rho + -screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*Y(H1)*state.rho) +
        (-screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*Y(H1)*state.rho + screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*Y(Si28)*state.rho);

    ydot_nuc(S32) =
        (screened_rates(k_Si28_He4_to_S32_reaclib)*Y(He4)*Y(Si28)*state.rho + -screened_rates(k_S32_to_He4_Si28_reaclib)*Y(S32)) +
        (screened_rates(k_P31_p_to_S32_reaclib)*Y(P31)*Y(H1)*state.rho + -screened_rates(k_S32_to_p_P31_reaclib)*Y(S32)) +
        0.5*screened_rates(k_O16_O16_to_S32_modified)*std::pow(Y(O16), 2)*state.rho +
        (-screened_rates(k_S32_He4_to_Ar36_approx)*Y(He4)*Y(S32)*state.rho + screened_rates(k_Ar36_to_S32_He4_approx)*Y(Ar36));

    ydot_nuc(Ar36) =
        (screened_rates(k_S32_He4_to_Ar36_approx)*Y(He4)*Y(S32)*state.rho + -screened_rates(k_Ar36_to_S32_He4_approx)*Y(Ar36)) +
        (-screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(Ar36)*Y(He4)*state.rho + screened_rates(k_Ca40_to_Ar36_He4_approx)*Y(Ca40));

    ydot_nuc(Ca40) =
        (screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(Ar36)*Y(He4)*state.rho + -screened_rates(k_Ca40_to_Ar36_He4_approx)*Y(Ca40)) +
        (-screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(Ca40)*Y(He4)*state.rho + screened_rates(k_Ti44_to_Ca40_He4_approx)*Y(Ti44));

    ydot_nuc(Ti44) =
        (screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(Ca40)*Y(He4)*state.rho + -screened_rates(k_Ti44_to_Ca40_He4_approx)*Y(Ti44)) +
        (-screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(He4)*Y(Ti44)*state.rho + screened_rates(k_Cr48_to_Ti44_He4_approx)*Y(Cr48));

    ydot_nuc(Cr48) =
        (-screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(Cr48)*Y(He4)*state.rho + screened_rates(k_Fe52_to_He4_Cr48_reaclib)*Y(Fe52)) +
        (-screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*Y(He4)*state.rho + screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*Y(H1)*state.rho) +
        (screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(He4)*Y(Ti44)*state.rho + -screened_rates(k_Cr48_to_Ti44_He4_approx)*Y(Cr48));

    ydot_nuc(Mn51) =
        (-screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(Mn51)*Y(H1)*state.rho + screened_rates(k_Fe52_to_p_Mn51_reaclib)*Y(Fe52)) +
        (-screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(He4)*Y(Mn51)*state.rho + screened_rates(k_Co55_to_He4_Mn51_reaclib)*Y(Co55)) +
        (screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*Y(He4)*state.rho + -screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*Y(H1)*state.rho) +
        (-screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*Y(Mn51)*state.rho + screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*Y(H1)*state.rho);

    ydot_nuc(Fe52) =
        (screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(Cr48)*Y(He4)*state.rho + -screened_rates(k_Fe52_to_He4_Cr48_reaclib)*Y(Fe52)) +
        (screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(Mn51)*Y(H1)*state.rho + -screened_rates(k_Fe52_to_p_Mn51_reaclib)*Y(Fe52)) +
        (-screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(Fe52)*Y(He4)*state.rho + screened_rates(k_Ni56_to_He4_Fe52_reaclib)*Y(Ni56)) +
        (-screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*Y(He4)*state.rho + screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*Y(H1)*state.rho) +
        (-0.5*screened_rates(k_Fe52_n_n_to_Fe54_approx)*Y(Fe52)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + screened_rates(k_Fe54_to_Fe52_n_n_approx)*Y(Fe54));

    ydot_nuc(Fe54) =
        (-screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(Fe54)*Y(H1)*state.rho + screened_rates(k_Co55_to_p_Fe54_reaclib)*Y(Co55)) +
        (-screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(Fe54)*Y(He4)*state.rho + screened_rates(k_Ni58_to_He4_Fe54_reaclib)*Y(Ni58)) +
        (screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*Y(Mn51)*state.rho + -screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*Y(H1)*state.rho) +
        (screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*Y(H1)*state.rho + -screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*Y(He4)*state.rho) +
        (0.5*screened_rates(k_Fe52_n_n_to_Fe54_approx)*Y(Fe52)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + -screened_rates(k_Fe54_to_Fe52_n_n_approx)*Y(Fe54)) +
        (-0.5*screened_rates(k_Fe54_n_n_to_Fe56_approx)*Y(Fe54)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + screened_rates(k_Fe56_to_Fe54_n_n_approx)*Y(Fe56));

    ydot_nuc(Fe56) =
        (-screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(Fe56)*Y(H1)*state.rho + screened_rates(k_Co57_to_p_Fe56_reaclib)*Y(Co57)) +
        (screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*Y(N)*state.rho + -screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*Y(H1)*state.rho) +
        (0.5*screened_rates(k_Fe54_n_n_to_Fe56_approx)*Y(Fe54)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + -screened_rates(k_Fe56_to_Fe54_n_n_approx)*Y(Fe56)) +
        (screened_rates(k_Co56_to_Fe56_electron_capture_weaktab)*Y(Co56) + -screened_rates(k_Fe56_to_Co56_beta_neg_weaktab)*Y(Fe56));

    ydot_nuc(Co55) =
        (screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(He4)*Y(Mn51)*state.rho + -screened_rates(k_Co55_to_He4_Mn51_reaclib)*Y(Co55)) +
        (-screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(Co55)*Y(H1)*state.rho + screened_rates(k_Ni56_to_p_Co55_reaclib)*Y(Ni56)) +
        (screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*Y(He4)*state.rho + -screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*Y(H1)*state.rho) +
        (screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(Fe54)*Y(H1)*state.rho + -screened_rates(k_Co55_to_p_Fe54_reaclib)*Y(Co55)) +
        (-screened_rates(k_Co55_n_to_Co56_reaclib)*Y(Co55)*Y(N)*state.rho + screened_rates(k_Co56_to_n_Co55_reaclib)*Y(Co56)) +
        (-screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*Y(He4)*state.rho + screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*Y(H1)*state.rho);

    ydot_nuc(Co56) =
        (screened_rates(k_Co55_n_to_Co56_reaclib)*Y(Co55)*Y(N)*state.rho + -screened_rates(k_Co56_to_n_Co55_reaclib)*Y(Co56)) +
        (-screened_rates(k_Co56_n_to_Co57_reaclib)*Y(Co56)*Y(N)*state.rho + screened_rates(k_Co57_to_n_Co56_reaclib)*Y(Co57)) +
        (-screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*Y(N)*state.rho + screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*Y(H1)*state.rho) +
        (screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*Y(N)*state.rho + -screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*Y(H1)*state.rho) +
        (-screened_rates(k_Co56_to_Fe56_electron_capture_weaktab)*Y(Co56) + screened_rates(k_Fe56_to_Co56_beta_neg_weaktab)*Y(Fe56)) +
        (screened_rates(k_Ni56_to_Co56_electron_capture_weaktab)*Y(Ni56) + -screened_rates(k_Co56_to_Ni56_beta_neg_weaktab)*Y(Co56));

    ydot_nuc(Co57) =
        (screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(Fe56)*Y(H1)*state.rho + -screened_rates(k_Co57_to_p_Fe56_reaclib)*Y(Co57)) +
        (screened_rates(k_Co56_n_to_Co57_reaclib)*Y(Co56)*Y(N)*state.rho + -screened_rates(k_Co57_to_n_Co56_reaclib)*Y(Co57)) +
        (-screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(Co57)*Y(H1)*state.rho + screened_rates(k_Ni58_to_p_Co57_reaclib)*Y(Ni58)) +
        (-screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*Y(H1)*state.rho + screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*Y(He4)*state.rho);

    ydot_nuc(Ni56) =
        (screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(Fe52)*Y(He4)*state.rho + -screened_rates(k_Ni56_to_He4_Fe52_reaclib)*Y(Ni56)) +
        (screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(Co55)*Y(H1)*state.rho + -screened_rates(k_Ni56_to_p_Co55_reaclib)*Y(Ni56)) +
        (-screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*Y(N)*state.rho + screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*Y(H1)*state.rho) +
        (-0.5*screened_rates(k_Ni56_n_n_to_Ni58_approx)*Y(Ni56)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + screened_rates(k_Ni58_to_Ni56_n_n_approx)*Y(Ni58)) +
        (-screened_rates(k_Ni56_to_Co56_electron_capture_weaktab)*Y(Ni56) + screened_rates(k_Co56_to_Ni56_beta_neg_weaktab)*Y(Co56));

    ydot_nuc(Ni58) =
        (screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(Fe54)*Y(He4)*state.rho + -screened_rates(k_Ni58_to_He4_Fe54_reaclib)*Y(Ni58)) +
        (screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(Co57)*Y(H1)*state.rho + -screened_rates(k_Ni58_to_p_Co57_reaclib)*Y(Ni58)) +
        (screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*Y(He4)*state.rho + -screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*Y(H1)*state.rho) +
        (0.5*screened_rates(k_Ni56_n_n_to_Ni58_approx)*Y(Ni56)*std::pow(Y(N), 2)*std::pow(state.rho, 2) + -screened_rates(k_Ni58_to_Ni56_n_n_approx)*Y(Ni58));

}


inline
void actual_rhs (burn_t& state, Array1D<Real, 1, NumSpec>& ydot, Real& enu_weak)
{

    using namespace Rates;

    compute_ye(state);

    for (int i = 1; i <= NumSpec; ++i) {
        ydot(i) = 0.0_rt;
    }


    // Set molar abundances
    Array1D<Real, 1, NumSpec> Y;
    for (int i = 1; i <= NumSpec; ++i) {
        Y(i) = state.xn[i-1] * aion_inv[i-1];
    }

    // build the rates

    rate_t rate_eval;

    constexpr int do_T_derivatives = 0;
    evaluate_rates<do_T_derivatives, rate_t>(state, rate_eval);

    rhs_nuc(state, ydot, Y, rate_eval.screened_rates);

    // enu_weak is the neutrino losses from the weak rates.  it is
    // already negative, so it should just be added to the energy from
    // the mass difference / composition changes.
    enu_weak = rate_eval.enuc_weak;

}


template<class MatrixType>
inline
void jac_nuc(const burn_t& state,
             MatrixType& jac,
             const Array1D<Real, 1, NumSpec>& Y,
             const rate_derivs_t& rate_eval)
{

    using namespace Rates;
    using namespace Species;

    const auto& screened_rates = rate_eval.screened_rates;

    Real scratch;

    // n row

    scratch = -screened_rates(k_Co55_n_to_Co56_reaclib)*Y(Co55)*state.rho
              - screened_rates(k_Co56_n_to_Co57_reaclib)*Y(Co56)*state.rho
              - screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*state.rho
              - 2.0*screened_rates(k_Fe52_n_n_to_Fe54_approx)*Y(Fe52)*Y(N)*std::pow(state.rho, 2)
              - 2.0*screened_rates(k_Fe54_n_n_to_Fe56_approx)*Y(Fe54)*Y(N)*std::pow(state.rho, 2)
              - screened_rates(k_He3_n_to_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_n_to_d_d_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*state.rho
              - 2.0*screened_rates(k_He4_n_n_to_t_t_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              - screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2)
              - screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*state.rho
              - screened_rates(k_N13_n_to_N14_reaclib)*Y(N13)*state.rho
              - screened_rates(k_Na22_n_to_Na23_reaclib)*Y(Na22)*state.rho
              - screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(Ne20)*state.rho
              - 2.0*screened_rates(k_Ni56_n_n_to_Ni58_approx)*Y(Ni56)*Y(N)*std::pow(state.rho, 2)
              - screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*state.rho
              - screened_rates(k_d_n_to_t_reaclib)*Y(H2)*state.rho
              - screened_rates(k_n_to_p_beta_neg_weaktab)
              - screened_rates(k_p_n_to_d_reaclib)*Y(H1)*state.rho
              - 0.5*screened_rates(k_p_p_n_to_p_d_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)
              - Y(Fe52)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Fe52_n_n_to_Fe54_approx_dYN
              - Y(Fe54)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Fe54_n_n_to_Fe56_approx_dYN
              + 2.0*Y(Fe54)*rate_eval.drate_Fe54_to_Fe52_n_n_approx_dYN
              + 2.0*Y(Fe56)*rate_eval.drate_Fe56_to_Fe54_n_n_approx_dYN
              - Y(Ni56)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Ni56_n_n_to_Ni58_approx_dYN
              + 2.0*Y(Ni58)*rate_eval.drate_Ni58_to_Ni56_n_n_approx_dYN;
    jac.set(N, N, scratch);

    scratch = screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*state.rho
              + screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              + screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H2)*state.rho
              - screened_rates(k_p_n_to_d_reaclib)*Y(N)*state.rho
              - 1.0*screened_rates(k_p_p_n_to_p_d_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_p_to_n_electron_capture_weaktab)
              + screened_rates(k_t_p_to_n_He3_reaclib)*Y(H3)*state.rho;
    jac.set(N, H1, scratch);

    scratch = 1.0*screened_rates(k_d_d_to_n_He3_reaclib)*Y(H2)*state.rho
              - screened_rates(k_d_n_to_t_reaclib)*Y(N)*state.rho
              + screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H1)*state.rho
              + screened_rates(k_d_to_n_p_reaclib)
              + screened_rates(k_t_d_to_n_He4_reaclib)*Y(H3)*state.rho;
    jac.set(N, H2, scratch);

    scratch = screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*state.rho
              + screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*state.rho
              + 2.0*screened_rates(k_t_t_to_n_n_He4_reaclib)*Y(H3)*state.rho
              + screened_rates(k_t_to_n_d_reaclib);
    jac.set(N, H3, scratch);

    scratch = -screened_rates(k_He3_n_to_He4_reaclib)*Y(N)*state.rho
              - screened_rates(k_He3_n_to_d_d_reaclib)*Y(N)*state.rho
              - screened_rates(k_He3_n_to_p_t_reaclib)*Y(N)*state.rho
              + screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(H3)*state.rho;
    jac.set(N, He3, scratch);

    scratch = -screened_rates(k_He4_n_n_to_t_t_reaclib)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              - screened_rates(k_He4_n_to_d_t_reaclib)*Y(N)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_He4_to_n_He3_reaclib)
              + screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(Ne21)*state.rho;
    jac.set(N, He4, scratch);

    jac.set(N, C12, 0.0);

    scratch = -screened_rates(k_N13_n_to_N14_reaclib)*Y(N)*state.rho;
    jac.set(N, N13, scratch);

    scratch = screened_rates(k_N14_to_n_N13_reaclib);
    jac.set(N, N14, scratch);

    jac.set(N, O16, 0.0);

    jac.set(N, F18, 0.0);

    scratch = -screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(N)*state.rho;
    jac.set(N, Ne20, scratch);

    scratch = screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Ne21_to_n_Ne20_reaclib);
    jac.set(N, Ne21, scratch);

    scratch = -screened_rates(k_Na22_n_to_Na23_reaclib)*Y(N)*state.rho;
    jac.set(N, Na22, scratch);

    scratch = screened_rates(k_Na23_to_n_Na22_reaclib);
    jac.set(N, Na23, scratch);

    scratch = -screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(N)*state.rho;
    jac.set(N, Mg24, scratch);

    jac.set(N, Al27, 0.0);

    jac.set(N, Si28, 0.0);

    jac.set(N, P31, 0.0);

    jac.set(N, S32, 0.0);

    jac.set(N, Ar36, 0.0);

    jac.set(N, Ca40, 0.0);

    jac.set(N, Ti44, 0.0);

    jac.set(N, Cr48, 0.0);

    jac.set(N, Mn51, 0.0);

    scratch = -screened_rates(k_Fe52_n_n_to_Fe54_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2);
    jac.set(N, Fe52, scratch);

    scratch = -screened_rates(k_Fe54_n_n_to_Fe56_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              + 2.0*screened_rates(k_Fe54_to_Fe52_n_n_approx);
    jac.set(N, Fe54, scratch);

    scratch = screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(H1)*state.rho
              + 2.0*screened_rates(k_Fe56_to_Fe54_n_n_approx);
    jac.set(N, Fe56, scratch);

    scratch = -screened_rates(k_Co55_n_to_Co56_reaclib)*Y(N)*state.rho;
    jac.set(N, Co55, scratch);

    scratch = -screened_rates(k_Co56_n_to_Co57_reaclib)*Y(N)*state.rho
              - screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(N)*state.rho
              + screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Co56_to_n_Co55_reaclib);
    jac.set(N, Co56, scratch);

    scratch = screened_rates(k_Co57_to_n_Co56_reaclib);
    jac.set(N, Co57, scratch);

    scratch = -screened_rates(k_Ni56_n_n_to_Ni58_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              - screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(N)*state.rho;
    jac.set(N, Ni56, scratch);

    scratch = 2.0*screened_rates(k_Ni58_to_Ni56_n_n_approx);
    jac.set(N, Ni58, scratch);


    // p row

    scratch = screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*state.rho
              + screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*state.rho
              + screened_rates(k_n_to_p_beta_neg_weaktab)
              - screened_rates(k_p_n_to_d_reaclib)*Y(H1)*state.rho
              - 0.5*screened_rates(k_p_p_n_to_p_d_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2);
    jac.set(H1, N, scratch);

    scratch = -screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_Al27_p_to_Si28_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*state.rho
              - screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(Co55)*state.rho
              - screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*state.rho
              - screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*state.rho
              - screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(Co57)*state.rho
              - screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(Fe54)*state.rho
              - screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*state.rho
              - screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(Fe56)*state.rho
              - screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*state.rho
              - screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              - 2.0*screened_rates(k_He4_p_p_to_He3_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2)
              - screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(Mn51)*state.rho
              - screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*state.rho
              - screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(Na23)*state.rho
              - screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*state.rho
              - screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(Na23)*state.rho
              - screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*state.rho
              - screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(Ne21)*state.rho
              - screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*state.rho
              - screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*state.rho
              - screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*state.rho
              - screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*state.rho
              - screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(P31)*state.rho
              - screened_rates(k_P31_p_to_S32_reaclib)*Y(P31)*state.rho
              - screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*state.rho
              + screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H2)*state.rho
              - screened_rates(k_p_n_to_d_reaclib)*Y(N)*state.rho
              - 1.0*screened_rates(k_p_p_n_to_p_d_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              - 2.0*screened_rates(k_p_p_to_d_beta_pos_reaclib)*Y(H1)*state.rho
              - 2.0*screened_rates(k_p_p_to_d_electron_capture_reaclib)*Y(H1)*std::pow(state.rho, 2)*state.y_e
              - screened_rates(k_p_to_n_electron_capture_weaktab)
              - screened_rates(k_t_p_to_He4_reaclib)*Y(H3)*state.rho
              - screened_rates(k_t_p_to_d_d_reaclib)*Y(H3)*state.rho
              - screened_rates(k_t_p_to_n_He3_reaclib)*Y(H3)*state.rho;
    jac.set(H1, H1, scratch);

    scratch = screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              + 1.0*screened_rates(k_d_d_to_p_t_reaclib)*Y(H2)*state.rho
              - screened_rates(k_d_p_to_He3_reaclib)*Y(H1)*state.rho
              + screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H1)*state.rho
              + screened_rates(k_d_to_n_p_reaclib);
    jac.set(H1, H2, scratch);

    scratch = screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_t_p_to_He4_reaclib)*Y(H1)*state.rho
              - screened_rates(k_t_p_to_d_d_reaclib)*Y(H1)*state.rho
              - screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*state.rho;
    jac.set(H1, H3, scratch);

    scratch = 2.0*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho
              + screened_rates(k_He3_n_to_p_t_reaclib)*Y(N)*state.rho
              - screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(H1)*state.rho
              + screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(H3)*state.rho
              + screened_rates(k_He3_to_p_d_reaclib);
    jac.set(H1, He3, scratch);

    scratch = screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*state.rho
              + screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*state.rho
              + screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              + screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*state.rho
              + screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              - screened_rates(k_He4_p_p_to_He3_He3_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)
              - screened_rates(k_He4_p_to_d_He3_reaclib)*Y(H1)*state.rho
              + screened_rates(k_He4_to_p_t_reaclib)
              + screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(Mg24)*state.rho
              + screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(Mn51)*state.rho
              + screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho
              + screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(Ne20)*state.rho
              + screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(Si28)*state.rho;
    jac.set(H1, He4, scratch);

    scratch = 1.0*screened_rates(k_C12_C12_to_p_Na23_reaclib)*Y(C12)*state.rho
              - screened_rates(k_C12_p_to_N13_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(Ne20)*state.rho
              + screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(O16)*state.rho;
    jac.set(H1, C12, scratch);

    scratch = screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho
              + screened_rates(k_N13_to_p_C12_reaclib);
    jac.set(H1, N13, scratch);

    jac.set(H1, N14, 0.0);

    scratch = screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*state.rho
              + 1.0*screened_rates(k_O16_O16_to_p_P31_reaclib)*Y(O16)*state.rho
              - screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(H1)*state.rho;
    jac.set(H1, O16, scratch);

    scratch = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho;
    jac.set(H1, F18, scratch);

    scratch = screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*state.rho
              + screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*state.rho;
    jac.set(H1, Ne20, scratch);

    scratch = -screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Ne21, scratch);

    scratch = screened_rates(k_Na22_to_p_Ne21_reaclib);
    jac.set(H1, Na22, scratch);

    scratch = -screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Na23, scratch);

    scratch = screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Mg24_to_p_Na23_reaclib);
    jac.set(H1, Mg24, scratch);

    scratch = -screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Al27_p_to_Si28_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Al27, scratch);

    scratch = screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Si28_to_p_Al27_reaclib);
    jac.set(H1, Si28, scratch);

    scratch = -screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(H1)*state.rho
              - screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(H1)*state.rho
              - screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(H1)*state.rho
              - screened_rates(k_P31_p_to_S32_reaclib)*Y(H1)*state.rho;
    jac.set(H1, P31, scratch);

    scratch = screened_rates(k_S32_to_p_P31_reaclib);
    jac.set(H1, S32, scratch);

    jac.set(H1, Ar36, 0.0);

    jac.set(H1, Ca40, 0.0);

    jac.set(H1, Ti44, 0.0);

    scratch = screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(He4)*state.rho;
    jac.set(H1, Cr48, scratch);

    scratch = screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Mn51, scratch);

    scratch = screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Fe52_to_p_Mn51_reaclib);
    jac.set(H1, Fe52, scratch);

    scratch = screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Fe54, scratch);

    scratch = -screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Fe56, scratch);

    scratch = screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Co55_to_p_Fe54_reaclib);
    jac.set(H1, Co55, scratch);

    scratch = screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(N)*state.rho
              - screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Co56, scratch);

    scratch = -screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Co57_to_p_Fe56_reaclib);
    jac.set(H1, Co57, scratch);

    scratch = screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(N)*state.rho
              + screened_rates(k_Ni56_to_p_Co55_reaclib);
    jac.set(H1, Ni56, scratch);

    scratch = -screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Ni58_to_p_Co57_reaclib);
    jac.set(H1, Ni58, scratch);


    // d row

    scratch = 2.0*screened_rates(k_He3_n_to_d_d_reaclib)*Y(He3)*state.rho
              + screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*state.rho
              - screened_rates(k_d_n_to_t_reaclib)*Y(H2)*state.rho
              + screened_rates(k_p_n_to_d_reaclib)*Y(H1)*state.rho
              + 0.5*screened_rates(k_p_p_n_to_p_d_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2);
    jac.set(H2, N, scratch);

    scratch = screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*state.rho
              - screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*state.rho
              - screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H2)*state.rho
              + screened_rates(k_p_n_to_d_reaclib)*Y(N)*state.rho
              + 1.0*screened_rates(k_p_p_n_to_p_d_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              + 1.0*screened_rates(k_p_p_to_d_beta_pos_reaclib)*Y(H1)*state.rho
              + 1.0*screened_rates(k_p_p_to_d_electron_capture_reaclib)*Y(H1)*std::pow(state.rho, 2)*state.y_e
              + 2.0*screened_rates(k_t_p_to_d_d_reaclib)*Y(H3)*state.rho;
    jac.set(H2, H1, scratch);

    scratch = -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*state.rho
              - 2.0*screened_rates(k_d_d_to_He4_reaclib)*Y(H2)*state.rho
              - 2.0*screened_rates(k_d_d_to_n_He3_reaclib)*Y(H2)*state.rho
              - 2.0*screened_rates(k_d_d_to_p_t_reaclib)*Y(H2)*state.rho
              - screened_rates(k_d_n_to_t_reaclib)*Y(N)*state.rho
              - screened_rates(k_d_p_to_He3_reaclib)*Y(H1)*state.rho
              - screened_rates(k_d_p_to_n_p_p_reaclib)*Y(H1)*state.rho
              - screened_rates(k_d_to_n_p_reaclib)
              - screened_rates(k_t_d_to_n_He4_reaclib)*Y(H3)*state.rho;
    jac.set(H2, H2, scratch);

    scratch = screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*state.rho
              + 2.0*screened_rates(k_t_p_to_d_d_reaclib)*Y(H1)*state.rho
              + screened_rates(k_t_to_n_d_reaclib);
    jac.set(H2, H3, scratch);

    scratch = -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho
              + 2.0*screened_rates(k_He3_n_to_d_d_reaclib)*Y(N)*state.rho
              + screened_rates(k_He3_t_to_d_He4_reaclib)*Y(H3)*state.rho
              + screened_rates(k_He3_to_p_d_reaclib);
    jac.set(H2, He3, scratch);

    scratch = screened_rates(k_He4_n_to_d_t_reaclib)*Y(N)*state.rho
              + screened_rates(k_He4_p_to_d_He3_reaclib)*Y(H1)*state.rho
              + 2.0*screened_rates(k_He4_to_d_d_reaclib)
              - screened_rates(k_d_He4_to_t_He3_reaclib)*Y(H2)*state.rho;
    jac.set(H2, He4, scratch);

    jac.set(H2, C12, 0.0);

    jac.set(H2, N13, 0.0);

    jac.set(H2, N14, 0.0);

    jac.set(H2, O16, 0.0);

    jac.set(H2, F18, 0.0);

    jac.set(H2, Ne20, 0.0);

    jac.set(H2, Ne21, 0.0);

    jac.set(H2, Na22, 0.0);

    jac.set(H2, Na23, 0.0);

    jac.set(H2, Mg24, 0.0);

    jac.set(H2, Al27, 0.0);

    jac.set(H2, Si28, 0.0);

    jac.set(H2, P31, 0.0);

    jac.set(H2, S32, 0.0);

    jac.set(H2, Ar36, 0.0);

    jac.set(H2, Ca40, 0.0);

    jac.set(H2, Ti44, 0.0);

    jac.set(H2, Cr48, 0.0);

    jac.set(H2, Mn51, 0.0);

    jac.set(H2, Fe52, 0.0);

    jac.set(H2, Fe54, 0.0);

    jac.set(H2, Fe56, 0.0);

    jac.set(H2, Co55, 0.0);

    jac.set(H2, Co56, 0.0);

    jac.set(H2, Co57, 0.0);

    jac.set(H2, Ni56, 0.0);

    jac.set(H2, Ni58, 0.0);


    // t row

    scratch = screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*state.rho
              + 2.0*screened_rates(k_He4_n_n_to_t_t_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              + screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*state.rho
              + screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_d_n_to_t_reaclib)*Y(H2)*state.rho;
    jac.set(H3, N, scratch);

    scratch = screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              - screened_rates(k_t_p_to_He4_reaclib)*Y(H3)*state.rho
              - screened_rates(k_t_p_to_d_d_reaclib)*Y(H3)*state.rho
              - screened_rates(k_t_p_to_n_He3_reaclib)*Y(H3)*state.rho;
    jac.set(H3, H1, scratch);

    scratch = screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*state.rho
              + 1.0*screened_rates(k_d_d_to_p_t_reaclib)*Y(H2)*state.rho
              + screened_rates(k_d_n_to_t_reaclib)*Y(N)*state.rho
              - screened_rates(k_t_d_to_n_He4_reaclib)*Y(H3)*state.rho;
    jac.set(H3, H2, scratch);

    scratch = -screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*state.rho
              - screened_rates(k_t_p_to_He4_reaclib)*Y(H1)*state.rho
              - screened_rates(k_t_p_to_d_d_reaclib)*Y(H1)*state.rho
              - screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*state.rho
              - 2.0*screened_rates(k_t_t_to_n_n_He4_reaclib)*Y(H3)*state.rho
              - screened_rates(k_t_to_He3_beta_neg_reaclib)
              - screened_rates(k_t_to_n_d_reaclib);
    jac.set(H3, H3, scratch);

    scratch = screened_rates(k_He3_n_to_p_t_reaclib)*Y(N)*state.rho
              - screened_rates(k_He3_t_to_d_He4_reaclib)*Y(H3)*state.rho
              - screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(H3)*state.rho
              + screened_rates(k_He3_to_t_electron_capture_reaclib)*state.rho*state.y_e;
    jac.set(H3, He3, scratch);

    scratch = screened_rates(k_He4_n_n_to_t_t_reaclib)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              + screened_rates(k_He4_n_to_d_t_reaclib)*Y(N)*state.rho
              + screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_He4_to_p_t_reaclib)
              + screened_rates(k_d_He4_to_t_He3_reaclib)*Y(H2)*state.rho;
    jac.set(H3, He4, scratch);

    jac.set(H3, C12, 0.0);

    jac.set(H3, N13, 0.0);

    jac.set(H3, N14, 0.0);

    jac.set(H3, O16, 0.0);

    jac.set(H3, F18, 0.0);

    jac.set(H3, Ne20, 0.0);

    jac.set(H3, Ne21, 0.0);

    jac.set(H3, Na22, 0.0);

    jac.set(H3, Na23, 0.0);

    jac.set(H3, Mg24, 0.0);

    jac.set(H3, Al27, 0.0);

    jac.set(H3, Si28, 0.0);

    jac.set(H3, P31, 0.0);

    jac.set(H3, S32, 0.0);

    jac.set(H3, Ar36, 0.0);

    jac.set(H3, Ca40, 0.0);

    jac.set(H3, Ti44, 0.0);

    jac.set(H3, Cr48, 0.0);

    jac.set(H3, Mn51, 0.0);

    jac.set(H3, Fe52, 0.0);

    jac.set(H3, Fe54, 0.0);

    jac.set(H3, Fe56, 0.0);

    jac.set(H3, Co55, 0.0);

    jac.set(H3, Co56, 0.0);

    jac.set(H3, Co57, 0.0);

    jac.set(H3, Ni56, 0.0);

    jac.set(H3, Ni58, 0.0);


    // He3 row

    scratch = -screened_rates(k_He3_n_to_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_n_to_d_d_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_n_to_p_t_reaclib)*Y(He3)*state.rho
              + screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2);
    jac.set(He3, N, scratch);

    scratch = -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*state.rho
              + screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              + 2.0*screened_rates(k_He4_p_p_to_He3_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*state.rho
              + screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*state.rho
              + screened_rates(k_t_p_to_n_He3_reaclib)*Y(H3)*state.rho;
    jac.set(He3, H1, scratch);

    scratch = -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*state.rho
              + 1.0*screened_rates(k_d_d_to_n_He3_reaclib)*Y(H2)*state.rho
              + screened_rates(k_d_p_to_He3_reaclib)*Y(H1)*state.rho;
    jac.set(He3, H2, scratch);

    scratch = -screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_t_p_to_n_He3_reaclib)*Y(H1)*state.rho
              + screened_rates(k_t_to_He3_beta_neg_reaclib);
    jac.set(He3, H3, scratch);

    scratch = -2.0*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho
              - screened_rates(k_He3_n_to_He4_reaclib)*Y(N)*state.rho
              - screened_rates(k_He3_n_to_d_d_reaclib)*Y(N)*state.rho
              - screened_rates(k_He3_n_to_p_t_reaclib)*Y(N)*state.rho
              - screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(H1)*state.rho
              - screened_rates(k_He3_t_to_d_He4_reaclib)*Y(H3)*state.rho
              - screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(H3)*state.rho
              - screened_rates(k_He3_to_p_d_reaclib)
              - screened_rates(k_He3_to_t_electron_capture_reaclib)*state.rho*state.y_e;
    jac.set(He3, He3, scratch);

    scratch = screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_He4_p_p_to_He3_He3_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)
              + screened_rates(k_He4_p_to_d_He3_reaclib)*Y(H1)*state.rho
              + screened_rates(k_He4_to_n_He3_reaclib)
              + screened_rates(k_d_He4_to_t_He3_reaclib)*Y(H2)*state.rho;
    jac.set(He3, He4, scratch);

    jac.set(He3, C12, 0.0);

    jac.set(He3, N13, 0.0);

    jac.set(He3, N14, 0.0);

    jac.set(He3, O16, 0.0);

    jac.set(He3, F18, 0.0);

    jac.set(He3, Ne20, 0.0);

    jac.set(He3, Ne21, 0.0);

    jac.set(He3, Na22, 0.0);

    jac.set(He3, Na23, 0.0);

    jac.set(He3, Mg24, 0.0);

    jac.set(He3, Al27, 0.0);

    jac.set(He3, Si28, 0.0);

    jac.set(He3, P31, 0.0);

    jac.set(He3, S32, 0.0);

    jac.set(He3, Ar36, 0.0);

    jac.set(He3, Ca40, 0.0);

    jac.set(He3, Ti44, 0.0);

    jac.set(He3, Cr48, 0.0);

    jac.set(He3, Mn51, 0.0);

    jac.set(He3, Fe52, 0.0);

    jac.set(He3, Fe54, 0.0);

    jac.set(He3, Fe56, 0.0);

    jac.set(He3, Co55, 0.0);

    jac.set(He3, Co56, 0.0);

    jac.set(He3, Co57, 0.0);

    jac.set(He3, Ni56, 0.0);

    jac.set(He3, Ni58, 0.0);


    // He4 row

    scratch = screened_rates(k_He3_n_to_He4_reaclib)*Y(He3)*state.rho
              - 1.0*screened_rates(k_He4_n_n_to_t_t_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              - screened_rates(k_He4_n_to_d_t_reaclib)*Y(He4)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2)
              + screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*state.rho;
    jac.set(He4, N, scratch);

    scratch = screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*state.rho
              + screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*state.rho
              + screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*state.rho
              + screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*state.rho
              + screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(He4)*Y(N)*std::pow(state.rho, 2)
              - 1.0*screened_rates(k_He4_p_p_to_He3_He3_reaclib)*Y(He4)*Y(H1)*std::pow(state.rho, 2)
              - screened_rates(k_He4_p_to_d_He3_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*state.rho
              + screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*state.rho
              + screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*state.rho
              + screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*state.rho
              + screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*state.rho
              + screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*state.rho
              + screened_rates(k_t_p_to_He4_reaclib)*Y(H3)*state.rho;
    jac.set(He4, H1, scratch);

    scratch = screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_d_He4_to_t_He3_reaclib)*Y(He4)*state.rho
              + 1.0*screened_rates(k_d_d_to_He4_reaclib)*Y(H2)*state.rho
              + screened_rates(k_t_d_to_n_He4_reaclib)*Y(H3)*state.rho;
    jac.set(He4, H2, scratch);

    scratch = screened_rates(k_He3_t_to_d_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_t_d_to_n_He4_reaclib)*Y(H2)*state.rho
              + screened_rates(k_t_p_to_He4_reaclib)*Y(H1)*state.rho
              + 1.0*screened_rates(k_t_t_to_n_n_He4_reaclib)*Y(H3)*state.rho;
    jac.set(He4, H3, scratch);

    scratch = 1.0*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho
              + screened_rates(k_He3_n_to_He4_reaclib)*Y(N)*state.rho
              + screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(H1)*state.rho
              + screened_rates(k_He3_t_to_d_He4_reaclib)*Y(H3)*state.rho
              + screened_rates(k_He3_t_to_n_p_He4_reaclib)*Y(H3)*state.rho;
    jac.set(He4, He3, scratch);

    scratch = -screened_rates(k_Al27_He4_to_P31_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(Ar36)*state.rho
              - screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(Ca40)*state.rho
              - screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*state.rho
              - screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(Cr48)*state.rho
              - screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*state.rho
              - screened_rates(k_F18_He4_to_Na22_reaclib)*Y(F18)*state.rho
              - screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              - screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(Fe52)*state.rho
              - screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*state.rho
              - screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(Fe54)*state.rho
              - screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*state.rho
              - 1.5*screened_rates(k_He4_He4_He4_to_C12_reaclib)*std::pow(Y(He4), 2)*std::pow(state.rho, 2)
              - 0.5*screened_rates(k_He4_n_n_to_t_t_reaclib)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              - screened_rates(k_He4_n_to_d_t_reaclib)*Y(N)*state.rho
              - screened_rates(k_He4_p_n_to_t_He3_reaclib)*Y(N)*Y(H1)*std::pow(state.rho, 2)
              - 0.5*screened_rates(k_He4_p_p_to_He3_He3_reaclib)*std::pow(Y(H1), 2)*std::pow(state.rho, 2)
              - screened_rates(k_He4_p_to_d_He3_reaclib)*Y(H1)*state.rho
              - screened_rates(k_He4_to_d_d_reaclib)
              - screened_rates(k_He4_to_n_He3_reaclib)
              - screened_rates(k_He4_to_p_t_reaclib)
              - screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(Mg24)*state.rho
              - screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(Mg24)*state.rho
              - screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(Mg24)*state.rho
              - screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(Mn51)*state.rho
              - screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(Mn51)*state.rho
              - screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho
              - screened_rates(k_N14_He4_to_F18_reaclib)*Y(N14)*state.rho
              - screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(Na23)*state.rho
              - screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(Ne21)*state.rho
              - screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(O16)*state.rho
              - screened_rates(k_S32_He4_to_Ar36_approx)*Y(S32)*state.rho
              - screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(Si28)*state.rho
              - screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(Si28)*state.rho
              - screened_rates(k_Si28_He4_to_S32_reaclib)*Y(Si28)*state.rho
              - screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(Si28)*state.rho
              - screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(Ti44)*state.rho
              - screened_rates(k_d_He4_to_t_He3_reaclib)*Y(H2)*state.rho;
    jac.set(He4, He4, scratch);

    scratch = 1.0*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*Y(C12)*state.rho
              - screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho
              + 3.0*screened_rates(k_C12_to_3He4_reaclib)
              + screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(Ne20)*state.rho
              + screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(O16)*state.rho;
    jac.set(He4, C12, scratch);

    scratch = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho;
    jac.set(He4, N13, scratch);

    scratch = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*state.rho;
    jac.set(He4, N14, scratch);

    scratch = screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*state.rho
              - screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*state.rho
              + 1.0*screened_rates(k_O16_O16_to_He4_Si28_reaclib)*Y(O16)*state.rho
              + screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(H1)*state.rho
              + screened_rates(k_O16_to_He4_C12_reaclib);
    jac.set(He4, O16, scratch);

    scratch = -screened_rates(k_F18_He4_to_Na22_reaclib)*Y(He4)*state.rho
              - screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho
              + screened_rates(k_F18_to_He4_N14_reaclib);
    jac.set(He4, F18, scratch);

    scratch = screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Ne20_to_He4_O16_reaclib);
    jac.set(He4, Ne20, scratch);

    scratch = -screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(H1)*state.rho;
    jac.set(He4, Ne21, scratch);

    scratch = screened_rates(k_Na22_to_He4_F18_reaclib);
    jac.set(He4, Na22, scratch);

    scratch = -screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(H1)*state.rho;
    jac.set(He4, Na23, scratch);

    scratch = -screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(N)*state.rho
              + screened_rates(k_Mg24_to_He4_Ne20_reaclib);
    jac.set(He4, Mg24, scratch);

    scratch = -screened_rates(k_Al27_He4_to_P31_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Al27_to_He4_Na23_reaclib);
    jac.set(He4, Al27, scratch);

    scratch = -screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Si28_He4_to_S32_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Si28_to_He4_Mg24_reaclib);
    jac.set(He4, Si28, scratch);

    scratch = screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(H1)*state.rho
              + screened_rates(k_P31_to_He4_Al27_reaclib);
    jac.set(He4, P31, scratch);

    scratch = -screened_rates(k_S32_He4_to_Ar36_approx)*Y(He4)*state.rho
              + screened_rates(k_S32_to_He4_Si28_reaclib);
    jac.set(He4, S32, scratch);

    scratch = -screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(He4)*state.rho
              + screened_rates(k_Ar36_to_S32_He4_approx);
    jac.set(He4, Ar36, scratch);

    scratch = -screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(He4)*state.rho
              + screened_rates(k_Ca40_to_Ar36_He4_approx);
    jac.set(He4, Ca40, scratch);

    scratch = -screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(He4)*state.rho
              + screened_rates(k_Ti44_to_Ca40_He4_approx);
    jac.set(He4, Ti44, scratch);

    scratch = -screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Cr48_to_Ti44_He4_approx);
    jac.set(He4, Cr48, scratch);

    scratch = -screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(H1)*state.rho;
    jac.set(He4, Mn51, scratch);

    scratch = -screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Fe52_to_He4_Cr48_reaclib);
    jac.set(He4, Fe52, scratch);

    scratch = -screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(H1)*state.rho;
    jac.set(He4, Fe54, scratch);

    jac.set(He4, Fe56, 0.0);

    scratch = -screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(He4)*state.rho
              + screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Co55_to_He4_Mn51_reaclib);
    jac.set(He4, Co55, scratch);

    jac.set(He4, Co56, 0.0);

    scratch = screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(H1)*state.rho;
    jac.set(He4, Co57, scratch);

    scratch = screened_rates(k_Ni56_to_He4_Fe52_reaclib);
    jac.set(He4, Ni56, scratch);

    scratch = screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Ni58_to_He4_Fe54_reaclib);
    jac.set(He4, Ni58, scratch);


    // C12 row

    jac.set(C12, N, 0.0);

    scratch = screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*state.rho
              + 2.0*screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(Na23)*state.rho
              + screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*state.rho;
    jac.set(C12, H1, scratch);

    jac.set(C12, H2, 0.0);

    jac.set(C12, H3, 0.0);

    jac.set(C12, He3, 0.0);

    scratch = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              + 0.5*screened_rates(k_He4_He4_He4_to_C12_reaclib)*std::pow(Y(He4), 2)*std::pow(state.rho, 2)
              + screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(Mg24)*state.rho
              + 2.0*screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(Ne20)*state.rho
              + screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(Si28)*state.rho;
    jac.set(C12, He4, scratch);

    scratch = -2.0*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*Y(C12)*state.rho
              - 2.0*screened_rates(k_C12_C12_to_Mg24_modified)*Y(C12)*state.rho
              - 2.0*screened_rates(k_C12_C12_to_p_Na23_reaclib)*Y(C12)*state.rho
              - screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_C12_p_to_N13_reaclib)*Y(H1)*state.rho
              - screened_rates(k_C12_to_3He4_reaclib)
              - screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(O16)*state.rho
              - screened_rates(k_O16_C12_to_Si28_modified)*Y(O16)*state.rho
              - screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(O16)*state.rho;
    jac.set(C12, C12, scratch);

    scratch = screened_rates(k_N13_to_p_C12_reaclib);
    jac.set(C12, N13, scratch);

    jac.set(C12, N14, 0.0);

    scratch = -screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*state.rho
              - screened_rates(k_O16_C12_to_Si28_modified)*Y(C12)*state.rho
              - screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*state.rho
              + screened_rates(k_O16_to_He4_C12_reaclib);
    jac.set(C12, O16, scratch);

    jac.set(C12, F18, 0.0);

    scratch = -screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*state.rho
              + 2.0*screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(He4)*state.rho;
    jac.set(C12, Ne20, scratch);

    jac.set(C12, Ne21, 0.0);

    jac.set(C12, Na22, 0.0);

    scratch = 2.0*screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(H1)*state.rho;
    jac.set(C12, Na23, scratch);

    scratch = screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*state.rho;
    jac.set(C12, Mg24, scratch);

    scratch = screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(H1)*state.rho;
    jac.set(C12, Al27, scratch);

    scratch = screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*state.rho;
    jac.set(C12, Si28, scratch);

    scratch = screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(H1)*state.rho;
    jac.set(C12, P31, scratch);

    jac.set(C12, S32, 0.0);

    jac.set(C12, Ar36, 0.0);

    jac.set(C12, Ca40, 0.0);

    jac.set(C12, Ti44, 0.0);

    jac.set(C12, Cr48, 0.0);

    jac.set(C12, Mn51, 0.0);

    jac.set(C12, Fe52, 0.0);

    jac.set(C12, Fe54, 0.0);

    jac.set(C12, Fe56, 0.0);

    jac.set(C12, Co55, 0.0);

    jac.set(C12, Co56, 0.0);

    jac.set(C12, Co57, 0.0);

    jac.set(C12, Ni56, 0.0);

    jac.set(C12, Ni58, 0.0);


    // N13 row

    scratch = -screened_rates(k_N13_n_to_N14_reaclib)*Y(N13)*state.rho;
    jac.set(N13, N, scratch);

    scratch = screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*state.rho
              + screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*state.rho;
    jac.set(N13, H1, scratch);

    jac.set(N13, H2, 0.0);

    jac.set(N13, H3, 0.0);

    jac.set(N13, He3, 0.0);

    scratch = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho;
    jac.set(N13, He4, scratch);

    scratch = screened_rates(k_C12_p_to_N13_reaclib)*Y(H1)*state.rho;
    jac.set(N13, C12, scratch);

    scratch = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_N13_n_to_N14_reaclib)*Y(N)*state.rho
              - screened_rates(k_N13_to_p_C12_reaclib);
    jac.set(N13, N13, scratch);

    scratch = screened_rates(k_N14_to_n_N13_reaclib);
    jac.set(N13, N14, scratch);

    scratch = screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(H1)*state.rho;
    jac.set(N13, O16, scratch);

    jac.set(N13, F18, 0.0);

    jac.set(N13, Ne20, 0.0);

    jac.set(N13, Ne21, 0.0);

    jac.set(N13, Na22, 0.0);

    jac.set(N13, Na23, 0.0);

    jac.set(N13, Mg24, 0.0);

    jac.set(N13, Al27, 0.0);

    jac.set(N13, Si28, 0.0);

    jac.set(N13, P31, 0.0);

    jac.set(N13, S32, 0.0);

    jac.set(N13, Ar36, 0.0);

    jac.set(N13, Ca40, 0.0);

    jac.set(N13, Ti44, 0.0);

    jac.set(N13, Cr48, 0.0);

    jac.set(N13, Mn51, 0.0);

    jac.set(N13, Fe52, 0.0);

    jac.set(N13, Fe54, 0.0);

    jac.set(N13, Fe56, 0.0);

    jac.set(N13, Co55, 0.0);

    jac.set(N13, Co56, 0.0);

    jac.set(N13, Co57, 0.0);

    jac.set(N13, Ni56, 0.0);

    jac.set(N13, Ni58, 0.0);


    // N14 row

    scratch = screened_rates(k_N13_n_to_N14_reaclib)*Y(N13)*state.rho;
    jac.set(N14, N, scratch);

    jac.set(N14, H1, 0.0);

    jac.set(N14, H2, 0.0);

    jac.set(N14, H3, 0.0);

    jac.set(N14, He3, 0.0);

    scratch = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(N14)*state.rho;
    jac.set(N14, He4, scratch);

    jac.set(N14, C12, 0.0);

    scratch = screened_rates(k_N13_n_to_N14_reaclib)*Y(N)*state.rho;
    jac.set(N14, N13, scratch);

    scratch = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*state.rho
              - screened_rates(k_N14_to_n_N13_reaclib);
    jac.set(N14, N14, scratch);

    jac.set(N14, O16, 0.0);

    scratch = screened_rates(k_F18_to_He4_N14_reaclib);
    jac.set(N14, F18, scratch);

    jac.set(N14, Ne20, 0.0);

    jac.set(N14, Ne21, 0.0);

    jac.set(N14, Na22, 0.0);

    jac.set(N14, Na23, 0.0);

    jac.set(N14, Mg24, 0.0);

    jac.set(N14, Al27, 0.0);

    jac.set(N14, Si28, 0.0);

    jac.set(N14, P31, 0.0);

    jac.set(N14, S32, 0.0);

    jac.set(N14, Ar36, 0.0);

    jac.set(N14, Ca40, 0.0);

    jac.set(N14, Ti44, 0.0);

    jac.set(N14, Cr48, 0.0);

    jac.set(N14, Mn51, 0.0);

    jac.set(N14, Fe52, 0.0);

    jac.set(N14, Fe54, 0.0);

    jac.set(N14, Fe56, 0.0);

    jac.set(N14, Co55, 0.0);

    jac.set(N14, Co56, 0.0);

    jac.set(N14, Co57, 0.0);

    jac.set(N14, Ni56, 0.0);

    jac.set(N14, Ni58, 0.0);


    // O16 row

    jac.set(O16, N, 0.0);

    scratch = screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(O16)*state.rho
              + 2.0*screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(P31)*state.rho;
    jac.set(O16, H1, scratch);

    jac.set(O16, H2, 0.0);

    jac.set(O16, H3, 0.0);

    jac.set(O16, He3, 0.0);

    scratch = screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              + screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(Mg24)*state.rho
              + screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho
              - screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(O16)*state.rho
              + 2.0*screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(Si28)*state.rho;
    jac.set(O16, He4, scratch);

    scratch = screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(O16)*state.rho
              - screened_rates(k_O16_C12_to_Si28_modified)*Y(O16)*state.rho
              - screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(O16)*state.rho;
    jac.set(O16, C12, scratch);

    scratch = screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho;
    jac.set(O16, N13, scratch);

    jac.set(O16, N14, 0.0);

    scratch = -screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*state.rho
              - screened_rates(k_O16_C12_to_Si28_modified)*Y(C12)*state.rho
              - screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*state.rho
              - screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*state.rho
              - 2.0*screened_rates(k_O16_O16_to_He4_Si28_reaclib)*Y(O16)*state.rho
              - 2.0*screened_rates(k_O16_O16_to_S32_modified)*Y(O16)*state.rho
              - 2.0*screened_rates(k_O16_O16_to_p_P31_reaclib)*Y(O16)*state.rho
              - screened_rates(k_O16_p_to_He4_N13_reaclib)*Y(H1)*state.rho
              - screened_rates(k_O16_to_He4_C12_reaclib);
    jac.set(O16, O16, scratch);

    jac.set(O16, F18, 0.0);

    scratch = screened_rates(k_Ne20_to_He4_O16_reaclib);
    jac.set(O16, Ne20, scratch);

    jac.set(O16, Ne21, 0.0);

    jac.set(O16, Na22, 0.0);

    jac.set(O16, Na23, 0.0);

    scratch = screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*state.rho;
    jac.set(O16, Mg24, scratch);

    scratch = screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(H1)*state.rho;
    jac.set(O16, Al27, scratch);

    scratch = 2.0*screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(He4)*state.rho;
    jac.set(O16, Si28, scratch);

    scratch = 2.0*screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(H1)*state.rho;
    jac.set(O16, P31, scratch);

    jac.set(O16, S32, 0.0);

    jac.set(O16, Ar36, 0.0);

    jac.set(O16, Ca40, 0.0);

    jac.set(O16, Ti44, 0.0);

    jac.set(O16, Cr48, 0.0);

    jac.set(O16, Mn51, 0.0);

    jac.set(O16, Fe52, 0.0);

    jac.set(O16, Fe54, 0.0);

    jac.set(O16, Fe56, 0.0);

    jac.set(O16, Co55, 0.0);

    jac.set(O16, Co56, 0.0);

    jac.set(O16, Co57, 0.0);

    jac.set(O16, Ni56, 0.0);

    jac.set(O16, Ni58, 0.0);


    // F18 row

    jac.set(F18, N, 0.0);

    scratch = screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*state.rho;
    jac.set(F18, H1, scratch);

    jac.set(F18, H2, 0.0);

    jac.set(F18, H3, 0.0);

    jac.set(F18, He3, 0.0);

    scratch = -screened_rates(k_F18_He4_to_Na22_reaclib)*Y(F18)*state.rho
              - screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              + screened_rates(k_N14_He4_to_F18_reaclib)*Y(N14)*state.rho;
    jac.set(F18, He4, scratch);

    jac.set(F18, C12, 0.0);

    jac.set(F18, N13, 0.0);

    scratch = screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*state.rho;
    jac.set(F18, N14, scratch);

    jac.set(F18, O16, 0.0);

    scratch = -screened_rates(k_F18_He4_to_Na22_reaclib)*Y(He4)*state.rho
              - screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho
              - screened_rates(k_F18_to_He4_N14_reaclib);
    jac.set(F18, F18, scratch);

    jac.set(F18, Ne20, 0.0);

    scratch = screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(H1)*state.rho;
    jac.set(F18, Ne21, scratch);

    scratch = screened_rates(k_Na22_to_He4_F18_reaclib);
    jac.set(F18, Na22, scratch);

    jac.set(F18, Na23, 0.0);

    jac.set(F18, Mg24, 0.0);

    jac.set(F18, Al27, 0.0);

    jac.set(F18, Si28, 0.0);

    jac.set(F18, P31, 0.0);

    jac.set(F18, S32, 0.0);

    jac.set(F18, Ar36, 0.0);

    jac.set(F18, Ca40, 0.0);

    jac.set(F18, Ti44, 0.0);

    jac.set(F18, Cr48, 0.0);

    jac.set(F18, Mn51, 0.0);

    jac.set(F18, Fe52, 0.0);

    jac.set(F18, Fe54, 0.0);

    jac.set(F18, Fe56, 0.0);

    jac.set(F18, Co55, 0.0);

    jac.set(F18, Co56, 0.0);

    jac.set(F18, Co57, 0.0);

    jac.set(F18, Ni56, 0.0);

    jac.set(F18, Ni58, 0.0);


    // Ne20 row

    scratch = -screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(Ne20)*state.rho;
    jac.set(Ne20, N, scratch);

    scratch = screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*state.rho
              + screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*state.rho;
    jac.set(Ne20, H1, scratch);

    jac.set(Ne20, H2, 0.0);

    jac.set(Ne20, H3, 0.0);

    jac.set(Ne20, He3, 0.0);

    scratch = -screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(Ne20)*state.rho
              + screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(O16)*state.rho
              + screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(Si28)*state.rho;
    jac.set(Ne20, He4, scratch);

    scratch = 1.0*screened_rates(k_C12_C12_to_He4_Ne20_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(Ne20)*state.rho
              - screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(Ne20)*state.rho;
    jac.set(Ne20, C12, scratch);

    jac.set(Ne20, N13, 0.0);

    jac.set(Ne20, N14, 0.0);

    scratch = screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*state.rho;
    jac.set(Ne20, O16, scratch);

    jac.set(Ne20, F18, 0.0);

    scratch = -screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*state.rho
              - screened_rates(k_Ne20_He4_to_C12_C12_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(N)*state.rho
              - screened_rates(k_Ne20_to_He4_O16_reaclib);
    jac.set(Ne20, Ne20, scratch);

    scratch = screened_rates(k_Ne21_to_n_Ne20_reaclib);
    jac.set(Ne20, Ne21, scratch);

    jac.set(Ne20, Na22, 0.0);

    scratch = screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(H1)*state.rho;
    jac.set(Ne20, Na23, scratch);

    scratch = screened_rates(k_Mg24_to_He4_Ne20_reaclib);
    jac.set(Ne20, Mg24, scratch);

    jac.set(Ne20, Al27, 0.0);

    scratch = screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*state.rho;
    jac.set(Ne20, Si28, scratch);

    scratch = screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(H1)*state.rho;
    jac.set(Ne20, P31, scratch);

    jac.set(Ne20, S32, 0.0);

    jac.set(Ne20, Ar36, 0.0);

    jac.set(Ne20, Ca40, 0.0);

    jac.set(Ne20, Ti44, 0.0);

    jac.set(Ne20, Cr48, 0.0);

    jac.set(Ne20, Mn51, 0.0);

    jac.set(Ne20, Fe52, 0.0);

    jac.set(Ne20, Fe54, 0.0);

    jac.set(Ne20, Fe56, 0.0);

    jac.set(Ne20, Co55, 0.0);

    jac.set(Ne20, Co56, 0.0);

    jac.set(Ne20, Co57, 0.0);

    jac.set(Ne20, Ni56, 0.0);

    jac.set(Ne20, Ni58, 0.0);


    // Ne21 row

    scratch = screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*state.rho
              + screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(Ne20)*state.rho;
    jac.set(Ne21, N, scratch);

    scratch = -screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(Ne21)*state.rho
              - screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(Ne21)*state.rho;
    jac.set(Ne21, H1, scratch);

    jac.set(Ne21, H2, 0.0);

    jac.set(Ne21, H3, 0.0);

    jac.set(Ne21, He3, 0.0);

    scratch = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              - screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(Ne21)*state.rho;
    jac.set(Ne21, He4, scratch);

    jac.set(Ne21, C12, 0.0);

    jac.set(Ne21, N13, 0.0);

    jac.set(Ne21, N14, 0.0);

    jac.set(Ne21, O16, 0.0);

    scratch = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho;
    jac.set(Ne21, F18, scratch);

    scratch = screened_rates(k_Ne20_n_to_Ne21_reaclib)*Y(N)*state.rho;
    jac.set(Ne21, Ne20, scratch);

    scratch = -screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Ne21_p_to_He4_F18_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Ne21_to_n_Ne20_reaclib);
    jac.set(Ne21, Ne21, scratch);

    scratch = screened_rates(k_Na22_to_p_Ne21_reaclib);
    jac.set(Ne21, Na22, scratch);

    jac.set(Ne21, Na23, 0.0);

    scratch = screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(N)*state.rho;
    jac.set(Ne21, Mg24, scratch);

    jac.set(Ne21, Al27, 0.0);

    jac.set(Ne21, Si28, 0.0);

    jac.set(Ne21, P31, 0.0);

    jac.set(Ne21, S32, 0.0);

    jac.set(Ne21, Ar36, 0.0);

    jac.set(Ne21, Ca40, 0.0);

    jac.set(Ne21, Ti44, 0.0);

    jac.set(Ne21, Cr48, 0.0);

    jac.set(Ne21, Mn51, 0.0);

    jac.set(Ne21, Fe52, 0.0);

    jac.set(Ne21, Fe54, 0.0);

    jac.set(Ne21, Fe56, 0.0);

    jac.set(Ne21, Co55, 0.0);

    jac.set(Ne21, Co56, 0.0);

    jac.set(Ne21, Co57, 0.0);

    jac.set(Ne21, Ni56, 0.0);

    jac.set(Ne21, Ni58, 0.0);


    // Na22 row

    scratch = -screened_rates(k_Na22_n_to_Na23_reaclib)*Y(Na22)*state.rho;
    jac.set(Na22, N, scratch);

    scratch = screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(Ne21)*state.rho;
    jac.set(Na22, H1, scratch);

    jac.set(Na22, H2, 0.0);

    jac.set(Na22, H3, 0.0);

    jac.set(Na22, He3, 0.0);

    scratch = screened_rates(k_F18_He4_to_Na22_reaclib)*Y(F18)*state.rho;
    jac.set(Na22, He4, scratch);

    jac.set(Na22, C12, 0.0);

    jac.set(Na22, N13, 0.0);

    jac.set(Na22, N14, 0.0);

    jac.set(Na22, O16, 0.0);

    scratch = screened_rates(k_F18_He4_to_Na22_reaclib)*Y(He4)*state.rho;
    jac.set(Na22, F18, scratch);

    jac.set(Na22, Ne20, 0.0);

    scratch = screened_rates(k_Ne21_p_to_Na22_reaclib)*Y(H1)*state.rho;
    jac.set(Na22, Ne21, scratch);

    scratch = -screened_rates(k_Na22_n_to_Na23_reaclib)*Y(N)*state.rho
              - screened_rates(k_Na22_to_He4_F18_reaclib)
              - screened_rates(k_Na22_to_p_Ne21_reaclib);
    jac.set(Na22, Na22, scratch);

    scratch = screened_rates(k_Na23_to_n_Na22_reaclib);
    jac.set(Na22, Na23, scratch);

    jac.set(Na22, Mg24, 0.0);

    jac.set(Na22, Al27, 0.0);

    jac.set(Na22, Si28, 0.0);

    jac.set(Na22, P31, 0.0);

    jac.set(Na22, S32, 0.0);

    jac.set(Na22, Ar36, 0.0);

    jac.set(Na22, Ca40, 0.0);

    jac.set(Na22, Ti44, 0.0);

    jac.set(Na22, Cr48, 0.0);

    jac.set(Na22, Mn51, 0.0);

    jac.set(Na22, Fe52, 0.0);

    jac.set(Na22, Fe54, 0.0);

    jac.set(Na22, Fe56, 0.0);

    jac.set(Na22, Co55, 0.0);

    jac.set(Na22, Co56, 0.0);

    jac.set(Na22, Co57, 0.0);

    jac.set(Na22, Ni56, 0.0);

    jac.set(Na22, Ni58, 0.0);


    // Na23 row

    scratch = screened_rates(k_Na22_n_to_Na23_reaclib)*Y(Na22)*state.rho;
    jac.set(Na23, N, scratch);

    scratch = -screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(Na23)*state.rho
              - screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(Na23)*state.rho
              - screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(Na23)*state.rho;
    jac.set(Na23, H1, scratch);

    jac.set(Na23, H2, 0.0);

    jac.set(Na23, H3, 0.0);

    jac.set(Na23, He3, 0.0);

    scratch = -screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(Na23)*state.rho
              + screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(Ne20)*state.rho;
    jac.set(Na23, He4, scratch);

    scratch = 1.0*screened_rates(k_C12_C12_to_p_Na23_reaclib)*Y(C12)*state.rho;
    jac.set(Na23, C12, scratch);

    jac.set(Na23, N13, 0.0);

    jac.set(Na23, N14, 0.0);

    jac.set(Na23, O16, 0.0);

    jac.set(Na23, F18, 0.0);

    scratch = screened_rates(k_Ne20_He4_to_p_Na23_reaclib)*Y(He4)*state.rho;
    jac.set(Na23, Ne20, scratch);

    jac.set(Na23, Ne21, 0.0);

    scratch = screened_rates(k_Na22_n_to_Na23_reaclib)*Y(N)*state.rho;
    jac.set(Na23, Na22, scratch);

    scratch = -screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Na23_p_to_C12_C12_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Na23_p_to_He4_Ne20_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Na23_to_n_Na22_reaclib);
    jac.set(Na23, Na23, scratch);

    scratch = screened_rates(k_Mg24_to_p_Na23_reaclib);
    jac.set(Na23, Mg24, scratch);

    scratch = screened_rates(k_Al27_to_He4_Na23_reaclib);
    jac.set(Na23, Al27, scratch);

    jac.set(Na23, Si28, 0.0);

    jac.set(Na23, P31, 0.0);

    jac.set(Na23, S32, 0.0);

    jac.set(Na23, Ar36, 0.0);

    jac.set(Na23, Ca40, 0.0);

    jac.set(Na23, Ti44, 0.0);

    jac.set(Na23, Cr48, 0.0);

    jac.set(Na23, Mn51, 0.0);

    jac.set(Na23, Fe52, 0.0);

    jac.set(Na23, Fe54, 0.0);

    jac.set(Na23, Fe56, 0.0);

    jac.set(Na23, Co55, 0.0);

    jac.set(Na23, Co56, 0.0);

    jac.set(Na23, Co57, 0.0);

    jac.set(Na23, Ni56, 0.0);

    jac.set(Na23, Ni58, 0.0);


    // Mg24 row

    scratch = -screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(Mg24)*state.rho;
    jac.set(Mg24, N, scratch);

    scratch = screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*state.rho
              + screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(Na23)*state.rho;
    jac.set(Mg24, H1, scratch);

    jac.set(Mg24, H2, 0.0);

    jac.set(Mg24, H3, 0.0);

    jac.set(Mg24, He3, 0.0);

    scratch = -screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(Mg24)*state.rho
              - screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(Mg24)*state.rho
              - screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(Mg24)*state.rho
              + screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(Ne20)*state.rho
              + screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(Ne21)*state.rho;
    jac.set(Mg24, He4, scratch);

    scratch = 1.0*screened_rates(k_C12_C12_to_Mg24_modified)*Y(C12)*state.rho
              + screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(O16)*state.rho;
    jac.set(Mg24, C12, scratch);

    jac.set(Mg24, N13, 0.0);

    jac.set(Mg24, N14, 0.0);

    scratch = screened_rates(k_O16_C12_to_He4_Mg24_reaclib)*Y(C12)*state.rho;
    jac.set(Mg24, O16, scratch);

    jac.set(Mg24, F18, 0.0);

    scratch = screened_rates(k_Ne20_He4_to_Mg24_reaclib)*Y(He4)*state.rho;
    jac.set(Mg24, Ne20, scratch);

    scratch = screened_rates(k_Ne21_He4_to_n_Mg24_reaclib)*Y(He4)*state.rho;
    jac.set(Mg24, Ne21, scratch);

    jac.set(Mg24, Na22, 0.0);

    scratch = screened_rates(k_Na23_p_to_Mg24_reaclib)*Y(H1)*state.rho;
    jac.set(Mg24, Na23, scratch);

    scratch = -screened_rates(k_Mg24_He4_to_C12_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mg24_n_to_He4_Ne21_reaclib)*Y(N)*state.rho
              - screened_rates(k_Mg24_to_He4_Ne20_reaclib)
              - screened_rates(k_Mg24_to_p_Na23_reaclib);
    jac.set(Mg24, Mg24, scratch);

    scratch = screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(H1)*state.rho;
    jac.set(Mg24, Al27, scratch);

    scratch = screened_rates(k_Si28_to_He4_Mg24_reaclib);
    jac.set(Mg24, Si28, scratch);

    jac.set(Mg24, P31, 0.0);

    jac.set(Mg24, S32, 0.0);

    jac.set(Mg24, Ar36, 0.0);

    jac.set(Mg24, Ca40, 0.0);

    jac.set(Mg24, Ti44, 0.0);

    jac.set(Mg24, Cr48, 0.0);

    jac.set(Mg24, Mn51, 0.0);

    jac.set(Mg24, Fe52, 0.0);

    jac.set(Mg24, Fe54, 0.0);

    jac.set(Mg24, Fe56, 0.0);

    jac.set(Mg24, Co55, 0.0);

    jac.set(Mg24, Co56, 0.0);

    jac.set(Mg24, Co57, 0.0);

    jac.set(Mg24, Ni56, 0.0);

    jac.set(Mg24, Ni58, 0.0);


    // Al27 row

    jac.set(Al27, N, 0.0);

    scratch = -screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(Al27)*state.rho
              - screened_rates(k_Al27_p_to_Si28_reaclib)*Y(Al27)*state.rho;
    jac.set(Al27, H1, scratch);

    jac.set(Al27, H2, 0.0);

    jac.set(Al27, H3, 0.0);

    jac.set(Al27, He3, 0.0);

    scratch = -screened_rates(k_Al27_He4_to_P31_reaclib)*Y(Al27)*state.rho
              + screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(Mg24)*state.rho
              + screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(Na23)*state.rho;
    jac.set(Al27, He4, scratch);

    scratch = screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(O16)*state.rho;
    jac.set(Al27, C12, scratch);

    jac.set(Al27, N13, 0.0);

    jac.set(Al27, N14, 0.0);

    scratch = screened_rates(k_O16_C12_to_p_Al27_reaclib)*Y(C12)*state.rho;
    jac.set(Al27, O16, scratch);

    jac.set(Al27, F18, 0.0);

    jac.set(Al27, Ne20, 0.0);

    jac.set(Al27, Ne21, 0.0);

    jac.set(Al27, Na22, 0.0);

    scratch = screened_rates(k_Na23_He4_to_Al27_reaclib)*Y(He4)*state.rho;
    jac.set(Al27, Na23, scratch);

    scratch = screened_rates(k_Mg24_He4_to_p_Al27_reaclib)*Y(He4)*state.rho;
    jac.set(Al27, Mg24, scratch);

    scratch = -screened_rates(k_Al27_He4_to_P31_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Al27_p_to_C12_O16_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Al27_p_to_He4_Mg24_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Al27_p_to_Si28_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Al27_to_He4_Na23_reaclib);
    jac.set(Al27, Al27, scratch);

    scratch = screened_rates(k_Si28_to_p_Al27_reaclib);
    jac.set(Al27, Si28, scratch);

    scratch = screened_rates(k_P31_to_He4_Al27_reaclib);
    jac.set(Al27, P31, scratch);

    jac.set(Al27, S32, 0.0);

    jac.set(Al27, Ar36, 0.0);

    jac.set(Al27, Ca40, 0.0);

    jac.set(Al27, Ti44, 0.0);

    jac.set(Al27, Cr48, 0.0);

    jac.set(Al27, Mn51, 0.0);

    jac.set(Al27, Fe52, 0.0);

    jac.set(Al27, Fe54, 0.0);

    jac.set(Al27, Fe56, 0.0);

    jac.set(Al27, Co55, 0.0);

    jac.set(Al27, Co56, 0.0);

    jac.set(Al27, Co57, 0.0);

    jac.set(Al27, Ni56, 0.0);

    jac.set(Al27, Ni58, 0.0);


    // Si28 row

    jac.set(Si28, N, 0.0);

    scratch = screened_rates(k_Al27_p_to_Si28_reaclib)*Y(Al27)*state.rho
              + screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*state.rho;
    jac.set(Si28, H1, scratch);

    jac.set(Si28, H2, 0.0);

    jac.set(Si28, H3, 0.0);

    jac.set(Si28, He3, 0.0);

    scratch = screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(Mg24)*state.rho
              - screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(Si28)*state.rho
              - screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(Si28)*state.rho
              - screened_rates(k_Si28_He4_to_S32_reaclib)*Y(Si28)*state.rho
              - screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(Si28)*state.rho;
    jac.set(Si28, He4, scratch);

    scratch = screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(Ne20)*state.rho
              + screened_rates(k_O16_C12_to_Si28_modified)*Y(O16)*state.rho;
    jac.set(Si28, C12, scratch);

    jac.set(Si28, N13, 0.0);

    jac.set(Si28, N14, 0.0);

    scratch = screened_rates(k_O16_C12_to_Si28_modified)*Y(C12)*state.rho
              + 1.0*screened_rates(k_O16_O16_to_He4_Si28_reaclib)*Y(O16)*state.rho;
    jac.set(Si28, O16, scratch);

    jac.set(Si28, F18, 0.0);

    scratch = screened_rates(k_Ne20_C12_to_He4_Si28_reaclib)*Y(C12)*state.rho;
    jac.set(Si28, Ne20, scratch);

    jac.set(Si28, Ne21, 0.0);

    jac.set(Si28, Na22, 0.0);

    jac.set(Si28, Na23, 0.0);

    scratch = screened_rates(k_Mg24_He4_to_Si28_reaclib)*Y(He4)*state.rho;
    jac.set(Si28, Mg24, scratch);

    scratch = screened_rates(k_Al27_p_to_Si28_reaclib)*Y(H1)*state.rho;
    jac.set(Si28, Al27, scratch);

    scratch = -screened_rates(k_Si28_He4_to_C12_Ne20_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Si28_He4_to_O16_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Si28_He4_to_S32_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Si28_to_He4_Mg24_reaclib)
              - screened_rates(k_Si28_to_p_Al27_reaclib);
    jac.set(Si28, Si28, scratch);

    scratch = screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(H1)*state.rho;
    jac.set(Si28, P31, scratch);

    scratch = screened_rates(k_S32_to_He4_Si28_reaclib);
    jac.set(Si28, S32, scratch);

    jac.set(Si28, Ar36, 0.0);

    jac.set(Si28, Ca40, 0.0);

    jac.set(Si28, Ti44, 0.0);

    jac.set(Si28, Cr48, 0.0);

    jac.set(Si28, Mn51, 0.0);

    jac.set(Si28, Fe52, 0.0);

    jac.set(Si28, Fe54, 0.0);

    jac.set(Si28, Fe56, 0.0);

    jac.set(Si28, Co55, 0.0);

    jac.set(Si28, Co56, 0.0);

    jac.set(Si28, Co57, 0.0);

    jac.set(Si28, Ni56, 0.0);

    jac.set(Si28, Ni58, 0.0);


    // P31 row

    jac.set(P31, N, 0.0);

    scratch = -screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(P31)*state.rho
              - screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(P31)*state.rho
              - screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(P31)*state.rho
              - screened_rates(k_P31_p_to_S32_reaclib)*Y(P31)*state.rho;
    jac.set(P31, H1, scratch);

    jac.set(P31, H2, 0.0);

    jac.set(P31, H3, 0.0);

    jac.set(P31, He3, 0.0);

    scratch = screened_rates(k_Al27_He4_to_P31_reaclib)*Y(Al27)*state.rho
              + screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(Si28)*state.rho;
    jac.set(P31, He4, scratch);

    scratch = screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(Ne20)*state.rho;
    jac.set(P31, C12, scratch);

    jac.set(P31, N13, 0.0);

    jac.set(P31, N14, 0.0);

    scratch = 1.0*screened_rates(k_O16_O16_to_p_P31_reaclib)*Y(O16)*state.rho;
    jac.set(P31, O16, scratch);

    jac.set(P31, F18, 0.0);

    scratch = screened_rates(k_Ne20_C12_to_p_P31_reaclib)*Y(C12)*state.rho;
    jac.set(P31, Ne20, scratch);

    jac.set(P31, Ne21, 0.0);

    jac.set(P31, Na22, 0.0);

    jac.set(P31, Na23, 0.0);

    jac.set(P31, Mg24, 0.0);

    scratch = screened_rates(k_Al27_He4_to_P31_reaclib)*Y(He4)*state.rho;
    jac.set(P31, Al27, scratch);

    scratch = screened_rates(k_Si28_He4_to_p_P31_reaclib)*Y(He4)*state.rho;
    jac.set(P31, Si28, scratch);

    scratch = -screened_rates(k_P31_p_to_C12_Ne20_reaclib)*Y(H1)*state.rho
              - screened_rates(k_P31_p_to_He4_Si28_reaclib)*Y(H1)*state.rho
              - screened_rates(k_P31_p_to_O16_O16_reaclib)*Y(H1)*state.rho
              - screened_rates(k_P31_p_to_S32_reaclib)*Y(H1)*state.rho
              - screened_rates(k_P31_to_He4_Al27_reaclib);
    jac.set(P31, P31, scratch);

    scratch = screened_rates(k_S32_to_p_P31_reaclib);
    jac.set(P31, S32, scratch);

    jac.set(P31, Ar36, 0.0);

    jac.set(P31, Ca40, 0.0);

    jac.set(P31, Ti44, 0.0);

    jac.set(P31, Cr48, 0.0);

    jac.set(P31, Mn51, 0.0);

    jac.set(P31, Fe52, 0.0);

    jac.set(P31, Fe54, 0.0);

    jac.set(P31, Fe56, 0.0);

    jac.set(P31, Co55, 0.0);

    jac.set(P31, Co56, 0.0);

    jac.set(P31, Co57, 0.0);

    jac.set(P31, Ni56, 0.0);

    jac.set(P31, Ni58, 0.0);


    // S32 row

    jac.set(S32, N, 0.0);

    scratch = screened_rates(k_P31_p_to_S32_reaclib)*Y(P31)*state.rho;
    jac.set(S32, H1, scratch);

    jac.set(S32, H2, 0.0);

    jac.set(S32, H3, 0.0);

    jac.set(S32, He3, 0.0);

    scratch = -screened_rates(k_S32_He4_to_Ar36_approx)*Y(S32)*state.rho
              + screened_rates(k_Si28_He4_to_S32_reaclib)*Y(Si28)*state.rho;
    jac.set(S32, He4, scratch);

    jac.set(S32, C12, 0.0);

    jac.set(S32, N13, 0.0);

    jac.set(S32, N14, 0.0);

    scratch = 1.0*screened_rates(k_O16_O16_to_S32_modified)*Y(O16)*state.rho;
    jac.set(S32, O16, scratch);

    jac.set(S32, F18, 0.0);

    jac.set(S32, Ne20, 0.0);

    jac.set(S32, Ne21, 0.0);

    jac.set(S32, Na22, 0.0);

    jac.set(S32, Na23, 0.0);

    jac.set(S32, Mg24, 0.0);

    jac.set(S32, Al27, 0.0);

    scratch = screened_rates(k_Si28_He4_to_S32_reaclib)*Y(He4)*state.rho;
    jac.set(S32, Si28, scratch);

    scratch = screened_rates(k_P31_p_to_S32_reaclib)*Y(H1)*state.rho;
    jac.set(S32, P31, scratch);

    scratch = -screened_rates(k_S32_He4_to_Ar36_approx)*Y(He4)*state.rho
              - screened_rates(k_S32_to_He4_Si28_reaclib)
              - screened_rates(k_S32_to_p_P31_reaclib);
    jac.set(S32, S32, scratch);

    scratch = screened_rates(k_Ar36_to_S32_He4_approx);
    jac.set(S32, Ar36, scratch);

    jac.set(S32, Ca40, 0.0);

    jac.set(S32, Ti44, 0.0);

    jac.set(S32, Cr48, 0.0);

    jac.set(S32, Mn51, 0.0);

    jac.set(S32, Fe52, 0.0);

    jac.set(S32, Fe54, 0.0);

    jac.set(S32, Fe56, 0.0);

    jac.set(S32, Co55, 0.0);

    jac.set(S32, Co56, 0.0);

    jac.set(S32, Co57, 0.0);

    jac.set(S32, Ni56, 0.0);

    jac.set(S32, Ni58, 0.0);


    // Ar36 row

    jac.set(Ar36, N, 0.0);

    jac.set(Ar36, H1, 0.0);

    jac.set(Ar36, H2, 0.0);

    jac.set(Ar36, H3, 0.0);

    jac.set(Ar36, He3, 0.0);

    scratch = -screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(Ar36)*state.rho
              + screened_rates(k_S32_He4_to_Ar36_approx)*Y(S32)*state.rho;
    jac.set(Ar36, He4, scratch);

    jac.set(Ar36, C12, 0.0);

    jac.set(Ar36, N13, 0.0);

    jac.set(Ar36, N14, 0.0);

    jac.set(Ar36, O16, 0.0);

    jac.set(Ar36, F18, 0.0);

    jac.set(Ar36, Ne20, 0.0);

    jac.set(Ar36, Ne21, 0.0);

    jac.set(Ar36, Na22, 0.0);

    jac.set(Ar36, Na23, 0.0);

    jac.set(Ar36, Mg24, 0.0);

    jac.set(Ar36, Al27, 0.0);

    jac.set(Ar36, Si28, 0.0);

    jac.set(Ar36, P31, 0.0);

    scratch = screened_rates(k_S32_He4_to_Ar36_approx)*Y(He4)*state.rho;
    jac.set(Ar36, S32, scratch);

    scratch = -screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(He4)*state.rho
              - screened_rates(k_Ar36_to_S32_He4_approx);
    jac.set(Ar36, Ar36, scratch);

    scratch = screened_rates(k_Ca40_to_Ar36_He4_approx);
    jac.set(Ar36, Ca40, scratch);

    jac.set(Ar36, Ti44, 0.0);

    jac.set(Ar36, Cr48, 0.0);

    jac.set(Ar36, Mn51, 0.0);

    jac.set(Ar36, Fe52, 0.0);

    jac.set(Ar36, Fe54, 0.0);

    jac.set(Ar36, Fe56, 0.0);

    jac.set(Ar36, Co55, 0.0);

    jac.set(Ar36, Co56, 0.0);

    jac.set(Ar36, Co57, 0.0);

    jac.set(Ar36, Ni56, 0.0);

    jac.set(Ar36, Ni58, 0.0);


    // Ca40 row

    jac.set(Ca40, N, 0.0);

    jac.set(Ca40, H1, 0.0);

    jac.set(Ca40, H2, 0.0);

    jac.set(Ca40, H3, 0.0);

    jac.set(Ca40, He3, 0.0);

    scratch = screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(Ar36)*state.rho
              - screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(Ca40)*state.rho;
    jac.set(Ca40, He4, scratch);

    jac.set(Ca40, C12, 0.0);

    jac.set(Ca40, N13, 0.0);

    jac.set(Ca40, N14, 0.0);

    jac.set(Ca40, O16, 0.0);

    jac.set(Ca40, F18, 0.0);

    jac.set(Ca40, Ne20, 0.0);

    jac.set(Ca40, Ne21, 0.0);

    jac.set(Ca40, Na22, 0.0);

    jac.set(Ca40, Na23, 0.0);

    jac.set(Ca40, Mg24, 0.0);

    jac.set(Ca40, Al27, 0.0);

    jac.set(Ca40, Si28, 0.0);

    jac.set(Ca40, P31, 0.0);

    jac.set(Ca40, S32, 0.0);

    scratch = screened_rates(k_Ar36_He4_to_Ca40_approx)*Y(He4)*state.rho;
    jac.set(Ca40, Ar36, scratch);

    scratch = -screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(He4)*state.rho
              - screened_rates(k_Ca40_to_Ar36_He4_approx);
    jac.set(Ca40, Ca40, scratch);

    scratch = screened_rates(k_Ti44_to_Ca40_He4_approx);
    jac.set(Ca40, Ti44, scratch);

    jac.set(Ca40, Cr48, 0.0);

    jac.set(Ca40, Mn51, 0.0);

    jac.set(Ca40, Fe52, 0.0);

    jac.set(Ca40, Fe54, 0.0);

    jac.set(Ca40, Fe56, 0.0);

    jac.set(Ca40, Co55, 0.0);

    jac.set(Ca40, Co56, 0.0);

    jac.set(Ca40, Co57, 0.0);

    jac.set(Ca40, Ni56, 0.0);

    jac.set(Ca40, Ni58, 0.0);


    // Ti44 row

    jac.set(Ti44, N, 0.0);

    jac.set(Ti44, H1, 0.0);

    jac.set(Ti44, H2, 0.0);

    jac.set(Ti44, H3, 0.0);

    jac.set(Ti44, He3, 0.0);

    scratch = screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(Ca40)*state.rho
              - screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(Ti44)*state.rho;
    jac.set(Ti44, He4, scratch);

    jac.set(Ti44, C12, 0.0);

    jac.set(Ti44, N13, 0.0);

    jac.set(Ti44, N14, 0.0);

    jac.set(Ti44, O16, 0.0);

    jac.set(Ti44, F18, 0.0);

    jac.set(Ti44, Ne20, 0.0);

    jac.set(Ti44, Ne21, 0.0);

    jac.set(Ti44, Na22, 0.0);

    jac.set(Ti44, Na23, 0.0);

    jac.set(Ti44, Mg24, 0.0);

    jac.set(Ti44, Al27, 0.0);

    jac.set(Ti44, Si28, 0.0);

    jac.set(Ti44, P31, 0.0);

    jac.set(Ti44, S32, 0.0);

    jac.set(Ti44, Ar36, 0.0);

    scratch = screened_rates(k_Ca40_He4_to_Ti44_approx)*Y(He4)*state.rho;
    jac.set(Ti44, Ca40, scratch);

    scratch = -screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(He4)*state.rho
              - screened_rates(k_Ti44_to_Ca40_He4_approx);
    jac.set(Ti44, Ti44, scratch);

    scratch = screened_rates(k_Cr48_to_Ti44_He4_approx);
    jac.set(Ti44, Cr48, scratch);

    jac.set(Ti44, Mn51, 0.0);

    jac.set(Ti44, Fe52, 0.0);

    jac.set(Ti44, Fe54, 0.0);

    jac.set(Ti44, Fe56, 0.0);

    jac.set(Ti44, Co55, 0.0);

    jac.set(Ti44, Co56, 0.0);

    jac.set(Ti44, Co57, 0.0);

    jac.set(Ti44, Ni56, 0.0);

    jac.set(Ti44, Ni58, 0.0);


    // Cr48 row

    jac.set(Cr48, N, 0.0);

    scratch = screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*state.rho;
    jac.set(Cr48, H1, scratch);

    jac.set(Cr48, H2, 0.0);

    jac.set(Cr48, H3, 0.0);

    jac.set(Cr48, He3, 0.0);

    scratch = -screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(Cr48)*state.rho
              - screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*state.rho
              + screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(Ti44)*state.rho;
    jac.set(Cr48, He4, scratch);

    jac.set(Cr48, C12, 0.0);

    jac.set(Cr48, N13, 0.0);

    jac.set(Cr48, N14, 0.0);

    jac.set(Cr48, O16, 0.0);

    jac.set(Cr48, F18, 0.0);

    jac.set(Cr48, Ne20, 0.0);

    jac.set(Cr48, Ne21, 0.0);

    jac.set(Cr48, Na22, 0.0);

    jac.set(Cr48, Na23, 0.0);

    jac.set(Cr48, Mg24, 0.0);

    jac.set(Cr48, Al27, 0.0);

    jac.set(Cr48, Si28, 0.0);

    jac.set(Cr48, P31, 0.0);

    jac.set(Cr48, S32, 0.0);

    jac.set(Cr48, Ar36, 0.0);

    jac.set(Cr48, Ca40, 0.0);

    scratch = screened_rates(k_Ti44_He4_to_Cr48_approx)*Y(He4)*state.rho;
    jac.set(Cr48, Ti44, scratch);

    scratch = -screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Cr48_to_Ti44_He4_approx);
    jac.set(Cr48, Cr48, scratch);

    scratch = screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(H1)*state.rho;
    jac.set(Cr48, Mn51, scratch);

    scratch = screened_rates(k_Fe52_to_He4_Cr48_reaclib);
    jac.set(Cr48, Fe52, scratch);

    jac.set(Cr48, Fe54, 0.0);

    jac.set(Cr48, Fe56, 0.0);

    jac.set(Cr48, Co55, 0.0);

    jac.set(Cr48, Co56, 0.0);

    jac.set(Cr48, Co57, 0.0);

    jac.set(Cr48, Ni56, 0.0);

    jac.set(Cr48, Ni58, 0.0);


    // Mn51 row

    jac.set(Mn51, N, 0.0);

    scratch = screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*state.rho
              - screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(Mn51)*state.rho
              - screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(Mn51)*state.rho;
    jac.set(Mn51, H1, scratch);

    jac.set(Mn51, H2, 0.0);

    jac.set(Mn51, H3, 0.0);

    jac.set(Mn51, He3, 0.0);

    scratch = screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(Cr48)*state.rho
              - screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(Mn51)*state.rho
              - screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(Mn51)*state.rho;
    jac.set(Mn51, He4, scratch);

    jac.set(Mn51, C12, 0.0);

    jac.set(Mn51, N13, 0.0);

    jac.set(Mn51, N14, 0.0);

    jac.set(Mn51, O16, 0.0);

    jac.set(Mn51, F18, 0.0);

    jac.set(Mn51, Ne20, 0.0);

    jac.set(Mn51, Ne21, 0.0);

    jac.set(Mn51, Na22, 0.0);

    jac.set(Mn51, Na23, 0.0);

    jac.set(Mn51, Mg24, 0.0);

    jac.set(Mn51, Al27, 0.0);

    jac.set(Mn51, Si28, 0.0);

    jac.set(Mn51, P31, 0.0);

    jac.set(Mn51, S32, 0.0);

    jac.set(Mn51, Ar36, 0.0);

    jac.set(Mn51, Ca40, 0.0);

    jac.set(Mn51, Ti44, 0.0);

    scratch = screened_rates(k_Cr48_He4_to_p_Mn51_reaclib)*Y(He4)*state.rho;
    jac.set(Mn51, Cr48, scratch);

    scratch = -screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Mn51_p_to_He4_Cr48_reaclib)*Y(H1)*state.rho;
    jac.set(Mn51, Mn51, scratch);

    scratch = screened_rates(k_Fe52_to_p_Mn51_reaclib);
    jac.set(Mn51, Fe52, scratch);

    scratch = screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(H1)*state.rho;
    jac.set(Mn51, Fe54, scratch);

    jac.set(Mn51, Fe56, 0.0);

    scratch = screened_rates(k_Co55_to_He4_Mn51_reaclib);
    jac.set(Mn51, Co55, scratch);

    jac.set(Mn51, Co56, 0.0);

    jac.set(Mn51, Co57, 0.0);

    jac.set(Mn51, Ni56, 0.0);

    jac.set(Mn51, Ni58, 0.0);


    // Fe52 row

    scratch = -1.0*screened_rates(k_Fe52_n_n_to_Fe54_approx)*Y(Fe52)*Y(N)*std::pow(state.rho, 2)
              - 0.5*Y(Fe52)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Fe52_n_n_to_Fe54_approx_dYN
              + Y(Fe54)*rate_eval.drate_Fe54_to_Fe52_n_n_approx_dYN;
    jac.set(Fe52, N, scratch);

    scratch = screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*state.rho
              + screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(Mn51)*state.rho;
    jac.set(Fe52, H1, scratch);

    jac.set(Fe52, H2, 0.0);

    jac.set(Fe52, H3, 0.0);

    jac.set(Fe52, He3, 0.0);

    scratch = screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(Cr48)*state.rho
              - screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(Fe52)*state.rho
              - screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*state.rho;
    jac.set(Fe52, He4, scratch);

    jac.set(Fe52, C12, 0.0);

    jac.set(Fe52, N13, 0.0);

    jac.set(Fe52, N14, 0.0);

    jac.set(Fe52, O16, 0.0);

    jac.set(Fe52, F18, 0.0);

    jac.set(Fe52, Ne20, 0.0);

    jac.set(Fe52, Ne21, 0.0);

    jac.set(Fe52, Na22, 0.0);

    jac.set(Fe52, Na23, 0.0);

    jac.set(Fe52, Mg24, 0.0);

    jac.set(Fe52, Al27, 0.0);

    jac.set(Fe52, Si28, 0.0);

    jac.set(Fe52, P31, 0.0);

    jac.set(Fe52, S32, 0.0);

    jac.set(Fe52, Ar36, 0.0);

    jac.set(Fe52, Ca40, 0.0);

    jac.set(Fe52, Ti44, 0.0);

    scratch = screened_rates(k_Cr48_He4_to_Fe52_reaclib)*Y(He4)*state.rho;
    jac.set(Fe52, Cr48, scratch);

    scratch = screened_rates(k_Mn51_p_to_Fe52_reaclib)*Y(H1)*state.rho;
    jac.set(Fe52, Mn51, scratch);

    scratch = -screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(He4)*state.rho
              - 0.5*screened_rates(k_Fe52_n_n_to_Fe54_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              - screened_rates(k_Fe52_to_He4_Cr48_reaclib)
              - screened_rates(k_Fe52_to_p_Mn51_reaclib);
    jac.set(Fe52, Fe52, scratch);

    scratch = screened_rates(k_Fe54_to_Fe52_n_n_approx);
    jac.set(Fe52, Fe54, scratch);

    jac.set(Fe52, Fe56, 0.0);

    scratch = screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(H1)*state.rho;
    jac.set(Fe52, Co55, scratch);

    jac.set(Fe52, Co56, 0.0);

    jac.set(Fe52, Co57, 0.0);

    scratch = screened_rates(k_Ni56_to_He4_Fe52_reaclib);
    jac.set(Fe52, Ni56, scratch);

    jac.set(Fe52, Ni58, 0.0);


    // Fe54 row

    scratch = 1.0*screened_rates(k_Fe52_n_n_to_Fe54_approx)*Y(Fe52)*Y(N)*std::pow(state.rho, 2)
              - 1.0*screened_rates(k_Fe54_n_n_to_Fe56_approx)*Y(Fe54)*Y(N)*std::pow(state.rho, 2)
              + 0.5*Y(Fe52)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Fe52_n_n_to_Fe54_approx_dYN
              - 0.5*Y(Fe54)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Fe54_n_n_to_Fe56_approx_dYN
              - Y(Fe54)*rate_eval.drate_Fe54_to_Fe52_n_n_approx_dYN
              + Y(Fe56)*rate_eval.drate_Fe56_to_Fe54_n_n_approx_dYN;
    jac.set(Fe54, N, scratch);

    scratch = screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*state.rho
              - screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(Fe54)*state.rho
              - screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(Fe54)*state.rho;
    jac.set(Fe54, H1, scratch);

    jac.set(Fe54, H2, 0.0);

    jac.set(Fe54, H3, 0.0);

    jac.set(Fe54, He3, 0.0);

    scratch = -screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(Fe54)*state.rho
              - screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*state.rho
              + screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(Mn51)*state.rho;
    jac.set(Fe54, He4, scratch);

    jac.set(Fe54, C12, 0.0);

    jac.set(Fe54, N13, 0.0);

    jac.set(Fe54, N14, 0.0);

    jac.set(Fe54, O16, 0.0);

    jac.set(Fe54, F18, 0.0);

    jac.set(Fe54, Ne20, 0.0);

    jac.set(Fe54, Ne21, 0.0);

    jac.set(Fe54, Na22, 0.0);

    jac.set(Fe54, Na23, 0.0);

    jac.set(Fe54, Mg24, 0.0);

    jac.set(Fe54, Al27, 0.0);

    jac.set(Fe54, Si28, 0.0);

    jac.set(Fe54, P31, 0.0);

    jac.set(Fe54, S32, 0.0);

    jac.set(Fe54, Ar36, 0.0);

    jac.set(Fe54, Ca40, 0.0);

    jac.set(Fe54, Ti44, 0.0);

    jac.set(Fe54, Cr48, 0.0);

    scratch = screened_rates(k_Mn51_He4_to_p_Fe54_reaclib)*Y(He4)*state.rho;
    jac.set(Fe54, Mn51, scratch);

    scratch = 0.5*screened_rates(k_Fe52_n_n_to_Fe54_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2);
    jac.set(Fe54, Fe52, scratch);

    scratch = -screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(He4)*state.rho
              - 0.5*screened_rates(k_Fe54_n_n_to_Fe56_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              - screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Fe54_p_to_He4_Mn51_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Fe54_to_Fe52_n_n_approx);
    jac.set(Fe54, Fe54, scratch);

    scratch = screened_rates(k_Fe56_to_Fe54_n_n_approx);
    jac.set(Fe54, Fe56, scratch);

    scratch = screened_rates(k_Co55_to_p_Fe54_reaclib);
    jac.set(Fe54, Co55, scratch);

    jac.set(Fe54, Co56, 0.0);

    scratch = screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(H1)*state.rho;
    jac.set(Fe54, Co57, scratch);

    jac.set(Fe54, Ni56, 0.0);

    scratch = screened_rates(k_Ni58_to_He4_Fe54_reaclib);
    jac.set(Fe54, Ni58, scratch);


    // Fe56 row

    scratch = screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*state.rho
              + 1.0*screened_rates(k_Fe54_n_n_to_Fe56_approx)*Y(Fe54)*Y(N)*std::pow(state.rho, 2)
              + 0.5*Y(Fe54)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Fe54_n_n_to_Fe56_approx_dYN
              - Y(Fe56)*rate_eval.drate_Fe56_to_Fe54_n_n_approx_dYN;
    jac.set(Fe56, N, scratch);

    scratch = -screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(Fe56)*state.rho
              - screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*state.rho;
    jac.set(Fe56, H1, scratch);

    jac.set(Fe56, H2, 0.0);

    jac.set(Fe56, H3, 0.0);

    jac.set(Fe56, He3, 0.0);

    jac.set(Fe56, He4, 0.0);

    jac.set(Fe56, C12, 0.0);

    jac.set(Fe56, N13, 0.0);

    jac.set(Fe56, N14, 0.0);

    jac.set(Fe56, O16, 0.0);

    jac.set(Fe56, F18, 0.0);

    jac.set(Fe56, Ne20, 0.0);

    jac.set(Fe56, Ne21, 0.0);

    jac.set(Fe56, Na22, 0.0);

    jac.set(Fe56, Na23, 0.0);

    jac.set(Fe56, Mg24, 0.0);

    jac.set(Fe56, Al27, 0.0);

    jac.set(Fe56, Si28, 0.0);

    jac.set(Fe56, P31, 0.0);

    jac.set(Fe56, S32, 0.0);

    jac.set(Fe56, Ar36, 0.0);

    jac.set(Fe56, Ca40, 0.0);

    jac.set(Fe56, Ti44, 0.0);

    jac.set(Fe56, Cr48, 0.0);

    jac.set(Fe56, Mn51, 0.0);

    jac.set(Fe56, Fe52, 0.0);

    scratch = 0.5*screened_rates(k_Fe54_n_n_to_Fe56_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2);
    jac.set(Fe56, Fe54, scratch);

    scratch = -screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Fe56_to_Co56_beta_neg_weaktab)
              - screened_rates(k_Fe56_to_Fe54_n_n_approx);
    jac.set(Fe56, Fe56, scratch);

    jac.set(Fe56, Co55, 0.0);

    scratch = screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(N)*state.rho
              + screened_rates(k_Co56_to_Fe56_electron_capture_weaktab);
    jac.set(Fe56, Co56, scratch);

    scratch = screened_rates(k_Co57_to_p_Fe56_reaclib);
    jac.set(Fe56, Co57, scratch);

    jac.set(Fe56, Ni56, 0.0);

    jac.set(Fe56, Ni58, 0.0);


    // Co55 row

    scratch = -screened_rates(k_Co55_n_to_Co56_reaclib)*Y(Co55)*state.rho;
    jac.set(Co55, N, scratch);

    scratch = -screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(Co55)*state.rho
              - screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(Co55)*state.rho
              + screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(Fe54)*state.rho
              + screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*state.rho;
    jac.set(Co55, H1, scratch);

    jac.set(Co55, H2, 0.0);

    jac.set(Co55, H3, 0.0);

    jac.set(Co55, He3, 0.0);

    scratch = -screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*state.rho
              + screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(Fe52)*state.rho
              + screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(Mn51)*state.rho;
    jac.set(Co55, He4, scratch);

    jac.set(Co55, C12, 0.0);

    jac.set(Co55, N13, 0.0);

    jac.set(Co55, N14, 0.0);

    jac.set(Co55, O16, 0.0);

    jac.set(Co55, F18, 0.0);

    jac.set(Co55, Ne20, 0.0);

    jac.set(Co55, Ne21, 0.0);

    jac.set(Co55, Na22, 0.0);

    jac.set(Co55, Na23, 0.0);

    jac.set(Co55, Mg24, 0.0);

    jac.set(Co55, Al27, 0.0);

    jac.set(Co55, Si28, 0.0);

    jac.set(Co55, P31, 0.0);

    jac.set(Co55, S32, 0.0);

    jac.set(Co55, Ar36, 0.0);

    jac.set(Co55, Ca40, 0.0);

    jac.set(Co55, Ti44, 0.0);

    jac.set(Co55, Cr48, 0.0);

    scratch = screened_rates(k_Mn51_He4_to_Co55_reaclib)*Y(He4)*state.rho;
    jac.set(Co55, Mn51, scratch);

    scratch = screened_rates(k_Fe52_He4_to_p_Co55_reaclib)*Y(He4)*state.rho;
    jac.set(Co55, Fe52, scratch);

    scratch = screened_rates(k_Fe54_p_to_Co55_reaclib)*Y(H1)*state.rho;
    jac.set(Co55, Fe54, scratch);

    jac.set(Co55, Fe56, 0.0);

    scratch = -screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Co55_n_to_Co56_reaclib)*Y(N)*state.rho
              - screened_rates(k_Co55_p_to_He4_Fe52_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Co55_to_He4_Mn51_reaclib)
              - screened_rates(k_Co55_to_p_Fe54_reaclib);
    jac.set(Co55, Co55, scratch);

    scratch = screened_rates(k_Co56_to_n_Co55_reaclib);
    jac.set(Co55, Co56, scratch);

    jac.set(Co55, Co57, 0.0);

    scratch = screened_rates(k_Ni56_to_p_Co55_reaclib);
    jac.set(Co55, Ni56, scratch);

    scratch = screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(H1)*state.rho;
    jac.set(Co55, Ni58, scratch);


    // Co56 row

    scratch = screened_rates(k_Co55_n_to_Co56_reaclib)*Y(Co55)*state.rho
              - screened_rates(k_Co56_n_to_Co57_reaclib)*Y(Co56)*state.rho
              - screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(Co56)*state.rho
              + screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*state.rho;
    jac.set(Co56, N, scratch);

    scratch = -screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*state.rho
              + screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(Fe56)*state.rho;
    jac.set(Co56, H1, scratch);

    jac.set(Co56, H2, 0.0);

    jac.set(Co56, H3, 0.0);

    jac.set(Co56, He3, 0.0);

    jac.set(Co56, He4, 0.0);

    jac.set(Co56, C12, 0.0);

    jac.set(Co56, N13, 0.0);

    jac.set(Co56, N14, 0.0);

    jac.set(Co56, O16, 0.0);

    jac.set(Co56, F18, 0.0);

    jac.set(Co56, Ne20, 0.0);

    jac.set(Co56, Ne21, 0.0);

    jac.set(Co56, Na22, 0.0);

    jac.set(Co56, Na23, 0.0);

    jac.set(Co56, Mg24, 0.0);

    jac.set(Co56, Al27, 0.0);

    jac.set(Co56, Si28, 0.0);

    jac.set(Co56, P31, 0.0);

    jac.set(Co56, S32, 0.0);

    jac.set(Co56, Ar36, 0.0);

    jac.set(Co56, Ca40, 0.0);

    jac.set(Co56, Ti44, 0.0);

    jac.set(Co56, Cr48, 0.0);

    jac.set(Co56, Mn51, 0.0);

    jac.set(Co56, Fe52, 0.0);

    jac.set(Co56, Fe54, 0.0);

    scratch = screened_rates(k_Fe56_p_to_n_Co56_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Fe56_to_Co56_beta_neg_weaktab);
    jac.set(Co56, Fe56, scratch);

    scratch = screened_rates(k_Co55_n_to_Co56_reaclib)*Y(N)*state.rho;
    jac.set(Co56, Co55, scratch);

    scratch = -screened_rates(k_Co56_n_to_Co57_reaclib)*Y(N)*state.rho
              - screened_rates(k_Co56_n_to_p_Fe56_reaclib)*Y(N)*state.rho
              - screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Co56_to_Fe56_electron_capture_weaktab)
              - screened_rates(k_Co56_to_Ni56_beta_neg_weaktab)
              - screened_rates(k_Co56_to_n_Co55_reaclib);
    jac.set(Co56, Co56, scratch);

    scratch = screened_rates(k_Co57_to_n_Co56_reaclib);
    jac.set(Co56, Co57, scratch);

    scratch = screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(N)*state.rho
              + screened_rates(k_Ni56_to_Co56_electron_capture_weaktab);
    jac.set(Co56, Ni56, scratch);

    jac.set(Co56, Ni58, 0.0);


    // Co57 row

    scratch = screened_rates(k_Co56_n_to_Co57_reaclib)*Y(Co56)*state.rho;
    jac.set(Co57, N, scratch);

    scratch = -screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(Co57)*state.rho
              - screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(Co57)*state.rho
              + screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(Fe56)*state.rho;
    jac.set(Co57, H1, scratch);

    jac.set(Co57, H2, 0.0);

    jac.set(Co57, H3, 0.0);

    jac.set(Co57, He3, 0.0);

    scratch = screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(Fe54)*state.rho;
    jac.set(Co57, He4, scratch);

    jac.set(Co57, C12, 0.0);

    jac.set(Co57, N13, 0.0);

    jac.set(Co57, N14, 0.0);

    jac.set(Co57, O16, 0.0);

    jac.set(Co57, F18, 0.0);

    jac.set(Co57, Ne20, 0.0);

    jac.set(Co57, Ne21, 0.0);

    jac.set(Co57, Na22, 0.0);

    jac.set(Co57, Na23, 0.0);

    jac.set(Co57, Mg24, 0.0);

    jac.set(Co57, Al27, 0.0);

    jac.set(Co57, Si28, 0.0);

    jac.set(Co57, P31, 0.0);

    jac.set(Co57, S32, 0.0);

    jac.set(Co57, Ar36, 0.0);

    jac.set(Co57, Ca40, 0.0);

    jac.set(Co57, Ti44, 0.0);

    jac.set(Co57, Cr48, 0.0);

    jac.set(Co57, Mn51, 0.0);

    jac.set(Co57, Fe52, 0.0);

    scratch = screened_rates(k_Fe54_He4_to_p_Co57_reaclib)*Y(He4)*state.rho;
    jac.set(Co57, Fe54, scratch);

    scratch = screened_rates(k_Fe56_p_to_Co57_reaclib)*Y(H1)*state.rho;
    jac.set(Co57, Fe56, scratch);

    jac.set(Co57, Co55, 0.0);

    scratch = screened_rates(k_Co56_n_to_Co57_reaclib)*Y(N)*state.rho;
    jac.set(Co57, Co56, scratch);

    scratch = -screened_rates(k_Co57_p_to_He4_Fe54_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Co57_to_n_Co56_reaclib)
              - screened_rates(k_Co57_to_p_Fe56_reaclib);
    jac.set(Co57, Co57, scratch);

    jac.set(Co57, Ni56, 0.0);

    scratch = screened_rates(k_Ni58_to_p_Co57_reaclib);
    jac.set(Co57, Ni58, scratch);


    // Ni56 row

    scratch = -1.0*screened_rates(k_Ni56_n_n_to_Ni58_approx)*Y(Ni56)*Y(N)*std::pow(state.rho, 2)
              - screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(Ni56)*state.rho
              - 0.5*Y(Ni56)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Ni56_n_n_to_Ni58_approx_dYN
              + Y(Ni58)*rate_eval.drate_Ni58_to_Ni56_n_n_approx_dYN;
    jac.set(Ni56, N, scratch);

    scratch = screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(Co55)*state.rho
              + screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(Co56)*state.rho;
    jac.set(Ni56, H1, scratch);

    jac.set(Ni56, H2, 0.0);

    jac.set(Ni56, H3, 0.0);

    jac.set(Ni56, He3, 0.0);

    scratch = screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(Fe52)*state.rho;
    jac.set(Ni56, He4, scratch);

    jac.set(Ni56, C12, 0.0);

    jac.set(Ni56, N13, 0.0);

    jac.set(Ni56, N14, 0.0);

    jac.set(Ni56, O16, 0.0);

    jac.set(Ni56, F18, 0.0);

    jac.set(Ni56, Ne20, 0.0);

    jac.set(Ni56, Ne21, 0.0);

    jac.set(Ni56, Na22, 0.0);

    jac.set(Ni56, Na23, 0.0);

    jac.set(Ni56, Mg24, 0.0);

    jac.set(Ni56, Al27, 0.0);

    jac.set(Ni56, Si28, 0.0);

    jac.set(Ni56, P31, 0.0);

    jac.set(Ni56, S32, 0.0);

    jac.set(Ni56, Ar36, 0.0);

    jac.set(Ni56, Ca40, 0.0);

    jac.set(Ni56, Ti44, 0.0);

    jac.set(Ni56, Cr48, 0.0);

    jac.set(Ni56, Mn51, 0.0);

    scratch = screened_rates(k_Fe52_He4_to_Ni56_reaclib)*Y(He4)*state.rho;
    jac.set(Ni56, Fe52, scratch);

    jac.set(Ni56, Fe54, 0.0);

    jac.set(Ni56, Fe56, 0.0);

    scratch = screened_rates(k_Co55_p_to_Ni56_reaclib)*Y(H1)*state.rho;
    jac.set(Ni56, Co55, scratch);

    scratch = screened_rates(k_Co56_p_to_n_Ni56_reaclib)*Y(H1)*state.rho
              + screened_rates(k_Co56_to_Ni56_beta_neg_weaktab);
    jac.set(Ni56, Co56, scratch);

    jac.set(Ni56, Co57, 0.0);

    scratch = -0.5*screened_rates(k_Ni56_n_n_to_Ni58_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2)
              - screened_rates(k_Ni56_n_to_p_Co56_reaclib)*Y(N)*state.rho
              - screened_rates(k_Ni56_to_Co56_electron_capture_weaktab)
              - screened_rates(k_Ni56_to_He4_Fe52_reaclib)
              - screened_rates(k_Ni56_to_p_Co55_reaclib);
    jac.set(Ni56, Ni56, scratch);

    scratch = screened_rates(k_Ni58_to_Ni56_n_n_approx);
    jac.set(Ni56, Ni58, scratch);


    // Ni58 row

    scratch = 1.0*screened_rates(k_Ni56_n_n_to_Ni58_approx)*Y(Ni56)*Y(N)*std::pow(state.rho, 2)
              + 0.5*Y(Ni56)*std::pow(Y(N), 2)*std::pow(state.rho, 2)*rate_eval.drate_Ni56_n_n_to_Ni58_approx_dYN
              - Y(Ni58)*rate_eval.drate_Ni58_to_Ni56_n_n_approx_dYN;
    jac.set(Ni58, N, scratch);

    scratch = screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(Co57)*state.rho
              - screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(Ni58)*state.rho;
    jac.set(Ni58, H1, scratch);

    jac.set(Ni58, H2, 0.0);

    jac.set(Ni58, H3, 0.0);

    jac.set(Ni58, He3, 0.0);

    scratch = screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(Co55)*state.rho
              + screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(Fe54)*state.rho;
    jac.set(Ni58, He4, scratch);

    jac.set(Ni58, C12, 0.0);

    jac.set(Ni58, N13, 0.0);

    jac.set(Ni58, N14, 0.0);

    jac.set(Ni58, O16, 0.0);

    jac.set(Ni58, F18, 0.0);

    jac.set(Ni58, Ne20, 0.0);

    jac.set(Ni58, Ne21, 0.0);

    jac.set(Ni58, Na22, 0.0);

    jac.set(Ni58, Na23, 0.0);

    jac.set(Ni58, Mg24, 0.0);

    jac.set(Ni58, Al27, 0.0);

    jac.set(Ni58, Si28, 0.0);

    jac.set(Ni58, P31, 0.0);

    jac.set(Ni58, S32, 0.0);

    jac.set(Ni58, Ar36, 0.0);

    jac.set(Ni58, Ca40, 0.0);

    jac.set(Ni58, Ti44, 0.0);

    jac.set(Ni58, Cr48, 0.0);

    jac.set(Ni58, Mn51, 0.0);

    jac.set(Ni58, Fe52, 0.0);

    scratch = screened_rates(k_Fe54_He4_to_Ni58_reaclib)*Y(He4)*state.rho;
    jac.set(Ni58, Fe54, scratch);

    jac.set(Ni58, Fe56, 0.0);

    scratch = screened_rates(k_Co55_He4_to_p_Ni58_reaclib)*Y(He4)*state.rho;
    jac.set(Ni58, Co55, scratch);

    jac.set(Ni58, Co56, 0.0);

    scratch = screened_rates(k_Co57_p_to_Ni58_reaclib)*Y(H1)*state.rho;
    jac.set(Ni58, Co57, scratch);

    scratch = 0.5*screened_rates(k_Ni56_n_n_to_Ni58_approx)*std::pow(Y(N), 2)*std::pow(state.rho, 2);
    jac.set(Ni58, Ni56, scratch);

    scratch = -screened_rates(k_Ni58_p_to_He4_Co55_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Ni58_to_He4_Fe54_reaclib)
              - screened_rates(k_Ni58_to_Ni56_n_n_approx)
              - screened_rates(k_Ni58_to_p_Co57_reaclib);
    jac.set(Ni58, Ni58, scratch);



    // add ∂λ_weak / ∂Y_e terms now
    // this uses ∂Y_e/∂Y_i = Z_i
    for (int irow = 1; irow <= NumSpec; ++irow) {
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            jac.set(irow, jcol, jac.get(irow, jcol) + rate_eval.dweak_ydot_dYe(irow) * zion[jcol-1]);
        }
    }

}



template<class MatrixType>
inline
void actual_jac(burn_t& state, MatrixType& jac)
{

    compute_ye(state);

    // Set molar abundances
    Array1D<Real, 1, NumSpec> Y;
    for (int i = 1; i <= NumSpec; ++i) {
        Y(i) = state.xn[i-1] * aion_inv[i-1];
    }


    jac.zero();

    rate_derivs_t rate_eval;

    constexpr int do_T_derivatives = 0;
    evaluate_rates<do_T_derivatives, rate_derivs_t>(state, rate_eval);

    // Species Jacobian elements with respect to other species

    jac_nuc(state, jac, Y, rate_eval);

}

#endif
