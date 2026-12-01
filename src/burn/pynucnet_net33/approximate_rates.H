#ifndef APPROXIMATE_RATES_H
#define APPROXIMATE_RATES_H

#include <amrex_bridge.H>

#include <tfactors.H>
#include <actual_network.H>
#include <rate_type.H>

namespace approximate_rates {

    using namespace Rates;
    using namespace Species;

    template <typename T>
    inline
    void rate_S32_He4_to_Ar36_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_Cl35_p_to_Ar36_reaclib);
        Real r_pa = rate_eval.screened_rates(k_Cl35_p_to_He4_S32_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ag = rate_eval.screened_rates(k_S32_He4_to_Ar36_reaclib);
        Real r_ap = rate_eval.screened_rates(k_S32_He4_to_p_Cl35_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ag = rate_eval.dscreened_rates_dT(k_S32_He4_to_Ar36_reaclib);
            Real drdT_ap = rate_eval.dscreened_rates_dT(k_S32_He4_to_p_Cl35_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_Cl35_p_to_Ar36_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_Cl35_p_to_He4_S32_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_S32_He4_to_Ar36_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_S32_He4_to_Ar36_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ar36_to_S32_He4_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_Cl35_p_to_Ar36_reaclib);
        Real r_pa = rate_eval.screened_rates(k_Cl35_p_to_He4_S32_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ga = rate_eval.screened_rates(k_Ar36_to_He4_S32_reaclib);
        Real r_gp = rate_eval.screened_rates(k_Ar36_to_p_Cl35_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ga = rate_eval.dscreened_rates_dT(k_Ar36_to_He4_S32_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_Cl35_p_to_He4_S32_reaclib);
            Real drdT_gp = rate_eval.dscreened_rates_dT(k_Ar36_to_p_Cl35_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_Cl35_p_to_Ar36_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ar36_to_S32_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ar36_to_S32_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ar36_He4_to_Ca40_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_K39_p_to_Ca40_reaclib);
        Real r_pa = rate_eval.screened_rates(k_K39_p_to_He4_Ar36_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ag = rate_eval.screened_rates(k_Ar36_He4_to_Ca40_reaclib);
        Real r_ap = rate_eval.screened_rates(k_Ar36_He4_to_p_K39_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ag = rate_eval.dscreened_rates_dT(k_Ar36_He4_to_Ca40_reaclib);
            Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ar36_He4_to_p_K39_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_K39_p_to_Ca40_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_K39_p_to_He4_Ar36_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ar36_He4_to_Ca40_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ar36_He4_to_Ca40_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ca40_to_Ar36_He4_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_K39_p_to_Ca40_reaclib);
        Real r_pa = rate_eval.screened_rates(k_K39_p_to_He4_Ar36_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ga = rate_eval.screened_rates(k_Ca40_to_He4_Ar36_reaclib);
        Real r_gp = rate_eval.screened_rates(k_Ca40_to_p_K39_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ga = rate_eval.dscreened_rates_dT(k_Ca40_to_He4_Ar36_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_K39_p_to_He4_Ar36_reaclib);
            Real drdT_gp = rate_eval.dscreened_rates_dT(k_Ca40_to_p_K39_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_K39_p_to_Ca40_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ca40_to_Ar36_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ca40_to_Ar36_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ca40_He4_to_Ti44_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_Sc43_p_to_Ti44_reaclib);
        Real r_pa = rate_eval.screened_rates(k_Sc43_p_to_He4_Ca40_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ag = rate_eval.screened_rates(k_Ca40_He4_to_Ti44_reaclib);
        Real r_ap = rate_eval.screened_rates(k_Ca40_He4_to_p_Sc43_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ag = rate_eval.dscreened_rates_dT(k_Ca40_He4_to_Ti44_reaclib);
            Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ca40_He4_to_p_Sc43_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_Sc43_p_to_Ti44_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_Sc43_p_to_He4_Ca40_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ca40_He4_to_Ti44_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ca40_He4_to_Ti44_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ti44_to_Ca40_He4_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_Sc43_p_to_Ti44_reaclib);
        Real r_pa = rate_eval.screened_rates(k_Sc43_p_to_He4_Ca40_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ga = rate_eval.screened_rates(k_Ti44_to_He4_Ca40_reaclib);
        Real r_gp = rate_eval.screened_rates(k_Ti44_to_p_Sc43_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ga = rate_eval.dscreened_rates_dT(k_Ti44_to_He4_Ca40_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_Sc43_p_to_He4_Ca40_reaclib);
            Real drdT_gp = rate_eval.dscreened_rates_dT(k_Ti44_to_p_Sc43_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_Sc43_p_to_Ti44_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ti44_to_Ca40_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ti44_to_Ca40_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ti44_He4_to_Cr48_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_V47_p_to_Cr48_reaclib);
        Real r_pa = rate_eval.screened_rates(k_V47_p_to_He4_Ti44_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ag = rate_eval.screened_rates(k_Ti44_He4_to_Cr48_reaclib);
        Real r_ap = rate_eval.screened_rates(k_Ti44_He4_to_p_V47_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ag = rate_eval.dscreened_rates_dT(k_Ti44_He4_to_Cr48_reaclib);
            Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ti44_He4_to_p_V47_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_V47_p_to_Cr48_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_V47_p_to_He4_Ti44_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ti44_He4_to_Cr48_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ti44_He4_to_Cr48_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Cr48_to_Ti44_He4_approx(T& rate_eval) {

        Real rate{}, drate_dT{};
        Real r_pg = rate_eval.screened_rates(k_V47_p_to_Cr48_reaclib);
        Real r_pa = rate_eval.screened_rates(k_V47_p_to_He4_Ti44_reaclib);
        Real r_pY = 0.0_rt;
        Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        Real r_ga = rate_eval.screened_rates(k_Cr48_to_He4_Ti44_reaclib);
        Real r_gp = rate_eval.screened_rates(k_Cr48_to_p_V47_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real drdT_ga = rate_eval.dscreened_rates_dT(k_Cr48_to_He4_Ti44_reaclib);
            Real drdT_pa = rate_eval.dscreened_rates_dT(k_V47_p_to_He4_Ti44_reaclib);
            Real drdT_gp = rate_eval.dscreened_rates_dT(k_Cr48_to_p_V47_reaclib);
            Real drdT_pg = rate_eval.dscreened_rates_dT(k_V47_p_to_Cr48_reaclib);
            Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Cr48_to_Ti44_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Cr48_to_Ti44_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Fe52_n_n_to_Fe54_approx(T& rate_eval, const Real rho, const Array1D<Real, 1, NumSpec>& Y) {

        Real rate{}, drate_dT{};
        Real drate_dYN{};
        Real Yn = Y(N);
        Real r2_ng = rate_eval.screened_rates(k_Fe53_n_to_Fe54_reaclib);
        Real r1_gn = rate_eval.screened_rates(k_Fe53_to_n_Fe52_reaclib);
        Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        Real r1_ng = rate_eval.screened_rates(k_Fe52_n_to_Fe53_reaclib);
        rate = 2.0_rt * r1_ng * r2_ng * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real dr1dT_ng = rate_eval.dscreened_rates_dT(k_Fe52_n_to_Fe53_reaclib);
            Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe53_n_to_Fe54_reaclib);
            Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe53_to_n_Fe52_reaclib);
            drate_dT = 2.0_rt * (dr1dT_ng * r2_ng * dd + r1_ng * dr2dT_ng * dd - r1_ng * r2_ng * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn));
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe52_n_n_to_Fe54_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe52_n_n_to_Fe54_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe52_n_n_to_Fe54_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Fe54_to_Fe52_n_n_approx(T& rate_eval, const Real rho, const Array1D<Real, 1, NumSpec>& Y) {

        Real rate{}, drate_dT{};
        Real drate_dYN{};
        Real Yn = Y(N);
        Real r2_ng = rate_eval.screened_rates(k_Fe53_n_to_Fe54_reaclib);
        Real r1_gn = rate_eval.screened_rates(k_Fe53_to_n_Fe52_reaclib);
        Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        Real r2_gn = rate_eval.screened_rates(k_Fe54_to_n_Fe53_reaclib);
        rate = r1_gn * r2_gn * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe53_to_n_Fe52_reaclib);
            Real dr2dT_gn = rate_eval.dscreened_rates_dT(k_Fe54_to_n_Fe53_reaclib);
            Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe53_n_to_Fe54_reaclib);
            drate_dT = dr1dT_gn * r2_gn * dd + r1_gn * dr2dT_gn * dd - r1_gn * r2_gn * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn);
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe54_to_Fe52_n_n_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe54_to_Fe52_n_n_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe54_to_Fe52_n_n_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Fe54_n_n_to_Fe56_approx(T& rate_eval, const Real rho, const Array1D<Real, 1, NumSpec>& Y) {

        Real rate{}, drate_dT{};
        Real drate_dYN{};
        Real Yn = Y(N);
        Real r2_ng = rate_eval.screened_rates(k_Fe55_n_to_Fe56_reaclib);
        Real r1_gn = rate_eval.screened_rates(k_Fe55_to_n_Fe54_reaclib);
        Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        Real r1_ng = rate_eval.screened_rates(k_Fe54_n_to_Fe55_reaclib);
        rate = 2.0_rt * r1_ng * r2_ng * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real dr1dT_ng = rate_eval.dscreened_rates_dT(k_Fe54_n_to_Fe55_reaclib);
            Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe55_n_to_Fe56_reaclib);
            Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe55_to_n_Fe54_reaclib);
            drate_dT = 2.0_rt * (dr1dT_ng * r2_ng * dd + r1_ng * dr2dT_ng * dd - r1_ng * r2_ng * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn));
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe54_n_n_to_Fe56_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe54_n_n_to_Fe56_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe54_n_n_to_Fe56_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Fe56_to_Fe54_n_n_approx(T& rate_eval, const Real rho, const Array1D<Real, 1, NumSpec>& Y) {

        Real rate{}, drate_dT{};
        Real drate_dYN{};
        Real Yn = Y(N);
        Real r2_ng = rate_eval.screened_rates(k_Fe55_n_to_Fe56_reaclib);
        Real r1_gn = rate_eval.screened_rates(k_Fe55_to_n_Fe54_reaclib);
        Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        Real r2_gn = rate_eval.screened_rates(k_Fe56_to_n_Fe55_reaclib);
        rate = r1_gn * r2_gn * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe55_to_n_Fe54_reaclib);
            Real dr2dT_gn = rate_eval.dscreened_rates_dT(k_Fe56_to_n_Fe55_reaclib);
            Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe55_n_to_Fe56_reaclib);
            drate_dT = dr1dT_gn * r2_gn * dd + r1_gn * dr2dT_gn * dd - r1_gn * r2_gn * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn);
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe56_to_Fe54_n_n_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe56_to_Fe54_n_n_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe56_to_Fe54_n_n_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ni56_n_n_to_Ni58_approx(T& rate_eval, const Real rho, const Array1D<Real, 1, NumSpec>& Y) {

        Real rate{}, drate_dT{};
        Real drate_dYN{};
        Real Yn = Y(N);
        Real r2_ng = rate_eval.screened_rates(k_Ni57_n_to_Ni58_reaclib);
        Real r1_gn = rate_eval.screened_rates(k_Ni57_to_n_Ni56_reaclib);
        Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        Real r1_ng = rate_eval.screened_rates(k_Ni56_n_to_Ni57_reaclib);
        rate = 2.0_rt * r1_ng * r2_ng * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real dr1dT_ng = rate_eval.dscreened_rates_dT(k_Ni56_n_to_Ni57_reaclib);
            Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Ni57_n_to_Ni58_reaclib);
            Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Ni57_to_n_Ni56_reaclib);
            drate_dT = 2.0_rt * (dr1dT_ng * r2_ng * dd + r1_ng * dr2dT_ng * dd - r1_ng * r2_ng * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn));
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Ni56_n_n_to_Ni58_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Ni56_n_n_to_Ni58_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ni56_n_n_to_Ni58_approx) = drate_dT;
        }
    }

    template <typename T>
    inline
    void rate_Ni58_to_Ni56_n_n_approx(T& rate_eval, const Real rho, const Array1D<Real, 1, NumSpec>& Y) {

        Real rate{}, drate_dT{};
        Real drate_dYN{};
        Real Yn = Y(N);
        Real r2_ng = rate_eval.screened_rates(k_Ni57_n_to_Ni58_reaclib);
        Real r1_gn = rate_eval.screened_rates(k_Ni57_to_n_Ni56_reaclib);
        Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        Real r2_gn = rate_eval.screened_rates(k_Ni58_to_n_Ni57_reaclib);
        rate = r1_gn * r2_gn * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Ni57_to_n_Ni56_reaclib);
            Real dr2dT_gn = rate_eval.dscreened_rates_dT(k_Ni58_to_n_Ni57_reaclib);
            Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Ni57_n_to_Ni58_reaclib);
            drate_dT = dr1dT_gn * r2_gn * dd + r1_gn * dr2dT_gn * dd - r1_gn * r2_gn * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn);
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Ni58_to_Ni56_n_n_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Ni58_to_Ni56_n_n_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ni58_to_Ni56_n_n_approx) = drate_dT;
        }
    }


}
#endif
