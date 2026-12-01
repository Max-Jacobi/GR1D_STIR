#ifndef FILL_RATES_H
#define FILL_RATES_H

#include <amrex_bridge.H>

#include <tfactors.H>
#include <actual_network.H>
#include <rate_type.H>

namespace rate_util {

    using namespace Rates;
    using namespace Species;

    template <typename T>
    inline
    void
    fill_rates([[maybe_unused]] const tf_t& tfactors,
               [[maybe_unused]] const Real temp,
               [[maybe_unused]] const Real rho,
               [[maybe_unused]] const Real rhoy,
               [[maybe_unused]] const Array1D<Real, 1, NumSpec>& Y,
               [[maybe_unused]] T& rate_eval)
    {

        [[maybe_unused]] Real rate{};
        [[maybe_unused]] Real drate_dT{};

        [[maybe_unused]] const Real log_temp = std::log10(temp);
        [[maybe_unused]] const Real log_rhoy = std::log10(rhoy);

        rate_eval.enuc_weak = 0.0_rt;

        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            for (int n = 1; n <= NumSpec; ++n) {
                rate_eval.dweak_ydot_dYe(n) = 0.0_rt;
                rate_eval.denuc_weak_dY(n) = 0.0_rt;
            }
            rate_eval.denuc_weak_dT = 0.0_rt;
            rate_eval.denuc_weak_dYe = 0.0_rt;

        }

        // rates are filled in a topologically-sorted order

        {
            // t_to_He3_beta_neg_reaclib
            reaclib_rates::rate_t_to_He3_beta_neg_reaclib(rate_eval, tfactors);
        }

        {
            // He3_to_t_electron_capture_reaclib
            reaclib_rates::rate_He3_to_t_electron_capture_reaclib(rate_eval, tfactors);
        }

        {
            // d_to_n_p_reaclib
            reaclib_rates::rate_d_to_n_p_reaclib(rate_eval, tfactors);
        }

        {
            // t_to_n_d_reaclib
            reaclib_rates::rate_t_to_n_d_reaclib(rate_eval, tfactors);
        }

        {
            // He3_to_p_d_reaclib
            reaclib_rates::rate_He3_to_p_d_reaclib(rate_eval, tfactors);
        }

        {
            // He4_to_n_He3_reaclib
            reaclib_rates::rate_He4_to_n_He3_reaclib(rate_eval, tfactors);
        }

        {
            // He4_to_p_t_reaclib
            reaclib_rates::rate_He4_to_p_t_reaclib(rate_eval, tfactors);
        }

        {
            // He4_to_d_d_reaclib
            reaclib_rates::rate_He4_to_d_d_reaclib(rate_eval, tfactors);
        }

        {
            // N13_to_p_C12_reaclib
            reaclib_rates::rate_N13_to_p_C12_reaclib(rate_eval, tfactors);
        }

        {
            // N14_to_n_N13_reaclib
            reaclib_rates::rate_N14_to_n_N13_reaclib(rate_eval, tfactors);
        }

        {
            // O16_to_He4_C12_reaclib
            reaclib_rates::rate_O16_to_He4_C12_reaclib(rate_eval, tfactors);
        }

        {
            // F18_to_He4_N14_reaclib
            reaclib_rates::rate_F18_to_He4_N14_reaclib(rate_eval, tfactors);
        }

        {
            // Ne20_to_He4_O16_reaclib
            reaclib_rates::rate_Ne20_to_He4_O16_reaclib(rate_eval, tfactors);
        }

        {
            // Ne21_to_n_Ne20_reaclib
            reaclib_rates::rate_Ne21_to_n_Ne20_reaclib(rate_eval, tfactors);
        }

        {
            // Na22_to_p_Ne21_reaclib
            reaclib_rates::rate_Na22_to_p_Ne21_reaclib(rate_eval, tfactors);
        }

        {
            // Na22_to_He4_F18_reaclib
            reaclib_rates::rate_Na22_to_He4_F18_reaclib(rate_eval, tfactors);
        }

        {
            // Na23_to_n_Na22_reaclib
            reaclib_rates::rate_Na23_to_n_Na22_reaclib(rate_eval, tfactors);
        }

        {
            // Mg24_to_p_Na23_reaclib
            reaclib_rates::rate_Mg24_to_p_Na23_reaclib(rate_eval, tfactors);
        }

        {
            // Mg24_to_He4_Ne20_reaclib
            reaclib_rates::rate_Mg24_to_He4_Ne20_reaclib(rate_eval, tfactors);
        }

        {
            // Al27_to_He4_Na23_reaclib
            reaclib_rates::rate_Al27_to_He4_Na23_reaclib(rate_eval, tfactors);
        }

        {
            // Si28_to_p_Al27_reaclib
            reaclib_rates::rate_Si28_to_p_Al27_reaclib(rate_eval, tfactors);
        }

        {
            // Si28_to_He4_Mg24_reaclib
            reaclib_rates::rate_Si28_to_He4_Mg24_reaclib(rate_eval, tfactors);
        }

        {
            // P31_to_He4_Al27_reaclib
            reaclib_rates::rate_P31_to_He4_Al27_reaclib(rate_eval, tfactors);
        }

        {
            // S32_to_p_P31_reaclib
            reaclib_rates::rate_S32_to_p_P31_reaclib(rate_eval, tfactors);
        }

        {
            // S32_to_He4_Si28_reaclib
            reaclib_rates::rate_S32_to_He4_Si28_reaclib(rate_eval, tfactors);
        }

        {
            // Fe52_to_p_Mn51_reaclib
            reaclib_rates::rate_Fe52_to_p_Mn51_reaclib(rate_eval, tfactors);
        }

        {
            // Fe52_to_He4_Cr48_reaclib
            reaclib_rates::rate_Fe52_to_He4_Cr48_reaclib(rate_eval, tfactors);
        }

        {
            // Co55_to_He4_Mn51_reaclib
            reaclib_rates::rate_Co55_to_He4_Mn51_reaclib(rate_eval, tfactors);
        }

        {
            // Ni56_to_p_Co55_reaclib
            reaclib_rates::rate_Ni56_to_p_Co55_reaclib(rate_eval, tfactors);
        }

        {
            // Ni56_to_He4_Fe52_reaclib
            reaclib_rates::rate_Ni56_to_He4_Fe52_reaclib(rate_eval, tfactors);
        }

        {
            // C12_to_3He4_reaclib
            reaclib_rates::rate_C12_to_3He4_reaclib(rate_eval, tfactors);
        }

        {
            // p_n_to_d_reaclib
            reaclib_rates::rate_p_n_to_d_reaclib(rate_eval, tfactors);
        }

        {
            // p_p_to_d_beta_pos_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_p);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_p);
            }
#endif
            reaclib_rates::rate_p_p_to_d_beta_pos_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // p_p_to_d_electron_capture_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_p);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_p);
            }
#endif
            reaclib_rates::rate_p_p_to_d_electron_capture_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // d_n_to_t_reaclib
            reaclib_rates::rate_d_n_to_t_reaclib(rate_eval, tfactors);
        }

        {
            // d_p_to_He3_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_d);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_d);
            }
#endif
            reaclib_rates::rate_d_p_to_He3_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // d_d_to_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_d_d);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_d_d);
            }
#endif
            reaclib_rates::rate_d_d_to_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // t_p_to_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_t);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_t);
            }
#endif
            reaclib_rates::rate_t_p_to_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He3_n_to_He4_reaclib
            reaclib_rates::rate_He3_n_to_He4_reaclib(rate_eval, tfactors);
        }

        {
            // He3_p_to_He4_beta_pos_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_He3);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_He3);
            }
#endif
            reaclib_rates::rate_He3_p_to_He4_beta_pos_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // C12_p_to_N13_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_C12);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_C12);
            }
#endif
            reaclib_rates::rate_C12_p_to_N13_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // C12_He4_to_O16_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_C12);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_C12);
            }
#endif
            reaclib_rates::rate_C12_He4_to_O16_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // N13_n_to_N14_reaclib
            reaclib_rates::rate_N13_n_to_N14_reaclib(rate_eval, tfactors);
        }

        {
            // N14_He4_to_F18_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_N14);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_N14);
            }
#endif
            reaclib_rates::rate_N14_He4_to_F18_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_He4_to_Ne20_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_O16);
            }
#endif
            reaclib_rates::rate_O16_He4_to_Ne20_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // F18_He4_to_Na22_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_F18);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_F18);
            }
#endif
            reaclib_rates::rate_F18_He4_to_Na22_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne20_n_to_Ne21_reaclib
            reaclib_rates::rate_Ne20_n_to_Ne21_reaclib(rate_eval, tfactors);
        }

        {
            // Ne20_He4_to_Mg24_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ne20);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ne20);
            }
#endif
            reaclib_rates::rate_Ne20_He4_to_Mg24_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne21_p_to_Na22_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Ne21);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Ne21);
            }
#endif
            reaclib_rates::rate_Ne21_p_to_Na22_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Na22_n_to_Na23_reaclib
            reaclib_rates::rate_Na22_n_to_Na23_reaclib(rate_eval, tfactors);
        }

        {
            // Na23_p_to_Mg24_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Na23);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Na23);
            }
#endif
            reaclib_rates::rate_Na23_p_to_Mg24_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Na23_He4_to_Al27_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Na23);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Na23);
            }
#endif
            reaclib_rates::rate_Na23_He4_to_Al27_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Mg24_He4_to_Si28_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Mg24);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Mg24);
            }
#endif
            reaclib_rates::rate_Mg24_He4_to_Si28_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Al27_p_to_Si28_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Al27);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Al27);
            }
#endif
            reaclib_rates::rate_Al27_p_to_Si28_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Al27_He4_to_P31_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Al27);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Al27);
            }
#endif
            reaclib_rates::rate_Al27_He4_to_P31_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Si28_He4_to_S32_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Si28);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Si28);
            }
#endif
            reaclib_rates::rate_Si28_He4_to_S32_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // P31_p_to_S32_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_P31);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_P31);
            }
#endif
            reaclib_rates::rate_P31_p_to_S32_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Cr48_He4_to_Fe52_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Cr48);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Cr48);
            }
#endif
            reaclib_rates::rate_Cr48_He4_to_Fe52_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Mn51_p_to_Fe52_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Mn51);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Mn51);
            }
#endif
            reaclib_rates::rate_Mn51_p_to_Fe52_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Mn51_He4_to_Co55_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Mn51);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Mn51);
            }
#endif
            reaclib_rates::rate_Mn51_He4_to_Co55_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Fe52_He4_to_Ni56_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Fe52);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Fe52);
            }
#endif
            reaclib_rates::rate_Fe52_He4_to_Ni56_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Co55_p_to_Ni56_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Co55);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Co55);
            }
#endif
            reaclib_rates::rate_Co55_p_to_Ni56_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // d_d_to_n_He3_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_d_d);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_d_d);
            }
#endif
            reaclib_rates::rate_d_d_to_n_He3_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // d_d_to_p_t_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_d_d);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_d_d);
            }
#endif
            reaclib_rates::rate_d_d_to_p_t_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // t_p_to_n_He3_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_t);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_t);
            }
#endif
            reaclib_rates::rate_t_p_to_n_He3_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // t_p_to_d_d_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_t);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_t);
            }
#endif
            reaclib_rates::rate_t_p_to_d_d_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // t_d_to_n_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_d_t);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_d_t);
            }
#endif
            reaclib_rates::rate_t_d_to_n_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He3_n_to_p_t_reaclib
            reaclib_rates::rate_He3_n_to_p_t_reaclib(rate_eval, tfactors);
        }

        {
            // He3_n_to_d_d_reaclib
            reaclib_rates::rate_He3_n_to_d_d_reaclib(rate_eval, tfactors);
        }

        {
            // He3_d_to_p_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_d_He3);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_d_He3);
            }
#endif
            reaclib_rates::rate_He3_d_to_p_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He3_t_to_d_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_t_He3);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_t_He3);
            }
#endif
            reaclib_rates::rate_He3_t_to_d_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He4_n_to_d_t_reaclib
            reaclib_rates::rate_He4_n_to_d_t_reaclib(rate_eval, tfactors);
        }

        {
            // He4_p_to_d_He3_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_He4);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_He4);
            }
#endif
            reaclib_rates::rate_He4_p_to_d_He3_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // d_He4_to_t_He3_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_d_He4);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_d_He4);
            }
#endif
            reaclib_rates::rate_d_He4_to_t_He3_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // C12_C12_to_p_Na23_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_C12);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_C12);
            }
#endif
            reaclib_rates::rate_C12_C12_to_p_Na23_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // C12_C12_to_He4_Ne20_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_C12);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_C12);
            }
#endif
            reaclib_rates::rate_C12_C12_to_He4_Ne20_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // N13_He4_to_p_O16_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_N13);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_N13);
            }
#endif
            reaclib_rates::rate_N13_He4_to_p_O16_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_p_to_He4_N13_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_O16);
            }
#endif
            reaclib_rates::rate_O16_p_to_He4_N13_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_C12_to_p_Al27_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_O16);
            }
#endif
            reaclib_rates::rate_O16_C12_to_p_Al27_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_C12_to_He4_Mg24_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_O16);
            }
#endif
            reaclib_rates::rate_O16_C12_to_He4_Mg24_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_O16_to_p_P31_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_O16_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_O16_O16);
            }
#endif
            reaclib_rates::rate_O16_O16_to_p_P31_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_O16_to_He4_Si28_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_O16_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_O16_O16);
            }
#endif
            reaclib_rates::rate_O16_O16_to_He4_Si28_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // F18_He4_to_p_Ne21_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_F18);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_F18);
            }
#endif
            reaclib_rates::rate_F18_He4_to_p_Ne21_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne20_He4_to_p_Na23_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ne20);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ne20);
            }
#endif
            reaclib_rates::rate_Ne20_He4_to_p_Na23_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne20_He4_to_C12_C12_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ne20);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ne20);
            }
#endif
            reaclib_rates::rate_Ne20_He4_to_C12_C12_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne20_C12_to_p_P31_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_Ne20);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_Ne20);
            }
#endif
            reaclib_rates::rate_Ne20_C12_to_p_P31_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne20_C12_to_He4_Si28_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_Ne20);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_Ne20);
            }
#endif
            reaclib_rates::rate_Ne20_C12_to_He4_Si28_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne21_p_to_He4_F18_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Ne21);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Ne21);
            }
#endif
            reaclib_rates::rate_Ne21_p_to_He4_F18_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ne21_He4_to_n_Mg24_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ne21);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ne21);
            }
#endif
            reaclib_rates::rate_Ne21_He4_to_n_Mg24_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Na23_p_to_He4_Ne20_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Na23);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Na23);
            }
#endif
            reaclib_rates::rate_Na23_p_to_He4_Ne20_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Na23_p_to_C12_C12_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Na23);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Na23);
            }
#endif
            reaclib_rates::rate_Na23_p_to_C12_C12_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Mg24_n_to_He4_Ne21_reaclib
            reaclib_rates::rate_Mg24_n_to_He4_Ne21_reaclib(rate_eval, tfactors);
        }

        {
            // Mg24_He4_to_p_Al27_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Mg24);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Mg24);
            }
#endif
            reaclib_rates::rate_Mg24_He4_to_p_Al27_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Mg24_He4_to_C12_O16_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Mg24);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Mg24);
            }
#endif
            reaclib_rates::rate_Mg24_He4_to_C12_O16_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Al27_p_to_He4_Mg24_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Al27);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Al27);
            }
#endif
            reaclib_rates::rate_Al27_p_to_He4_Mg24_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Al27_p_to_C12_O16_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Al27);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Al27);
            }
#endif
            reaclib_rates::rate_Al27_p_to_C12_O16_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Si28_He4_to_p_P31_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Si28);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Si28);
            }
#endif
            reaclib_rates::rate_Si28_He4_to_p_P31_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Si28_He4_to_C12_Ne20_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Si28);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Si28);
            }
#endif
            reaclib_rates::rate_Si28_He4_to_C12_Ne20_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Si28_He4_to_O16_O16_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Si28);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Si28);
            }
#endif
            reaclib_rates::rate_Si28_He4_to_O16_O16_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // P31_p_to_He4_Si28_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_P31);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_P31);
            }
#endif
            reaclib_rates::rate_P31_p_to_He4_Si28_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // P31_p_to_C12_Ne20_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_P31);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_P31);
            }
#endif
            reaclib_rates::rate_P31_p_to_C12_Ne20_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // P31_p_to_O16_O16_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_P31);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_P31);
            }
#endif
            reaclib_rates::rate_P31_p_to_O16_O16_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Cr48_He4_to_p_Mn51_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Cr48);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Cr48);
            }
#endif
            reaclib_rates::rate_Cr48_He4_to_p_Mn51_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Mn51_p_to_He4_Cr48_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Mn51);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Mn51);
            }
#endif
            reaclib_rates::rate_Mn51_p_to_He4_Cr48_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Fe52_He4_to_p_Co55_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Fe52);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Fe52);
            }
#endif
            reaclib_rates::rate_Fe52_He4_to_p_Co55_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Co55_p_to_He4_Fe52_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Co55);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Co55);
            }
#endif
            reaclib_rates::rate_Co55_p_to_He4_Fe52_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // d_p_to_n_p_p_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_d);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_d);
            }
#endif
            reaclib_rates::rate_d_p_to_n_p_p_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // t_t_to_n_n_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_t_t);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_t_t);
            }
#endif
            reaclib_rates::rate_t_t_to_n_n_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He3_t_to_n_p_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_t_He3);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_t_He3);
            }
#endif
            reaclib_rates::rate_He3_t_to_n_p_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He3_He3_to_p_p_He4_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He3_He3);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He3_He3);
            }
#endif
            reaclib_rates::rate_He3_He3_to_p_p_He4_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He4_He4_He4_to_C12_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_He4) + rate_eval.log_screen(k_He4_Be8);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_He4) + rate_eval.dlog_screen_dT(k_He4_Be8);
            }
#endif
            reaclib_rates::rate_He4_He4_He4_to_C12_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // p_p_n_to_p_d_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_p);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_p);
            }
#endif
            reaclib_rates::rate_p_p_n_to_p_d_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He4_n_n_to_t_t_reaclib
            reaclib_rates::rate_He4_n_n_to_t_t_reaclib(rate_eval, tfactors);
        }

        {
            // He4_p_n_to_t_He3_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_He4);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_He4);
            }
#endif
            reaclib_rates::rate_He4_p_n_to_t_He3_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // He4_p_p_to_He3_He3_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_p) + rate_eval.log_screen(k_He2_He4);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_p) + rate_eval.dlog_screen_dT(k_He2_He4);
            }
#endif
            reaclib_rates::rate_He4_p_p_to_He3_He3_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // C12_C12_to_n_Mg23_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_C12);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_C12);
            }
#endif
            reaclib_rates::rate_C12_C12_to_n_Mg23_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_O16_to_n_S31_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_O16_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_O16_O16);
            }
#endif
            reaclib_rates::rate_O16_O16_to_n_S31_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_C12_to_n_Si27_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_O16);
            }
#endif
            reaclib_rates::rate_O16_C12_to_n_Si27_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Co55_to_p_Fe54_reaclib
            reaclib_rates::rate_Co55_to_p_Fe54_reaclib(rate_eval, tfactors);
        }

        {
            // Co56_to_n_Co55_reaclib
            reaclib_rates::rate_Co56_to_n_Co55_reaclib(rate_eval, tfactors);
        }

        {
            // Co57_to_n_Co56_reaclib
            reaclib_rates::rate_Co57_to_n_Co56_reaclib(rate_eval, tfactors);
        }

        {
            // Co57_to_p_Fe56_reaclib
            reaclib_rates::rate_Co57_to_p_Fe56_reaclib(rate_eval, tfactors);
        }

        {
            // Ni58_to_p_Co57_reaclib
            reaclib_rates::rate_Ni58_to_p_Co57_reaclib(rate_eval, tfactors);
        }

        {
            // Ni58_to_He4_Fe54_reaclib
            reaclib_rates::rate_Ni58_to_He4_Fe54_reaclib(rate_eval, tfactors);
        }

        {
            // Fe54_p_to_Co55_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Fe54);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Fe54);
            }
#endif
            reaclib_rates::rate_Fe54_p_to_Co55_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Fe54_He4_to_Ni58_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Fe54);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Fe54);
            }
#endif
            reaclib_rates::rate_Fe54_He4_to_Ni58_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Fe56_p_to_Co57_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Fe56);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Fe56);
            }
#endif
            reaclib_rates::rate_Fe56_p_to_Co57_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Co55_n_to_Co56_reaclib
            reaclib_rates::rate_Co55_n_to_Co56_reaclib(rate_eval, tfactors);
        }

        {
            // Co56_n_to_Co57_reaclib
            reaclib_rates::rate_Co56_n_to_Co57_reaclib(rate_eval, tfactors);
        }

        {
            // Co57_p_to_Ni58_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Co57);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Co57);
            }
#endif
            reaclib_rates::rate_Co57_p_to_Ni58_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Mn51_He4_to_p_Fe54_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Mn51);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Mn51);
            }
#endif
            reaclib_rates::rate_Mn51_He4_to_p_Fe54_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Fe54_p_to_He4_Mn51_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Fe54);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Fe54);
            }
#endif
            reaclib_rates::rate_Fe54_p_to_He4_Mn51_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Fe54_He4_to_p_Co57_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Fe54);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Fe54);
            }
#endif
            reaclib_rates::rate_Fe54_He4_to_p_Co57_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Fe56_p_to_n_Co56_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Fe56);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Fe56);
            }
#endif
            reaclib_rates::rate_Fe56_p_to_n_Co56_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Co55_He4_to_p_Ni58_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Co55);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Co55);
            }
#endif
            reaclib_rates::rate_Co55_He4_to_p_Ni58_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Co56_n_to_p_Fe56_reaclib
            reaclib_rates::rate_Co56_n_to_p_Fe56_reaclib(rate_eval, tfactors);
        }

        {
            // Co56_p_to_n_Ni56_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Co56);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Co56);
            }
#endif
            reaclib_rates::rate_Co56_p_to_n_Ni56_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Co57_p_to_He4_Fe54_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Co57);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Co57);
            }
#endif
            reaclib_rates::rate_Co57_p_to_He4_Fe54_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ni56_n_to_p_Co56_reaclib
            reaclib_rates::rate_Ni56_n_to_p_Co56_reaclib(rate_eval, tfactors);
        }

        {
            // Ni58_p_to_He4_Co55_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Ni58);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Ni58);
            }
#endif
            reaclib_rates::rate_Ni58_p_to_He4_Co55_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // S32_He4_to_p_Cl35_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_S32);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_S32);
            }
#endif
            reaclib_rates::rate_S32_He4_to_p_Cl35_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // S32_He4_to_Ar36_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_S32);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_S32);
            }
#endif
            reaclib_rates::rate_S32_He4_to_Ar36_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Cl35_p_to_He4_S32_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Cl35);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Cl35);
            }
#endif
            reaclib_rates::rate_Cl35_p_to_He4_S32_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Cl35_p_to_Ar36_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Cl35);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Cl35);
            }
#endif
            reaclib_rates::rate_Cl35_p_to_Ar36_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ar36_to_He4_S32_reaclib
            reaclib_rates::rate_Ar36_to_He4_S32_reaclib(rate_eval, tfactors);
        }

        {
            // Ar36_to_p_Cl35_reaclib
            reaclib_rates::rate_Ar36_to_p_Cl35_reaclib(rate_eval, tfactors);
        }

        {
            // Ar36_He4_to_p_K39_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ar36);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ar36);
            }
#endif
            reaclib_rates::rate_Ar36_He4_to_p_K39_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ar36_He4_to_Ca40_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ar36);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ar36);
            }
#endif
            reaclib_rates::rate_Ar36_He4_to_Ca40_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // K39_p_to_He4_Ar36_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_K39);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_K39);
            }
#endif
            reaclib_rates::rate_K39_p_to_He4_Ar36_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // K39_p_to_Ca40_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_K39);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_K39);
            }
#endif
            reaclib_rates::rate_K39_p_to_Ca40_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ca40_to_He4_Ar36_reaclib
            reaclib_rates::rate_Ca40_to_He4_Ar36_reaclib(rate_eval, tfactors);
        }

        {
            // Ca40_to_p_K39_reaclib
            reaclib_rates::rate_Ca40_to_p_K39_reaclib(rate_eval, tfactors);
        }

        {
            // Ca40_He4_to_p_Sc43_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ca40);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ca40);
            }
#endif
            reaclib_rates::rate_Ca40_He4_to_p_Sc43_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ca40_He4_to_Ti44_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ca40);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ca40);
            }
#endif
            reaclib_rates::rate_Ca40_He4_to_Ti44_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Sc43_p_to_He4_Ca40_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Sc43);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Sc43);
            }
#endif
            reaclib_rates::rate_Sc43_p_to_He4_Ca40_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Sc43_p_to_Ti44_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_Sc43);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_Sc43);
            }
#endif
            reaclib_rates::rate_Sc43_p_to_Ti44_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ti44_to_He4_Ca40_reaclib
            reaclib_rates::rate_Ti44_to_He4_Ca40_reaclib(rate_eval, tfactors);
        }

        {
            // Ti44_to_p_Sc43_reaclib
            reaclib_rates::rate_Ti44_to_p_Sc43_reaclib(rate_eval, tfactors);
        }

        {
            // Ti44_He4_to_p_V47_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ti44);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ti44);
            }
#endif
            reaclib_rates::rate_Ti44_He4_to_p_V47_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Ti44_He4_to_Cr48_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_He4_Ti44);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_He4_Ti44);
            }
#endif
            reaclib_rates::rate_Ti44_He4_to_Cr48_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // V47_p_to_He4_Ti44_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_V47);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_V47);
            }
#endif
            reaclib_rates::rate_V47_p_to_He4_Ti44_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // V47_p_to_Cr48_reaclib
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_p_V47);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_p_V47);
            }
#endif
            reaclib_rates::rate_V47_p_to_Cr48_reaclib(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // Cr48_to_He4_Ti44_reaclib
            reaclib_rates::rate_Cr48_to_He4_Ti44_reaclib(rate_eval, tfactors);
        }

        {
            // Cr48_to_p_V47_reaclib
            reaclib_rates::rate_Cr48_to_p_V47_reaclib(rate_eval, tfactors);
        }

        {
            // Fe52_n_to_Fe53_reaclib
            reaclib_rates::rate_Fe52_n_to_Fe53_reaclib(rate_eval, tfactors);
        }

        {
            // Fe53_to_n_Fe52_reaclib
            reaclib_rates::rate_Fe53_to_n_Fe52_reaclib(rate_eval, tfactors);
        }

        {
            // Fe53_n_to_Fe54_reaclib
            reaclib_rates::rate_Fe53_n_to_Fe54_reaclib(rate_eval, tfactors);
        }

        {
            // Fe54_to_n_Fe53_reaclib
            reaclib_rates::rate_Fe54_to_n_Fe53_reaclib(rate_eval, tfactors);
        }

        {
            // Fe54_n_to_Fe55_reaclib
            reaclib_rates::rate_Fe54_n_to_Fe55_reaclib(rate_eval, tfactors);
        }

        {
            // Fe55_to_n_Fe54_reaclib
            reaclib_rates::rate_Fe55_to_n_Fe54_reaclib(rate_eval, tfactors);
        }

        {
            // Fe55_n_to_Fe56_reaclib
            reaclib_rates::rate_Fe55_n_to_Fe56_reaclib(rate_eval, tfactors);
        }

        {
            // Fe56_to_n_Fe55_reaclib
            reaclib_rates::rate_Fe56_to_n_Fe55_reaclib(rate_eval, tfactors);
        }

        {
            // Ni56_n_to_Ni57_reaclib
            reaclib_rates::rate_Ni56_n_to_Ni57_reaclib(rate_eval, tfactors);
        }

        {
            // Ni57_to_n_Ni56_reaclib
            reaclib_rates::rate_Ni57_to_n_Ni56_reaclib(rate_eval, tfactors);
        }

        {
            // Ni57_n_to_Ni58_reaclib
            reaclib_rates::rate_Ni57_n_to_Ni58_reaclib(rate_eval, tfactors);
        }

        {
            // Ni58_to_n_Ni57_reaclib
            reaclib_rates::rate_Ni58_to_n_Ni57_reaclib(rate_eval, tfactors);
        }

        {
            // Co56_to_Fe56_electron_capture_weaktab
            tabular_weak_rates::rate_Co56_to_Fe56_electron_capture_weaktab(rate_eval, temp, log_temp, rho, rhoy, log_rhoy, Y);
        }

        {
            // Co56_to_Ni56_beta_neg_weaktab
            tabular_weak_rates::rate_Co56_to_Ni56_beta_neg_weaktab(rate_eval, temp, log_temp, rho, rhoy, log_rhoy, Y);
        }

        {
            // Fe56_to_Co56_beta_neg_weaktab
            tabular_weak_rates::rate_Fe56_to_Co56_beta_neg_weaktab(rate_eval, temp, log_temp, rho, rhoy, log_rhoy, Y);
        }

        {
            // Ni56_to_Co56_electron_capture_weaktab
            tabular_weak_rates::rate_Ni56_to_Co56_electron_capture_weaktab(rate_eval, temp, log_temp, rho, rhoy, log_rhoy, Y);
        }

        {
            // n_to_p_beta_neg_weaktab
            tabular_weak_rates::rate_n_to_p_beta_neg_weaktab(rate_eval, temp, log_temp, rho, rhoy, log_rhoy, Y);
        }

        {
            // p_to_n_electron_capture_weaktab
            tabular_weak_rates::rate_p_to_n_electron_capture_weaktab(rate_eval, temp, log_temp, rho, rhoy, log_rhoy, Y);
        }

        {
            // S32_He4_to_Ar36_approx
            approximate_rates::rate_S32_He4_to_Ar36_approx(rate_eval);
        }

        {
            // Ar36_to_S32_He4_approx
            approximate_rates::rate_Ar36_to_S32_He4_approx(rate_eval);
        }

        {
            // Ar36_He4_to_Ca40_approx
            approximate_rates::rate_Ar36_He4_to_Ca40_approx(rate_eval);
        }

        {
            // Ca40_to_Ar36_He4_approx
            approximate_rates::rate_Ca40_to_Ar36_He4_approx(rate_eval);
        }

        {
            // Ca40_He4_to_Ti44_approx
            approximate_rates::rate_Ca40_He4_to_Ti44_approx(rate_eval);
        }

        {
            // Ti44_to_Ca40_He4_approx
            approximate_rates::rate_Ti44_to_Ca40_He4_approx(rate_eval);
        }

        {
            // Ti44_He4_to_Cr48_approx
            approximate_rates::rate_Ti44_He4_to_Cr48_approx(rate_eval);
        }

        {
            // Cr48_to_Ti44_He4_approx
            approximate_rates::rate_Cr48_to_Ti44_He4_approx(rate_eval);
        }

        {
            // Fe52_n_n_to_Fe54_approx
            approximate_rates::rate_Fe52_n_n_to_Fe54_approx(rate_eval, rho, Y);
        }

        {
            // Fe54_to_Fe52_n_n_approx
            approximate_rates::rate_Fe54_to_Fe52_n_n_approx(rate_eval, rho, Y);
        }

        {
            // Fe54_n_n_to_Fe56_approx
            approximate_rates::rate_Fe54_n_n_to_Fe56_approx(rate_eval, rho, Y);
        }

        {
            // Fe56_to_Fe54_n_n_approx
            approximate_rates::rate_Fe56_to_Fe54_n_n_approx(rate_eval, rho, Y);
        }

        {
            // Ni56_n_n_to_Ni58_approx
            approximate_rates::rate_Ni56_n_n_to_Ni58_approx(rate_eval, rho, Y);
        }

        {
            // Ni58_to_Ni56_n_n_approx
            approximate_rates::rate_Ni58_to_Ni56_n_n_approx(rate_eval, rho, Y);
        }

        {
            // C12_C12_to_Mg24_modified
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_C12);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_C12);
            }
#endif
            modified_rates::rate_C12_C12_to_Mg24_modified(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_O16_to_S32_modified
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_O16_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_O16_O16);
            }
#endif
            modified_rates::rate_O16_O16_to_S32_modified(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }

        {
            // O16_C12_to_Si28_modified
            Real log_scor {0.0_rt};
            Real dlog_scor_dT {0.0_rt};
#ifdef SCREENING
            log_scor = rate_eval.log_screen(k_C12_O16);
            if constexpr (std::is_same_v<T, rate_derivs_t>) {
                dlog_scor_dT = rate_eval.dlog_screen_dT(k_C12_O16);
            }
#endif
            modified_rates::rate_O16_C12_to_Si28_modified(rate_eval, tfactors, log_scor, dlog_scor_dT);
        }


    }

}

#endif
