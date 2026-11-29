#ifndef ACTUAL_NETWORK_H
#define ACTUAL_NETWORK_H

#include <amrex_bridge.H>

#include <fundamental_constants.H>
#include <network_properties.H>

inline void actual_network_init() {}

const std::string network_name = "pynucastro-cxx";

namespace network
{

    // nuclei masses (in grams)

    inline Array1D<Real, 1, NumSpec> mion{
        6.646479071584587e-24_rt,  // He4
        1.99264687992e-23_rt,  // C12
        2.6560180592333686e-23_rt,  // O16
        3.3198227947612416e-23_rt,  // Ne20
        3.9828098739467446e-23_rt,  // Mg24
        4.6456779473820677e-23_rt,  // Si28
        5.309087322384128e-23_rt,  // S32
        5.972551377884467e-23_rt,  // Ar36
        6.635944331004904e-23_rt,  // Ca40
        7.299678247096977e-23_rt,  // Ti44
        7.962953983065421e-23_rt,  // Cr48
        8.626187166893794e-23_rt,  // Fe52
        9.289408870379396e-23_rt,  // Ni56
    };
}

namespace Rates
{

    enum NetworkRates
    {
        k_C12_He4_to_O16_reaclib = 1,
        k_O16_He4_to_Ne20_reaclib = 2,
        k_Ne20_C12_to_He4_Si28_reaclib = 3,
        k_He4_He4_He4_to_C12_reaclib = 4,
        k_C12_C12_to_p_Na23_reaclib = 5,
        k_Na23_p_to_He4_Ne20_reaclib = 6,
        k_Na23_p_to_Mg24_reaclib = 7,
        k_C12_C12_to_He4_Ne20_reaclib = 8,
        k_Ne20_He4_to_Mg24_reaclib = 9,
        k_O16_C12_to_p_Al27_reaclib = 10,
        k_Al27_p_to_He4_Mg24_reaclib = 11,
        k_Al27_p_to_Si28_reaclib = 12,
        k_O16_C12_to_He4_Mg24_reaclib = 13,
        k_Mg24_He4_to_Si28_reaclib = 14,
        k_O16_O16_to_p_P31_reaclib = 15,
        k_P31_p_to_He4_Si28_reaclib = 16,
        k_P31_p_to_S32_reaclib = 17,
        k_O16_O16_to_He4_Si28_reaclib = 18,
        k_Si28_He4_to_S32_reaclib = 19,
        k_S32_He4_to_Ar36_reaclib = 20,
        k_Cl35_p_to_He4_S32_reaclib = 21,
        k_Cl35_p_to_Ar36_reaclib = 22,
        k_Ar36_He4_to_Ca40_reaclib = 23,
        k_K39_p_to_He4_Ar36_reaclib = 24,
        k_K39_p_to_Ca40_reaclib = 25,
        k_Ca40_He4_to_Ti44_reaclib = 26,
        k_Sc43_p_to_He4_Ca40_reaclib = 27,
        k_Sc43_p_to_Ti44_reaclib = 28,
        k_Ti44_He4_to_p_V47_reaclib = 29,
        k_Ti44_He4_to_Cr48_reaclib = 30,
        k_V47_p_to_Cr48_reaclib = 31,
        k_Cr48_He4_to_p_Mn51_reaclib = 32,
        k_Cr48_He4_to_Fe52_reaclib = 33,
        k_Mn51_p_to_Fe52_reaclib = 34,
        k_Fe52_He4_to_p_Co55_reaclib = 35,
        k_Fe52_He4_to_Ni56_reaclib = 36,
        k_Co55_p_to_Ni56_reaclib = 37,
        k_C12_C12_to_Mg24_approx = 38,
        k_Mg24_to_C12_C12_approx = 39,
        k_C12_C12_to_Ne20_He4_approx = 40,
        k_Ne20_He4_to_C12_C12_approx = 41,
        k_Ne20_He4_to_Mg24_approx = 42,
        k_Mg24_to_Ne20_He4_approx = 43,
        k_C12_O16_to_Si28_approx = 44,
        k_Si28_to_O16_C12_approx = 45,
        k_C12_O16_to_Mg24_He4_approx = 46,
        k_Mg24_He4_to_O16_C12_approx = 47,
        k_Mg24_He4_to_Si28_approx = 48,
        k_Si28_to_Mg24_He4_approx = 49,
        k_O16_O16_to_S32_approx = 50,
        k_S32_to_O16_O16_approx = 51,
        k_O16_O16_to_Si28_He4_approx = 52,
        k_Si28_He4_to_O16_O16_approx = 53,
        k_Si28_He4_to_S32_approx = 54,
        k_S32_to_Si28_He4_approx = 55,
        k_S32_He4_to_Ar36_approx = 56,
        k_Ar36_to_S32_He4_approx = 57,
        k_Ar36_He4_to_Ca40_approx = 58,
        k_Ca40_to_Ar36_He4_approx = 59,
        k_Ca40_He4_to_Ti44_approx = 60,
        k_Ti44_to_Ca40_He4_approx = 61,
        k_Ti44_He4_to_Cr48_approx = 62,
        k_Cr48_to_Ti44_He4_approx = 63,
        k_Cr48_He4_to_Fe52_approx = 64,
        k_Fe52_to_Cr48_He4_approx = 65,
        k_Fe52_He4_to_Ni56_approx = 66,
        k_Ni56_to_Fe52_He4_approx = 67,
        k_O16_to_He4_C12_derived = 68,
        k_Ne20_to_He4_O16_derived = 69,
        k_C12_to_3He4_derived = 70,
        k_Si28_He4_to_C12_Ne20_derived = 71,
        k_Na23_p_to_C12_C12_derived = 72,
        k_Mg24_to_p_Na23_derived = 73,
        k_Ne20_He4_to_C12_C12_derived = 74,
        k_Ne20_He4_to_p_Na23_derived = 75,
        k_Mg24_to_He4_Ne20_derived = 76,
        k_Al27_p_to_C12_O16_derived = 77,
        k_Si28_to_p_Al27_derived = 78,
        k_Mg24_He4_to_C12_O16_derived = 79,
        k_Mg24_He4_to_p_Al27_derived = 80,
        k_Si28_to_He4_Mg24_derived = 81,
        k_P31_p_to_O16_O16_derived = 82,
        k_S32_to_p_P31_derived = 83,
        k_Si28_He4_to_O16_O16_derived = 84,
        k_Si28_He4_to_p_P31_derived = 85,
        k_S32_to_He4_Si28_derived = 86,
        k_S32_He4_to_p_Cl35_derived = 87,
        k_Ar36_to_He4_S32_derived = 88,
        k_Ar36_to_p_Cl35_derived = 89,
        k_Ar36_He4_to_p_K39_derived = 90,
        k_Ca40_to_He4_Ar36_derived = 91,
        k_Ca40_to_p_K39_derived = 92,
        k_Ca40_He4_to_p_Sc43_derived = 93,
        k_Ti44_to_He4_Ca40_derived = 94,
        k_Ti44_to_p_Sc43_derived = 95,
        k_V47_p_to_He4_Ti44_derived = 96,
        k_Cr48_to_He4_Ti44_derived = 97,
        k_Cr48_to_p_V47_derived = 98,
        k_Mn51_p_to_He4_Cr48_derived = 99,
        k_Fe52_to_He4_Cr48_derived = 100,
        k_Fe52_to_p_Mn51_derived = 101,
        k_Co55_p_to_He4_Fe52_derived = 102,
        k_Ni56_to_He4_Fe52_derived = 103,
        k_Ni56_to_p_Co55_derived = 104,
        NumRates = k_Ni56_to_p_Co55_derived
    };

    enum ScreenPairs
    {
        k_He4_O16 = 1,
        k_p_K39 = 2,
        k_He4_Ca40 = 3,
        k_He4_Ar36 = 4,
        k_p_Sc43 = 5,
        k_He4_C12 = 6,
        k_He4_Ti44 = 7,
        k_He4_Mg24 = 8,
        k_C12_O16 = 9,
        k_p_V47 = 10,
        k_He4_Cr48 = 11,
        k_C12_C12 = 12,
        k_p_Co55 = 13,
        k_He4_Ne20 = 14,
        k_p_Al27 = 15,
        k_p_Mn51 = 16,
        k_p_Na23 = 17,
        k_He4_Fe52 = 18,
        k_He4_S32 = 19,
        k_p_P31 = 20,
        k_He4_He4 = 21,
        k_He4_Si28 = 22,
        k_C12_Ne20 = 23,
        k_p_Cl35 = 24,
        k_O16_O16 = 25,
        k_He4_Be8 = 26,
        NumScreenPairs = k_He4_Be8
    };

    // rate names -- note: the rates are 1-based, not zero-based, so we pad
    // this vector with rate_names[0] = "" so the indices line up with the
    // NetworkRates enum

    static const std::vector<std::string> rate_names = {
        "",   // 0
        "C12_He4_to_O16_reaclib",  // 1,
        "O16_He4_to_Ne20_reaclib",  // 2,
        "Ne20_C12_to_He4_Si28_reaclib",  // 3,
        "He4_He4_He4_to_C12_reaclib",  // 4,
        "C12_C12_to_p_Na23_reaclib",  // 5,
        "Na23_p_to_He4_Ne20_reaclib",  // 6,
        "Na23_p_to_Mg24_reaclib",  // 7,
        "C12_C12_to_He4_Ne20_reaclib",  // 8,
        "Ne20_He4_to_Mg24_reaclib",  // 9,
        "O16_C12_to_p_Al27_reaclib",  // 10,
        "Al27_p_to_He4_Mg24_reaclib",  // 11,
        "Al27_p_to_Si28_reaclib",  // 12,
        "O16_C12_to_He4_Mg24_reaclib",  // 13,
        "Mg24_He4_to_Si28_reaclib",  // 14,
        "O16_O16_to_p_P31_reaclib",  // 15,
        "P31_p_to_He4_Si28_reaclib",  // 16,
        "P31_p_to_S32_reaclib",  // 17,
        "O16_O16_to_He4_Si28_reaclib",  // 18,
        "Si28_He4_to_S32_reaclib",  // 19,
        "S32_He4_to_Ar36_reaclib",  // 20,
        "Cl35_p_to_He4_S32_reaclib",  // 21,
        "Cl35_p_to_Ar36_reaclib",  // 22,
        "Ar36_He4_to_Ca40_reaclib",  // 23,
        "K39_p_to_He4_Ar36_reaclib",  // 24,
        "K39_p_to_Ca40_reaclib",  // 25,
        "Ca40_He4_to_Ti44_reaclib",  // 26,
        "Sc43_p_to_He4_Ca40_reaclib",  // 27,
        "Sc43_p_to_Ti44_reaclib",  // 28,
        "Ti44_He4_to_p_V47_reaclib",  // 29,
        "Ti44_He4_to_Cr48_reaclib",  // 30,
        "V47_p_to_Cr48_reaclib",  // 31,
        "Cr48_He4_to_p_Mn51_reaclib",  // 32,
        "Cr48_He4_to_Fe52_reaclib",  // 33,
        "Mn51_p_to_Fe52_reaclib",  // 34,
        "Fe52_He4_to_p_Co55_reaclib",  // 35,
        "Fe52_He4_to_Ni56_reaclib",  // 36,
        "Co55_p_to_Ni56_reaclib",  // 37,
        "C12_C12_to_Mg24_approx",  // 38,
        "Mg24_to_C12_C12_approx",  // 39,
        "C12_C12_to_Ne20_He4_approx",  // 40,
        "Ne20_He4_to_C12_C12_approx",  // 41,
        "Ne20_He4_to_Mg24_approx",  // 42,
        "Mg24_to_Ne20_He4_approx",  // 43,
        "C12_O16_to_Si28_approx",  // 44,
        "Si28_to_O16_C12_approx",  // 45,
        "C12_O16_to_Mg24_He4_approx",  // 46,
        "Mg24_He4_to_O16_C12_approx",  // 47,
        "Mg24_He4_to_Si28_approx",  // 48,
        "Si28_to_Mg24_He4_approx",  // 49,
        "O16_O16_to_S32_approx",  // 50,
        "S32_to_O16_O16_approx",  // 51,
        "O16_O16_to_Si28_He4_approx",  // 52,
        "Si28_He4_to_O16_O16_approx",  // 53,
        "Si28_He4_to_S32_approx",  // 54,
        "S32_to_Si28_He4_approx",  // 55,
        "S32_He4_to_Ar36_approx",  // 56,
        "Ar36_to_S32_He4_approx",  // 57,
        "Ar36_He4_to_Ca40_approx",  // 58,
        "Ca40_to_Ar36_He4_approx",  // 59,
        "Ca40_He4_to_Ti44_approx",  // 60,
        "Ti44_to_Ca40_He4_approx",  // 61,
        "Ti44_He4_to_Cr48_approx",  // 62,
        "Cr48_to_Ti44_He4_approx",  // 63,
        "Cr48_He4_to_Fe52_approx",  // 64,
        "Fe52_to_Cr48_He4_approx",  // 65,
        "Fe52_He4_to_Ni56_approx",  // 66,
        "Ni56_to_Fe52_He4_approx",  // 67,
        "O16_to_He4_C12_derived",  // 68,
        "Ne20_to_He4_O16_derived",  // 69,
        "C12_to_3He4_derived",  // 70,
        "Si28_He4_to_C12_Ne20_derived",  // 71,
        "Na23_p_to_C12_C12_derived",  // 72,
        "Mg24_to_p_Na23_derived",  // 73,
        "Ne20_He4_to_C12_C12_derived",  // 74,
        "Ne20_He4_to_p_Na23_derived",  // 75,
        "Mg24_to_He4_Ne20_derived",  // 76,
        "Al27_p_to_C12_O16_derived",  // 77,
        "Si28_to_p_Al27_derived",  // 78,
        "Mg24_He4_to_C12_O16_derived",  // 79,
        "Mg24_He4_to_p_Al27_derived",  // 80,
        "Si28_to_He4_Mg24_derived",  // 81,
        "P31_p_to_O16_O16_derived",  // 82,
        "S32_to_p_P31_derived",  // 83,
        "Si28_He4_to_O16_O16_derived",  // 84,
        "Si28_He4_to_p_P31_derived",  // 85,
        "S32_to_He4_Si28_derived",  // 86,
        "S32_He4_to_p_Cl35_derived",  // 87,
        "Ar36_to_He4_S32_derived",  // 88,
        "Ar36_to_p_Cl35_derived",  // 89,
        "Ar36_He4_to_p_K39_derived",  // 90,
        "Ca40_to_He4_Ar36_derived",  // 91,
        "Ca40_to_p_K39_derived",  // 92,
        "Ca40_He4_to_p_Sc43_derived",  // 93,
        "Ti44_to_He4_Ca40_derived",  // 94,
        "Ti44_to_p_Sc43_derived",  // 95,
        "V47_p_to_He4_Ti44_derived",  // 96,
        "Cr48_to_He4_Ti44_derived",  // 97,
        "Cr48_to_p_V47_derived",  // 98,
        "Mn51_p_to_He4_Cr48_derived",  // 99,
        "Fe52_to_He4_Cr48_derived",  // 100,
        "Fe52_to_p_Mn51_derived",  // 101,
        "Co55_p_to_He4_Fe52_derived",  // 102,
        "Ni56_to_He4_Fe52_derived",  // 103,
        "Ni56_to_p_Co55_derived"  // 104,
    };

}

#endif
