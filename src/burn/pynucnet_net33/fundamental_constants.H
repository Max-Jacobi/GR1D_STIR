#ifndef FUNDAMENTAL_CONSTANTS_H
#define FUNDAMENTAL_CONSTANTS_H

// HAND-EDITED after generation (pynucastro ships the CODATA 2010 set of AMReX
// Microphysics): values of the common set, src/physconst.F90 (CONVENTIONS.md
// section 2). Reapply after regenerating the network. m_p and m_n are not in
// the common set and unused.

#include <cmath>

#include <amrex_bridge.H>

namespace C
{
    // speed of light in vacuum
    constexpr Real c_light = 2.99792458e10;  // cm/s

    // boltzmann's constant
    constexpr Real k_B = 1.38064852e-16;  // erg/K

    // convert eV to erg
    constexpr Real ev2erg = 1.6021766208e-12;

    // hbar c
    constexpr Real hbarc = 197.3269804e-13 * 1.0e6 * ev2erg;  // erg cm

    // planck's constant over 2pi
    constexpr Real hbar = hbarc / c_light;  // erg s

    // convert MeV to eV
    constexpr Real MeV2eV = 1.0e6;

    // convert MeV to grams
    constexpr Real MeV2gr  = (MeV2eV * ev2erg) / (c_light * c_light);

    // atomic mass unit
    constexpr Real m_u = 931.49410242 * MeV2gr; // g

    // avogradro's Number: baryons per gram, rho = m_u n_b
    constexpr Real n_A = 1.0 / m_u;  // mol^-1

    // conversion factor for nuclear energy generation rate
    constexpr Real enuc_conv2 = -n_A * c_light * c_light;

    // mass of proton
    constexpr Real m_p = 1.672621777e-24;  // g

    // mass of neutron
    constexpr Real m_n = 1.674927351e-24;  // g

    // mass of electron
    constexpr Real m_e = 0.51099895000 * MeV2gr;  // g

    // electron charge
    // NIST: q_e = 1.602176565e-19 C
    //
    // C is the SI unit Coulomb; in cgs we have the definition:
    //     1 C = 0.1 * |c_light| * 1 statC
    // where statC is the cgs unit statCoulomb; 1 statC = 1 erg^1/2 cm^1/2
    // and |c_light| is the speed of light in cgs (but without units)
    // here e^2 = alpha hbar c
    inline const Real q_e = std::sqrt(7.2973525693e-3 * hbarc);  // erg^1/2 cm^1/2

}

#endif
