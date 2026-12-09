#pragma once

#include <string>

/**
 * @file nmr3state_exchange.h
 * @brief Three-state NMR chemical exchange simulation.
 *
 * Simulates the evolution of transverse magnetization under linear three-site
 * exchange (A <-> B <-> C, no direct A <-> C transition) using Bloch-McConnell
 * dynamics, and writes M+(t) = M_A + M_B + M_C to a text file.
 *
 * Supported nuclei:
 * - 'H' : 1H
 * - 'N' : 15N (default)
 * - 'C' : 13C
 */

/**
 * @brief Simulate 3-state linear NMR exchange (A <-> B <-> C).
 * @param k_ab        A -> B exchange rate (s^-1)
 * @param k_ba        B -> A exchange rate (s^-1)
 * @param k_bc        B -> C exchange rate (s^-1)
 * @param k_cb        C -> B exchange rate (s^-1)
 * @param cs_A        Chemical shift of state A (ppm)
 * @param cs_B        Chemical shift of state B (ppm)
 * @param cs_C        Chemical shift of state C (ppm)
 * @param r2_A        Transverse relaxation rate of state A (s^-1)
 * @param r2_B        Transverse relaxation rate of state B (s^-1)
 * @param r2_C        Transverse relaxation rate of state C (s^-1)
 * @param mag_A       Initial magnetization of state A
 * @param mag_B       Initial magnetization of state B
 * @param mag_C       Initial magnetization of state C
 * @param dt          Integration timestep (s)
 * @param steps       Number of integration steps
 * @param print_every Write every Nth point to the output file
 * @param filename    Output file for the magnetization trajectory
 * @param nucleus     Observed nucleus: 'H', 'N' (default) or 'C'. Sets the
 *                    gyromagnetic ratio and hence the Hz-per-ppm conversion.
 */
void nmr3stateExchange(
    double k_ab = 432.3,
    double k_ba = 706.3,
    double k_bc = 8.8,
    double k_cb = 27.3,
    double cs_A = -6.0,
    double cs_B = 0.0,
    double cs_C = 6.0,
    double r2_A = 7.0,
    double r2_B = 18.0,
    double r2_C = 20.0,
    double mag_A = 0.55,
    double mag_B = 0.34,
    double mag_C = 0.11,
    double dt = 0.00001,
    int steps = 20000,
    int print_every = 10,
    const std::string &filename = "magnetization_3state.txt",
    char nucleus = 'N');
