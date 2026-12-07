#pragma once

#include <string>

/**
 * @file nmr2state_exchange.h
 * @brief Two-state NMR chemical exchange simulation.
 *
 * Simulates the evolution of transverse magnetization under two-site
 * exchange (A <-> B) using Bloch-McConnell dynamics, and writes M+(t) = M_A + M_B
 * to a text file.
 *
 * Characteristic exchange regimes (for equal rates, cs difference ~ 1 ppm):
 * - Slow exchange:         k_ab = k_ba = 20 s^-1
 * - Intermediate exchange: k_ab = k_ba = 200 s^-1
 * - Fast exchange:         k_ab = k_ba = 20000 s^-1
 *
 * Supported nuclei:
 * - 'H' : 1H
 * - 'N' : 15N (default)
 * - 'C' : 13C
 */

/**
 * @brief Simulate 2-state NMR conformational exchange.
 * @param k_ab        A -> B exchange rate (s^-1)
 * @param k_ba        B -> A exchange rate (s^-1)
 * @param cs_free     Chemical shift of state A (ppm)
 * @param cs_bound    Chemical shift of state B (ppm)
 * @param r2_free     Transverse relaxation rate of state A (s^-1)
 * @param r2_bound    Transverse relaxation rate of state B (s^-1)
 * @param mag_free    Initial magnetization of state A
 * @param mag_bound   Initial magnetization of state B
 * @param dt          Integration timestep (s)
 * @param steps       Number of integration steps
 * @param print_every Write every Nth point to the output file
 * @param filename    Output file for the magnetization trajectory
 * @param nucleus     Observed nucleus: 'H', 'N' (default) or 'C'. Sets the
 *                    gyromagnetic ratio and hence the Hz-per-ppm conversion.
 */
void nmr2stateExchange(
    double k_ab = 150,
    double k_ba = 150,
    double cs_free = 0.0,
    double cs_bound = 1.0,
    double r2_free = 10.0,
    double r2_bound = 10.0,
    double mag_free = 0.55,
    double mag_bound = 0.34,
    double dt = 0.00001,
    int steps = 20000,
    int print_every = 10,
    const std::string &filename = "magnetization_evolution.txt",
    char nucleus = 'N');
