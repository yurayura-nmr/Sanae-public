#pragma once

/**
 * @file heterobivalent_utils.h
 * @brief Equilibrium binding to two different, coupled sites.
 *
 * Models one protein with two distinct binding sites, A and B, that can be
 * occupied at the same time. There are four species (free, A only, B only,
 * both), with the binding polynomial
 *
 *   Z = 1 + a + b + f * a * b,    a = [L]/Kd_a,   b = [L]/Kd_b
 *
 * Each species fraction is its term divided by Z.
 *
 * @par Assumptions:
 *   - [L] is the FREE ligand concentration. Ligand depletion by the protein
 *     is not accounted for.
 *   - The doubly bound state holds two ligand molecules (its weight grows as
 *     [L]^2). A tethered bivalent ligand that bridges both sites as a single
 *     molecule is NOT described by this model.
 *
 * @par Definition of the coupling factor f:
 *   f > 1: favorable coupling (positive cooperativity)
 *   f = 1: independent sites
 *   f < 1: unfavorable coupling (negative cooperativity)
 *
 *   Some papers instead define f as a penalty on an effective ligand
 *   concentration ([L]/f), where f > 1 is unfavorable. Take care when
 *   comparing values with the literature.
 *
 * @note Inputs are not validated. Rate constants must be positive and the
 *       ligand concentration and f non-negative.
 */

namespace HeterobivalentUtils
{

	/**
	 * @struct BindingResults
	 * @brief Result of a two-site binding calculation.
	 */
	struct BindingResults
	{
		double Kd_a;             ///< Dissociation constant of site A (M)
		double Kd_b;             ///< Dissociation constant of site B (M)
		double frac_free;        ///< Fraction with neither site occupied
		double frac_a_only;      ///< Fraction with only site A occupied
		double frac_b_only;      ///< Fraction with only site B occupied
		double frac_both;        ///< Fraction with both sites occupied
		double site_a_occupancy; ///< frac_a_only + frac_both
		double site_b_occupancy; ///< frac_b_only + frac_both
	};

	/**
	 * @brief Equilibrium dissociation constant, Kd = k_off / k_on.
	 *
	 * @param k_off Dissociation rate constant (s^-1)
	 * @param k_on  Association rate constant (M^-1 s^-1)
	 * @return Kd (M)
	 */
	double Kd(double k_off, double k_on);

	/**
	 * @brief Species fractions and site occupancies at a given free ligand
	 *        concentration.
	 *
	 * @param k_on_a  Association rate constant for site A (M^-1 s^-1)
	 * @param k_off_a Dissociation rate constant for site A (s^-1)
	 * @param k_on_b  Association rate constant for site B (M^-1 s^-1)
	 * @param k_off_b Dissociation rate constant for site B (s^-1)
	 * @param f       Coupling factor between the sites (see file comment)
	 * @param L       Free ligand concentration (M)
	 * @param print_results Whether to print a report to std::cout
	 * @return Dissociation constants, species fractions and occupancies
	 */
	BindingResults AnalyzeHeterobivalent(
		double k_on_a,
		double k_off_a,
		double k_on_b,
		double k_off_b,
		double f,
		double L,
		bool print_results = true);

} // namespace HeterobivalentUtils
