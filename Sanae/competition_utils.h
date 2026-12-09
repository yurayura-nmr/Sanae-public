#pragma once

#include <Eigen/Dense>

/**
 * @file competition_utils.h
 * @brief Generic 2:1 protein competition equilibrium solver.
 *
 * Models TWO competitor proteins (A, B) binding ONE target protein (T) via
 * mutually exclusive 1:1 complexes:
 *
 *   A + T <-> AT    (competitor A : target)    Kd_AT = [A][T]/[AT]
 *   B + T <-> BT    (competitor B : target)    Kd_BT = [B][T]/[BT]
 *
 * T cannot bind A and B at the same time (no ternary complex ATB).
 *
 * @par Mass balance:
 *   Atot = [A] + [AT]
 *   Btot = [B] + [BT]
 *   Ttot = [T] + [AT] + [BT]
 *
 * Substituting [AT] = [A][T]/Kd_AT and [BT] = [B][T]/Kd_BT turns these into
 * three nonlinear equations F([A],[B],[T]) = 0 in the three free
 * concentrations. They are solved with Newton-Raphson
 * (NumericalUtils::newtonRaphson), whose line search keeps all free
 * concentrations strictly positive.
 *
 * @par Useful identity at equilibrium:
 *   [AT]/[BT] = (Kd_BT / Kd_AT) * ([A] / [B])
 *   The ratio of the two complexes depends on the Kd ratio AND on the ratio
 *   of the FREE competitor concentrations, so a tenfold tighter Kd does not
 *   by itself guarantee a tenfold excess of that complex.
 *
 * @par Units:
 *   Any consistent concentration unit works (the documentation uses uM).
 *   Totals and Kd values must use the same unit.
 *
 * @note GENERAL PURPOSE: the roles are interchangeable, e.g.
 *       A = HIF-1 alpha, B = CITED2, T = TAZ1, or
 *       A = ligand 1, B = ligand 2, T = enzyme.
 *
 * @note Invalid input (Kd <= 0, negative totals, Ttot <= 0, NaN) is
 *       rejected: SolveEquilibrium() returns false and AnalyzeCompetition()
 *       prints an error and returns, instead of dividing by zero.
 *
 * @todo AnalyzeCompetition() only prints its results. Consider returning a
 *       result struct (free and complexed concentrations, target fractions)
 *       so callers and tests can use the numbers directly.
 */

namespace Sanae
{

	/**
	 * @brief Solve a 2:1 competition equilibrium, then print the free and
	 *        complexed concentrations and the partitioning of the target.
	 *
	 * @param Atot   Total competitor A        (uM)
	 * @param Btot   Total competitor B        (uM)
	 * @param Ttot   Total target protein      (uM)
	 * @param Kd_AT  Dissociation constant of A:T  (uM; lower = tighter binding)
	 * @param Kd_BT  Dissociation constant of B:T  (uM; lower = tighter binding)
	 *
	 * @note Prints [A], [B], [T], [AT], [BT] and the target fractions
	 *       (free T, T in AT, T in BT), which sum to 1.0.
	 * @note Example: Kd_AT = 0.01 and Kd_BT = 0.1 give a Kd ratio of 10, so
	 *       when the free concentrations [A] and [B] are equal, [AT] is ten
	 *       times [BT]. See the identity in the file documentation.
	 */
	void AnalyzeCompetition(double Atot, double Btot, double Ttot, double Kd_AT, double Kd_BT);

	// ----------------------------------------------------------------------
	// Low-level API (advanced use)
	// ----------------------------------------------------------------------

	/**
	 * @brief Solve the 2:1 competition equilibrium for the free
	 *        concentrations.
	 *
	 * @param Atot   Total competitor A        (uM)
	 * @param Btot   Total competitor B        (uM)
	 * @param Ttot   Total target protein      (uM)
	 * @param Kd_AT  Dissociation constant of A:T  (uM)
	 * @param Kd_BT  Dissociation constant of B:T  (uM)
	 * @param x      Output: the free concentrations ([A], [B], [T]), in that
	 *               order. Any incoming value is ignored: the solver starts
	 *               from its own guess (all components equal to
	 *               (Atot + Btot + Ttot) / 6). On return it holds the last
	 *               iterate, which is the solution when the function
	 *               returns true. It is left unmodified if the inputs are
	 *               invalid.
	 *
	 * @return true if Newton-Raphson converged; false if it did not
	 *         converge or if the inputs are invalid. Valid inputs require
	 *         Kd_AT > 0, Kd_BT > 0, Atot >= 0, Btot >= 0 and Ttot > 0.
	 *         The complexes follow from x via [AT] = [A][T]/Kd_AT and
	 *         [BT] = [B][T]/Kd_BT.
	 */
	bool SolveEquilibrium(double Atot, double Btot, double Ttot, double Kd_AT, double Kd_BT, Eigen::Vector3d &x);

	/**
	 * @brief Residual vector and Jacobian of the mass-balance system,
	 *        evaluated at the given free concentrations.
	 *
	 * @param A      Free competitor A, [A]    (uM)
	 * @param B      Free competitor B, [B]    (uM)
	 * @param T      Free target, [T]          (uM)
	 * @param Atot   Total competitor A        (uM)
	 * @param Btot   Total competitor B        (uM)
	 * @param Ttot   Total target protein      (uM)
	 * @param Kd_AT  Dissociation constant of A:T  (uM)
	 * @param Kd_BT  Dissociation constant of B:T  (uM)
	 * @param F      Output: residuals of the mass-balance equations for A, B
	 *               and T, in that order. All three are zero at equilibrium.
	 * @param J      Output: Jacobian dF/d([A],[B],[T]); row i holds the
	 *               derivatives of F(i), column j is the derivative with
	 *               respect to the j-th free concentration (A, B, T).
	 *
	 * Matches the callable signature expected by
	 * NumericalUtils::newtonRaphson() once the totals and Kd values are bound.
	 */
	void ResidualAndJacobian(double A, double B, double T, double Atot, double Btot, double Ttot,
							 double Kd_AT, double Kd_BT, Eigen::Vector3d &F, Eigen::Matrix3d &J);

}