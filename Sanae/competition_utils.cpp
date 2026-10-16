#include "competition_utils.h"
#include "numerical_solvers.h"
#include <iomanip>
#include <iostream>
#include <string>

namespace Sanae
{
	using Vector3d = Eigen::Vector3d;
	using Matrix3d = Eigen::Matrix3d;

	namespace
	{
		/**
		 * Check that the inputs describe a well-defined equilibrium.
		 * Written with negated comparisons so that NaN is rejected too.
		 */
		bool validInputs(double Atot, double Btot, double Ttot,
						 double Kd_AT, double Kd_BT, std::string &error)
		{
			if (!(Kd_AT > 0.0) || !(Kd_BT > 0.0))
			{
				error = "Kd_AT and Kd_BT must be positive";
				return false;
			}
			if (!(Atot >= 0.0) || !(Btot >= 0.0))
			{
				error = "Atot and Btot must be non-negative";
				return false;
			}
			if (!(Ttot > 0.0))
			{
				error = "Ttot must be positive";
				return false;
			}
			return true;
		}
	} // anonymous namespace

	/**
	 * Mass balance residuals + analytical Jacobian: F([A],[B],[T]) = 0,
	 * J = dF/dx.
	 *
	 * GENERALIZED notation:
	 * F0 = [A] + [AT] - Atot = [A] + [A][T]/Kd_AT - Atot = 0
	 * F1 = [B] + [BT] - Btot = [B] + [B][T]/Kd_BT - Btot = 0
	 * F2 = [T] + [AT] + [BT] - Ttot
	 *    = [T] + [A][T]/Kd_AT + [B][T]/Kd_BT - Ttot = 0
	 */
	void ResidualAndJacobian(double A, double B, double T, double Atot, double Btot, double Ttot,
							 double Kd_AT, double Kd_BT, Vector3d &F, Matrix3d &J)
	{
		// Bound complexes from law of mass action
		double AT = (A * T) / Kd_AT; // [AT] = [A][T]/Kd_AT
		double BT = (B * T) / Kd_BT; // [BT] = [B][T]/Kd_BT

		// Mass balance residuals
		F << A + AT - Atot,		// Competitor A: free + bound = total
			B + BT - Btot,		// Competitor B: free + bound = total
			T + AT + BT - Ttot; // Target: free + both complexes = total

		// Analytical Jacobian dF_i/d[A,B,T]
		J << 1.0 + T / Kd_AT, 0.0, A / Kd_AT,
			0.0, 1.0 + T / Kd_BT, B / Kd_BT,
			T / Kd_AT, T / Kd_BT, 1.0 + A / Kd_AT + B / Kd_BT;
	}

	/**
	 * @brief Newton-Raphson: x(n+1) = x(n) - alpha * inv(J) * F(x(n))
	 * @note x = [A_free, B_free, T_free]. The incoming x is ignored; the
	 *       solver starts from x = (Atot + Btot + Ttot) / 6 in every
	 *       component. Convergence criterion is ||F||_2 < 1e-12 (the
	 *       default of NumericalUtils::newtonRaphson).
	 */
	bool SolveEquilibrium(double Atot, double Btot, double Ttot,
						  double Kd_AT, double Kd_BT,
						  Eigen::Vector3d &x)
	{
		std::string error;
		if (!validInputs(Atot, Btot, Ttot, Kd_AT, Kd_BT, error))
			return false;

		x.setConstant(0.5 * (Atot + Btot + Ttot) / 3.0);

		auto rj = [&](const Eigen::Vector3d &xi,
					  Eigen::Vector3d &F,
					  Eigen::Matrix3d &J)
		{
			ResidualAndJacobian(
				xi(0), xi(1), xi(2),
				Atot, Btot, Ttot,
				Kd_AT, Kd_BT,
				F, J);
		};

		return NumericalUtils::newtonRaphson(rj, x);
	}

	/**
	 * @brief High-level: Solve + print complete competition state
	 *
	 * Outputs all concentrations + Target partitioning fractions (always sum to 1.0)
	 */
	void AnalyzeCompetition(double Atot, double Btot, double Ttot, double Kd_AT, double Kd_BT)
	{
		std::string error;
		if (!validInputs(Atot, Btot, Ttot, Kd_AT, Kd_BT, error))
		{
			std::cerr << "ERROR: invalid competition input: " << error << ".\n";
			return;
		}

		Vector3d x;
		if (!SolveEquilibrium(Atot, Btot, Ttot, Kd_AT, Kd_BT, x))
		{
			std::cerr << "ERROR: Equilibrium solver failed to converge!\n";
			return;
		}

		double A = x(0), B = x(1), T = x(2);
		double AT = (A * T) / Kd_AT;
		double BT = (B * T) / Kd_BT;

		// Restore the caller's stream formatting afterwards, so printing
		// here does not silently change later std::cout output.
		const std::ios_base::fmtflags old_flags = std::cout.flags();
		const std::streamsize old_precision = std::cout.precision();

		std::cout << std::fixed << std::setprecision(6);
		std::cout << "Protein Competition Analysis (uM):\n";
		std::cout << "  Totals - Atot: " << Atot << "  Btot: " << Btot << "  Ttot: " << Ttot << "\n";
		std::cout << "  Kd's   - Kd_AT: " << Kd_AT << "  Kd_BT: " << Kd_BT << "\n\n";
		std::cout << "  Free   - [A]: " << A << "  [B]: " << B << "  [T]: " << T << "\n";
		std::cout << "  Bound  - [AT]: " << AT << "  [BT]: " << BT << "\n\n";
		std::cout << "  Target fractions:\n";
		std::cout << "    Free:  " << (T / Ttot) << "  A-bound: " << (AT / Ttot) << "  B-bound: " << (BT / Ttot) << "\n\n";

		std::cout.flags(old_flags);
		std::cout.precision(old_precision);
	}

} // namespace Sanae