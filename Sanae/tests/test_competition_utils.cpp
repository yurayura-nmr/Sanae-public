//  g++ -std=c++17 -Wall -I../../include/eigen3/ -o bin/test_competition_utils ../competition_utils.cpp test_competition_utils.cpp
//  cl /EHsc /std:c++17 /I"..\..\include\eigen3" /Fe:test_competition_utils.exe ^
//     ../competition_utils.cpp test_competition_utils.cpp

#include "../competition_utils.h"

#include <Eigen/Dense>
#include <iostream>
#include <sstream>
#include <cassert>
#include <cmath>
#include <limits>
#include <algorithm>

// Solve and assert convergence; returns the free concentrations (A, B, T).
static Eigen::Vector3d SolveOrDie(double Atot, double Btot, double Ttot,
								  double Kd_AT, double Kd_BT)
{
	Eigen::Vector3d x;
	bool converged = Sanae::SolveEquilibrium(Atot, Btot, Ttot, Kd_AT, Kd_BT, x);
	assert(converged);
	(void)converged;
	return x;
}

int main()
{
	std::cout << "=== Testing Sanae competition_utils (2:1 competition) ===\n";

	// Reference scenario used by several tests
	const double Atot = 10.0, Btot = 5.0, Ttot = 8.0;
	const double Kd_AT = 0.5, Kd_BT = 2.0;

	// -------------------------------------------------------------
	std::cout << "\n--- Mass balance and Kd identities at the solution ---\n";
	{
		Eigen::Vector3d x = SolveOrDie(Atot, Btot, Ttot, Kd_AT, Kd_BT);
		double A = x(0), B = x(1), T = x(2);

		// Take the complexes from the mass balance (NOT from the Kd
		// expression), so the Kd identities below are a real check.
		double AT = Atot - A;
		double BT = Btot - B;

		std::cout << "[A] = " << A << "  [B] = " << B << "  [T] = " << T << "\n";
		std::cout << "[AT] = " << AT << "  [BT] = " << BT << "\n";

		double err_T = std::abs(T + AT + BT - Ttot);
		double err_KdA = std::abs(A * T / AT - Kd_AT);
		double err_KdB = std::abs(B * T / BT - Kd_BT);

		std::cout << "|T + AT + BT - Ttot|  = " << err_T << "\n";
		std::cout << "|[A][T]/[AT] - Kd_AT| = " << err_KdA << "\n";
		std::cout << "|[B][T]/[BT] - Kd_BT| = " << err_KdB << "\n";

		bool positive = A > 0.0 && B > 0.0 && T > 0.0 && AT > 0.0 && BT > 0.0;
		bool target_ok = err_T < 1e-9;
		bool kd_ok = err_KdA < 1e-9 && err_KdB < 1e-9;
		assert(positive);
		assert(target_ok);
		assert(kd_ok);
		std::cout << "Positivity Check: " << (positive ? "PASSED" : "FAILED") << "\n";
		std::cout << "Target Mass Balance Check: " << (target_ok ? "PASSED" : "FAILED") << "\n";
		std::cout << "Kd Identity Check: " << (kd_ok ? "PASSED" : "FAILED") << "\n";

		// Residual function itself must vanish at the solution
		Eigen::Vector3d F;
		Eigen::Matrix3d J;
		Sanae::ResidualAndJacobian(A, B, T, Atot, Btot, Ttot, Kd_AT, Kd_BT, F, J);
		bool resid_ok = F.norm() < 1e-9;
		std::cout << "||F(solution)|| = " << F.norm() << "\n";
		assert(resid_ok);
		std::cout << "Residual At Solution Check: " << (resid_ok ? "PASSED" : "FAILED") << "\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Competition ratio identity: [AT]/[BT] = (Kd_BT/Kd_AT)*([A]/[B]) ---\n";
	{
		Eigen::Vector3d x = SolveOrDie(Atot, Btot, Ttot, Kd_AT, Kd_BT);
		double AT = Atot - x(0);
		double BT = Btot - x(1);

		double lhs = AT / BT;
		double rhs = (Kd_BT / Kd_AT) * (x(0) / x(1));
		std::cout << "[AT]/[BT] = " << lhs << "  vs  (Kd_BT/Kd_AT)*([A]/[B]) = " << rhs << "\n";

		bool ok = std::abs(lhs - rhs) < 1e-9 * std::max(1.0, std::abs(lhs));
		assert(ok);
		std::cout << "Ratio Identity Check: " << (ok ? "PASSED" : "FAILED") << "\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Tighter binder wins when totals are equal ---\n";
	{
		Eigen::Vector3d x = SolveOrDie(5.0, 5.0, 5.0, 0.01, 1.0);
		double AT = 5.0 - x(0);
		double BT = 5.0 - x(1);
		std::cout << "Kd_AT = 0.01, Kd_BT = 1.0:  [AT] = " << AT << ", [BT] = " << BT << "\n";

		bool ok = AT > BT;
		assert(ok);
		std::cout << "Tighter Binder Check: " << (ok ? "PASSED" : "FAILED")
				  << " (A, the lower Kd, forms more complex)\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Swapping A and B swaps the results ---\n";
	{
		Eigen::Vector3d x1 = SolveOrDie(Atot, Btot, Ttot, Kd_AT, Kd_BT);
		Eigen::Vector3d x2 = SolveOrDie(Btot, Atot, Ttot, Kd_BT, Kd_AT);

		double err = std::max({std::abs(x2(0) - x1(1)),
							   std::abs(x2(1) - x1(0)),
							   std::abs(x2(2) - x1(2))});
		std::cout << "max deviation from swapped solution = " << err << "\n";

		bool ok = err < 1e-9;
		assert(ok);
		std::cout << "A/B Swap Symmetry Check: " << (ok ? "PASSED" : "FAILED") << "\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Limit Btot = 0 reduces to simple 1:1 binding (closed form) ---\n";
	{
		// A + T <-> AT:  [AT] = ((A+T+Kd) - sqrt((A+T+Kd)^2 - 4*A*T)) / 2
		const double At = 3.0, Tt = 2.0, Kd = 0.5;
		double s = At + Tt + Kd;
		double AT_expected = 0.5 * (s - std::sqrt(s * s - 4.0 * At * Tt)); // = 1.5

		Eigen::Vector3d x = SolveOrDie(At, 0.0, Tt, Kd, 2.0);
		double err_A = std::abs(x(0) - (At - AT_expected));
		double err_T = std::abs(x(2) - (Tt - AT_expected));

		std::cout << "Expected [AT] = " << AT_expected << "\n";
		std::cout << "Solver [A] = " << x(0) << " (expected " << (At - AT_expected) << ")\n";
		std::cout << "Solver [T] = " << x(2) << " (expected " << (Tt - AT_expected) << ")\n";
		std::cout << "Solver [B] = " << x(1) << " (expected 0)\n";

		bool ok = err_A < 1e-8 && err_T < 1e-8 && std::abs(x(1)) < 1e-8;
		assert(ok);
		std::cout << "Btot = 0 Limit Check: " << (ok ? "PASSED" : "FAILED") << "\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Limit Atot = 0 reduces to simple 1:1 binding (mirror case) ---\n";
	{
		const double Bt = 3.0, Tt = 2.0, Kd = 0.5;
		double s = Bt + Tt + Kd;
		double BT_expected = 0.5 * (s - std::sqrt(s * s - 4.0 * Bt * Tt));

		Eigen::Vector3d x = SolveOrDie(0.0, Bt, Tt, 2.0, Kd);
		double err_B = std::abs(x(1) - (Bt - BT_expected));
		double err_T = std::abs(x(2) - (Tt - BT_expected));

		bool ok = err_B < 1e-8 && err_T < 1e-8 && std::abs(x(0)) < 1e-8;
		std::cout << "Solver [A] = " << x(0) << " (expected 0), [B] = " << x(1)
				  << " (expected " << (Bt - BT_expected) << ")\n";
		assert(ok);
		std::cout << "Atot = 0 Limit Check: " << (ok ? "PASSED" : "FAILED") << "\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Analytical Jacobian matches central finite differences ---\n";
	{
		const double A0 = 1.3, B0 = 0.7, T0 = 2.1;
		const double h = 1e-6;

		Eigen::Vector3d F0;
		Eigen::Matrix3d J_analytic;
		Sanae::ResidualAndJacobian(A0, B0, T0, Atot, Btot, Ttot, Kd_AT, Kd_BT, F0, J_analytic);

		Eigen::Matrix3d J_fd;
		Eigen::Vector3d base(A0, B0, T0);
		for (int j = 0; j < 3; ++j)
		{
			Eigen::Vector3d xp = base, xm = base;
			xp(j) += h;
			xm(j) -= h;

			Eigen::Vector3d Fp, Fm;
			Eigen::Matrix3d Jtmp;
			Sanae::ResidualAndJacobian(xp(0), xp(1), xp(2), Atot, Btot, Ttot, Kd_AT, Kd_BT, Fp, Jtmp);
			Sanae::ResidualAndJacobian(xm(0), xm(1), xm(2), Atot, Btot, Ttot, Kd_AT, Kd_BT, Fm, Jtmp);
			J_fd.col(j) = (Fp - Fm) / (2.0 * h);
		}

		double max_err = (J_analytic - J_fd).cwiseAbs().maxCoeff();
		std::cout << "max|J_analytic - J_finite_difference| = " << max_err << "\n";

		bool ok = max_err < 1e-6;
		assert(ok);
		std::cout << "Jacobian Check: " << (ok ? "PASSED" : "FAILED") << "\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Invalid input is rejected and leaves x untouched ---\n";
	{
		const double nan = std::numeric_limits<double>::quiet_NaN();

		struct Case
		{
			const char *name;
			double Atot, Btot, Ttot, KdA, KdB;
		};
		const Case cases[] = {
			{"Kd_AT = 0", 1.0, 1.0, 1.0, 0.0, 1.0},
			{"Kd_BT < 0", 1.0, 1.0, 1.0, 1.0, -1.0},
			{"Atot < 0", -1.0, 1.0, 1.0, 1.0, 1.0},
			{"Btot < 0", 1.0, -1.0, 1.0, 1.0, 1.0},
			{"Ttot = 0", 1.0, 1.0, 0.0, 1.0, 1.0},
			{"Ttot < 0", 1.0, 1.0, -1.0, 1.0, 1.0},
			{"NaN Atot", nan, 1.0, 1.0, 1.0, 1.0},
			{"NaN Kd_AT", 1.0, 1.0, 1.0, nan, 1.0},
		};

		bool all_rejected = true;
		for (const Case &c : cases)
		{
			Eigen::Vector3d x(7.0, 8.0, 9.0);
			bool ok = Sanae::SolveEquilibrium(c.Atot, c.Btot, c.Ttot, c.KdA, c.KdB, x);
			bool untouched = (x(0) == 7.0 && x(1) == 8.0 && x(2) == 9.0);
			bool pass = !ok && untouched;
			std::cout << "  " << c.name << ": returned " << (ok ? "true" : "false")
					  << ", x " << (untouched ? "untouched" : "MODIFIED")
					  << " -> " << (pass ? "ok" : "BAD") << "\n";
			if (!pass)
				all_rejected = false;
		}
		assert(all_rejected);
		std::cout << "Invalid Input Guard Check: " << (all_rejected ? "PASSED" : "FAILED") << "\n";

		// AnalyzeCompetition must not crash on invalid input (prints an error to cerr)
		Sanae::AnalyzeCompetition(1.0, 1.0, 0.0, 1.0, 1.0);
		std::cout << "AnalyzeCompetition Invalid Input Check: PASSED (no crash)\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- AnalyzeCompetition output and stream-state restoration ---\n";
	{
		// Make the stream state distinguishable from what AnalyzeCompetition sets
		// (it uses std::fixed and precision 6).
		const std::ios_base::fmtflags flags_before = std::cout.flags();
		const std::streamsize precision_before = std::cout.precision();
		std::cout.precision(3);

		// Capture its output instead of printing it
		std::ostringstream captured;
		std::streambuf *old_buf = std::cout.rdbuf(captured.rdbuf());
		Sanae::AnalyzeCompetition(Atot, Btot, Ttot, Kd_AT, Kd_BT);
		std::cout.rdbuf(old_buf);

		bool flags_restored = (std::cout.flags() == flags_before);
		bool precision_restored = (std::cout.precision() == 3);
		bool has_header = captured.str().find("Protein Competition Analysis") != std::string::npos;
		bool has_fractions = captured.str().find("Target fractions") != std::string::npos;

		std::cout.precision(precision_before);

		assert(has_header && has_fractions);
		assert(flags_restored);
		assert(precision_restored);
		std::cout << "Output Content Check: "
				  << ((has_header && has_fractions) ? "PASSED" : "FAILED") << "\n";
		std::cout << "Stream State Restored Check: "
				  << ((flags_restored && precision_restored) ? "PASSED" : "FAILED")
				  << " (flags and precision unchanged after AnalyzeCompetition)\n";
	}

	std::cout << "\nAll tests passed! competition_utils (2:1 competition) is solid.\n";
	return 0;
}