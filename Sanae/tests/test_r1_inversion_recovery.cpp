// g++ -std=c++17 -Wall -I../../include/eigen3/ -o bin/test_r1_inversion_recovery ../r1_inversion_recovery.cpp ../Solution.cpp ../State.cpp ../Environment.cpp ../RungeKutta.cpp ../fileio.cpp test_r1_inversion_recovery.cpp

#include "../r1_inversion_recovery.h"

#include <Eigen/Dense>
#include <iostream>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <string>

int main()
{
	std::cout << "=== Testing Sanae::R1_inversion_recovery ===\n";

	const std::string test_output_file = "test_r1_inversion_recovery_tmp.txt";

	// -------------------------------------------------------------
	std::cout << "\n--- Basic run: default parameters ---\n";
	{
		Eigen::MatrixXcd M = Sanae::R1_inversion_recovery(
			5.0, 7.0, 1.0, 0.1, 'N', test_output_file, false);

		bool nonempty = (M.rows() > 0 && M.cols() > 0);
		assert(nonempty);
		std::cout << "Trace Shape Check: "
				  << (nonempty ? "PASSED" : "FAILED")
				  << " (rows=" << M.rows() << ", cols=" << M.cols() << ")\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Initial magnetization is 1 - 2*exp(-R1*tau) (Meq=1) ---\n";
	{
		const double R1 = 5.0;
		// full inversion, before / at / after the null point, full recovery
		const double null_tau = std::log(2.0) / R1;
		const double taus[] = {0.0, 0.1, null_tau, 0.5, 10.0};
		const double expected[] = {-1.0, 1.0 - 2.0 * std::exp(-0.5), 0.0, 1.0 - 2.0 * std::exp(-2.5), 1.0};

		for (int i = 0; i < 5; ++i)
		{
			Eigen::MatrixXcd M = Sanae::R1_inversion_recovery(
				R1, 7.0, 1.0, taus[i], 'N', test_output_file, false);
			const double actual = M(0, 0).real();
			std::cout << "tau = " << taus[i] << "  expected " << expected[i] << "  actual " << actual << "\n";
			assert(std::abs(actual - expected[i]) < 1e-9);
		}
		std::cout << "Initial Magnetization Check: PASSED\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Larger R1 recovers faster ---\n";
	{
		Eigen::MatrixXcd M_slow = Sanae::R1_inversion_recovery(
			2.0, 7.0, 1.0, 0.1, 'N', test_output_file, false);
		Eigen::MatrixXcd M_fast = Sanae::R1_inversion_recovery(
			20.0, 7.0, 1.0, 0.1, 'N', test_output_file, false);

		assert(M_fast(0, 0).real() > M_slow(0, 0).real());
		std::cout << "R1 Ordering Check: PASSED\n";
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Runs across supported nuclei without crashing ---\n";
	{
		bool all_ok = true;
		for (char nucleus : {'H', 'N', 'C', 'F'})
		{
			Eigen::MatrixXcd M = Sanae::R1_inversion_recovery(
				5.0, 7.0, 1.0, 0.1, nucleus, test_output_file, false);
			if (M.rows() == 0 || M.cols() == 0)
				all_ok = false;
		}
		assert(all_ok);
		std::cout << "Nucleus Sweep Check: "
				  << (all_ok ? "PASSED" : "FAILED")
				  << " (H, N, C, F all produced a trace)\n";
	}

	// -------------------------------------------------------------
	// Cleanup: remove the temp output file created by Solution's
	// internal writeMagnetizationToFile() call.
	std::remove(test_output_file.c_str());

	std::cout << "\nAll tests passed! r1_inversion_recovery.cpp (R1_inversion_recovery) is solid.\n";
	return 0;
}