//  g++ -std=c++17 -Wall -I../../include/eigen3/ -o bin/test_nmr3state_exchange ../nmr3state_exchange.cpp ../nmr2state_exchange.cpp ../Solution.cpp ../State.cpp ../Environment.cpp ../RungeKutta.cpp ../fileio.cpp test_nmr3state_exchange.cpp

#include "../nmr3state_exchange.h"
#include "../nmr2state_exchange.h"
#include "../Environment.h"

#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>

#include <cassert>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using cd = std::complex<double>;

// Reads the data lines (non-comment) of a magnetization file.
static std::vector<cd> readFile(const std::string &filename)
{
	std::vector<cd> out;
	std::ifstream f(filename);
	std::string line;
	while (std::getline(f, line))
	{
		if (!line.empty() && line[0] == '#')
			continue;
		std::stringstream ss(line);
		double re, im;
		if (ss >> re >> im)
			out.push_back(cd(re, im));
	}
	return out;
}

struct Params
{
	double k_ab, k_ba, k_bc, k_cb;
	double cs_A, cs_B, cs_C;
	double r2_A, r2_B, r2_C;
	double m_A, m_B, m_C;
	char nucleus;
};

// Compares the file against M+(t) = sum(exp(A t) M0), with A written out here
// independently of the Solution class.
static void checkAgainstExact(const std::vector<cd> &d, const Params &p, double spacing)
{
	Sanae::Environment env;
	env.SetGamma(p.nucleus);
	const double rad_per_ppm = 2.0 * std::acos(-1.0) * env.GetSFO1() * 1e-6;

	Eigen::Matrix3cd A;
	A << cd(-p.r2_A - p.k_ab, p.cs_A * rad_per_ppm), p.k_ba, 0.0,
		p.k_ab, cd(-p.r2_B - p.k_ba - p.k_bc, p.cs_B * rad_per_ppm), p.k_cb,
		0.0, p.k_bc, cd(-p.r2_C - p.k_cb, p.cs_C * rad_per_ppm);
	const Eigen::Vector3cd M0(p.m_A, p.m_B, p.m_C);

	for (size_t k = 0; k < d.size(); ++k)
	{
		const Eigen::Matrix3cd At = A * (k * spacing);
		const Eigen::Matrix3cd U = At.exp();
		const cd expected = (U * M0).sum();
		assert(std::abs(d[k] - expected) < 1e-4);
	}
}

int main()
{
	std::cout << "=== Testing nmr3stateExchange ===\n";

	const double dt = 1e-5;
	const int steps = 5000;
	const int pf = 50;

	// -------------------------------------------------------------
	std::cout << "\n--- All rates, shifts and R2 distinct: matches exact solution ---\n";
	for (char nucleus : {'N', 'H', 'C'})
	{
		const Params p = {250, 400, 90, 130, -1.5, 0.5, 2.0, 7, 18, 25, 0.6, 0.3, 0.1, nucleus};
		const char *fn = "test_nmr3_exact.txt";
		nmr3stateExchange(p.k_ab, p.k_ba, p.k_bc, p.k_cb, p.cs_A, p.cs_B, p.cs_C,
						  p.r2_A, p.r2_B, p.r2_C, p.m_A, p.m_B, p.m_C, dt, steps, pf, fn, nucleus);
		const std::vector<cd> d = readFile(fn);
		assert(d.size() == (size_t)(steps / pf));
		checkAgainstExact(d, p, pf * dt);
		std::remove(fn);
	}
	std::cout << "Exact solution (N, H, C): PASSED\n";

	// -------------------------------------------------------------
	std::cout << "\n--- State C decoupled and empty: equals the 2-state module ---\n";
	{
		const char *fn3 = "test_nmr3_reduced.txt";
		const char *fn2 = "test_nmr3_twostate.txt";
		nmr3stateExchange(200, 300, 0, 0, 0.0, 1.0, 6.0, 8, 15, 20, 0.6, 0.4, 0.0, dt, steps, pf, fn3, 'N');
		nmr2stateExchange(200, 300, 0.0, 1.0, 8, 15, 0.6, 0.4, dt, steps, pf, fn2, 'N');
		const std::vector<cd> d3 = readFile(fn3);
		const std::vector<cd> d2 = readFile(fn2);
		assert(d3.size() == (size_t)(steps / pf) && d3.size() == d2.size());
		for (size_t k = 0; k < d3.size(); ++k)
			assert(std::abs(d3[k] - d2[k]) < 1e-6);
		std::cout << "Two-state limit: PASSED\n";
		std::remove(fn3);
		std::remove(fn2);
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Default arguments ---\n";
	{
		const Params p = {432.3, 706.3, 8.8, 27.3, -6, 0, 6, 7, 18, 20, 0.55, 0.34, 0.11, 'N'};
		const char *fn = "magnetization_3state.txt";
		nmr3stateExchange();
		const std::vector<cd> d = readFile(fn);
		assert(d.size() == 2000);
		checkAgainstExact(d, p, 10 * 1e-5);
		std::cout << "Defaults: PASSED\n";
		std::remove(fn);
	}

	std::cout << "\nAll nmr3stateExchange tests passed.\n";
	return 0;
}
