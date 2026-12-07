//  g++ -std=c++17 -Wall -I../../include/eigen3/ -o bin/test_nmr2state_exchange ../nmr2state_exchange.cpp ../Solution.cpp ../State.cpp ../Environment.cpp ../RungeKutta.cpp ../fileio.cpp test_nmr2state_exchange.cpp

#include "../nmr2state_exchange.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

struct Point
{
	double re, im;
};

// Reads the data lines (non-comment) of a magnetization file.
static std::vector<Point> readFile(const std::string &filename, std::vector<std::string> &header)
{
	std::vector<Point> out;
	std::ifstream f(filename);
	std::string line;
	while (std::getline(f, line))
	{
		if (!line.empty() && line[0] == '#')
		{
			header.push_back(line);
			continue;
		}
		std::stringstream ss(line);
		Point p;
		if (ss >> p.re >> p.im)
			out.push_back(p);
	}
	return out;
}

int main()
{
	std::cout << "=== Testing nmr2stateExchange ===\n";

	const double dt = 1e-4;
	const int steps = 2000;
	const int pf = 100;

	// -------------------------------------------------------------
	std::cout << "\n--- Identical states: M+ must decay as exp(-R2 t), independent of exchange ---\n";
	{
		const double r2 = 10.0, mA = 0.55, mB = 0.34;
		const char *fn = "test_nmr2_identical.txt";
		nmr2stateExchange(200, 200, 0.0, 0.0, r2, r2, mA, mB, dt, steps, pf, fn, 'N');

		std::vector<std::string> header;
		std::vector<Point> d = readFile(fn, header);

		assert(header.size() == 4);
		assert(header[1].find("dt = 0.0001") != std::string::npos);
		assert(header[2].find("steps = 2000") != std::string::npos);
		assert(header[3].find("print_every = 100") != std::string::npos);
		assert(d.size() == (size_t)(steps / pf));

		assert(std::abs(d[0].re - (mA + mB)) < 1e-9);
		assert(std::abs(d[0].im) < 1e-9);

		for (size_t k = 0; k < d.size(); ++k)
		{
			double t = k * pf * dt;
			double expected = (mA + mB) * std::exp(-r2 * t);
			assert(std::abs(d[k].re - expected) < 1e-4);
			assert(std::abs(d[k].im) < 1e-6);
		}
		std::cout << "Identical-state decay: PASSED (" << d.size() << " points)\n";
		std::remove(fn);
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Different shifts: signal is complex and bounded by initial M+ ---\n";
	{
		const char *fn = "test_nmr2_shift.txt";
		nmr2stateExchange(20, 20, 0.0, 1.0, 10.0, 10.0, 0.55, 0.34, dt, steps, pf, fn, 'N');

		std::vector<std::string> header;
		std::vector<Point> d = readFile(fn, header);
		assert(d.size() == (size_t)(steps / pf));

		bool has_imag = false;
		for (const Point &p : d)
		{
			double mag = std::sqrt(p.re * p.re + p.im * p.im);
			assert(std::isfinite(mag));
			assert(mag <= 0.89 + 1e-9);
			if (std::abs(p.im) > 1e-3)
				has_imag = true;
		}
		assert(has_imag);
		std::cout << "Shifted states: PASSED\n";
		std::remove(fn);
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Nucleus changes the Hz-per-ppm conversion ---\n";
	{
		const char *fnN = "test_nmr2_nuc_N.txt";
		const char *fnH = "test_nmr2_nuc_H.txt";
		nmr2stateExchange(20, 20, 0.0, 1.0, 10.0, 10.0, 0.55, 0.34, dt, steps, pf, fnN, 'N');
		nmr2stateExchange(20, 20, 0.0, 1.0, 10.0, 10.0, 0.55, 0.34, dt, steps, pf, fnH, 'H');

		std::vector<std::string> hN, hH;
		std::vector<Point> dN = readFile(fnN, hN);
		std::vector<Point> dH = readFile(fnH, hH);
		assert(dN.size() == dH.size() && dN.size() > 2);

		// t=0 identical, later points differ
		assert(std::abs(dN[0].re - dH[0].re) < 1e-9);
		bool differs = false;
		for (size_t k = 1; k < dN.size(); ++k)
			if (std::abs(dN[k].re - dH[k].re) > 1e-3 || std::abs(dN[k].im - dH[k].im) > 1e-3)
				differs = true;
		assert(differs);
		std::cout << "Nucleus dependence: PASSED\n";
		std::remove(fnN);
		std::remove(fnH);
	}

	std::cout << "\nAll nmr2stateExchange tests passed.\n";
	return 0;
}
