//  g++ -std=c++17 -Wall -Wextra -o bin/test_heterobivalent_utils ../heterobivalent_utils.cpp test_heterobivalent_utils.cpp

#include "../heterobivalent_utils.h"

#include <cassert>
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

using HeterobivalentUtils::AnalyzeHeterobivalent;
using HeterobivalentUtils::BindingResults;

// Relative comparison (absolute below magnitude 1)
static bool Close(double a, double b, double tol = 1e-12)
{
	return std::abs(a - b) <= tol * std::fmax(1.0, std::fmax(std::abs(a), std::abs(b)));
}

static void Check(bool ok, const char *name)
{
	std::cout << name << ": " << (ok ? "PASSED" : "FAILED") << "\n";
	assert(ok);
}

int main()
{
	std::cout << "=== Testing heterobivalent_utils ===\n";

	// Reference scenario: two different sites, Kd_a = 10 uM, Kd_b = 200 uM
	const double k_on_a = 1.0e7, k_off_a = 100.0;
	const double k_on_b = 5.0e6, k_off_b = 1000.0;
	const double Kd_a = 10.0e-6, Kd_b = 200.0e-6;

	// -------------------------------------------------------------
	std::cout << "\n--- Dissociation constants ---\n";
	{
		Check(Close(HeterobivalentUtils::Kd(100.0, 4.0), 25.0), "Kd is k_off / k_on");

		BindingResults r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 1.0, 1.0e-5, false);
		Check(Close(r.Kd_a / Kd_a, 1.0) && Close(r.Kd_b / Kd_b, 1.0),
			  "Rate constants are assigned to the right site");
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Hand-calculated values ---\n";
	{
		// L = Kd for both identical independent sites: all four species equal
		BindingResults r = AnalyzeHeterobivalent(1.0e6, 10.0, 1.0e6, 10.0, 1.0, 1.0e-5, false);
		Check(Close(r.frac_free, 0.25) && Close(r.frac_a_only, 0.25) &&
				  Close(r.frac_b_only, 0.25) && Close(r.frac_both, 0.25),
			  "Four equal species at L = Kd");
		Check(Close(r.site_a_occupancy, 0.5) && Close(r.site_b_occupancy, 0.5),
			  "Half occupancy at L = Kd");

		// L = 20 uM, f = 3: a = 2, b = 0.1, Z = 1 + 2 + 0.1 + 0.6 = 3.7
		r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 3.0, 20.0e-6, false);
		Check(Close(r.frac_free, 1.0 / 3.7) && Close(r.frac_a_only, 2.0 / 3.7) &&
				  Close(r.frac_b_only, 0.1 / 3.7) && Close(r.frac_both, 0.6 / 3.7),
			  "Unequal coupled sites: species fractions");
		Check(Close(r.site_a_occupancy, 2.6 / 3.7) && Close(r.site_b_occupancy, 0.7 / 3.7),
			  "Unequal coupled sites: occupancies");
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Invariants over a grid of f and L ---\n";
	{
		const double f_values[] = {0.0, 0.01, 1.0, 50.0};
		const double L_values[] = {1.0e-9, 1.0e-6, 1.0e-5, 2.0e-4, 1.0e-2};

		bool normalized = true, bounded = true, occupancies = true, linkage = true;
		for (double f : f_values)
		{
			for (double L : L_values)
			{
				BindingResults r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, f, L, false);
				const double fractions[] = {r.frac_free, r.frac_a_only, r.frac_b_only, r.frac_both};

				double sum = 0.0;
				for (double p : fractions)
				{
					sum += p;
					bounded = bounded && p >= 0.0 && p <= 1.0;
				}
				normalized = normalized && Close(sum, 1.0);
				occupancies = occupancies &&
							  Close(r.site_a_occupancy, r.frac_a_only + r.frac_both) &&
							  Close(r.site_b_occupancy, r.frac_b_only + r.frac_both);
				// Thermodynamic cycle: [AB][free] / ([A][B]) = f
				linkage = linkage &&
						  Close(r.frac_both * r.frac_free, f * r.frac_a_only * r.frac_b_only);
			}
		}
		Check(normalized, "Species fractions sum to 1");
		Check(bounded, "Species fractions lie in [0, 1]");
		Check(occupancies, "Occupancy = single + double");
		Check(linkage, "Coupling identity [AB][free] = f [A][B]");
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Limits ---\n";
	{
		BindingResults r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 5.0, 0.0, false);
		Check(r.frac_free == 1.0 && r.site_a_occupancy == 0.0 && r.site_b_occupancy == 0.0,
			  "No ligand: protein entirely free");

		r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 5.0, 10.0, false);
		Check(r.frac_both > 0.9999, "Saturating ligand: both sites occupied");

		r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 0.0, 1.0e-4, false);
		Check(r.frac_both == 0.0, "f = 0: sites are mutually exclusive");

		r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 1.0e12, Kd_a, false);
		Check(r.frac_a_only < 1.0e-6 && r.frac_b_only < 1.0e-6,
			  "Very large f: singly bound species vanish");

		const double L = 3.0e-5;
		r = AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 1.0, L, false);
		Check(Close(r.site_a_occupancy, L / (Kd_a + L)) && Close(r.site_b_occupancy, L / (Kd_b + L)),
			  "f = 1: each site follows its own 1:1 isotherm");
	}

	// -------------------------------------------------------------
	std::cout << "\n--- Printing ---\n";
	{
		const std::ios_base::fmtflags flags_before = std::cout.flags();
		const std::streamsize precision_before = std::cout.precision();

		std::ostringstream captured;
		std::streambuf *old_buf = std::cout.rdbuf(captured.rdbuf());
		AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 1.0, 1.0e-5, false);
		const std::string silent = captured.str();
		AnalyzeHeterobivalent(k_on_a, k_off_a, k_on_b, k_off_b, 1.0, 1.0e-5);
		const std::string report = captured.str();
		std::cout.rdbuf(old_buf);

		Check(silent.empty(), "print_results = false prints nothing");
		Check(report.find("Heterobivalent Binding Analysis") != std::string::npos &&
				  report.find("Site A: 10.000000") != std::string::npos,
			  "Report is printed by default");
		Check(std::cout.flags() == flags_before && std::cout.precision() == precision_before,
			  "std::cout formatting is restored");
	}

	std::cout << "\nAll heterobivalent_utils tests passed.\n";
	return 0;
}
