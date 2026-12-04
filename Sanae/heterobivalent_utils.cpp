#include "heterobivalent_utils.h"

#include <iomanip>
#include <iostream>

namespace HeterobivalentUtils
{
	namespace
	{
		// Print the report, leaving the formatting state of std::cout unchanged.
		void printReport(const BindingResults &results,
						 double k_on_a, double k_off_a,
						 double k_on_b, double k_off_b,
						 double f, double L)
		{
			const std::ios_base::fmtflags flags = std::cout.flags();
			const std::streamsize precision = std::cout.precision();

			std::cout << std::fixed << std::setprecision(6);
			std::cout << "\n=== Heterobivalent Binding Analysis ===\n";
			std::cout << "Input Parameters:\n";
			std::cout << " k_on_a:  " << k_on_a << " M^-1 s^-1\n";
			std::cout << " k_off_a: " << k_off_a << " s^-1\n";
			std::cout << " k_on_b:  " << k_on_b << " M^-1 s^-1\n";
			std::cout << " k_off_b: " << k_off_b << " s^-1\n";
			std::cout << " f:       " << f << " (coupling factor)\n";
			std::cout << " L:       " << L << " M\n";

			std::cout << "\nEquilibrium Constants (Kd):\n";
			std::cout << " Site A: " << results.Kd_a * 1E6 << " μM\n";
			std::cout << " Site B: " << results.Kd_b * 1E6 << " μM\n";

			std::cout << "\nFractional Species Distribution:\n";
			std::cout << " Free (neither bound):    " << results.frac_free << '\n';
			std::cout << " Site A bound only:       " << results.frac_a_only << '\n';
			std::cout << " Site B bound only:       " << results.frac_b_only << '\n';
			std::cout << " Both sites bound:        " << results.frac_both << '\n';

			std::cout << "\nSite Occupancies:\n";
			std::cout << " Site A occupancy:        " << results.site_a_occupancy << '\n';
			std::cout << " Site B occupancy:        " << results.site_b_occupancy << '\n';

			// The four species fractions must add up to one
			const double total = results.frac_free + results.frac_a_only +
								 results.frac_b_only + results.frac_both;
			std::cout << "\nVerification (should = 1.0): " << total << '\n';
			std::cout << "========================================\n\n";

			std::cout.flags(flags);
			std::cout.precision(precision);
		}
	} // anonymous namespace

	double Kd(double k_off, double k_on)
	{
		return k_off / k_on;
	}

	BindingResults AnalyzeHeterobivalent(
		double k_on_a,
		double k_off_a,
		double k_on_b,
		double k_off_b,
		double f,
		double L,
		bool print_results)
	{
		BindingResults results;

		results.Kd_a = Kd(k_off_a, k_on_a);
		results.Kd_b = Kd(k_off_b, k_on_b);

		// Dimensionless ligand concentrations
		const double alpha_a = L / results.Kd_a;
		const double alpha_b = L / results.Kd_b;

		// Binding polynomial (partition function)
		const double Z = 1.0 + alpha_a + alpha_b + f * alpha_a * alpha_b;

		// Species fractions
		results.frac_free = 1.0 / Z;
		results.frac_a_only = alpha_a / Z;
		results.frac_b_only = alpha_b / Z;
		results.frac_both = (f * alpha_a * alpha_b) / Z;

		// Site occupancies
		results.site_a_occupancy = results.frac_a_only + results.frac_both;
		results.site_b_occupancy = results.frac_b_only + results.frac_both;

		if (print_results)
		{
			printReport(results, k_on_a, k_off_a, k_on_b, k_off_b, f, L);
		}

		return results;
	}

} // namespace HeterobivalentUtils
