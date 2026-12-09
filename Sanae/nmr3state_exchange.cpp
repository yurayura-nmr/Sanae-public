#include "nmr3state_exchange.h"
#include "State.h"
#include "Solution.h"

void nmr3stateExchange(
	double k_ab, double k_ba,
	double k_bc, double k_cb,
	double cs_A, double cs_B, double cs_C,
	double r2_A, double r2_B, double r2_C,
	double mag_A, double mag_B, double mag_C,
	double dt, int steps, int print_every,
	const std::string& filename, char nucleus)
{
	Sanae::Environment Avance700;
	Avance700.SetGamma(nucleus);
	Avance700.DisplayInfo();

	Sanae::State Free, Intermediate, Bound;

	Free.SetName("State A (Free)");
	Free.SetR2(r2_A);
	Free.SetID(0);
	Free.SetCS_ppm(cs_A, Avance700);
	Free.SetInitMag(mag_A);

	Intermediate.SetName("State B (Intermediate)");
	Intermediate.SetR2(r2_B);
	Intermediate.SetID(1);
	Intermediate.SetCS_ppm(cs_B, Avance700);
	Intermediate.SetInitMag(mag_B);

	Bound.SetName("State C (Bound)");
	Bound.SetR2(r2_C);
	Bound.SetID(2);
	Bound.SetCS_ppm(cs_C, Avance700);
	Bound.SetInitMag(mag_C);

	Free.DisplayInfo();
	Intermediate.DisplayInfo();
	Bound.DisplayInfo();

	// Linear topology: A <-> B <-> C, no direct A <-> C
	Sanae::Solution Solution(3);
	Solution.SetCrossterm(k_ab, Free, Intermediate);
	Solution.SetCrossterm(k_ba, Intermediate, Free);
	Solution.SetCrossterm(k_bc, Intermediate, Bound);
	Solution.SetCrossterm(k_cb, Bound, Intermediate);

	// Diagonal: total outgoing rate of each state (B leaves to both A and C)
	Solution.SetDiagonaltermsThreeState(k_ab, k_ba + k_bc, k_cb,
		Free, Intermediate, Bound);

	Solution.SetOutputFilename(filename);

	Solution.SetMethod(1);
	Solution.SetPF(print_every);
	Solution.SetDT(dt);
	Solution.SetSteps(steps);
	Solution.DisplayInfo();

	Solution.SetupThreeState(Free, Intermediate, Bound);
}
