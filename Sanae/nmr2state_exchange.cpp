#include "nmr2state_exchange.h"
#include "State.h"
#include "Solution.h"

void nmr2stateExchange(
	double k_ab, double k_ba,
	double cs_free, double cs_bound,
	double r2_free, double r2_bound,
	double mag_free, double mag_bound,
	double dt, int steps, int print_every,
	const std::string& filename, char nucleus)
{
	Sanae::Environment Avance700;
	Avance700.SetGamma(nucleus);
	Avance700.DisplayInfo();

	Sanae::State Free, Bound;

	Free.SetName("Free protein [A]");
	Free.SetR2(r2_free);
	Free.SetID(0);
	Free.SetCS_ppm(cs_free, Avance700);
	Free.SetInitMag(mag_free);

	Bound.SetName("Bound protein (specific, non-specific, encounter-complex etc.) [B*]");
	Bound.SetR2(r2_bound);
	Bound.SetID(1);
	Bound.SetCS_ppm(cs_bound, Avance700);
	Bound.SetInitMag(mag_bound);

	Free.DisplayInfo();
	Bound.DisplayInfo();

	Sanae::Solution Solution(2);
	Solution.SetCrossterm(k_ab, Free, Bound);
	Solution.SetCrossterm(k_ba, Bound, Free);
	Solution.SetDiagonaltermsTwoState(k_ab, k_ba, Free, Bound);

	Solution.SetOutputFilename(filename);

	Solution.SetMethod(1);
	Solution.SetPF(print_every);
	Solution.SetDT(dt);
	Solution.SetSteps(steps);

	// Display after the setters so the printed values are the ones used
	Solution.DisplayInfo();

	Solution.SetupTwoState(Free, Bound);
}
