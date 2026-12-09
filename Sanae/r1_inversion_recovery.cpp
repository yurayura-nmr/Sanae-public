#include "r1_inversion_recovery.h"
#include "State.h"
#include "Solution.h"

namespace Sanae
{
	Eigen::MatrixXcd R1_inversion_recovery(double R1, double R2, double CSppm, double tau, char nucleus, const std::string &output_filename, bool verbose)
	{
		/*
		Inversion recovery of a single spin with longitudinal relaxation rate R1:

		  180 degree pulse  - delay tau -  90 degree pulse  - acquisition

		With complete inversion and Meq = 1, the longitudinal magnetization after
		the delay is

		  Mz(tau) = 1 - 2 * exp(-R1 * tau)

		The 90 degree pulse turns Mz(tau) into the initial transverse
		magnetization of the FID, which is negative for tau < ln(2) / R1.
		*/

		// --- NMR environment ----------------------------------------------------
		Sanae::Environment env;
		env.SetGamma(nucleus); // User chooses nucleus (H, N, C, etc.)
		env.DisplayInfo();

		// --- Define the single spin state --------------------------------------
		Sanae::State A;

		A.SetID(0);
		A.SetName("Single spin prepared by inversion recovery");
		A.SetR1(R1);
		A.SetR2(R2);
		A.SetCS_ppm(CSppm, env);

		double Mx_iR = 1.0 - 2.0 * std::exp(-tau * R1);

		// Set magnetization at end of inversion recovery for simulation in transverse
		A.SetInitMag(Mx_iR);
		A.DisplayInfo_R1(tau);

		// --- Numerical simulation setup ----------------------------------------
		Sanae::Solution Solution(1); // Use 1-state integrator
		Solution.SetVerbose(verbose);
		Solution.SetNumericPars();	 // Integration parameters		
		Solution.SetupOneState(A);	 // TODO: rename / change return type -- see header @todo

		return Solution.GetLastMagnetization();
	}
}