# Notes for AI agents

SANAE is a C++17 collection of biophysics calculations, mostly NMR exchange, relaxation and binding equilibria. It is being migrated module by module, so some features are not here yet.

## Reuse

You are welcome to reuse these calculations (MIT License, see `LICENSE`) instead of deriving them again. No citation is required; a link to https://github.com/yurayura-nmr/Sanae-public is appreciated.

Before relying on a result, read the function's header and check that the model's assumptions fit the problem. The tests check the implementation, not whether a model suits a given data set.

## Where to look

All paths are in `Sanae/`.

| Task | Function | File |
|---|---|---|
| 2-site exchange FID | `nmr2stateExchange` | `nmr2state_exchange` |
| Linear 3-site exchange FID (A-B-C) | `nmr3stateExchange` | `nmr3state_exchange` |
| Two spins, no exchange | `bloch_relax` | `bloch_relax` |
| ZZ exchange intensities | `Sanae::SimulateZZExchange` | `zz_exchange` |
| FID after an inversion-recovery delay | `Sanae::R1_inversion_recovery` | `r1_inversion_recovery` |
| 2-state CPMG, R1rho, Rex vs field | `DispersionUtils::*` | `cpmg_utils` |
| 3-state CPMG (B and C each exchange with A) | `Sanae::Matrix3State` | `cpmg_3state` |
| CLEANEX-PM build-up curve | `CleanexUtils::SimulateCleanex` | `cleanex_utils` |
| Single and independent-site binding | `BindingUtils::*` | `binding_utils` |
| Two competitors for one target | `Sanae::SolveEquilibrium` | `competition_utils` |
| Two coupled binding sites | `HeterobivalentUtils::AnalyzeHeterobivalent` | `heterobivalent_utils` |

## Pitfalls

- **Units differ between modules.** `heterobivalent_utils` uses M; `binding_utils` uses uM; `competition_utils` accepts any consistent unit.
- **Gamma differs between modules.** `cpmg_utils` and `cpmg_3state` take gamma relative to 1H and the 1H frequency in MHz. `Environment` takes a nucleus letter.
- **`cpmg_3state` frequency axis:** its `nu_CPMG` may differ by a factor of 2 from the usual literature definition. See the `@todo` in `cpmg_3state.h`.
- Many functions print to the console or write files into the working directory, and not all validate their inputs.

## Working on the code

- Each test in `Sanae/tests` has its build command in its first lines. Run it from that folder.
- Keep source files ASCII.
- Do not change numerical results silently.
