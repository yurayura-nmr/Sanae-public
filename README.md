# SANAE
**Simulation Ab Initio for NMR, Anisotropy, and Exchange**

SANAE is a C++ toolkit for biomolecular biophysics simulation and experimental planning.

> **Status: migration in progress**
> SANAE started as an in-house tool and is being published module by module, each with its own test.
> The command-line program and its input files are not here yet. For now, the modules are used from C++.

> **Note**
> I started this project to explore how magnetization changes in NMR experiments.
> The analytical equations, while often elegant, rely on approximations, and it is tough to keep track of which equation remains valid in which regime.
> SANAE's NMR FID simulations therefore integrate the Bloch-McConnell equations numerically in the time domain.
> Some other modules (for example the Carver-Richards equation) do use analytical expressions.

## What is available

| Area | Modules (in `Sanae/`) |
|---|---|
| NMR exchange and relaxation | `nmr2state_exchange`, `nmr3state_exchange`, `bloch_relax`, `zz_exchange`, `r1_inversion_recovery` |
| Relaxation dispersion | `cpmg_utils`, `cpmg_3state` |
| Hydrogen exchange | `cleanex_utils` |
| Binding equilibria | `binding_utils`, `competition_utils`, `heterobivalent_utils` |
| Building blocks | `Environment`, `State`, `Solution`, `RungeKutta`, `numerical_solvers`, `noise`, `fileio` |

Each header documents its functions, parameters and units.

## Building and running a test

You need a C++17 compiler. [Eigen](https://eigen.tuxfamily.org) is included in `include/eigen3`.

The first lines of each file in `Sanae/tests` give its build command. Run it from `Sanae/tests`, after creating a `bin` folder there. For example:

```bash
cd Sanae/tests
mkdir -p bin
g++ -std=c++17 -Wall -I../../include/eigen3/ -o bin/test_zz_exchange ../zz_exchange.cpp ../RungeKutta.cpp test_zz_exchange.cpp
./bin/test_zz_exchange
```

The tests use `assert`, so do not build them with `-DNDEBUG`.

## License

SANAE is released under the [MIT License](LICENSE). Eigen, in `include/eigen3`, is a separate project under its own license; see the notices in its files.

No citation is required. A link to this repository is appreciated.
