# Monte Carlo study of 3D ℤ₂ lattice gauge theory

**Confinement, Wilson loops and statistical error analysis in a discrete gauge model.**

This computational physics project implements Metropolis updates on a periodic cubic lattice and investigates how gauge-invariant Wilson loops distinguish confined and deconfined regimes.

[![Build and numerical checks](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/build.yml/badge.svg)](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/build.yml) [![Analysis checks](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/analysis.yml/badge.svg)](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/analysis.yml)

## Scientific results

| Confined regime (β = 0.72) | Deconfined regime (β = 0.80) |
| --- | --- |
| ![Area-law fit](figures/area_law_beta072.png) | ![Perimeter-law fit](figures/perimeter_law_beta080.png) |
| Area-law comparison | Perimeter-law comparison |

The figures document the original numerical study. They are illustrative historical results, not automatically reproduced by the current source snapshot.

## Model and methods

The link variables take values in ℤ₂, and the action is constructed from products of links around elementary plaquettes. The study considers:

- Metropolis sampling, periodic boundary conditions and hot/cold initialization.
- Wilson loops in the three lattice planes and area/perimeter-law fits.
- Thermalization diagnostics, autocorrelation-aware jackknife blocking and a variance-reduced observable.

![Jackknife blocking comparison at beta 0.80](figures/jackknife_beta080_sequential_sweep0.png)

For derivations, additional figures and the original numerical methodology, see [technical notes](docs/technical_notes.md).

## Repository and current reproducibility

| Path | Contents |
| --- | --- |
| [src/](src/) | C simulation, lattice initialization, updates and measurements |
| [include/](include/) | Model declarations and lattice parameters |
| [analysis/](analysis/) | Python plotting and fitting scripts |
| [figures/](figures/) | Historical numerical results |

### Build and check

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

On Linux, run `./build/ising_gauge --quick`; on Windows with a Visual Studio generator use `build\Release\ising_gauge.exe --quick`. The quick run has a fixed seed and reduced workload; it is a software check, not an equilibrated physics experiment. Run without `--quick` for the original substantial workload. The standalone analysis scripts are now invoked manually rather than by legacy paths.

The invariant test checks ordered-lattice energy, periodic Wilson loops, local versus total energy changes and energy conservation under overrelaxation. CI is configured for Linux and Windows; passing these checks does not validate historical statistical estimates.

### Automated post-processing

```bash
python -m pip install -r analysis/requirements.txt
python analysis/fit_wilson.py path/to/wilson_loop_data.txt --output fits
python analysis/plot_thermalization.py path/to/thermalization_data.txt --output thermalization.png
```

The fit compares both laws on the same loop sizes, uses the input uncertainties as diagonal weights and writes a JSON report plus a plot. Use `--min-size` and `--max-size` to define a fit window. Zero-error rows are excluded and reported. The fit does not assume the observations are positive, and the plot uses a linear axis. The legacy scripts remain available.

Input errors from the present C driver are naive rather than configuration-blocked; the fitted uncertainties and chi-square are illustrative until correlated uncertainties are supplied. Raw historical data are not bundled.

## Validation priorities

Before using this snapshot for new quantitative results, validate statistical uncertainties using configuration-level blocking. The current output's naive standard errors are not autocorrelation-corrected. The variance from overlapping spatial loops should not be treated as independent of temporal fluctuations without justification.

[Technical notes](docs/technical_notes.md) · [Source code](src/)
