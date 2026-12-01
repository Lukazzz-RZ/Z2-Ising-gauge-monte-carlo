# Monte Carlo study of 3D ℤ₂ lattice gauge theory

**Confinement, Wilson loops and statistical error analysis in a discrete gauge model.**

This computational physics project implements Metropolis updates on a periodic cubic lattice and investigates how gauge-invariant Wilson loops distinguish confined and deconfined regimes.

[![Build and numerical checks](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/build.yml/badge.svg)](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/build.yml) [![Analysis checks](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/analysis.yml/badge.svg)](https://github.com/Lukazzz-RZ/Z2-Ising-gauge-monte-carlo/actions/workflows/analysis.yml)

## Scientific results

| Confined regime (β = 0.72) | Deconfined regime (β = 0.80) |
| --- | --- |
| ![Area-law fit](figures/area_law_beta072_en.svg) | ![Perimeter-law fit](figures/perimeter_law_beta080_en.svg) |
| Area-law comparison | Perimeter-law comparison |

The figures document the original numerical study. English annotation editions preserve the historical plotted data; the unmodified PNGs remain in [`figures/`](figures/). The original study and its analysis are described in the technical notes.

## Physics and methods

For link variables $U_\ell\in\{-1,1\}$, the dimensionless gauge action is $S=-\beta\sum_p\prod_{\ell\in p}U_\ell$. Square Wilson loops probe area-law decay in the confined regime and perimeter-law behaviour in the deconfined regime.

The link variables take values in ℤ₂, and the action is constructed from products of links around elementary plaquettes. The study considers:

- Metropolis sampling, periodic boundary conditions and hot/cold initialization.
- Wilson loops in the three lattice planes and area/perimeter-law fits.
- Thermalization diagnostics, autocorrelation-aware jackknife blocking and a variance-reduced observable.

![Jackknife blocking comparison at beta 0.80](figures/jackknife_beta080_sequential_sweep0_en.svg)

For derivations, additional figures and the original numerical methodology, see [technical notes](docs/technical_notes.md).

## Getting started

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

On Linux, run `./build/ising_gauge --quick`; on Windows with a Visual Studio generator use `build\Release\ising_gauge.exe --quick`. The quick run is a fixed-seed demonstration. Run without `--quick` for the production simulation. Use the Python tools below to analyse the output.

The invariant test checks ordered-lattice energy, periodic Wilson loops, local versus total energy changes and energy conservation under overrelaxation. GitHub Actions verifies these invariants and the demonstration on Linux and Windows.

### Automated post-processing

```bash
python -m pip install -r analysis/requirements.txt
python analysis/fit_wilson.py path/to/wilson_loop_data.txt --output fits
python analysis/plot_thermalization.py path/to/thermalization_data.txt --output thermalization.png
```

The fit compares both laws on the same loop sizes, uses diagonal uncertainties by default and writes a JSON report plus a plot. Use `--min-size` and `--max-size` to define a fit window. The script reports the selected fit window and uses a linear axis, accommodating signed measurements.

The simulation also writes `WilsonConfigs*.txt`, one row per measured configuration, with spatially averaged Wilson loops. Estimate correlated uncertainties using contiguous blocks:

```bash
python analysis/block_wilson.py path/to/WilsonConfigs.txt --block-size 16 --output blocked
python analysis/fit_wilson.py blocked/wilson_blocked.txt --covariance blocked/covariance.npz --output fits
```

The first command saves blocked means, standard errors, full cross-loop covariance and a blocking diagnostic. Choose the block size from error stabilization and retain enough blocks. The second command optionally performs generalized least squares with the full covariance. Covariance validation ensures that the selected matrix matches the input and is positive definite and sufficiently well conditioned. The `LoopsRed*.txt` output also provides spatial-sampling errors for comparison.

## Critical-region finite-volume pilot

A separate executable scans the mean plaquette and specific heat per lattice site for several couplings near the reference infinite-volume critical coupling beta_c ≈ 0.7614133 (from the 3D Ising duality; see Bonati et al., *Multicritical point of the three-dimensional Z2 gauge Higgs model*, 2022). The default production simulation is unchanged.

```bash
cmake -S . -B build8 -DGAUGE_LATTICE_SIZE=8 -DBUILD_TESTING=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build8 --target critical_scan --parallel
python analysis/critical_scan.py build8/critical_scan --output scan8
```

The [workflow](.github/workflows/critical.yml) runs L = 6, 8, 12 with hot and cold starts, retaining the raw plaquette series, blocked standard errors and fluctuation estimates. A sweep is 3L³ randomly chosen link proposals. The short burn-in and eight blocks per chain are pilot settings only: disagreement between starts, autocorrelation and finite-volume shifts must be studied with longer runs before estimating a critical exponent or coupling. Specific heat is a point estimate without a confidence interval.

## Statistical methodology

Production inference uses equilibrated configurations and a stable block-size range. Averaging Wilson loops within each configuration accounts for shared spatial samples; contiguous blocks estimate temporal and cross-observable correlations. The technical notes preserve the historical numerical study.

[Technical notes](docs/technical_notes.md) · [Source code](src/)

## Citation

See [CITATION.cff](CITATION.cff) for software citation metadata.
