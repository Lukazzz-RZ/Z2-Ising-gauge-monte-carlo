# Monte Carlo study of 3D ℤ₂ lattice gauge theory

**Confinement, Wilson loops and statistical error analysis in a discrete gauge model.**

This computational physics project implements Metropolis updates on a periodic cubic lattice and investigates how gauge-invariant Wilson loops distinguish confined and deconfined regimes.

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

The current C snapshot uses Windows-specific directory calls and contains unresolved type/declaration issues; a verified build and a short reproducible simulation are not yet provided. The default configuration in the source uses L = 24, β = 0.80, and a substantial measurement workload. The executable also refers to legacy Python script paths.

The standalone Python analysis scripts can be used as starting points for analysing compatible data:

```bash
python -m pip install numpy matplotlib scipy
python analysis/check_area_law.py path/to/wilson_loop_data.txt
python analysis/check_perimeter_law.py path/to/wilson_loop_data.txt
python analysis/check_thermalization.py path/to/thermalization_data.txt
```

Inspect the expected data format in each script. Raw data behind the historical figures and an end-to-end reproduction pipeline are not currently bundled.

## Validation priorities

Before using this snapshot for new quantitative results, verify the acceptance-probability types, Wilson-loop buffer types and declarations; compare local energy changes with direct energy differences; and validate statistical uncertainties using configuration-level blocking. The variance from overlapping spatial loops should not be treated as independent of temporal fluctuations without justification.

[Technical notes](docs/technical_notes.md) · [Source code](src/)
