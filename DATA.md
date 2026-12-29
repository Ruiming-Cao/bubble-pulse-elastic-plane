# Inputs, numerical data and figure index

[Return to the project](README.md) · [Read the paper](manuscript.pdf)

## Analytic inputs

The source is specified analytically. No measurement files are required. Let $\tau=s/T$. The prescribed volume flux is $Q_0(\cos\tau-\cos3\tau)$ for $0<\tau<\pi$ and zero elsewhere. The volume increment during the event is $(4Q_0 T/3)\sin^3\tau$. This defines both the time history and its spectrum, including values between sampled points.

- [Model and conventions](paper/model.tex) define $x=2kh$, $a=1+\rho_b/\rho$ and $\mu=m/(2\rho h)$.
- [Baseline pulse](paper/pulse.tex) defines $d=DT/(2\rho h)$ and $\epsilon=KT^2/(2\rho h)$ and uses $a=1$, $\mu=0$.
- [Spatial quadrature](code/pulse_kernel.py), [spectral quadrature](code/branch.py) and [time-domain calculation](code/time_domain.py) give complementary evaluations.
- [Dimensional example](paper/experiment.tex) and [observation-window calculation](code/window_mass.py) specify the illustrative scales for table 2. No laboratory observations enter that table.

Positive $J$ points away from the plane. The work $w$ includes all subsequent relaxation unless a time window is specified. A zero in `dp_or_zero` denotes the right-hand limit over positive damping. Heat at exactly zero damping vanishes. A NaN in `dn` indicates that the search found no neutral root.

## Map from results to scripts

| Result | Generator | Source quantities |
|---|---|---|
| [Figure 1](figures/Fig1.pdf) | [illustrations.py](code/illustrations.py) | Geometry, analytic work density and the transfer function |
| [Figure 2](figures/Fig2.pdf) | [illustrations.py](code/illustrations.py) | Pulse response, resistance sweep and low-stiffness branch |
| [Figure 3](figures/Fig3.pdf) | [illustrations.py](code/illustrations.py) | Wave residue and finite-time heat, computed directly from the kernels |
| [Figure 4](figures/Fig4.pdf) and [graphical abstract](Graphical_Abstract.jpg) | [branch_figures.py](code/branch_figures.py) | Signed density, `balance.csv` and `two_windows.csv` |
| [Figure 5](figures/Fig5.pdf) | [branch_figures.py](code/branch_figures.py) | `branches.csv`, `near_return.csv` and `stiff_limit.csv` |
| [Figure 6](figures/Fig6.pdf) | [branch_figures.py](code/branch_figures.py) | `slope_kernel.csv`, `slope_parts.csv`, `band.csv` and `stiff_tail.csv` |
| [Figure 7](figures/Fig7.pdf) | [illustrations.py](code/illustrations.py) | Analytic harmonic traces and spectral constraints |
| Table 1 | [acoustic.py](code/acoustic.py) | [Propagation test](data/acoustic.csv) |
| Table 2 | [window_mass.py](code/window_mass.py) | [Dimensional values and heat collection](data/window_mass.txt) |

Run [reproduce.py](reproduce.py) to resolve dependencies in order. The branch calculation supplies the high-stiffness ratios used in the mechanism calculation. Some plots evaluate continuum formulas on their own grids, so the drawing code is part of the data definition.

## Numerical tables

The following counts exclude header rows. The first line of each CSV gives the exact field names.

| Data | Rows | Program |
|---|---:|---|
| [acoustic.csv](data/acoustic.csv) | 5 | [acoustic.py](code/acoustic.py) |
| [balance.csv](data/balance.csv) | 79 | [mechanism.py](code/mechanism.py) |
| [band.csv](data/band.csv) | 3040 | [mechanism.py](code/mechanism.py) |
| [branches.csv](data/branches.csv) | 391 | [branch.py](code/branch.py) |
| [fixed_pulse.csv](data/fixed_pulse.csv) | 30 | [extension.py](code/extension.py) |
| [near_return.csv](data/near_return.csv) | 453 | [branch_figures.py](code/branch_figures.py) |
| [pulse.csv](data/pulse.csv) | 10 | [illustrations.py](code/illustrations.py) |
| [pulse_variants.csv](data/pulse_variants.csv) | 3 | [branch.py](code/branch.py) |
| [resistance.csv](data/resistance.csv) | 1280 | [illustrations.py](code/illustrations.py) |
| [scan_counts.csv](data/scan_counts.csv) | 391 | [branch.py](code/branch.py) |
| [slope_kernel.csv](data/slope_kernel.csv) | 601 | [mechanism.py](code/mechanism.py) |
| [slope_parts.csv](data/slope_parts.csv) | 164 | [mechanism.py](code/mechanism.py) |
| [sound_slopes.csv](data/sound_slopes.csv) | 4 | [branch.py](code/branch.py) |
| [stiff_limit.csv](data/stiff_limit.csv) | 12 | [branch.py](code/branch.py) |
| [stiff_tail.csv](data/stiff_tail.csv) | 15 | [mechanism.py](code/mechanism.py) |
| [stiffness.csv](data/stiffness.csv) | 173 | [illustrations.py](code/illustrations.py) |
| [two_windows.csv](data/two_windows.csv) | 203 | [mechanism.py](code/mechanism.py) |

All CSV files have headers. Stiffness, resistance, time, frequency, work and impulse use the dimensionless variables of the paper.

- `branches.csv` contains the selected work and impulse and the right-limit values. NaN denotes a missing neutral root. A zero peak coordinate denotes the right-limit choice. `scan_counts.csv` records detected sign changes at 391 stiffnesses. The two grid maxima omit root refinement. `near_return.csv` contains both work w and its analytic derivative g for the three stiffnesses in figure 5(c). The panel displays 1000 times g through d = 1.6.
- `slope_parts.csv` gives the three **signed** integrals. Negate the middle column of contributions for the denominator in figure 6(b). `slope_kernel.csv` tabulates the unattenuated integrand. `band.csv` and `stiff_tail.csv` provide panels (c) and (d).
- `stiff_limit.csv` compares a stationary point found by the frequency integral, the two-term objective and the first perturbation of the ratio. The largest stiffnesses are mathematical tests. `fixed_pulse.csv` gives extended cases for two pulses and three pairs of mass and backing parameters. These are numerical stationary ratios.
- `balance.csv` gives the contributions at neutral resistance. `two_windows.csv` separates heat during and after the pulse. `pulse_variants.csv` and `sound_slopes.csv` give numerical tests of pulse asymmetry and finite propagation speed.
- `pulse.csv`, `stiffness.csv` and `resistance.csv` underlie the low-stiffness plots. `acoustic.csv` provides table 1, and `window_mass.txt` includes the dimensional data for table 2.

## Logs and certificates

Each of the 19 executed programs writes one log named `data/<program>.txt`. The [JSON certificate](data/certificates.json) is the additional machine-readable output. The ten proof logs and this certificate form the proof-only verification set defined in [verify_release.py](verify_release.py).

- [Coincidence](data/single_coincidence.txt), [loss](data/terminal_peak.txt), [return](data/return_proof.txt), [endpoint count](data/endpoint_count.txt), [gap exclusion](data/gap_proof.txt) and [limiting profile](data/limit_proof.txt) support appendix B.
- [Baseline](data/certificate.txt), [stationary contacts](data/stationary.txt), [harmonic tests](data/harmonic.txt) and [half-space tests](data/halfspace.txt) cover the supporting inequalities.
- [Time integration](data/time_domain.txt), [mechanism](data/mechanism.txt), [dispersion](data/dispersion_check.txt) and [pulse variants](data/extension.txt) give additional numerical checks.
