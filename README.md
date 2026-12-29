# Kelvin impulse and the return of optimal damping for a bubble pulse near an elastic plane

[Manuscript](manuscript.pdf) · [Research summary](significance.pdf) · [Data and figure index](DATA.md) · [LaTeX source](paper/main.tex)

A prescribed expansion and collapse excite waves on an elastic plane. Long and short waves can cancel each other's contributions to Kelvin impulse while both dissipate energy. As the stiffness increases, the resistance that maximises dissipation first tends to zero and then returns to a positive value. The high-stiffness return occurs because forced motion dissipates energy over an increasingly wide range of wavenumbers.

<p align="center"><img src="Graphical_Abstract.jpg" width="420" alt="Joint density of signed impulse in frequency and wavenumber, with the zero contour separating contributions of opposite sign."></p>

The graphical abstract shows the signed impulse density in figure 4(a). The plotted fields and contour lines come from [branch_figures.py](code/branch_figures.py).

## Main results and scope

| Dimensionless stiffness | Result for the baseline pulse | Evidence |
|---|---|---|
| $\epsilon_\times \approx 1.55133309$ | The neutral resistance coincides with a global work maximum at $d\approx0.715742$. | [Coincidence test](data/single_coincidence.txt) |
| $\epsilon_c \approx 1.79076257$ | The positive optimum disappears. | [First transition](data/terminal_peak.txt) |
| $\epsilon_c\le\epsilon\le\epsilon_r$ | Only the limit as $d\downarrow0$ reaches the supremum over positive resistance. | [Endpoint count](data/endpoint_count.txt) and [216-rectangle exclusion](data/gap_proof.txt) |
| $\epsilon_r \approx 69.50500863$ | A positive optimum returns above this stiffness. | [Second transition](data/return_proof.txt) |
| $\epsilon\to\infty$ | $d_{\mathrm{pk}}/\epsilon\to0.352017755\ldots$ | [Limiting profile](data/limit_proof.txt) |

These values apply to the prescribed pulse in equation (3.3), an incompressible fluid, local springs and dampers, zero sheet mass, prescribed back pressure and heat integrated through relaxation. The proof classifies the existence of positive global maxima. The uniqueness of the crossing stiffness and a complete count of all local stationary points remain open. Section 5.5 states the high-stiffness result for other fixed pulses. The model does not predict damage thresholds.

## Reproduce the study

The [data index](DATA.md) identifies the analytic inputs and the output of every computation. No experimental data, external downloads of input data or GPU are needed. Use a fresh checkout, keep Python assertions enabled and run commands from the repository root. On Windows use a non-system drive. The launcher writes temporary files under `work/` and replaces generated outputs in this checkout.

### Verify the snapshot or rerun the proof calculations

These commands use the Python standard library alone.

```sh
python -B verify_release.py
python -B reproduce.py --proofs
python -B verify_release.py --proofs
```

The ten proof programs generate ten UTF-8 logs and one JSON certificate with LF line endings. The interval test in [gap_proof.py](code/gap_proof.py) takes the most time. Run it alone with `python -B reproduce.py --gap-only`. The `--without-gap` option skips that test, so it cannot verify the global exclusion by itself. The manuscript supplies the analytic reductions and error bounds. These computer-assisted checks have not been formalised in a proof assistant.

### Regenerate all numerical results and figures

The reference build used CPython 3.13.9 on Windows. Install the three pinned dependencies in an isolated Python environment.

```sh
python -m pip install -r requirements.txt
python -B reproduce.py
python -B verify_release.py --proofs
python -B verify_release.py
```

The full run executes 19 programs, including the ten proof checks. It generates all 37 files in `data/`, seven vector figures and the graphical abstract from the source programs. There are no external data dependencies. To test generation from an empty directory, copy just `code/`, `reproduce.py` and `requirements.txt` into a new folder and run the full build there with the same dependencies.

The complete [manifest](SHA256SUMS.txt) verifies byte identity with this snapshot and excludes itself. Floating-point libraries, fonts, image compression and PDF timestamps can change file hashes. Compare numerical outputs and convergence checks separately when the environment differs. Git preserves the line endings written by each CSV generator.

## Build the paper

The manuscript uses the standard LaTeX `article` class, the `plainnat` bibliography style, pdfLaTeX and BibTeX. Install the packages listed in [front.tex](paper/front.tex) and [significance.tex](paper/significance.tex), including the New TX fonts. The checked-in figure PDFs allow a paper-only build without running Python.

```sh
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error significance.tex
```

The outputs are `paper/main.pdf` and `paper/significance.pdf`. Copy them to `manuscript.pdf` and `significance.pdf` at the repository root to update the reading copies. An optional PowerShell helper performs those steps using a portable MiKTeX installation on the same non-system drive. Run `./compile.ps1 -EngineRoot <portable-MiKTeX-root>` in the repository root. The engine is external to this project.

The figures share [one typography module](code/figure_style.py). Seven-inch source graphics are placed at 384 TeX points in the paper. The reference build embeds Times New Roman with 9.00 PDF points for base text and 6.30 for mathematical scripts. Matplotlib falls back to Liberation Serif or STIXGeneral when needed. Font files are not distributed separately. For the optional strict font check install `pypdf==6.21.4` and run `python -B tools/check_fonts.py` against the reading copy. See the [recorded checks](tools/font_audit.txt).

## Calculations in code/

| Program | Result or independent check |
|---|---|
| [certificate.py](code/certificate.py) | Appendix A. Scalar intervals and signs of polynomial coefficients |
| [stationary.py](code/stationary.py) | Appendix C. Supporting contacts, slopes and mixtures |
| [harmonic.py](code/harmonic.py) | Scalar trace comparisons for spectral bounds |
| [single_coincidence.py](code/single_coincidence.py) | Appendix B. Existence of a joint neutral and optimal point, excluding competitors on the whole resistance axis |
| [terminal_peak.py](code/terminal_peak.py) | Loss of the positive optimum and limiting impulse |
| [return_proof.py](code/return_proof.py) | Second transition, curvature, slope and exclusion at finite and large resistance |
| [endpoint_count.py](code/endpoint_count.py) | Two sign changes of the modal sensitivity and one of the impulse trace, with tail bounds |
| [gap_proof.py](code/gap_proof.py) | Tensor interpolation with remainder bounds and directed integer rounding |
| [limit_proof.py](code/limit_proof.py) | Unique maximiser of the limiting profile and brackets for its constants |
| [halfspace.py](code/halfspace.py) | Pure half-space bounds and polynomial tests for non-negative mixtures |
| [time_domain.py](code/time_domain.py) | Time-domain convolution and residual energy |
| [illustrations.py](code/illustrations.py) | Figures 1, 2, 3 and 7, spectral moments and wave residue |
| [acoustic.py](code/acoustic.py) | Table 1 at two quadrature resolutions |
| [window_mass.py](code/window_mass.py) | Table 2, observation times and finite surface mass |
| [dispersion_check.py](code/dispersion_check.py) | Direct spatial integration for pure and mixed restoring laws |
| [branch.py](code/branch.py) | Exponential-integral calculation, sign scans, asymmetric pulses, acoustic slope and stiff limits |
| [mechanism.py](code/mechanism.py) | Splitting the spectrum, sensitivity ODE, modal slope, return mechanism and dissipation timing |
| [extension.py](code/extension.py) | Fixed-pulse generalisation, direct spatial quadrature and independent angular integration |
| [branch_figures.py](code/branch_figures.py) | Figures 4, 5 and 6 and the graphical abstract |

The shared module `pulse_kernel.py` supplies numerical oscillator expressions. Proof programs use independent arithmetic. The analytic reductions and error estimates are in the paper.

## Draft status

This research draft awaits author review of the analysis, references and declarations. The paper describes the use of AI-assisted writing and computation. No experimental validation is claimed.
