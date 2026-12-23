# Hypothesis on the nature of electromagnetic wave propagation in spacetime

**Research and Development Department, Tagnect L.L.C.** (Wyoming, USA)
**Author:** Ieso Dutra Junior · [Leia em português](README.pt-BR.md)

This repository holds the manuscript *Hypothesis on the nature of electromagnetic
wave propagation in spacetime* (English original and Portuguese translation) and
two independent sets of checks, so that anyone can reproduce and test its claims:

| Folder | What it does | Tool |
|---|---|---|
| `manuscript/` | The manuscript, English (`en/`) and Brazilian Portuguese (`pt-BR/`), as PDF (for reading) and Word (editable source) | PDF reader / Word |
| `lean/` | Machine-checked proofs of the algebraic and analytic identities the argument rests on | Lean 4 + Mathlib |
| `matlab/` | Numerical checks and simulations of every step that needs a computation, each compared with the number printed in the manuscript | MATLAB or GNU Octave |
| `python/` | The original charge-sheet program of Section 2.12 (Table 5.18) | Python 3 + NumPy |
| `data/` | Input data: Drexhage's 96 points (Table 5.21), a CAMB ionization history (Table 5.1), the finite-width form factor and the CMS and ATLAS lepton-pair spectra (Section 2.17; sources in `data/SOURCES.md`) | CSV |
| `tools/` | Scripts that regenerate `data/camb_opacity.csv` (with CAMB) and `data/cosmic_opacity_P4.csv` (optical depths of Section 2.18) | Python |

## The hypothesis in one paragraph

Electromagnetic propagation is treated as a direct interaction between charges
along the null cone (Fokker, Wheeler–Feynman), with no independent field degrees
of freedom. The cone itself is taken from premetric electrodynamics (a local,
linear constitutive law), and a future boundary condition (P4: no free radiation
field on future null infinity) fixes the arrow of radiation. The manuscript
derives the consequences (radiation reaction, Larmor's law, transversality,
Purcell/Drexhage, time refraction, tails in Schwarzschild, gravitation of the
energy in transit) and states which of them are proved, which are tested
numerically and which remain open.

## Quick start

### Lean (proofs)

```bash
# install elan once: https://lean-lang.org/install/
cd lean
lake exe cache get     # downloads the precompiled Mathlib (about 5 GB on disk)
lake build             # checks every proof
```

`lake build` must end with `Build completed successfully`. No proof uses
`sorry`; `#print axioms` on every theorem lists only Lean's three standard
axioms (`propext`, `Classical.choice`, `Quot.sound`).

### MATLAB / Octave (numerics)

```matlab
cd matlab
run_all                          % every check, about 1 minute
run_all_quick = true; run_all    % skips the two slowest scripts (s10, s15)
```

From a shell with Octave: `cd matlab && octave --no-gui --eval run_all`.

Every check prints one line:

```
[PASS] <what is checked>   computed <value> | manuscript <value> | tol <tolerance>
```

and the run ends with a count of checks passed and failed. The full log is
written to `matlab/results.txt`.

### Python (original sheet program)

```bash
pip install numpy
python3 python/charge_sheets.py
```

## Status of the checks

Verified before publication (version 1.0.6) in GNU Octave 8.4.0 and, for the Lean files, unchanged since version 1.0.4, in Lean 4.37.0 / Mathlib v4.37.0:

* **Lean:** 56 theorems in 9 files, all compiled, no `sorry`.
* **MATLAB/Octave:** 280 checks in 20 scripts, 280 passed, 0 failed (about 2 minutes on two CPU cores). The log of that run is `matlab/results.txt`. The optional pseudo-experiments of s19 (`s19_ntoys = 4000; s19_lhc_dilepton_cms`, about 30 minutes) are not part of `run_all`.

The MATLAB code uses only base MATLAB (no toolboxes): `integral`, `fzero`,
`fminbnd`, `fminsearch`, `ode45`, `interp1`, `polyfit`. It was written to run
unchanged in MATLAB R2016b or later; it was run here in GNU Octave, not in
MATLAB itself.

## What is proved in Lean

| File | Manuscript | Statements |
|---|---|---|
| `Absorber.lean` | §2.3, §2.15, Table 5.14 | Wheeler–Feynman absorber identity (retarded and advanced readings); pair sum `Σ_{a≠b} q_a q_b = Q² − Σ q²`; ratio `1 − 1/N` for equal charges |
| `Transversality.lean` | §2.6 | Transversality theorem on the cone; the extra term off the cone; static limit (Coulomb); dipole pattern `|n×p|² = |p|² − (n·p)²` |
| `Coverage.lean` | §2.7, Table 5.16 | Narlikar weight `w = (f−p)/(2−f−p)`: invariance under a static cover, special cases, the limits 0, 1/3, 3/5 of an opaque cover, the rejected reading 2/3; cap integrals `(4−3u−u³)/8`, `(2−3u+u³)/4`; planar tensor |
| `Premetric.lean` | §2.9–2.11 | Fresnel determinant of the wave matrix for vacuum, isotropic, uniaxial (factorizes into two sheets) and biaxial media; boost invariance of `(ω²−k²)²`; no real cone for Euclidean signature |
| `TimeRefraction.lean` | §2.12 | Two-population identity (common motion + non-negative internal energy); amplitudes of a sudden switch; AM–GM energy bound; Wronskian bound |
| `Radiation.lean` | §2.5, §2.8, §2.11, §2.15 | `∫₀^π sin³ = 4/3` (Larmor); period averages; two-shell flux identity; `2(1−cos θ) = 4 sin²(θ/2)` and the stable form of the separation; Cherenkov threshold `nβ ≥ 1` |
| `DirectAction/Kernel.lean` | §2.16 | Coulomb–transverse split of the Fokker interaction in Fourier space; transverse projection; near-zone power `1 + (kr)²`, amplitude within `(kr)²/2`, phase lag |
| `DirectAction/FiniteWidth.lean` | §2.17 | Zero first moment of a symmetric profile; moments of the box and of the one-sided box; minimum time of transfer `√max(0, L² − ε)`. The Fourier transforms and the limit that removes the term in Q² are not formalized |
| `DirectAction/Opacity.lean` | §2.18 | Weight `w = tanh[(τ_f − τ_p)/2]`; `w < 1` for finite depths; sign of `w`; escape `e^{−τ}` strictly decreasing |

Lean checks the algebra and analysis of these steps; it does not check that the
physical postulates are true. Each statement is the exact identity used in the
text, with its hypotheses written out.

## What is simulated in MATLAB

| Script | Manuscript | Content |
|---|---|---|
| `s01_fokker_basics` | §2.2–2.6 | Coulomb from the Fokker action, Schott term, transversality |
| `s02_coverage_weight` | §2.7, Table 5.16 | Incomplete coverage, Narlikar weight, ΛCDM value |
| `s03_mirrors` | §2.7, Tables 5.2–5.4 | Perfect mirror, lossless and lossy silver (Chance–Prock–Silbey), coverage tensor |
| `s04_drexhage_fit` | §2.7, §2.17, Tables 5.17, 5.21 | Fit of the two-interface model to Drexhage's 96 points; Newey–West errors of the perpendicular fraction; empirical damping of the reflected wave (not a photon mass) |
| `s05_optical_depths` | §2.8, Table 5.1 | Thomson optical depth along null rays, future and past (CAMB history) |
| `s06_free_field_and_sources` | §2.8, Table 5.6 | Free field `R = (F_ret − F_adv)/2`, conditions of P4 on sources |
| `s07_premetric_lorentz` | §2.9–2.10, Tables 5.5, 5.7–5.9 | Fresnel quartic, kernel, Lorentz invariance, Fizeau |
| `s08_cherenkov_matter_cone` | §2.11, Table 5.10 | Cherenkov threshold in a uniaxial vacuum |
| `s09_light_deflection` | §2.12, Table 5.11 | Ray tracing through `n(r) = 1 + (1+γ)GM/(c²r)` |
| `s10_regge_wheeler_tails` | §2.13, Table 5.12 | Late-time power-law tails in Schwarzschild; none in flat space |
| `s11_axion_skewon` | §2.14, Table 5.13 | Principal, axion and skewon parts of the constitutive law |
| `s12_linet_cross_force` | §2.15, Table 5.15 | Cross force on a two-charge dumbbell, Copson–Linet static kernel |
| `s13_gravity_estimates` | §2.15, Table 5.14 | Orders of magnitude of the gravitation of the energy in transit |
| `s14_time_refraction` | §2.12, Table 5.18 | Time refraction in the continuum: single mode, Wronskian bound, packets, two populations |
| `s15_charge_sheets` | §2.12, Table 5.18 | Time refraction by direct action: retarded sums over charge sheets, step convergence, extrapolation |
| `s16_kernel_split_near_zone` | §2.16 | Instantaneous (Coulomb) and transverse parts of the Fokker kernel; near-zone phase and amplitude |
| `s17_finite_width_cone` | §2.17 | Cone of finite width: static potential, profile moments, timelike and spacelike form factors, analytic continuation of the box factor, Cauchy counterexample, minimum time of transfer |
| `s18_opacity_weight` | §2.18 | Weight of the material absorber from the optical depths of future and past: identities, and the values of §2.18 recomputed from the tabulated depths at 261 frequencies (`data/cosmic_opacity_P4.csv`, generated by `tools/make_cosmic_opacity.py`), and the band edges located by root finding (`data/cosmic_opacity_P4_edges.csv`) |
| `s19_lhc_dilepton_cms` | §2.17 | Profile-likelihood fit to the CMS 13 TeV lepton-pair spectra, variations, optional pseudo-experiments (at the grid point 1.2271 × 10⁻⁴ fm) |
| `s20_lhc_dilepton_atlas` | §2.17 | ATLAS spectra against their simulated background, predicted reductions, combination with CMS |

Shared functions are in `matlab/common/` (one function per file, so the code
runs in both MATLAB and Octave).

## Notes for reproduction

* **CAMB.** `data/camb_opacity.csv` was produced with CAMB 1.5.9 (RECFAST) by
  `tools/make_camb_opacity.py`. With it, the past optical depth to z = 1500 is
  22.73; other versions of CAMB or recombination codes can differ in the third
  significant figure.
* **Optical depths of Section 2.18 (s18).** `python tools/make_cosmic_opacity.py`
  (numpy, scipy, pandas; about two minutes) regenerates `data/cosmic_opacity_P4.csv` from
  `data/camb_opacity.csv` and published constants, and locates by root finding the edges of
  the bands quoted in Section 2.18 (`data/cosmic_opacity_P4_edges.csv`); the workflow
  `opacity.yml` checks that it reproduces both files to 1e-6. It was written for v1.0.5, independently of the program
  that produced the v1.0.4 table, which was not archived;
  `data/cosmic_opacity_P4_comparison_v104.csv` gives the ratio of the two tables for each
  column and the cause of each difference.
* **Regge–Wheeler tails (s10).** The fitted exponent depends on where time is
  measured from. Measured from the arrival of the direct pulse, the fit gives
  −5.05 and −7.00 for l = 1 and 2 (Price's −5 and −7); measured from t = 0 over
  600 ≤ t ≤ 1600 it gives −5.43 and −7.53. The script prints both.
* **Charge sheets (s15).** The MATLAB port reproduces the Python program to
  machine precision on a small grid (literal retarded double sum against the
  O(N) recursion).
* **PDF.** The PDFs were exported from the Word files with Microsoft Word. To
  regenerate one after editing, use Word (File → Save as → PDF); some other
  converters drop the equations.

## How to cite

Please cite the archived preprint. The DOI always resolves to the latest version:

> Dutra Junior, I. (2026). *Hypothesis on the nature of electromagnetic wave
> propagation in spacetime* [Preprint]. Research and Development Department,
> Tagnect L.L.C. Zenodo. https://doi.org/10.5281/zenodo.25342492

BibTeX:

```bibtex
@techreport{DutraJunior2026,
  author      = {Dutra Junior, Ieso},
  title       = {Hypothesis on the nature of electromagnetic wave propagation in spacetime},
  institution = {Research and Development Department, Tagnect L.L.C.},
  type        = {Preprint},
  year        = {2026},
  doi         = {10.5281/zenodo.25342492},
  url         = {https://doi.org/10.5281/zenodo.25342492}
}
```

## License

Copyright © 2026 Tagnect L.L.C., Research and Development Department.

* **Code** (`lean/`, `matlab/`, `python/`, `tools/`): MIT License (`LICENSE`).
  Anyone may use, modify and redistribute it, keeping the copyright notice.
* **Manuscript and data files** (`manuscript/`, `data/`): Creative Commons
  Attribution 4.0 International (`LICENSE-CC-BY-4.0.md`). Anyone may share and
  adapt them, including commercially, provided the author is credited.
* The Drexhage data were digitized from Chance, Miller, Prock and Silbey (1975),
  doi:10.1063/1.431483; cite that source when you use them.
