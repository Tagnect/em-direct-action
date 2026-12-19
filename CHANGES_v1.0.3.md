# Changes for manuscript v1.0.3 (files to add or replace in the repository)

Copy each file to the same path in `Tagnect/em-direct-action`. All other files are unchanged.

## Lean (`lean/`), checked with Lean 4.37.0 and Mathlib v4.37.0 (`lake build`, no `sorry`)
* New: `DirectAction/Kernel.lean` (Section 2.16), `DirectAction/FiniteWidth.lean` (2.17),
  `DirectAction/Opacity.lean` (2.18): 18 theorems; each depends only on
  `propext`, `Classical.choice`, `Quot.sound`.
* Changed: `DirectAction.lean` (imports the three new modules);
  `DirectAction/TimeRefraction.lean` (comments of `sudden_amplitudes` and
  `sudden_energy_ge_one` corrected; statements unchanged); `README.md` (table).

## MATLAB / GNU Octave (`matlab/`)
* New scripts: `s16_kernel_split_near_zone`, `s17_finite_width_cone`,
  `s18_opacity_weight`, `s19_lhc_dilepton_cms`, `s20_lhc_dilepton_atlas`.
* New functions in `common/`: `fw_static_shape`, `fw_form_factor_spacelike`,
  `fw_form_factor_table`, `dy_ratio`, `cms_model`, `nuisance_modes`,
  `poisson_profile`, `poisson_profile_grouped`, `poisson_draw`, `scan_limit`.
* Changed: `s10_regge_wheeler_tails.m` (checks the regenerated Table 5.12; manuscript values updated),
  `run_all.m` (20 scripts), `README.md`, `results.txt`
  (GNU Octave 8.4.0: 240 checks, 240 passed; see the revision below).
* Pseudo-experiments: `s19_ntoys = 4000; s19_lhc_dilepton_cms` (about 30 minutes).
  With 2000 toys (seeds 1 and 2), P(q > 2.71) = 4.0% +- 0.4% at the box bound.

## Data (`data/`)
* New: `SOURCES.md` and eight CSV files (form factor table; CMS CI and ADD selections
  with covariances; CMS spectra and Drell-Yan shares; ATLAS spectra with simulated
  background).

## Revision of 18 December 2026 (second review)

Manuscript (Sections 1.3, 2.17 and 3.3; abstract): the absence of the term in Q² is
stated for the box and the Gaussian, or for an even profile with a finite second
moment, with the Cauchy profile as a counterexample to parity alone; the minimum time
of transfer is the infimum √max(0, L² − ε)/c for the box and zero for the Gaussian;
each collider prediction names its width; the ATLAS reductions give their
denominators; the 13.6 TeV text cites the HEPData tables (record 172458 v1); the
comparison of order 10⁸ is with the muon g−2, and 1.5 × 10¹¹ with the LHC bound
(Section 2.17 and the Drexhage item of Section 3.3); in Section 2.17, cos θ* is
restored where lost asterisks had italicized the text between them. Section 2.17 now separates the equality of the
timelike and spacelike form factors from the absence of the term in Q², states what
`FiniteWidth.lean` covers, and distinguishes a null interval from a null travel time;
Section 2.18 states when the retarded description is recovered. The Portuguese
manuscript was updated to match.

* `lean/DirectAction/FiniteWidth.lean`: comments only (module header and five
  docstrings); statements and proofs unchanged.
* `matlab/s17_finite_width_cone.m`: three checks for the Cauchy counterexample;
  comments and one label made precise (minimum time of the box).
* `matlab/run_all.m`: deletes the previous `results.txt` before logging (the diary
  appended, and the earlier log held part of a run twice).
* `matlab/s20_lhc_dilepton_atlas.m`: one check of the four ATLAS reductions quoted in
  Section 2.17 (Drell–Yan component 26.6% and 27.0%, total background 18.6% and 24.1%,
  at 1.6 × 10⁻⁴ fm between 1.9 and 3.5 TeV).
* `matlab/results.txt`, `matlab/README.md`: GNU Octave 11.3.0, 244 checks, 244 passed.
