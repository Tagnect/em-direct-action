# Changes for manuscript v1.0.4 (22 December 2026)

Response to the independent review of 19 December 2026 ("Parecer científico / eletrodinâmica").
Copy each file to the same path in `Tagnect/em-direct-action`. All other files are unchanged.

## Manuscript (`manuscript/en`, `manuscript/pt-BR`)
* Abstract shortened to about 250 words; its former content is now the overview at the start of Section 1.
* Section 2.17: the preference of Drexhage's data for a damped reflected wave (length 3.1 μm, ΔBIC = −18.5)
  is no longer read as a photon mass (Proca keeps the optical wave propagating: k/k₀ = 0.99950 for 0.064 eV);
  Figure (b) no longer shows it.
* Section 2.17: the collider bounds are stated as conditional on a real form factor applied to the photon
  amplitude (a phenomenological prescription); the analytic continuation of the box factor is given for comparison.
  Pseudo-experiments are stated at the grid point 1.227 × 10⁻⁴ fm. Second independent recomputation and
  flavour-universality test of ATLAS added.
* Section 2.7 and Tables: the perpendicular fraction is 0.36 ± 0.02 when the correlation of the residuals is
  included (Newey–West, 0.017 to 0.023; formal error 0.011).
* Section 3.3: the correlation test with Heron and Pegg's absorber corrected (a causal response already
  correlates at the advanced lag when the modulation is autocorrelated).
* Sections 2.15, 2.19, 3.2, 4: "time-symmetric part" for the H term in general; comparison for given
  trajectories precedes the coupled solution. Section 2.16: signs of the near-zone power correction.
  Section 2.8: closed form 167772160π/969969 of the two-shell integral. Section 2.18: conclusions restricted to
  the material models examined; the 261-frequency sweep identified as an auxiliary calculation.
* Section 2.18 compared with the tabulated optical depths (now `data/cosmic_opacity_P4.csv`): two powers of ten
  corrected (1.5 × 10⁻¹² at 9.7 GHz; at most 2.5 × 10⁻²³ in the visible), the future becomes opaque to pair
  production above about 0.5 TeV (future depth = 1 between 0.43 and 0.55 TeV), and w ≈ −0.005 is stated as the value at
  9.7 GHz (−1.0 × 10⁻³ to −1.8 × 10⁻⁵ between 20 and 100 GHz).
* Section 2.17 (ATLAS): conditional binomial test of a common suppression (p = 0.33). Section 2.8: comparison with
  De Luca (2008), arXiv:0809.0201.
* References: CMS 13.6 TeV paper (CMS-EXO-25-021, CERN-EP-2026-295, arXiv:2612.24851) added to the
  preliminary summary.

## MATLAB / GNU Octave (`matlab/`)
* `common/cps_coverage.m`: optional damping length (exploratory, not a Proca model).
* `common/drexhage_fit.m`: returns the Jacobian.
* `s04_drexhage_fit.m`: Newey–West errors of the free fraction; empirical damping fit (ℓ = 3.10 μm,
  ΔBIC = −18.48); Proca dispersion at 612 nm.
* `s06_free_field_and_sources.m`: closed form of the two-shell integral.
* `s16_kernel_split_near_zone.m`: received power perpendicular to the dipole.
* `s17_finite_width_cone.m`: analytic continuation B(−ix) = B(x) + (iπ/2)[J₂(x) − I₂(x)].
* `s18_opacity_weight.m`: reads `data/cosmic_opacity_P4.csv` (new) and recomputes the totals, the weights and the
  values quoted in §2.18; the program that computed the depths is not included.
* `s19_lhc_dilepton_cms.m`: reports the grid point used for the pseudo-experiments.
* `results.txt`: GNU Octave 11.3.0, 269 checks, 269 passed.

## Lean (`lean/`)
* Unchanged (56 theorems in 9 files).
