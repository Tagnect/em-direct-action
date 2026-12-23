# Changes for v1.0.6 (22 December 2026)

Two independent reviews of the optical depths of Section 2.18 (22 December 2026) recomputed them with the
published generator. Every problem they found is confirmed here and corrected.

1. The band edges quoted in the text were grid samples, not crossings.
2. The generator cut the future integration too early for the photoionization of photons above 1 TeV.
3. Pair production on nuclei and electrons used the high-energy Bethe–Heitler formula, which vanishes below
   3.42 MeV, although the thresholds are 1.022 MeV (nuclear field) and 2.044 MeV (electron field). This moved
   the upper edge of the band where w > 0.
4. The text said that w > 0 requires a past cut at z ≤ 10⁴. Positive weights in fact persist to larger cuts.
5. The title of the Section 2.18 figure described only scenario A.
6. The abstract and the metadata quoted the CMS bound on the cone width as the result of CMS and ATLAS together.
7. Table 5.1 named a different CAMB version, and its depth to z = 1500 (22.8) is not what the deposited
   CAMB file gives.

The reviews also showed that the convergence statement of `CHANGES_v1.0.5.md` ("Doubling the quadrature panels
changes no column by more than 4 × 10⁻⁶") was wrong. That test covered only values above 10⁻¹², and moving the
future limit changed some photoionization values by large factors.

## Code and data
* `tools/make_cosmic_opacity.py`:
  * **Pair production.** The cross sections now start at their thresholds.
    * Nuclei: Maximon (1968), J. Res. NBS 72B, 79, eqs. 8 and 10, per unit Z². This is the Born approximation,
      unscreened (the gas is ionized) and without Coulomb correction (Z ≤ 2). It reproduces Table 1 of the paper
      within 3 × 10⁻⁴ from 1.2 to 10 MeV.
    * Electrons (triplet production): Haug (1981), Z. Naturforsch. 36a, 413, eqs. 2–5 (fractional error below
      0.3 %). Eq. 4 is used up to k = 14 and eq. 5 above; the two overlap from 14 to 18 and differ by less than
      10⁻⁴ at the junction.
    * Before, both used the high-energy formula, which is zero below 3.42 MeV. Compared with the new cross
      sections, that formula overestimates triplet production at 3.5–10 MeV (for example 1.18 against
      0.56 α r_e² at 5 MeV) and misses everything below 3.42 MeV.
  * **Future integration.** It now ends at ln a = 40 (was 25), beyond the 13.6 eV threshold of every photon up to
    10 PeV (ln a = 34.2). At 25, the photoionization of photons above 0.98 TeV was cut off before its threshold.
    The affected values are below 10⁻²⁸, where the future depth is at least 2.8 from pair production.
  * **Band edges.** The band edges quoted in Section 2.18 are now located by root finding with the same model and
    written to `data/cosmic_opacity_P4_edges.csv`. Each sign change between neighbouring grid frequencies is
    bracketed again twice with 21 frequencies, and the crossing is interpolated in ln ν.
  * **Largest past cut.** The program also locates the largest past cut that still leaves w > 0 somewhere in
    scenario B. It follows the largest w over 81 frequencies across the band as the cut grows and finds its zero
    in ln z.
  * **Convergence.** Tested on every value above 10⁻³⁰ in every column:
    * doubling the quadrature panels changes no value by more than 3.2 × 10⁻⁶ (`z_taup1`) and no weight by more
      than 1.6 × 10⁻⁷;
    * moving the future limit from ln a = 40 to 45 changes nothing.
* `data/cosmic_opacity_P4.csv`: regenerated. Pair production changes the depths of photons near and above
  1 MeV (future), and of photons whose blueshifted energy passes 1 MeV (past).
  * In scenario A, w remains ≤ 0 at every frequency and cut.
  * The future depths at 10 kHz, 1.1 TeV and 2 PeV and the edges at 21.03 kHz and 0.5051 TeV are unchanged at
    the precision quoted.
* `data/cosmic_opacity_P4_edges.csv` (new):

  | Quantity | Root | Grid points of v1.0.5 |
  |---|---|---|
  | future depth (A) = 1, low end | 21.03 kHz | 20.2–25.5 kHz |
  | future depth (A) = 1, high end | 0.5051 TeV | 0.433–0.547 TeV |
  | future depth (B) = 1 | 64.44 kHz; 14.42 and 236.9 eV; 0.5051 TeV | not quoted |
  | past depth to z = 10⁶ = 1, low end | 1.2173 GHz | 1.497 GHz |
  | past depth to z = 10⁶ = 1, high end | 1.1816 THz | 1.039 THz |
  | w > 0, scenario B, cut z = 1100 | 151.6 eV – 1830 eV | 158.3 eV – 2614 eV |
  | w > 0, scenario B, cut z = 10⁴ | 152.2 eV – 289.3 eV | up to 403.2 eV |
  | largest w, scenario B, cut z = 1100 | 0.2314 at 214.6 eV | 0.226 |
  | largest w, scenario B, cut z = 10⁴ | 0.1832 at 197.2 eV | 0.226 |
  | largest past cut with w > 0 (scenario B) | z = 14 368 | (stated as z ≤ 10⁴) |

  With the old pair-production formula, the bands would have been 151.6 eV – 3.30 keV (cut 1100) and
  151.6–418.2 eV (cut 10⁴), and w > 0 would have survived to a cut of z ≈ 24 000.
* `data/cosmic_opacity_P4_comparison_v104.csv`: rows for pair production, the totals and the weights updated,
  with the cause.
* `matlab/s18_opacity_weight.m`:
  * Eight new checks read the edges file. They confirm that each of the 12 roots lies between the two grid
    frequencies where the table changes sign, and compare the roots, the largest weights and the limiting cut
    with the values quoted in the text.
  * Two further checks cover the cross sections: Maximon's formula against Table 1 of his paper, and the
    junctions of Haug's four fits.
  * The grid-point checks are kept, labelled as such, with the new values.
* `matlab/s05_optical_depths.m`: the ΛCDM depth to z = 1500 is checked as 22.73 (tolerance 0.01; was 22.8 with
  tolerance 0.1).
* Octave 8.4.0: 280 checks, 280 passed (`matlab/results.txt`).
* `.github/workflows/opacity.yml`: also regenerates the edges file and compares it (relative 10⁻⁶).
* `CITATION.cff`, `.zenodo.json`: the bound of 1.2 × 10⁻⁴ fm is attributed to the CMS Run 2 spectra, with
  1.4 × 10⁻⁴ fm for the combination with ATLAS; version 1.0.6.
* `data/SOURCES.md`, `README.md`, `README.pt-BR.md`, `matlab/README.md`: the edges file, the cross sections,
  280 checks.

## Manuscript (`manuscript/en`, `manuscript/pt-BR`)
* Section 2.18:
  * Pair production on nuclei and electrons is described with its cross sections and thresholds.
  * The future is opaque below 21 kHz (τ_f = 4.6 at 10 kHz; was "about 20 kHz" and 4.5) and above 0.51 TeV
    (was "about 0.5 TeV", with the grid interval 0.43–0.55 TeV).
  * Transparent window with the past cut at z = 10⁶: 1.22 GHz to 1.18 THz (was 1.50 GHz to 1.04 THz).
  * Scenario B: w > 0 between 152 eV and 1.8 keV, up to 0.23 near 215 eV; with the cut at z = 10⁴, up to 289 eV
    and at most 0.18 (was 158 eV to 2.6 keV, and 403 eV).
  * w > 0 requires the past to be cut below z ≈ 1.4 × 10⁴ (was "at z ≤ 10⁴").
  * The edges are stated to be located by root finding and listed in `data/cosmic_opacity_P4_edges.csv`.
* Figure of Section 2.18: redrawn from the regenerated table, with the neutral title "Past and future absorption
  optical depths". The former title held for scenario A only; scenario B is opaque below 64 kHz and between 14
  and 237 eV.
* Section 3.3: the window is quoted as 1.2 GHz to 1.2 THz (was 1.5 GHz to 1.0 THz).
* Table 5.1: CAMB 1.5.9 (was 2.0.5), the version that produced `data/camb_opacity.csv`; ΛCDM depth to
  z = 1500 is 22.7 (was 22.8). The same value is corrected in Section 2.7 and in Table 5.16. All the other
  values of the table agree with the deposited file.
* Abstract and synthesis: the bound √ε < 1.2 × 10⁻⁴ fm is attributed to the CMS Run 2 spectra. The synthesis
  (Section 2.19) also gives 1.36 × 10⁻⁴ fm for the combination with ATLAS.
* References: Haug (1981) and Maximon (1968) added.
* Preface: history sentence for version 1.0.6. Version 1.0.6 in the preprint line and the citation.

The citation keeps the concept DOI (10.5281/zenodo.25342492), which always resolves to the latest version. A
version DOI is issued by Zenodo only after publication, so a document cannot cite its own.

Every other number of Section 2.18 holds at the precision quoted.

## Lean
Unchanged since version 1.0.4.
