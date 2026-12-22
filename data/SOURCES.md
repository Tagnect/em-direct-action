# Data sources

| File | Content | Source |
|---|---|---|
| `form_factor_timelike.csv` | Form factor of the cone of finite width for timelike momenta, `q = sqrt(eps) Q/(hbar c)`; box and Gaussian profiles (direct Fourier transform in the timelike region) | Computed in this work (Section 2.17); `s17` checks it against the spacelike factor, the second-moment formula and, for the box, the closed form `-K2(q) - (pi/2) Y2(q)` |
| `cms_ci_bins.csv`, `cms_ci_covariance.csv` | 144 bins of the CMS contact-interaction selection (counts, background; flavour 1 = ee, 2 = mumu; year; sign of cos theta*; eta category 1 = BB, 2 = BE; mass bin 1-6 with edges 400, 500, 700, 1100, 1900, 3500, 10000 GeV) and the bin-by-bin background matrix (covariance scale) | CMS Collaboration, JHEP 07 (2021) 208, arXiv:2103.02708; HEPData ins1849964 v2, tables 37 and 39, https://doi.org/10.17182/hepdata.101186.v2 (CC BY 4.0) |
| `cms_add_bins.csv`, `cms_add_covariance.csv` | Same for the ADD selection (83 events; mass bins with edges 1800, 2200, 2600, 3000, 3400, 10000 GeV) | Same record, tables 38 and 40 |
| `cms_mass_spectrum.csv` | Background mass spectrum per GeV, ee and mumu (weights inside each bin) | Same record, tables 3 and 4 |
| `cms_drell_yan_share.csv` | Total and Drell-Yan background yields per mass range, ee and mumu | Same record, tables 9 and 10 |
| `atlas_spectra_simulated_background.csv` | ATLAS counts per bin from 400 GeV and the total simulated background, with its Drell-Yan share | ATLAS Collaboration, JHEP 11 (2020) 005, arXiv:2006.12946: counts from HEPData ins1802523; simulated background read from the vector graphics of auxiliary figures 5a (ee) and 6a (mumu); bins above about 4.6 TeV, drawn at the axis floor, extrapolated by a power law |
| `cosmic_opacity_P4.csv` | Absorption optical depths (scattering excluded) of a photon emitted today, at 261 frequencies from 10 kHz: future (scenario A, today's ionization; B, recombining gas without ultraviolet background) and past (cuts at z = 1100, 1e4, 1e6) by process (free-free, photoionization of H and He, pair production on the CMB and the extragalactic background light, Bethe-Heitler), with the weights w of Section 2.18 | Computed by the author for Section 2.18 (ΛCDM, H0 = 67.7 km/s/Mpc, Omega_m = 0.315); the program that produced it is not included. `s18` recomputes the totals, the weights and the quoted values |

The last row of each HEPData matrix is labelled with a number (`143.5`, `119.5`)
instead of a bin name; it belongs to the last bin. The matrices have small negative
eigenvalues (14 for the CI selection) from rounding; `nuisance_modes.m` keeps only
eigenvalues above 1e-6 of the largest.

Files of earlier versions (`drexhage_table_5_21.csv`, `camb_opacity.csv`) are described in the scripts that read them.
