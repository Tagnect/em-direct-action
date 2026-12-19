# Lean 4 proofs

Machine-checked versions of the algebraic and analytic steps of the manuscript.
Toolchain: `leanprover/lean4:v4.37.0`, Mathlib `v4.37.0` (pinned in
`lean-toolchain`, `lakefile.toml` and `lake-manifest.json`).

```bash
cd lean
lake exe cache get   # precompiled Mathlib; without it, building Mathlib takes hours
lake build
```

To list the axioms used by a theorem:

```lean
import DirectAction
#print axioms DirectAction.weight_static_cover
-- 'DirectAction.weight_static_cover' depends on axioms: [propext, Classical.choice, Quot.sound]
```

| File | Theorems |
|---|---|
| `DirectAction/Absorber.lean` | `absorber_retarded`, `absorber_advanced`, `pair_sum`, `equal_charges_ratio` |
| `DirectAction/Transversality.lean` | `transversality_on_cone`, `transversality_off_cone`, `static_limit_term`, `cross_norm_sq` |
| `DirectAction/Coverage.lean` | `weight_static_cover`, `weight_complete`, `weight_transparent_past`, `weight_example`, `weight_opaque_ratio`, `opaque_limits`, `rejected_reading`, `rejected_reading_example`, `cap_Mxx`, `cap_Mzz`, `cap_values`, `planar_tensor` |
| `DirectAction/Premetric.lean` | `fresnel_vacuum`, `fresnel_isotropic`, `fresnel_uniaxial`, `fresnel_biaxial`, `boost_invariant`, `euclidean_no_cone`, `negative_eps_sign` |
| `DirectAction/TimeRefraction.lean` | `two_population`, `two_population_internal_nonneg`, `sudden_amplitudes`, `sudden_energy_ge_one`, `wronskian_bound` |
| `DirectAction/Radiation.lean` | `dipole_angular`, `period_averages`, `two_shell_flux`, `one_sub_cos`, `separation_stable`, `cherenkov_threshold` |
| `DirectAction/Kernel.lean` (2.16) | `coulomb_transverse_split`, `transverse_dot`, `transverse_orthogonal`, `near_zone_power`, `near_zone_amplitude`, `near_zone_phase` |
| `DirectAction/FiniteWidth.lean` (2.17) | `symmetric_first_moment`, `box_normalized`, `box_first_moment`, `box_second_moment`, `timelike_box_first_moment`, `min_transfer_le`, `min_transfer_zero_iff`, `min_transfer_null` |
| `DirectAction/Opacity.lean` (2.18) | `weight_tanh`, `weight_lt_one`, `weight_nonpos_iff`, `escape_strictAnti` |

Each docstring names the section of the manuscript it belongs to. The proofs
check mathematics, not physics: a theorem here shows that a step follows from
its stated hypotheses, not that the hypotheses describe nature.
