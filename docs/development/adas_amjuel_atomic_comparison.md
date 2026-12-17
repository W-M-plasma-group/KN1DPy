# Direct ADAS-to-AMJUEL Atomic Physics Comparison

## Scope and method

This report consolidates direct B-to-C comparisons from the completed C-Mod and MAST-U simulations:

- **B (reference):** ADAS ionization and recombination, Janev CX.
- **C (candidate):** AMJUEL ionization and recombination, Janev CX.

The comparison uses completed archives only. No scientific simulations were rerun. Each pair is interpolated linearly to 500 points on the common physical spatial domain. The profile difference is

\[
\Delta_{\mathrm{peak}}(x)=
\frac{C(x)-B(x)}
{\max(\max_x|B(x)|,\max_x|C(x)|)}\times100\%.
\]

It is a signed, peak-scaled difference, not a local relative error. The locations below identify where the absolute peak-scaled difference is largest. Integrated quantities use the same common domain for their pair; the reported integrated change is the candidate-minus-reference difference divided by the larger absolute pair integral. H/H2 density line integrals and atomic-flux integrals are also reported with their signed values.

ADAS is the preferred external comparison for ionization/recombination; Janev remains the historical implementation reference. **Both configurations retain Janev CX. This comparison does not independently validate HYDHEL CX.**

## Common-domain peak-scaled profile differences

Values are maximum absolute peak-scaled differences, with the position \(x\) of the maximum in parentheses.

| Profile | C-Mod simple | C-Mod full | MAST-U simple | MAST-U full |
|---|---:|---:|---:|---:|
| Atomic neutral density | 7.104% (0.003292 m) | 7.529% (0.003292 m) | 2.658% (0.614595 m) | 2.626% (0.614595 m) |
| Molecular neutral density | 0.0388% (0.002524 m) | 0.0354% (0.002524 m) | 0.8507% (0.283550 m) | 0.8478% (0.283550 m) |
| Atomic neutral flux | **24.150% (0.003292 m)** | **24.024% (0.003292 m)** | 2.135% (0.600433 m) | 2.119% (0.600433 m) |
| Ionization source | 12.835% (0.009819 m) | 12.833% (0.009819 m) | **11.385% (0.610346 m)** | **11.397% (0.610346 m)** |
| Recombination source | 8.149% (0.003292 m) | 8.149% (0.003292 m) | 2.062% (0.635836 m) | 2.062% (0.635836 m) |
| CX momentum transfer | 20.851% (0.003292 m) | 20.961% (0.003292 m) | 7.637% (0.625923 m) | 6.901% (0.624507 m) |
| CX energy transfer | 18.533% (0.013111 m) | 18.513% (0.013111 m) | 9.865% (0.618843 m) | 9.865% (0.618843 m) |

The largest C-Mod profile differences occur close to the upstream edge, around \(x=3.29\) mm, except for CX energy near 13.11 mm. In MAST-U, the largest ionization-source, momentum, and energy differences occur downstream near \(x=0.61\)–0.63 m; the molecular-density maximum is farther upstream at \(x\simeq0.284\) m.

## Integrated values on common domains

For each cell, values are **ADAS → AMJUEL**, followed by the signed integrated change percentage. The percentage uses the absolute larger pair integral as its scale.

| Case / CX | H line density (m^-2) | H2 line density (m^-2) | Integrated atomic flux (m^-1 s^-1) |
|---|---:|---:|---:|
| C-Mod simple | 3.5476e15 → 3.4980e15 (-1.398%) | 1.0023e16 → 1.0033e16 (+0.094%) | 8.2337e18 → 9.9034e18 (+16.860%) |
| C-Mod full | 3.5295e15 → 3.4827e15 (-1.327%) | 9.9637e15 → 9.9723e15 (+0.086%) | 7.6726e18 → 9.3335e18 (+17.795%) |
| MAST-U simple | 5.9780e14 → 6.0668e14 (+1.464%) | 5.9671e15 → 6.0458e15 (+1.301%) | -3.1293e18 → -2.9987e18 (+4.173%) |
| MAST-U full | 5.9438e14 → 6.0336e14 (+1.488%) | 5.9433e15 → 6.0215e15 (+1.299%) | -3.1791e18 → -3.0488e18 (+4.098%) |

| Case / CX | Integrated ionization source (m^-2 s^-1) | Integrated recombination source (m^-2 s^-1) | Integrated CX momentum (N m^-1) | Integrated CX energy (W m^-2) |
|---|---:|---:|---:|---:|
| C-Mod simple | 3.1631e21 → 3.2998e21 (+4.143%) | 4.3472e18 → 4.4237e18 (+1.729%) | -0.113223 → -0.105915 (+6.454%) | 1.79495e4 → 1.55059e4 (-13.614%) |
| C-Mod full | 3.1055e21 → 3.2398e21 (+4.147%) | 4.3472e18 → 4.4237e18 (+1.729%) | -0.133503 → -0.125214 (+6.209%) | 2.20379e4 → 1.89705e4 (-13.919%) |
| MAST-U simple | 7.8206e18 → 8.3837e18 (+6.716%) | 3.4829e17 → 3.5933e17 (+3.071%) | -4.41337e-4 → -4.10891e-4 (+6.899%) | 93.3702 → 85.7924 (-8.116%) |
| MAST-U full | 7.6925e18 → 8.2505e18 (+6.763%) | 3.4829e17 → 3.5933e17 (+3.071%) | -5.06258e-4 → -4.72278e-4 (+6.712%) | 113.574 → 104.318 (-8.150%) |

These are signed integrals; the CX momentum integrals are negative in all four pairs. Atomic and molecular density integrals use their respective common domains, which differ from each other.

## Grid and interpretation limitations

The B/C atomic velocity grids both have 10 radial by 20 axial nodes, but model-selected spatial meshes and normalization temperatures differ:

| Device | ADAS H mesh | AMJUEL H mesh | H2 nodes | H normalization temperature (eV), ADAS → AMJUEL | Common comparison domains (H / H2) |
|---|---:|---:|---:|---:|---|
| C-Mod | 62 nodes, 0–0.030194 m | 59 nodes, 0–0.027840 m | 52 | 220.36 → 211.16 | 0–0.027840 m / 0–0.011047 m |
| MAST-U | 206 nodes, 0–0.714222 m | 204 nodes, 0–0.706642 m | 147 | 173.20 → 163.57 | 0–0.706642 m / 0–0.615179 m |

Therefore the coupled profile differences combine rate-data changes with changed mesh extent/grading, normalization, interpolation, and the nonlinear solver response. They are not fixed-grid reaction-rate error estimates. The larger C-Mod upstream flux and CX-transfer differences and MAST-U downstream source differences are consistent with model sensitivity, but cannot be attributed exclusively to coefficient differences.

## Simple-versus-full CX context

These use the existing saved simple/full pairs and are not an expectation that the distinct operators should agree. Available pairs are C-Mod B/C and MAST-U A/B/C/D; C-Mod full A (Janev) and both simple/full D (HYDHEL) did not complete.

- In C-Mod B/C pairs, the largest simple/full profile changes are 17.16% in CX momentum and 16.67% in CX energy; atomic-density changes are below 0.95% and flux changes below 1.06%.
- In MAST-U A–D pairs, the largest simple/full changes are 20.79% in CX momentum and 16.08% in CX energy; atomic-density changes are below 0.98% and flux changes below 0.83%.

## Reproducible outputs

All results below are generated from saved archives and remain in ignored `Results/` directories:

- `Results/atomic_hydrogen_pairwise_comparisons/direct_pairwise_summary.csv` contains the pair/profile maxima, signed integrated changes, and grid dimensions.
- `Results/atomic_hydrogen_pairwise_comparisons/direct_pairwise_profiles.csv` contains the 500-point common-domain values and signed peak-scaled differences.
- `Results/atomic_hydrogen_pairwise_comparisons/pair_grid_metadata.json` records per-pair grid dimensions, domains, and normalization temperatures.
- C-Mod figures: `c_mod_b_to_c_simple_{profiles,differences}.{png,pdf}` and `c_mod_b_to_c_full_{profiles,differences}.{png,pdf}`.
- MAST-U figures: `mast_u_b_to_c_simple_{profiles,differences}.{png,pdf}` and `mast_u_b_to_c_full_{profiles,differences}.{png,pdf}`.
- Existing simple/full context figures are named `c_mod_simple_to_full_{b_adas,c_amjuel}_*` and `mast_u_simple_to_full_{a_janev,b_adas,c_amjuel,d_amjuel_hydhel}_*`.

The signed atomic-flux and CX momentum/energy profile figures use linear y-axes. Difference figures retain the signed peak-scaled normalization above.
