# KN1DPy Numerical Verification Program

## Objectives

The numerical verification program will:

- Verify numerical algorithms independently of atomic and molecular physics.
- Establish a reliable numerical baseline before reaction-physics changes.
- Support future improvements to solver stability.
- Support future extension of KN1DPy to helium and argon.

Verification should use analytical, manufactured, or controlled synthetic inputs wherever the production architecture permits. Reaction-rate accuracy is outside this program until the numerical baseline is established.

## Evidence Categories

- **Mathematical verification:** comparison against an independently derived analytical result or invariant.
- **Numerical characterization:** records actual behavior, including behavior for unsupported inputs, without declaring that behavior desirable.
- **Proposed software contract:** a proposed API behavior that has not been adopted or documented by production code.
- **Blocked verification:** a requirement that cannot yet be isolated or tested through a stable production interface.

A failing proposed-contract assertion records a gap; it does not by itself establish an existing documented guarantee. Confirmed implementation behavior and suspected numerical consequences must remain distinct.

## Package Scope

| Package | Scope |
|---|---|
| A1 | Velocity-space geometry |
| A2 | Velocity grid generation |
| A3 | Numerical quadrature |
| A4 | Distribution functions and moments |
| A5 | Normalization and dimensional consistency |
| A6 | Spatial grid generation |
| B | Interpolation and distribution remapping |
| C | Kinetic transport |
| D | Solver control and convergence |
| E | Integrated numerical verification |

## Package Records

### A1: Velocity-Space Geometry

- **Objectives:** Verify velocity-cell faces, widths, cylindrical radial weights, cell volumes, total domain volume, symmetry, and the squared-speed array for manually specified center grids. Characterize invalid, unsupported, and downstream-restricted inputs separately.
- **Production components:** [`VSpace_Differentials`](../../KN1DPy/make_dvr_dvx.py) computes radial and axial faces and widths, `dvr_vol`, `dvr_vol_h_order`, `volume`, `vmag_squared`, padded auxiliaries, and positive/negative velocity indices. Core formulas are at [`make_dvr_dvx.py`](../../KN1DPy/make_dvr_dvx.py#L50).
- **Analytical references:** For each cell, use `V = pi * (r_right**2 - r_left**2) * (vx_right - vx_left)`. Uniform case: `vr=[0.5, 1.5]`, `vx=[-1.5, -0.5, 0.5, 1.5]`; radial faces `[0, 1, 2]`, axial faces `[-2, -1, 0, 1, 2]`, total volume `16*pi`. Nonuniform case: `vr=[0.5, 1.5, 3]`, `vx=[-3, -1, 2, 5]`; radial faces `[0, 1, 2.25, 3.75]`, axial faces `[-4, -2, 0.5, 3.5, 6.5]`, total volume `(4725/32)*pi`. Independently specified `vmag_squared` is `vr[:,None]**2 + vx[None,:]**2` for these centers.
- **Verification requirements:** A01 uniform geometry; A02 nonuniform geometry; A03 radial boundary at the origin; A04 exact cylindrical cell volumes; A05 exact total velocity-domain volume; A06 mirrored axial faces and cell volumes; A07 malformed geometry, nonfinite centers, duplicate centers, dimensionality, and characterization of mathematically valid but unsupported grids.
- **Test location:** [`tests/numerics/test_velocity_geometry.py`](../../tests/numerics/test_velocity_geometry.py).
- **Results:** Final focused run on 2026-12-09: **13 passed, 12 failed, 8 warnings in 0.60 seconds**. The six geometry requirements A01-A06, analytical `vmag_squared`, zero-axial-center geometry, and unsupported-input characterization passed. The 12 failures were proposed validation checks, not failed analytical geometry identities.
- **Outstanding issues:** NUM-001. The constructor accepts many malformed/nonfinite center arrays without validation and leaks `IndexError` for empty input. Duplicate/decreasing centers produce zero, negative, or nonsensical widths/weights. The one-dimensional `ValueError` contract is proposed and requires formal adoption. Empty/singleton grids lack enough center spacing for current extrapolation; one-sided `vx` is rejected indirectly by unconditional sign-index lookup. A zero `vx` center is geometrically valid but is forbidden by downstream H/H2 solver validation.
- **Completion status:** A1 verification is complete with outstanding validation deficiencies. This does not mean the production input contract has been formally adopted or that the deficiencies are resolved.

### A2: Velocity Grid Generation

- **Objectives:** Verify the uniform and nonuniform production formulas, valid generated-grid geometry, energy-bin conversion/insertion, and temperature normalization using compact analytical cases.
- **Production components:** [`KineticMesh.create_vr_vx_mesh`](../../KN1DPy/kinetic_mesh.py#L187), with downstream geometry from `VSpace_Differentials`.
- **Analytical references:** Uniform case `nv=4`, `Ti=[2,2.2]`: `Tnorm=2.1`, `vmax=3.5`, and positive radial centers `[7/8, 7/4, 21/8, 7/2]`. Nonuniform case `nv=2`, `Ti=[1,4]`: `Tnorm=2.5`, `g=4`, `b=7/24`, and positive radial centers `[35/24, 7/2]`. For energy-bin case `Ti=[1,4]`, `E0=[1,4]`, the documented temperature mean is `2.5`; inserted centers are `[sqrt(2/5), sqrt(8/5)]`, since `v0=sqrt(E0/Tnorm)`.
- **Verification requirements:** A2-01 uniform grid; A2-02 nonuniform grid; A2-03 finite, ordered, positive radial centers and symmetric axial centers; A2-04 correct energy-to-velocity conversion and bin insertion; A2-05 temperature normalization. Detailed malformed-input, branch-threshold, and unusual-parameter characterization is deferred unless a correctness result requires it.
- **Test location:** [`tests/numerics/test_velocity_grid_generation.py`](../../tests/numerics/test_velocity_grid_generation.py).
- **Results:** Focused run on 2026-12-09: **3 passed, 1 failed in 0.42 seconds**. Uniform and nonuniform formulas, valid-grid properties, and energy-bin insertion/conversion pass. A2-05 asserts a profile-only mean of `2.5` for `Ti=[1,4]`, `E0=[1.5,2.5]`; the IDL-compatible augmented mean is `2.25`. The prior docstring did not explain augmentation; the current docstring does. After the scientific assessment and restoration, the expanded focused file reports **11 passed, 1 failed**, including four explicitly isolated experimental cases and the unchanged unresolved assertion.
- **Outstanding issues:** NUM-007 remains open for cutoff/truncation quantification. NUM-015 is an unresolved scientific-method assessment, not a confirmed translation defect. The original profile-only test remains an explicit failure until a normalization contract is adopted. NUM-020 tracks observed negative atomic distributions independently. ARCH-001 continues to constrain species generalization.
- **Completion status:** Partially verified. A2-01 through A2-04 pass the focused analytical cases; A2-05 requires an agreed scientific normalization contract. A2 is not closed.

#### NUM-015 investigation and restoration

- The legacy expression is `Taug = concatenate(Ti, E0[E0 > 0])`, filtered to `Taug < Tmax` when `Tmax > 0`, followed by `Tnorm = nanmean(Taug)`. The studied alternative uses the same E0-augmented and cutoff-filtered array for min/max grading but sets `Tnorm = nanmean(Ti[Ti < Tmax])`, or `nanmean(Ti)` without a cutoff. Both insert `v0 = sqrt(E0/Tnorm)` and use `vth = sqrt(2 Q Tnorm/(mu m_H))`; consequently `0.5 mu m_H (v0 vth)**2/Q = E0`. The local [`IDL implementation`](../../IDL/create_vrvxmesh.pro#L54) uses the augmented mean.
- [`num015_normalization_experiment.py`](../../scripts/num015_normalization_experiment.py) preserves the profile-only implementation independently of production and loads the legacy method from `938bbc0dd5ddc266ded82db8be0689e56bfa87ca`. [`assess_num015_convergence.py`](../../scripts/assess_num015_convergence.py) selects either method inside the scientific run; [`compare_num015_thermal_normalization.py`](../../scripts/compare_num015_thermal_normalization.py) likewise maps before/after to legacy/profile-only. The analysis script is [`summarize_num015_convergence.py`](../../scripts/summarize_num015_convergence.py). Repeated fixed-spatial C-Mod `nv=6` runs and the original comparison workflow reproduced all saved atomic, molecular and mesh arrays bit-for-bit for both conventions after restoration.
- The diagnostic C-Mod study held ionization, recombination and collision flags fixed; H2 `nv=6,12,18,24` was varied with H `nv=10`. Fixed-spatial runs satisfied the `1e-5` outer criterion in 9 iterations. Neither convention showed converged physical results: the peak-scaled H2 density change between `nv=18` and `24` was 7.37% legacy / 7.08% profile, and H2 CX energy transfer changed 15.19% / 14.61%. Maximum H2 radial node speeds were 149.217 / 158.628 km/s; different finite domains and changing outer cell boundaries preclude an isolated truncation conclusion. All E0 mesh targets were recovered within `4.17e-16` relative error.
- Final normalized global hydrogen-flux residuals were `4.17e-6`–`1.36e-5`; H2/H momentum mismatch decreased from 4.11% / 4.23% at `nv=6` to 1.31% / 1.36% at `nv=24`. H2 self-elastic particle/momentum/energy errors were at most `3.29e-15`; atomic self-elastic momentum and energy errors were approximately `3.31e-6` and `3.40e-6`. CX momentum comparisons with the configured simplified model differ by roughly 16.0–16.2% for H and 17.9–19.9% for H2; no global energy-closure result is available. Atomic negative distributions are separately tracked in NUM-020.
- Restored full-suite result: **242 passed, 13 failed, 17 warnings** versus **234 passed, 13 failed** before NUM-015. The same 12 NUM-001 cases and original NUM-015 assertion fail; eight added cases pass. All 48 regression snapshots pass, including the 29 that changed in the experiment. No snapshot or tolerance was modified. Logs, figures, CSVs and raw outputs remain in ignored `Results/num015_normalization_assessment/` and `Results/num015_thermal_normalization/`; the retained scientific summary includes complete reproduction commands.

To reproduce the fixed-spatial resolution study on Windows from the repository root, with the local legacy commit available, use a new output directory:

```powershell
$env:PYTHONPATH=(Get-Location).Path
$env:OPENBLAS_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'
$root='Results\num015_reproduction'
foreach ($nv in @(6,12,18,24)) {
  foreach ($model in @('legacy','profile')) {
    .\.venv\Scripts\python.exe scripts\assess_num015_convergence.py --convention $model --h2-nv $nv --output $root
    if ($LASTEXITCODE -ne 0) { throw 'Adaptive run failed' }
  }
}
foreach ($nv in @(6,12,18,24)) {
  foreach ($model in @('legacy','profile')) {
    .\.venv\Scripts\python.exe scripts\assess_num015_convergence.py --convention $model --h2-nv $nv --output "$root\fixed_tight" --fixed-spatial-reference "$root\legacy_h2nv6" --truncate 0.00001
    if ($LASTEXITCODE -ne 0) { throw 'Fixed run failed' }
  }
}
.\.venv\Scripts\python.exe scripts\summarize_num015_convergence.py --root $root --fixed-directory "$root\fixed_tight" --output-name assessment
if ($LASTEXITCODE -ne 0) { throw 'Analysis failed' }
```

The adaptive runs use `truncate=1e-3`; the fixed runs use `1e-5`, so the two sweeps differ in iteration criterion as well as spatial-mesh treatment. The separate integrated comparison supports `--stage before` then `--stage after`, with a new `--output-root`; it refuses to overwrite an existing stage or comparison directory.

#### Historical profile-only regression impact

The following are historical profile-only-versus-legacy snapshot differences, not failures after restoration. All 29 are float64 dimensionful spatial arrays; the test used `rtol=atol=1e-3`. `|Δ|max` is in the field's physical units, `%max` is the maximum absolute relative difference over nonzero references, and `Rmax=max(|Δ|/(1e-3+1e-3|reference|))`. Large relative tail values need not imply large absolute changes. Densities (`nH2`, `nHP`) use m^-3; temperatures (`TH`, `TH2`) eV; particle fluxes (`GammaxH`, `GammaxH2`) m^-2 s^-1; sources (`SH`, `SP`) m^-3 s^-1; and total energy fluxes (`qxH_total`, `qxH2_total`) W m^-2.

| Case | Field | Failed elements | \|Δ\|max | %max | Rmax |
|---|---|---:|---:|---:|---:|
| C-Mod | GammaxH2 | 48/52 | 3.56756e18 | 2.7157 | 27.157 |
| C-Mod | SH | 47/52 | 1.81282e21 | 2.65415 | 26.5415 |
| C-Mod | SP | 47/52 | 7.34524e20 | 2.65415 | 26.5415 |
| C-Mod | TH | 8/76 | 0.0632015 | 2.28588 | 16.7872 |
| C-Mod | TH2 | 51/52 | 0.0353657 | 1.58562 | 10.9478 |
| C-Mod | nH2 | 47/52 | 3.02364e15 | 2.65415 | 26.5415 |
| C-Mod | nHP | 47/52 | 6.32929e13 | 2.65415 | 26.5415 |
| C-Mod | qxH2_total | 52/52 | 2.05009 | 2.28561 | 22.2406 |
| C-Mod | qxH_total | 9/76 | 90.8179 | 0.695868 | 6.95814 |
| DIII-D | GammaxH | 5/72 | 1.30136e16 | 0.266278 | 2.66278 |
| DIII-D | GammaxH2 | 48/52 | 8.09627e15 | 3.72812 | 37.2812 |
| DIII-D | SH | 46/52 | 2.70788e18 | 3.99295 | 39.9295 |
| DIII-D | SP | 46/52 | 8.90751e17 | 3.99295 | 39.9295 |
| DIII-D | TH | 10/72 | 0.0406231 | 0.373964 | 3.41724 |
| DIII-D | TH2 | 45/52 | 0.0856158 | 1.88969 | 15.4801 |
| DIII-D | nH2 | 46/52 | 1.84541e13 | 3.99295 | 39.9295 |
| DIII-D | nHP | 46/52 | 2.40331e12 | 3.99295 | 39.9295 |
| DIII-D | qxH2_total | 52/52 | 0.011676 | 21.7821 | 11.082 |
| DIII-D | qxH_total | 2/72 | 0.252572 | 0.111784 | 1.11291 |
| MAST-U | GammaxH | 38/229 | 1.11685e16 | 17.9771 | 179.771 |
| MAST-U | GammaxH2 | 66/147 | 6.69969e15 | 1.64793 | 16.4793 |
| MAST-U | SH | 103/147 | 7.43108e17 | 1.89457 | 18.9457 |
| MAST-U | SP | 103/147 | 5.28818e17 | 1.89457 | 18.9457 |
| MAST-U | TH | 105/229 | 0.0254595 | 0.465016 | 3.928 |
| MAST-U | TH2 | 40/147 | 0.0135236 | 0.667958 | 3.41062 |
| MAST-U | nH2 | 103/147 | 1.34174e13 | 1.89457 | 18.9457 |
| MAST-U | nHP | 103/147 | 3.93677e11 | 1.89457 | 18.9457 |
| MAST-U | qxH2_total | 140/147 | 0.00959977 | 166.717 | 8.36128 |
| MAST-U | qxH_total | 21/229 | 0.122361 | 0.214538 | 1.49832 |

### A3: Numerical Quadrature

- **Objectives:** Verify cylindrical velocity quadrature on prescribed finite-domain distributions, independently of collision and reaction rates. A3 was assessed together with A4 and A5 as one moment-recovery activity.
- **Production components:** `VSpace_Differentials` supplies cell measures; [`KineticH2._compute_iteration_results`](../../KN1DPy/kinetic_h2.py#L617) calculates density, flux, mean velocity, pressure, and temperature from the distribution using these measures.
- **Analytical references:** Exact separable integrals of a drifting three-dimensional Maxwellian over a cylinder `0 <= vr <= R`, `vx_left <= vx <= vx_right`, using radial measure `2*pi*vr dvr` and analytic error-function axial integrals. The reference explicitly includes finite-domain truncation.
- **Verification requirements:** Stationary and drifting Maxwellian moment recovery plus fixed-physical-domain refinement. The test holds the physical domain fixed while refining center-sampled quadrature; it does not duplicate A1 cell-geometry checks.
- **Test location:** [`tests/numerics/test_velocity_moments.py`](../../tests/numerics/test_velocity_moments.py), shared with A4 and A5.
- **Results:** Focused run on 2026-12-09: **4 passed in 0.04 seconds**. Production density, flux, mean velocity, pressure, and central temperature matched the finite-domain reference; density, flux, and temperature errors decreased over the tested refinement sequence.
- **Outstanding issues:** The in-scope center-weighted distribution reductions were centralized in Step 2A; collision-only and conservation moments remain species-specific by design (ARCH-003). Fixed angular integration NUM-010 is not exercised by these collision-free cases.
- **Completion status:** Completed for the tested `KineticH2` molecular moment path. Atomic H result compilation and full solver constructor normalization remain blocked by physics coupling and are not claimed verified.

### A4: Distribution Functions and Moments

- **Objectives:** Verify stationary and drifting prescribed Maxwellians, including separation of thermal temperature from directed motion.
- **Production components:** [`KineticH2._compute_iteration_results`](../../KN1DPy/kinetic_h2.py#L617). Reference distributions are constructed directly from the physical Maxwellian formula, not with [`create_shifted_maxwellian`](../../KN1DPy/create_shifted_maxwellian.py).
- **Analytical references:** Finite-domain Gaussian integrals provide density, flux, mean velocity, central second moment, pressure, and temperature. Directed drift is excluded from central thermal temperature.
- **Verification requirements:** Recover stationary and drifting quantities and demonstrate velocity-grid refinement against the same finite-domain reference.
- **Test location:** [`tests/numerics/test_velocity_moments.py`](../../tests/numerics/test_velocity_moments.py), combined with A3 and A5.
- **Results:** Focused run on 2026-12-09: **4 passed in 0.04 seconds**. The tested molecular solver result path recovered density, flux, mean velocity, pressure, and central temperature.
- **Outstanding issues:** The test does not exercise atomic H `_compile_results`, `create_shifted_maxwellian`, collision operators, or the full solver constructor. Their rate-coupled paths remain blocked for this isolated activity. See ARCH-002 and ARCH-003; truncation policy remains NUM-007.
- **Completion status:** Completed for the selected collision-free molecular moment path; atomic and collision-operator moment verification remains blocked/not started.
- **Step 2A:** `tests/numerics/test_distribution_integration.py` independently compares the shared raw weighted-sum kernel with the original center expressions for signed synthetic data, full and partial domains, arbitrary velocity weights, and directly centered moments (3 passed). The four C-Mod/MAST-U frozen production runs reproduced every output array exactly; retained-distribution equivalence and benchmark details are in the [integration inventory](distribution_integration_inventory.md#11-step-2a-center-weighted-integral-refactor).
- **Step 2A.2 / 2B:** Added a center-only method-neutral grouped moment interface with density, flux, second moments, directly centered axial second moment, random energy, and axial energy flux. Independent tests cover full/partial domains, signed data, grouping, recalculation, positive scaling, and unsupported-method rejection. Final C-Mod/MAST-U benchmarks match both original frozen and accepted Step 2A arrays exactly.
- **Step 3A:** Added `PCHIPDistribution` and `method="pchip"` support. It transfers the accepted limited-face axial/radial reconstruction and shares one reconstruction for grouped moments. Existing experimental four-moment outputs, sample reproduction, partial domains, signed retained H slices and additional centered/energy moments are covered by focused tests. Center and compensation/remapping tests remain unchanged.
- **Step 3A.6–3A.8 cleanup:** Production PCHIP now caches immutable reference quadrature and grid/domain transforms, vectorizes origin/outer radial moments and limits integration work to requested moments. The cleaned backend reproduces the retained experimental four moments exactly; strengthened tests cover grid reuse/staleness, asymmetric/nonseparable distributions, partial positive/negative/straddling-zero domains and signed samples.
- **Steps 3B/3C.1:** Public `kn1d`/`kn1d_lite` calls accept `distribution_integration="center"|"pchip"` and `[numerical]` TOML configuration. PCHIP is final-output-only: separate `*_pchip` H/H2 moments are added after convergence. C-Mod/MAST-U center and PCHIP kinetic arrays and iteration histories matched exactly. Activated center arrays matched frozen references exactly.
- **3C.2:** The original center H/H2 total energy-flux expressions were already correct: `0.5*n*m*U**2` inside parentheses multiplied by `U`, equivalently `0.5*n*m*U**3` after distributing the factor. A recent attempted correction incorrectly introduced a fourth-power implementation. The correct expression is restored in center and PCHIP reporting; collision/conservation feedback is unchanged. Boundary PCHIP normalization uses a full smooth Maxwellian and is limited where a discontinuous half representation cannot be normalized consistently.
- **3C.2 correction:** Center and PCHIP reporting share the corrected physical conversion `0.5*n*m*U**3 + 2.5*p*Q*U + Q*pi_xx*U + qx`, using physical mass and eV/m³ pressure/stress. Molecular boundary PCHIP normalization uses the full underlying Maxwellian and retains center normalization when only a zeroed/discontinuous half distribution is available.
- **Final 3C.2 corrected benchmark:** C-Mod center/PCHIP runs were 9/8 outer iterations; MAST-U was 6/6. Corrected center runs preserve frozen non-total-energy arrays and intentionally change only `qxH_total`/`qxH2_total`; PCHIP boundary runs change H/H2 distributions and moments. Corrected arrays are separate from frozen references.
- **Task A energy-flux correction:** The replacement test compares center and PCHIP physical reporting against independent direct weighted integrals for H and H2 masses, positive/negative/near-zero drift and saved C-Mod H/H2 distributions. The PCHIP direct integral uses normalized `r,x` coordinates unchanged and is scaled once by `mass/2*vth**3`. A fourth-power expression is retained only inside a scale-aware regression test and fails the direct comparison.
- **Production named-moment connection:** H/H2 result compilation, moment caches, shifted-Maxwellian compensation, remapping targets, wall moments and source density now call `integrate_distribution_moments`. Full-domain calls use the original distribution directly; partial domains slice only when needed. Collision coefficient integrals and conservation diagnostics remain on `integrate_center_distribution`.

### A5: Normalization and Dimensional Consistency

- **Objectives:** Verify physical moments remain consistent under equivalent normalized representations and supported hydrogen/deuterium mass factors.
- **Production components:** The test invokes [`KineticH2._compute_iteration_results`](../../KN1DPy/kinetic_h2.py#L617), which applies `vth`, `mu`, and the molecular mass factor to moments. Constants are in [`common/constants.py`](../../KN1DPy/common/constants.py#L3).
- **Analytical references:** Direct physical Maxwellians for molecular masses `2*mu*H_MASS`, with fixed physical cell centers/domain while `Tnorm` changes. The test also checks the analytic characteristic-speed ratio `v_D/v_H=1/sqrt(2)` at equal temperature.
- **Verification requirements:** Compare density, flux, mean velocity, pressure, and temperature for `mu=1,2` under two reference temperatures while preserving the same physical distribution and integration domain.
- **Test location:** [`tests/numerics/test_velocity_moments.py`](../../tests/numerics/test_velocity_moments.py), combined with A3 and A4.
- **Results:** Focused run on 2026-12-09: **4 passed in 0.04 seconds**. Both supported mass factors and both normalizations matched the finite-domain references and each other.
- **Outstanding issues:** The test constructs the dimensionless solver object without running its full constructor; it verifies the moment scaling path with independently calculated `vth`, not constructor initialization end to end. Public species support remains restricted as tracked by ARCH-001. A2 normalization behavior NUM-015 remains open and is cross-relevant; this test does not close it.
- **Completion status:** Completed for the tested moment-path scaling; general species and full constructor normalization remain unverified.

### A6: Spatial Grid Generation

- **Objectives:** Verify spatial domain truncation, monotonicity, adaptive spacing, and behavior under controlled prescribed rate profiles. A6 was assessed in one activity with Package B.
- **Production components:** [`KineticMesh.__init__`](../../KN1DPy/kinetic_mesh.py#L44), including rate-derived optical-depth extent and adaptive `dx_max` construction.
- **Analytical references:** A linear spatial profile, exactly recovered by the production linear interpolator.
- **Verification requirements:** Linear spatial interpolation is verified. Full `KineticMesh.__init__` grid generation remains blocked in this activity because extent and adaptive spacing are coupled to reaction-rate calculations; no rate-independent constructor path was introduced.
- **Test location:** [`tests/numerics/test_mesh_remapping.py`](../../tests/numerics/test_mesh_remapping.py), shared with Package B.
- **Results:** Focused run on 2026-12-09: **2 passed, 2 failed, 4 warnings in 0.32 seconds**. The spatial interpolation case passed. The two remapping failures are recorded in B/NUM-016.
- **Outstanding issues:** ARCH-004; grid extent also depends on physical rate functions.
- **Completion status:** Verification activity closed with outstanding deficiency. Spatial interpolation passed; production spatial mesh construction remains blocked/unverified.

### B: Interpolation and Distribution Remapping

- **Objectives:** Verify interpolation accuracy, identical-grid remapping, conservative transfer between resolutions, and equivalent physical distributions across normalizations. Package B was assessed in one activity with A6.
- **Production components:** [`utils.py`](../../KN1DPy/utils.py#L241), [`interp_fvrvxx.py`](../../KN1DPy/interp_fvrvxx.py#L92), and `compensate_distribution`.
- **Analytical references:** Linear interpolation is exact. Maxwellian remapping references use exact finite-cylinder Gaussian integrals from A3-A5 on fixed physical cell domains. The coarse baseline treats each coarse value as piecewise constant at fine-grid centers. Moment accuracy is compared with the analytical finite-domain reference; the allowed transfer budget includes the production compensation path's `1e-6` low-weight cutoff and finite velocity support. Density is checked as a discrete conservation invariant.
- **Verification requirements:** Identity remap should preserve distribution and moments to roundoff; resolution remap should conserve density, preserve positivity, maintain moments within the finite-grid/cutoff budget, and improve distribution accuracy; normalization remap should preserve the physical distribution on equivalent physical grids.
- **Test location:** [`tests/numerics/test_mesh_remapping.py`](../../tests/numerics/test_mesh_remapping.py), shared with A6.
- **Results:** The initial focused run on 2026-12-09 had **2 passed, 2 failed, 4 warnings**. The signed-zero limiter defect was corrected using a scale-aware accumulation bound for no-op moments and a guarded positivity scale. The focused compensation/remapping/Maxwellian moment suite now passes **15 tests**, including identity, equivalent-normalization, near-zero flow, genuine correction, positivity-limited correction, and shifted-Maxwellian caller coverage. Coarse-to-fine remapping still preserves density to roundoff, stays nonnegative, improves the piecewise-constant coarse reconstruction's distribution error, and meets the cutoff-derived moment error budget.
- **Follow-up:** See the [NUM-008 raw-to-final comparison](#num-008-cylindrical-remapping). The MAST-U/C-Mod `max(Xa)` and `min(Vra)` warnings test edge values, not omitted particle content. NUM-009, NUM-011 and NUM-014 are distinct from the overlap coefficient.
- **Completion status:** The selected spatial interpolation, remapping, and moment-preservation tests pass. Broader support-boundary policies and other outstanding numerical issues remain open.

### C: Kinetic Transport

- **Objectives:** Verify production directional spatial sweeps with collision terms disabled, prescribed constant loss/source, inflow boundaries, and a compact refinement comparison.
- **Production components:** [`KineticH._compute_mesh_equation_coefficients`](../../KN1DPy/kinetic_h.py#L765) and [`KineticH._run_iteration_scheme`](../../KN1DPy/kinetic_h.py#L390); H₂ counterparts [`_compute_mesh_equation_coefficients`](../../KN1DPy/kinetic_h2.py#L832) and [`_run_iteration_scheme`](../../KN1DPy/kinetic_h2.py#L411). The zero-generation sweeps are production code; synthetic harnesses bypass physical rate initialization.
- **Analytical references:** Along distance `s` measured from inflow, `f(s)=f_in` for collisionless propagation with zero source; pure absorption `f(s)=f_in exp(-nu*s/abs(vx))`; constant source/loss `f(s)=S/nu+(f_in-S/nu)exp(-nu*s/abs(vx))`, with the `nu=0` limit `f_in+S*s/abs(vx)`. For constant loss, the production discrete attenuation factor is `r=(1-eta/2)/(1+eta/2)`, `eta=nu*dx/abs(vx)`.
- **Verification requirements:** C-01 collisionless transport; C-02 constant loss; C-03 constant source; C-04 combined source/loss; C-05 representative spatial refinement; C-06 positivity limit and mesh safeguard.
- **Test location:** [`tests/numerics/test_kinetic_transport.py`](../../tests/numerics/test_kinetic_transport.py).
- **Results:** Focused run on 2026-12-09 using the repository `.venv`: **4 passed in 0.08 seconds**. H and H₂ zero-generation sweeps matched collisionless, source, and absorption references with positive `vx` inflow at the left boundary and zero negative-velocity inflow at the right. The absorption factor matches trapezoidal attenuation. At `eta=1.8` solutions remained positive; a case with `eta>2` was rejected by the production mesh-spacing safeguard. Combined source/loss errors decreased over 8, 16, and 32 spatial intervals.
- **Outstanding issues:** Tests isolate zero-generation transport and do not verify collision-generation operators or integrated physical-rate setup (ARCH-002, ARCH-003, NUM-010, NUM-012). H₂ requires a minimal generation stub and active outer convergence guard; no-iteration H₂ nontermination is cross-referenced to NUM-003. The local safeguard's positivity limit applies to prescribed loss only in this synthetic case.
- **Completion status:** Completed for the tested rate-independent zero-generation transport path, with collision-generation and integrated solver requirements blocked/not verified.

### D: Solver Control and Convergence

- **Objectives:** Verify known convergent production iterations, compare stopping criteria with independent equation/solution error, and verify bounded, predictable nonconvergence.
- **Production components:** H outer seed loop and generation loop in [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L390); H₂ outer seed and generation loops in [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L411); coupled H/H₂ loop in [`kn1d.py`](../../KN1DPy/kn1d.py#L318).
- **Analytical references:** Controlled fixed points and independently computed transport residuals are suitable only after the iteration operator and stopping controller accept synthetic numerical inputs; no such case is currently established.
- **Verification requirements:** D-01 known-convergent production iteration; D-02 stopping accuracy against independent residual/solution error; D-03 bounded controlled nonconvergence. None was tested in this activity.
- **Test location:** None. `tests/numerics/test_solver_convergence.py` was not created because a meaningful rate-independent test requires fabricating collision/rate state or bypassing the convergence logic, and the production outer loops are unbounded.
- **Results:** No Package D tests were run. The review confirmed that collision-generation loops have a `max_gen` guard, but H/H₂ outer loops and the coupled loop do not. H₂'s no-iteration hang is recorded under NUM-003. Density-change stopping criteria and verbosity-dependent diagnostics are not exposed as independent residual results.
- **Outstanding issues:** NUM-002, NUM-003, NUM-004, NUM-005, NUM-006, and ARCH-002.
- **Minimal enabling changes:** Separate a rate-independent iteration operator from the species physics; accept prescribed source/loss/redistribution arrays; expose the convergence metric and governing-equation residual; add explicit caps and nonconvergence outcomes to all outer loops. Until then, controlled convergence/nonconvergence verification is blocked.
- **Completion status:** Blocked, not verified. Do not begin Package E until the iteration interface and termination behavior are testable.

### E: Integrated Numerical Verification

- **Objectives:** Verify conservation across integrated numerical components while keeping physical reaction accuracy out of scope.
- **Production components:** The Package C synthetic H/H₂ transport harness and the production zero-generation spatial sweeps.
- **Analytical references:** Steady particle balance `Gamma(x_right)-Gamma(x_left) = integral_x(source_density-loss_density) dx`. The source and loss terms are integrated with the spatial trapezoid used by the endpoint-averaged transport recurrence; velocity moments use the production cell-volume quadrature.
- **Verification requirements:** E-01 global particle conservation for representative prescribed constant source/loss transport.
- **Test location:** [`tests/numerics/test_particle_balance.py`](../../tests/numerics/test_particle_balance.py).
- **Results:** Focused run on 2026-12-09: **1 passed in 0.06 seconds**, using a 30-second external timeout. The independent boundary-flux difference matched spatially trapezoidal source-minus-loss for both H and H₂ synthetic transport solutions within a roundoff-scaled bound.
- **Outstanding issues:** This verifies only the zero-generation synthetic source/loss case. Production balance diagnostics, collision-generation conservation, and fully coupled physical cases remain unverified; see NUM-006, ARCH-002, and Package C's blocked scope.
- **Completion status:** Partially verified for the synthetic global particle balance; the broader integrated package remains incomplete.

## Documentation Maintenance Protocol

1. Every completed verification package updates this file.
2. Every new deficiency receives a stable technical debt identifier.
3. Every significant development decision is recorded in [`development_log.md`](development_log.md).
4. Every resolved issue references its verification evidence and resolution commit.
5. Every development session records the current branch, test status, outstanding blockers, and next action.
6. Existing issue identifiers must never be reused.
7. Do not delete resolved issues; retain their resolution history.
8. Do not invent source references, test results, or numerical acceptance criteria.
9. Keep confirmed defects distinct from suspected defects and proposed improvements.

## A03.2: Atomic Reaction and Operator Baseline

### Scope

Establish isolated coefficient, configuration, ionization/recombination operator, and CX baseline coverage before database implementation.

### Test locations

- [`tests/test_atomic_reaction_coefficients.py`](../../tests/test_atomic_reaction_coefficients.py): legacy coefficient formula and bundled-data characterization.
- [`tests/test_atomic_configuration.py`](../../tests/test_atomic_configuration.py): model dispatch, recombination enablement, CX enablement, and defaults.
- [`tests/test_atomic_ionization_recombination_operators.py`](../../tests/test_atomic_ionization_recombination_operators.py): production ionization/recombination normalization and particle balance.
- [`tests/test_atomic_cx_baseline.py`](../../tests/test_atomic_cx_baseline.py): simple/full CX conservation and representative held-fixed baseline quantities.

### Results

- 55 targeted atomic tests pass.
- Complete suite: **169 passed, 15 failed, 0 errors**.
- ENV-001 is resolved in the active `.venv` by `snaptol==0.0.5`; `snaptolshot` is registered.
- The 15 failures are the established NUM-001, NUM-015 and NUM-016 numerical baseline.

### CX units and regression clarification

- Simple-CX normalized sink/source is \(ni*nH*Kcx/vth\). For `ni=2e18`, `nH=1e18`, `Kcx=5e-14`, and `vth=100`, this is \(1e21\).
- The physical volumetric rate is \(ni*nH*Kcx=vth*(normalized-rate)\), or \(1e23\,m^{-3}s^{-1}\).
- Full-CX results retain the velocity-grid normalization and are multiplied by `vth` by `_compile_results` where physical source/sink quantities are required.
- `RxHCX` uses `Rx_coef = mu*m_H*vth` and has units \(\mathrm{N\,m^{-2}}\) (momentum transfer per area).
- `EHCX` uses `E_coef = 0.5*mu*m_H*vth**2` and has units \(\mathrm{W\,m^{-3}}\) (volumetric energy transfer).
- Synthetic quantities are not values from the actual Janev coefficient functions.

### Database implications

- Preserve existing operator functions and both CX modes.
- Verify HYDHEL data against the existing arguments and units rather than changing the operators.
- Keep H/D convention verification separate from original collision-reference validation.

## NUM-020: C-Mod Distribution Positivity

### Configuration and provenance

- Input is the existing `examples/C-Mod/input/cmod_test_in.sav` (SHA-256 `05fb472ffd613c9ca9a509cd09dfd3e9979db4d6282975a2d57971dadfff2994`); all collision flags from the existing C-Mod config are enabled, including `SIMPLE_CX`. Use `mu=2`, `truncate=1e-5`, `max_gen=100`, and one BLAS/OpenMP thread. The standard AMJUEL case uses H `nv=10`, H2 `nv=6`, and `grid_fctr=0.3`. Coefficients in the solver were checked against AMJUEL ionization and Janev recombination.
- Local historical snapshots were extracted from `fa86f8a173ff1b498b05d15691ddea37e05ae18d`, `2e0a72c9f295172a23533dd8b20425f72d6e1ed9`, `c2eb6daba9416b83144b1af2bc517d23c4f00891`, and current `0f8c3add2c4dc9eeb75352793a7745bcb6536544`. The identical-physics comparison uses Janev ionization and recombination and `grid_fctr=0.1`; `fa86f8a` with `grid_fctr=0.3` aborts on its existing `x mesh spacing is too large` check. The check was not suppressed. All four finer runs converge in seven outer iterations; all saved H, H2, and mesh arrays are exactly equal.
- ADAS was examined separately before and after the ADAS mesh fix, using `56991f11143ea4f5c7fc82cf7e6313516c3420a7` and `502bd93d02e46e2458d66c289430407e6e83d304`. Both use the same local `scd12_h.dat` SHA-256 `be148c6a9d1f5d55a35d9bc80f34e1fa9ca5962cb12385972b2063d10dba5897` and `acd12_h.dat` SHA-256 `7dedb1ca6f81382305e2b2f5ecf27e533bb755aa8120cb3ae8b498a0d3f166f6`; these data are not included in this work. The fix changes the H mesh from 186 to 179 nodes; minimum H distribution/global peak changes from -1.38085% to -1.42247%. These are different meshes, not a controlled fixed-grid amplification measurement.
- The standard AMJUEL run converges in nine iterations, final normalized molecular-density change `3.42424e-6`, with finite output arrays. AMJUEL/Janev selection was verified against the actual stored kinetic coefficients. Trace/no-trace raw H, H2 and mesh arrays are bit-identical. The optional detailed diagnostics give normalized global H flux residual `4.54996e-6` and H2/H momentum mismatch `0.0411313`; they do not establish global energy closure. `max(Xa)` and `min(Vra)` interpolation-support warnings and the viscosity cross-section message remain.
- At current `0f8c3ad`, changing only ionization from Janev to AMJUEL with Janev recombination and `grid_fctr=0.1` changes the minimum H distribution/global peak from -1.337% to -1.028% and the atomic mesh from 186 to 172 nodes. This shows model sensitivity for these settings, not an isolated fixed-mesh effect or a general bound on amplification. Every saved numeric H, H2 and mesh field in the nine compared historical, model and resolution runs was finite; all met the outer convergence criterion.

### First negative values and discrete feasibility

- Instrumentation observes negligible negative roundoff (`-6.29e-34` versus a peak of `18.59`) in an atomic shifted-Maxwellian correction. The first substantial negative then occurs in H2-H2 collision generation at [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L924): the nonnegative input slice enters [`compensate_distribution`](../../KN1DPy/create_shifted_maxwellian.py#L22) with `assume_pos=True` and emerges with minimum `-28730.1`, peak `73774.1`, and 86/338 negative cells. That target is realizable by nonnegative weights. The density-weighted H2-H2 collision distribution also becomes negative, but the saved H2 distribution and molecular atomic source remain nonnegative in the baseline run. Atomic elastic collision distributions later become negative; the traced atomic collision-generation transport updates and CX source first show only tiny negative values relative to their peaks. This does not prove positivity in other configurations.
- During H2-to-H remapping, the second radial row of the weighted interpolant is zero; the explicit `allow_neg` branch disables the limiter ([`create_shifted_maxwellian.py`](../../KN1DPy/create_shifted_maxwellian.py#L119), [`create_shifted_maxwellian.py`](../../KN1DPy/create_shifted_maxwellian.py#L205)). The first captured H2 remap has three negative cells; the first atomic-source remap has two, despite nonnegative inputs. The first H first-flight negative at `x=0.0033028282594345327 m` has zero incoming boundary distribution, positive transport coefficient (range `0.3773`–`0.9715` on that update), and negative source contribution. Later negative H is remapped back to H2. Thus transport is not the first producer of this observed atomic negativity.
- For nonnegative cell populations \(p_{ij}=f_{ij}V_{ij}/n\), \(\sum p_{ij}=1\), \(\sum p_{ij}v_{x,j}=u\), and \(\sum p_{ij}(v_{r,i}^2+v_{x,j}^2)=e\). Independent linear programs minimize/maximize \(e\) subject to the first two constraints and \(p_{ij}\ge0\). For the captured atomic-source remap, normalized target \(u=-3.0e-19\), \(e=0.01545666\), while the minimum realizable energy is `0.02354677`; with H `Tnorm=211.162512 eV`, these are `3.263867` and `4.972194 eV` on the mesh's reference-mass energy scale. For H2-to-H remapping the target is `0.067811 eV` on that same scale, also below the lower bound. No nonnegative redistribution on this unchanged grid can match those captured targets exactly.
- The captured H2 collision Maxwellian has normalized target energy `0.00161129` within its feasible range `[0.00110266, 24.5]`; negativity in that instance is not mathematically necessary. Captured distributions, target moments and independent feasibility results are saved in `first_compensation_*.npz` and `assessment/moment_feasibility.csv`. IDL contains the same `allow_neg` logic and unbounded Maxwellian correction ([`interp_fvrvxx.pro`](../../IDL/interp_fvrvxx.pro#L217), [`create_shifted_maxwellian.include`](../../IDL/create_shifted_maxwellian.include#L130)); no IDL simulation was run.
- The transport update uses a centered attenuation coefficient, for example \(A=(2v_x-\Delta x\alpha_k)/(2v_x+\Delta x\alpha_{k+1})\). It can become negative when \(\Delta x\alpha_k>2v_x\), even with nonnegative inputs; the code checks this separately. The observed first-flight negative occurs with positive \(A\), so this condition is a separate limitation, not the identified initiating event here.

### Clean PCHIP experimental assessment

- The preliminary PCHIP implementation used scalar PCHIP construction and scalar quadrature-point evaluation. It was not a mathematically efficient implementation and did not establish PCHIP accuracy independently.
- The replacement uses batched `PchipInterpolator` coefficients, vectorized evaluation, and four-point Gauss-Legendre integration over one-dimensional and tensor-cell intervals. A separable PCHIP oracle using exact segment-polynomial moments agrees with the general implementation to better than `2e-12`.
- On the retained `13x26` grid, the face-domain PCHIP raw density is `1.0740329518`, versus the full-face finite Maxwellian reference `1.0` and existing center density `1.2316009984`. PCHIP face density error is `7.403%`; center density error is `23.160%`.
- Face-domain PCHIP mean axial velocity is `1316.2224 m/s`, with radial and axial mean-squared velocities `1.1087153906e6` and `2.2661610705e6 m²/s²`. The corresponding finite-face references are `1262.5558623`, `889763.0244`, and `2038928.8176 m²/s²`.
- Node-to-node PCHIP density is `0.8237631380`, below the node-domain finite reference `0.7239971246255497` by about `13.78%`; the excluded radial/axial face regions are not renormalized. The node-domain result is not comparable as a complete-domain integral.
- Cylindrical-volume-weighted distribution error is `19.6447%` for face PCHIP and `20.2558%` for node PCHIP on their respective domains; existing face-center quadrature has `55.6885%` distribution error.
- The clean PCHIP implementation costs approximately `1.22 ms` per face-domain Maxwellian distribution and `1.47 ms` per node-domain distribution in a warmed focused run. Setup, coefficient construction, reconstruction evaluation and integration account for about `0.43`, `0.67`, and `0.12 ms`, respectively, for face PCHIP.
- The H2 target is D2: reference mass `2*m_H`, molecular mass `4*m_H`, molecular temperature `0.0185777000689814 eV`, and molecular thermal speed `943.2725080379255 m/s`.
- The result demonstrates clean PCHIP implementation and moderate distribution/moment improvement over center quadrature on this grid. It does not establish improved compensation positivity: alternative moments were not inserted into center-derived correction coefficients, and no production compensation or negativity result was changed.

### Superseded resolution-study normalization and radial-boundary follow-up

- **Superseded:** The earlier resolution-study output divided raw axial, radial and axial-squared moments by density more than once. The invalid normalized velocities included the earlier `996.5472 m/s` center value; valid center normalization is `1227.3486 m/s` for the retained `nv=6` grid. The earlier PCHIP and center second-moment/temperature rows derived from that same reporting error are also superseded.
- **Preserved:** The earlier raw-density findings, retained center compensation findings and the face-D2 physical inputs remain valid.
- The full-domain PCHIP boundary now uses the quadratic `f(r)=f1+d1(r²-r1²)/(2r1)`. At the retained peak-axial-neighborhood sample `vx=-0.012573803377245642`, `f1=316.4656685134781`, `d1=-19303.472241077838`, `a=437.82470074219407`, and `c=-767606.732105046`. The origin value is positive (`437.82470074219407`), and the zero-origin gradient and value/gradient continuity conditions pass numerically.
- The new coarse-grid face-domain PCHIP raw density is `1.1220199934` versus analytical `1.0000000000`; center raw density remains `1.2316009984`. PCHIP reduces the density error from `23.1601%` to `12.2020%`, not the historical constant-boundary PCHIP value of `7.4033%`.
- The new PCHIP mean axial velocity is `1316.2224 m/s`; radial and axial mean-squared velocities are `1.0653940813e6` and `2.2661610705e6 m²/s²`. Parallel, perpendicular and scalar temperatures are `0.02228747`, `0.02224477`, and `0.02225900 eV`.
- The cylindrical-volume-weighted distribution error is `18.44975%` for the new face PCHIP, compared with `55.44140%` for center quadrature and the historical constant-boundary PCHIP estimate `19.6447%`. The absolute-error integral is independently converged separately from four-point moment integration.
- The radial-origin sample is positive for the retained Maxwellian. No negative quadratic origin value was observed in the tested peaked Maxwellian and nonseparable positive verification distributions. Centrally depleted distributions remain a required explicit test state for the final implementation.

### Consolidated optimized PCHIP assessment

- Profile data identify `setup_boundary` and repeated radial-PCHIP evaluation as the former cost concentration. The optimized implementation now precomputes radial/axial face quadrature coordinates and weights, constructs one axial PCHIP, one radial PCHIP, and reuses the reconstructed tensor values for all moments.
- On 30 warmed repeats, median costs are: center `0.0241 ms`, Maxwellian PCHIP `0.9211 ms`, nonseparable PCHIP `0.6426 ms`, centrally depleted PCHIP `0.7138 ms`, and asymmetric axial PCHIP `0.5676 ms`. PCHIP is restored to the approximate 0.6–0.92 ms target range while remaining slower than center quadrature.
- The one-shot coefficient/reconstruction/integration breakdown is approximately `1.057/0.822/0.468 ms` for the Maxwellian in the retained local report.
- The optimized implementation preserves the established Maxwellian raw moments and distribution error: density `1.1220199934`, axial flux `0.0346401451`, radial moment `0.0006576738103`, axial moment `0.0013989140845`, and distribution error `18.44975%`.
- General distributions verify finite moments, sample-node reproduction, scale invariance and positive boundary closure for the Maxwellian, nonseparable, centrally depleted and asymmetric axial cases. The centrally depleted case is positive and has origin minimum `0.200000`.
- The quadratic positivity limitation is demonstrated independently by a permitted nonnegative radial profile `f(r)=1e-6+10(r-r1)`: `f1≈1e-6`, `d1≈10`, and the predicted origin value is `-0.06286801688622823`. It is not a numerical roundoff effect and no alternative boundary policy was introduced.
- The report, NPZ, moment/performance/positivity CSVs and profile/timing figure are retained under ignored `Results/num020_quadrature_comparison/`.

### Gradient-limited PCHIP boundary conflict

- The positivity limiter `D_limited=min(D,2F/h)` preserves `F-D_limited*h/2>=0` for a quadratic boundary polynomial.
- The resulting limit has been implemented in the radial, outer-radial, negative-axial and positive-axial experimental boundaries.
- The previously demonstrated violated profile `f(r)=1e-6+10*(r-r1)` has unconstrained origin value `-0.06286801688622823`; with the limiter, the retained origin reconstruction is limited to zero rather than a negative value.
- The earlier coefficient-extrema result incorrectly used reversed PCHIP coefficient order and the wrong `[0,1]` polynomial coordinate. Corrected extrema use descending PCHIP coefficients, the actual local interval `t=v-v[k]`, and interval endpoints plus real stationary points. The corrected test found no scale-significant negative minima in the retained Maxwellian or violation-profile adjacent cubic segments.
- This is a mathematical limitation, not a reason to introduce clipping or a substitute boundary policy.
- The task remains isolated from production compensation and transport; positive PCHIP boundaries do not establish positivity of compensated distributions.

### Gradient-limited PCHIP boundary checkpoint

- The accepted quadratic closure now uses `D_limited=min(D,2F/h)` at radial and axial physical boundaries. The limiter is implemented as a limited endpoint derivative used consistently for boundary quadratics and modified adjacent Hermite cubics.
- The limited profile resolves the demonstrated violation `f(r)=1e-6+10(r-r1)`: unconstrained origin `-0.06286801688622823` becomes a boundary-quadratic origin of zero.
- Corrected extrema of the actual modified `CubicHermiteSpline` coefficients found no scale-significant negative minima in the adjacent segments for the retained Maxwellian or violation profile. The limiter certifies the boundary quadratics and the tested adjacent segments with the corrected scale-aware extrema check.
- Repeated 30-run medians were approximately `1.152 ms` for the Maxwellian, `1.145 ms` for centrally depleted, `1.146 ms` for asymmetric axial, `1.147 ms` for nonseparable and `1.134 ms` for the violation profile.

### Corrected Hermite-extrema and production integration assessment

- **Positivity verification correction:** `CubicHermiteSpline.c[:, k, ...]` is descending in the local coordinate `t=v-v[k]`, not a descending polynomial in the normalized `[0,1]` coordinate. The verified extrema evaluate `P(t)=p0*t³+p1*t²+p2*t+p3`, `P'(t)=3*p0*t²+2*p1*t+p2`, for `0<=t<=v[k+1]-v[k]`. Degenerate derivatives and linear/quadratic portions are handled explicitly.
- **Verified result:** A 12-test focused suite now verifies the actual coefficients and interval widths. The retained Maxwellian and violation-profile adjacent axial/radial Hermite segments have no scale-significant negative extrema; the gradient limiter therefore preserves endpoint continuity and tested segment positivity.
- **Four-boundary implementation:** Radial origin, outer radial, negative-axial outer and positive-axial outer boundaries use the gradient-limited quadratic. Interior PCHIP segments use `CubicHermiteSpline` with PCHIP endpoint derivatives and endpoint-limited values. Supplied samples are unchanged.
- **Production interface:** Recommend a future optional `velocity_integration` setting with values `center` and `pchip`, under both `[kinetic_h]` and `[kinetic_h2]` or, preferably, a shared top-level `[numerical]` block forwarded to both species. `center` remains the default. Unknown values raise `ValueError` before grid/solver setup.
- **Moment architecture:** `VSpace_Differentials.dvr_vol`, face widths and `dvx` remain valid grid geometry and are not replaced by PCHIP. A shared raw-moment object should expose density, flux, radial moment and axial moment; PCHIP supplies distribution-dependent weights while center quadrature uses fixed weights.
- **Moment compensation:** `compensate_distribution` derives linear correction coefficients from current center-weighted moments and padded finite differences. PCHIP must not receive these coefficients as residual targets. A separate PCHIP-consistent compensation formulation is required.
- **Remapping:** `_raw_velocity_projection` is fixed face-overlap/cell-volume linear projection followed by moment compensation and density rescaling. PCHIP moments require a separate reconstruction interface; indiscriminately replacing only the raw projection would break correction coefficients and conservation.
- **Convergence and additivity:** Production densities, source sums, collision matrices and transport coefficients currently use fixed-weight linear sums. PCHIP reconstruction is nonlinear in samples, so `M(f+g)=M(f)+M(g)` does not hold in general. Linear transfer coefficients may remain center-weighted, while PCHIP may be used only for selected diagnostic/result moments until conservation compensation is separately designed.
- **Recommended staged implementation:** (1) pure shared moment interface and tests; (2) explicit configuration propagation with center default; (3) PCHIP diagnostic moments only; (4) PCHIP-construction sampling and normalization; (5) PCHIP-consistent compensation/remapping research; (6) collision/transport integration; (7) C-Mod/MAST-U comparison and profiling.
- **Stopping point:** Do not expose PCHIP as a production transport or compensation mode until stages 3-6 have conservation and feasibility validation. Current evidence supports experimental moments and reconstruction, not a production solver replacement.
- The complete JSON, NPZ, moment, performance and positivity artifacts are in `Results/num020_quadrature_comparison/`. The implementation remains experimental and does not claim compensation or transport positivity.

### Quantitative moments and resolution

- At the location of minimum H distribution, the local density is its spatial maximum `3.77019e17 m^-3`. The negative contribution is `-1.61822e16 m^-3` to density, `-2.49720e20 m^-2 s^-1` to particle flux, `-8.35375e-7 kg m^-2 s^-1` to axial momentum density, `-0.0128913 Pa` to axial momentum flux, and `-0.0465568 J m^-3` to kinetic energy. Signed totals are respectively `3.77019e17`, `8.27673e20`, `2.76877e-6`, `0.422169`, and `0.441945` in those units. Contributions are not a physical error estimate; in particular signed flux can nearly cancel.
- Velocity-volume fraction is \(\sum_{f<0}V/\sum V\), while the negative particle-weight fraction is \(\sum_{f<0}|f|V/\sum|f|V\); these are 17.588% and 3.953% at that location. Density, flux and kinetic-energy moments independently reconstructed from quadrature match saved solver outputs. All runs' integrated H and H2 densities remain positive. H2 `nv=12` has negative cells at only `3.29e-16` of its global peak.
- At `grid_fctr=0.1`, H nodes rise 59 to 172 and the AMJUEL minimum/peak changes from -1.698% to -1.028%; peak-density negative particle weight changes from 3.953% to 2.493%. Increasing both H and H2 `nv` from 10/6 to 12/12 gives H minimum/peak `-1.25e-36`. These changes also alter spatial grids and the sampled-profile augmented `Tnorm` (H: 211.16, 214.84, 212.54 eV), and physical velocity coverage; they do not establish independent spatial, velocity or finite-domain convergence.

### Controlled D2 quadrature assessment

- The captured D2 event uses reference mass `mu*m_H=2*m_H`, molecular mass `mol*mu*m_H=4*m_H`, normalization temperature `18.97526829297048 eV`, reference thermal speed `42633.419140557795 m/s`, target drift `1262.555862290959 m/s`, and target mean-squared velocity `2928691.8420355073 m^2/s^2`. The latter implies molecular temperature `0.0185777000689814 eV`; the earlier `0.00928885 eV` value omitted the factor of two in molecular mass and is withdrawn.
- The unnormalized controlled Maxwellian comparison is stored in `Results/num020_quadrature_comparison/`. Focused verification currently passes **8 tests**, including mass/unit identities, exact linear weighted integration, PCHIP finite/nonnegative reconstruction, symmetric drift and density scaling.
- The first implementation of this comparison used the wrong retained-normalized distribution basis for raw density and was not an independent approximation-accuracy test. The corrected experiment uses one D2 Maxwellian amplitude and physical finite-domain/target moments before any density normalization.
- Preliminary resolution output for `nv=6,12,13,18,24` shows PCHIP density error 7.40%, 6.35%, 7.09%, -0.89%, 2.34%; center density error 23.16%, 21.02%, 21.95%, 10.38%, 8.13%; linear density error 26.36%, 23.10%, 24.62%, 12.56%, 9.62%. These values are raw integration errors on the individual fixed-Tnorm grids and are not yet a completed finite-domain convergence assessment.
- Production compensation on the corrected D2 analytic samples removed all negatives at `nv=18` and `nv=24`, but this experiment used production compensation and did not establish alternative post-compensation positivity. Negative samples remain in the `nv=6,12,13` center-quadrature comparisons; exact `nv=12` values are highly sensitive to grid face/domain details and are not used as a fixed-grid convergence claim.
- PCHIP currently carries a large experimental cost (roughly 40–415 seconds per method/grid in the retained local timing) and repeated scalar PCHIP evaluation; its benefit is not demonstrated sufficiently to justify development. The result remains preliminary until the finite-domain reference table is reconciled directly against every normalized raw moment.

### Reproduction and correction criteria

Run the retained scripts from the checkout using `.venv`; each simulation requires a new output directory:

```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --checkpoint 0f8c3ad --ion-rate amjuel --compute-errors --output Results\num020_positivity\reproduce
.\.venv\Scripts\python.exe scripts\analyze_num020_feasibility.py --capture-dir Results\num020_positivity\reproduce --output Results\num020_positivity\reproduce\feasibility.csv
.\.venv\Scripts\python.exe scripts\summarize_num020_positivity.py --runs Results\num020_positivity\reproduce --output Results\num020_positivity\reproduce\analysis --plot Results\num020_positivity\reproduce
```

For historical reproduction, make an isolated detached worktree or extracted Git archive for each exact revision and pass `--source-root <snapshot> --checkpoint <revision> --ion-rate janev --grid-factor 0.1 --no-trace`; use `adas` for the two ADAS revisions and provide the same local ADAS data files in each snapshot. Never switch the active branch. The runner always loads the current checkout's identical C-Mod input/config and records source hashes.

Proposed next step for review: enforce a realizability check and positivity-preserving moment redistribution for both remapping and shifted Maxwellians, conserving density and attainable moments. When the target is outside the grid's moment hull, refine the low-speed grid or explicitly report and obtain approval for a quantified moment mismatch; do not silently clip. Verify positive input/output, feasible density/momentum/energy conservation, infeasible-target handling, transport positivity, integrated balances, common-domain refinement and computational cost. The exact algorithm and trade-off remain unapproved and unimplemented.

Complete suite: **242 passed, 13 failed, 17 warnings**; the failures are the 12 known NUM-001 geometry cases and unchanged NUM-015 assertion. All 48 regression snapshots pass; no reference or tolerance changed.

## NUM-020: Grid Feasibility and Positive Moment Redistribution

### Source moments and exact feasibility

The following investigation uses the C-Mod configuration and source hashes described above, with production checkpoint `04f61a7499fb6ad2874c9830c4fc3dfc006e8171`, AMJUEL ionization, Janev recombination, and enabled conservation diagnostics. The process-local audit records every call without changing production behavior. The repeated baseline with the additional source captures has bit-identical saved H, H2 and mesh arrays to the prior audited baseline.

With `mu=2`, atomic and molecular masses are `3.3452462e-27` and `6.6904924e-27 kg`. Both meshes use \(v_\mathrm{th}=\sqrt{2qT_\mathrm{norm}/(\mu m_H)}\), with species-specific `Tnorm`; molecular kinetic energy at a given velocity is twice the reference-mass energy. The source mesh has `Tnorm=18.9752683 eV`, `vth=42633.4191 m/s`; the baseline H mesh has `Tnorm=211.1625123 eV`, `vth=142221.2893 m/s`.

Independent midpoint cylindrical quadrature, \(V_{ij}=\pi(r_{i+1/2}^2-r_{i-1/2}^2)(v_{x,j+1/2}-v_{x,j-1/2})\), over the actual first-iteration atomic source gives rate `3.1645564e24 m^-3 s^-1`, near-zero mean axial velocity, energy `3.263867150545 eV`, and kinetic-energy source `1.6548392e6 W/m^3`. The first molecular distribution has density `5.2782325e18 m^-3`, mean axial velocity `498.915 m/s`, and `0.067811020765 eV` on the reference-mass scale, or `0.135622041529 eV` for its physical molecular mass. The baseline minimum H-grid energy is `4.972194280214 eV`; this is not a mass or unit conversion error. The final coupled source has a slightly different first-location mean energy, `3.261444819377 eV`.

The final molecular atomic-source mixture reconstructed from R2, R3, R4, R5, R6, R7, R8 and R10 agrees with saved `fSH` to `4.65e-16` of its global peak and its directly integrated mixture energy to `7.11e-15 eV`. At `x=0`, R2 contributes 80.65% of particles at `3.174 eV`, R7 10.54% at `4.690 eV`, R10 4.46% at `4.020 eV`, and R3 3.75% at `0.360 eV`; other channels are included in the CSV. R2-R6 originate from H2 and R7/R8/R10 from H2+. These are discrete mean product energies, not necessarily the analytic input energies. All eight channel means lie below the baseline grid floor at least at some overlapping H nodes; individual channels are diagnostic and need not be separately remapped by production.

For nonnegative normalized weights \(p_{ij}=f_{ij}V_{ij}/n\), realizable moments satisfy \(\sum p=1,\ \sum p v_x=u,\ \sum p(v_r^2+v_x^2)=e\). On these symmetric tensor grids, when \(u\) is inside the axial node range, the exact lower energy bound is \(v_{r,\min}^2\) plus linear interpolation of \(v_x^2\) between adjacent axial nodes; the upper bound uses \(v_{r,\max}^2\) and interpolation between the axial endpoints. Five asymmetric/interior/boundary test cases agree with independent linear programs; duplicate nodes are also tested. The diagnostic uses a `1e-10` normalized-energy comparison tolerance, not a solver or regression tolerance. The remapper interpolates density, mean velocity and mean energy separately in space, rather than interpolating density-weighted moment numerators; final density is rescaled separately. Independent target reconstruction agrees with the actual passed moments to at worst `3.91e-14 eV` and `2.67e-15` in the recorded velocity coordinate.

### Coupled grid and compensation experiments

| Atomic E0 / H grid factor | H spatial / velocity nodes | H `Tnorm` eV | Remap targets infeasible: `fH2A`, `fSHA`, `fHM` | H/H2 shifted collision calls infeasible; substantial negative | Outer iterations / instrumented seconds |
|---|---:|---:|---|---|---:|
| none / 0.3 | 59 / 10x20 | 211.163 | 54/54, 54/54, 0/416 | H 714/77,703; 833 negative. H2 0/12,428; 854 negative | 9 / 25.27 |
| 1 eV / 0.3 | 90 / 11x22 | 210.195 | 35/63, 0/63, 0/312 | H 60/102,600; 123 negative. H2 0/9,932; 701 negative | 7 / 32.45 |
| 0.03 eV / 0.15 | 827 / 11x22 | 216.879 | 0/378, 0/378, 0/260 | H 0/744,300; 596 negative. H2 0/8,216; 591 negative | 6 / 308.51 |

Counts are unique remap-sequence/spatial-index targets and individual shifted-correction calls across the entire coupled calculation, not independent species populations. A substantial shifted negative is below `-1e-8` of that slice's peak. Some shifted H targets follow earlier signed distributions; causation cannot be separated from these counts. All final saved H and H2 density profiles remain positive; baseline H minimum/global peak is `-1.6978%`, with 0.4153% of all saved cells negative and a 3.953% negative particle-weight fraction at peak density. Both added-bin runs have no negative saved distribution cells, despite the intermediate negatives tabulated above. This does not establish positivity for other cases.

The original H factor `0.3` with 0.03 eV fails the existing atomic spatial-grid spacing check; it was not suppressed. The successful 0.03 eV run changes only the atomic factor to 0.15; the molecular factor remains 0.3. Physical H radial node ranges are 15,432-497,775, 9,787-496,633 and 1,695-504,467 m/s respectively; minimum axial node spacings are 23,064, **90.15**, and 3,390 m/s. The near-coincident nodes at 1 eV warrant conditioning investigation. These runs differ in spatial resolution, velocity grading, sampled ion profile and augmented `Tnorm`, so their physical differences cannot be attributed to insertion alone. Wall times are instrumented observations, not controlled benchmarks.

The offline fixed-baseline-grid experiment isolates these mechanisms. With no grading or normalization change, insertion of 1, 0.1 and 0.03 eV yields `fH2A` infeasibility counts `36/54`, `9/54` and `0/54`; `fSHA` is `0/54` for all three. Without added bins, static H `nv=12` yields `54/54` and `0/54`. For these examples, the minimum total grid energy is `2*E0` when the inserted speed is the smallest positive radial and axial node. Static grading-plus-insertion and augmented-normalization variants, including outer velocity coverage, are recorded separately in `grid_isolation.csv`. These fixed target sets do not replace the full coupled audit.

### Conserved moments, output changes and algorithmic assessment

The solver's final normalized hydrogen-flux residual is `4.55e-6`, `5.70e-6`, `1.98e-6`; its H2/H momentum-transfer mismatch is `4.11%`, `5.00%`, `4.61%` in the table order. Its H self-elastic momentum/energy diagnostics are at most `3.89e-6`; H2 self-elastic particle/momentum/energy diagnostics are at most `8.13e-16`. The atomic energy-flux-gradient diagnostic maxima are `0.00135`, `0.00184`, `0.00205`; these are the code's global-peak-normalized local comparisons, not global energy closure. The last remap correction before final density rescaling has maximum fractional density errors up to `4.28e-4`, `1.81e-5`, `6.09e-5`; maximum physical mean-velocity residuals up to `4.94`, `0.207`, `0.763 m/s`; and maximum reference-mass mean-energy residuals up to `0.0105`, `0.000189`, `0.00171 eV`. These maxima may be dominated by weak tails. Uniform final density rescaling leaves normalized means unchanged, but completed-remap density residual was not independently audited. Other quantities and all stage-by-stage values are in `remap_counts.csv`. No full-system global energy closure is established.

For each quantity, the following changes are the maximum absolute difference on common spatial support divided by the baseline peak magnitude, not an error estimate. For 1 eV / 0.03 eV respectively, H density changes `39.15% / 141.87%`, temperature `1.37% / 1.33%`, particle flux `14.25% / 11.31%`, ionization `20.61% / 27.23%`, recombination `1.46% / 0.036%`, CX momentum `12.65% / 13.07%`, and CX energy `30.11% / 31.48%`. H2 density changes `2.19% / 4.90%`, temperature `0.88% / 1.75%`, particle flux `2.55% / 5.73%`, atomic source `2.90% / 6.49%`, proton source `3.69% / 8.28%`, CX momentum `3.42% / 7.69%`, and CX energy `1.09% / 2.44%`. Peak H densities are `3.770e17`, `5.283e17`, `9.426e17 m^-3`. The strongly changed cold-bin solution is not demonstrated to be more accurate or velocity/domain converged.

An offline L1 linear program finds nonnegative weights at the requested density, axial momentum and kinetic energy for each tested feasible captured shifted-Maxwellian and signed-input remap slice; maximum normalized moment residual in these examples is about `4.4e-16`. It explicitly reports infeasibility for captured impossible targets. For representative feasible baseline H2 and H shifted slices, limiting the existing correction to preserve positivity allows only `3.38%` and `0.334%` of the correction, leaving normalized velocity residuals `-7.98e-4` and `5.75e-3` and energy residuals `-6.20e-5` and `2.04e-3`. Thus a simple one-step positivity limiter is not an exact conservative fix. The LP takes roughly milliseconds per captured 200-338-cell slice on this machine and is not integrated into a coupled solve; extrapolation to hundreds of thousands of calls is not a benchmark. A faster constrained active-set method, its accuracy and conditioning, and the behavior of downstream transport still require investigation.

**Recommendation for review:** first develop and verify explicit discrete moment-hull checks and a positivity-preserving, exactly moment-conserving correction for feasible targets, with visible failure for infeasible targets. Separately investigate adaptive low-speed coverage, spatial-step and conditioning consequences, and common-domain velocity convergence before selecting a grid policy. Do not silently clip, weaken moments, or adopt the 0.03 eV example as a default. No production correction, default grid, reference or tolerance was changed.

### Reproduction and verification

The runner records source/config/input SHA-256, actual reaction models, flags and warnings. New simulation outputs must use fresh directories:

```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:PYTHONPATH=(Get-Location).Path
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --checkpoint 04f61a7 --ion-rate amjuel --compute-errors --no-trace --feasibility-audit --output Results\num020_grid_feasibility\reproduce_baseline
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --checkpoint 04f61a7 --ion-rate amjuel --compute-errors --no-trace --feasibility-audit --atomic-energy-bins 1 --output Results\num020_grid_feasibility\reproduce_1
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --checkpoint 04f61a7 --ion-rate amjuel --compute-errors --no-trace --feasibility-audit --atomic-energy-bins 0.03 --h-grid-factor 0.15 --output Results\num020_grid_feasibility\reproduce_003
.\.venv\Scripts\python.exe scripts\analyze_num020_source_populations.py --run Results\num020_grid_feasibility\reproduce_baseline --output Results\num020_grid_feasibility\reproduce_sources
.\.venv\Scripts\python.exe scripts\analyze_num020_grid_isolation.py --baseline Results\num020_grid_feasibility\reproduce_baseline --output Results\num020_grid_feasibility\reproduce_isolation
.\.venv\Scripts\python.exe scripts\num020_compensation_prototype.py --capture-dir Results\num020_grid_feasibility\reproduce_baseline --output Results\num020_grid_feasibility\reproduce_prototype
.\.venv\Scripts\python.exe scripts\summarize_num020_grid_study.py --baseline Results\num020_grid_feasibility\reproduce_baseline --variants Results\num020_grid_feasibility\reproduce_1 Results\num020_grid_feasibility\reproduce_003 --output Results\num020_grid_feasibility\reproduce_comparison
```

`.venv` focused diagnostic/remapping/moment tests: **15 passed**. Complete suite: **249 passed, 13 failed, 17 warnings**; seven new diagnostic tests pass, and the failures are exactly the 12 known NUM-001 geometry cases and the unchanged NUM-015 assertion. All **48** regression snapshot cases pass. The warnings are the existing invalid-geometry arithmetic and `max(Xa)`/`min(Vra)` interpolation-support warnings. PNG/PDF figures, CSVs, captures, metadata and logs remain under ignored `Results/num020_grid_feasibility/`; the earlier historical comparison remains under `Results/num020_positivity/`. No generated Results data are included in the diagnostic checkpoint.

## NUM-020: Transport Positivity and Constrained Compensation Follow-up

### Source assessment

The local [KN1D manual](../KN1D_Manual.pdf), Section 2.2.6, printed page 38, equations (2.21)-(2.27), derives trapezoidal transport recurrences and states the strict condition \(\Delta x<2|v_x|/\max(\alpha_{c,k},\alpha_{c,k+1})\). Equality makes an attenuation coefficient zero rather than negative; the implementation accepts equality. The source checks a dimensionless equivalent: normalized `alpha_c` is a frequency divided by `vth`, and mesh `vx` is normalized by `vth`.

The IDL mesh estimates in [`create_kinetic_h_mesh.pro`](../../IDL/create_kinetic_h_mesh.pro#L67) and [`create_kinetic_h2_mesh.pro`](../../IDL/create_kinetic_h2_mesh.pro#L65), and Python [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L147), use a safety factor `0.8*fctr`, the smallest radial speed, and a wall estimate at the largest radial speed. The atomic estimate includes ionization plus a proxy CX rate and walls; the molecular estimate includes three electron-destruction channels, `0.1*n*sigmav_cx_hh`, and walls. They do **not** evaluate the complete eventual collision frequency: actual molecular loss sums R1-R6, and the later solvers also include velocity-dependent CX and enabled elastic contributions. The approximation can be conservative in some places and insufficient in others; it is not a proof of the later condition. Reaction selection in Python includes approved ionization options, unlike the specific IDL mesh's JH estimate.

In each internal H or H2 iteration, [`_compute_collision_frequency`](../../KN1DPy/kinetic_h.py#L755) and [`_compute_collision_frequency`](../../KN1DPy/kinetic_h2.py#L809) sum ionization or molecular loss, enabled CX, elastic frequencies and wall loss, then invoke the spatial check before forming the transport coefficients. IDL has the same structure at [`kinetic_h.pro`](../../IDL/kinetic_h.pro#L1040) and [`kinetic_h2.pro`](../../IDL/kinetic_h2.pro#L1087). At this investigation checkpoint both implementations checked **only positive axial-velocity indices**, even though CX can depend on velocity direction. A synthetic asymmetric-loss test demonstrated that both Python guards could pass while a negative-velocity attenuation coefficient was negative. The IDL source has the same limitation; IDL was not executed. The subsequent NUM-021 correction is documented below.

Combined positive losses can exceed the bound even when each one alone satisfies it: with \(\Delta x=|v_x|=1\), two normalized losses of 1.2 give individual positive trapezoidal factors but a negative factor when summed. In the actual solver the summed loss is checked, so this is not an independent extra loss limiter or an observed baseline cause. Existing tests already verify constant combined source/loss, trapezoidal attenuation, rejection above the checked limit, spatial refinement, particle balance and NUM-016's roundoff-aware no-op; the new tests specifically exercise unequal velocity signs and loss summation.

### Observed spatial margins and prior results

The process-local two-direction audit records the maximum \(R=\Delta x\max(\alpha_{c,k},\alpha_{c,k+1})/(2|v_x|)\), and actual upwind attenuation signs, at every solver spacing check. Audited baseline and 1 eV added-bin H/H2/mesh outputs are bit-identical to their prior runs. Across all checks, baseline maxima for positive and negative directions were both `0.778993` H and `0.421614` H2; 1 eV gave `0.957095` H and `0.421614` H2. No negative attenuation was observed. In the 0.03 eV / H factor 0.3 attempt, the first H check found maximum `R=1.031536`, three violating velocity-space/cell combinations per direction and three negative backward attenuation coefficients; the existing guard rejected the run. The finer H factor 0.15 projected run had H `R<=0.724485` and H2 `R<=0.421614`, with no negative attenuation. These are configuration-specific maxima, not universal bounds.

Earlier NUM-020 tracing found that the first negative atomic first-flight update had a negative remapped source, zero incoming value and a positive attenuation coefficient: the spatial recurrence was not the initiating event in that traced run. The retained eight NUM-015 `fixed_tight` runs have last-check positive-direction H `max(dx/Max_dx)=0.76869-0.76945` and H2 `0.42142-0.63690`, under both normalization conventions. Their completed runs also necessarily passed the existing check during iterations, but the retained final `Max_dx` does not audit negative velocities or establish their full iteration histories. Therefore no spatial-condition violation is demonstrated as the cause of the NUM-015 or standard NUM-020 negatives; other configurations and finite spatial truncation/discretization errors remain open.

Cold neutral coverage is linked to spatial cost through `dx_max` proportional to the minimum represented speed divided by the estimated loss. Previous C-Mod runs decreased minimum physical H radial speed from `15432` to `1695 m/s`; the successful cold setup increased H spatial points from 59 to 827, additionally changing its atomic grid factor from 0.3 to 0.15. The original 0.3 case was rejected. This identifies a mechanism and measured cost, not a proof that all those extra points are necessary for accuracy.

### Constant-coefficient spatial comparison

For \(v\,df/dx=S-\nu f\) with constant nonnegative \(\nu,S\), define \(\tau=\nu\Delta x/|v|\). The homogeneous attenuation factors are \((1-\tau/2)/(1+\tau/2)\) for trapezoidal, \(1/(1+\tau)\) for backward Euler, and \(e^{-\tau}\) for exact exponential integration. The latter two remain nonnegative for all \(\tau\ge0\), unlike trapezoidal for \(\tau>2\). Backward Euler preserves its own cell balance \(v(f_\mathrm{out}-f_\mathrm{in})=\Delta x(S-\nu f_\mathrm{out})\), but is first-order rather than second-order; exponential integration gives the exact constant-coefficient balance, including the cell-integrated loss. Both require nonnegative sources. Variable coefficients, coupled collision/source cancellation, boundary conditions, accuracy and full-system conservation must be analyzed before any solver substitution.

For a diagnostic slab of optical depth 5, input 1 and equilibrium `S/nu=0.1`, a single trapezoidal cell gives `-0.285714` while backward Euler gives `0.25` and the exact/exponential result is `0.106064`. At four cells all factors are positive; terminal absolute errors are `0.003512` trapezoidal and `0.029053` backward Euler. The `spatial_methods.png` and `constant_slab.csv` show the refinement comparison. This is a scalar analytical experiment, not an integrated-solver benchmark or an approved mesh redesign.

### Feasible constrained redistribution

For probability weights \(p_0\) on a fixed grid, the diagnostic quadratic alternative solves \(\min_{p\ge0}\frac12\|p-p_0\|_2^2\), subject to \(Ap=(1,u,e)\). With scaled rows of \(A\), the dual has \(p=\max(0,p_0+A^T\lambda)\), and the root \(Ap-b=0\) has active-set Jacobian \(A_\mathrm{active}A_\mathrm{active}^T\). The three-variable semismooth least-squares root is polished from a BFGS dual initialization when needed; infeasible targets and nonconvergence are explicitly reported. A `1e-10` feasibility comparison and `1e-9` maximum normalized moment-residual acceptance criterion belong to this **experimental** diagnostic, not production or regression tolerances. The tested captured outputs have much smaller observed residuals, up to `4.45e-16`. The existing NUM-016 no-op remains untouched; the coupled experiment explicitly returns any unchanged production result unchanged.

For the representative baseline feasible H2 shifted slice, L1 and L2 corrections have respective L1 distortions `0.01505` and `0.01884`, and L2 distortions `0.00755` and `0.00477`; both are nonnegative and match the requested moments to roundoff. For the representative H slice, L2 distortion falls from `0.04566` with L1 optimization to `0.04390` with L2 optimization. Shape distortion depends on the chosen norm, and neither is shown to recover the true distribution. Captured scaled active-set condition numbers range from about 3 to `3.90e5`; the hard cold molecular remap required BFGS initialization after the initial root attempt stagnated. Representative offline solves took approximately `2.5-18 ms` per 200-338-cell slice, environment dependent. Infeasible baseline captures are explicitly rejected, not projected approximately. The L2 method is an exploratory prototype, not a production-ready solution.

A process-local experiment replaces only **substantial** negative shifted-Maxwellian compensation outputs, using the L2 solution on the same captured grid; it leaves unmodified exact no-ops and negative values no larger than `1e-12` of the slice peak, reporting the latter. This threshold does not prove that the unmodified negatives are roundoff, despite the diagnostic counter's name. It does not replace remapping, change source inputs or prove general positivity. On the baseline grid it stopped explicitly at an infeasible shifted target after 193 projections. On the same C-Mod 0.03 eV / H factor 0.15 grid used above it completed six coupled iterations: 754,692 shifted calls, 1,189 projections, 24 BFGS-polished projections, 1,378 tiny-negative outputs unmodified, and maximum accepted normalized moment residual `1.33e-15`. This selective experiment does not audit feasibility of every unchanged shifted output or remap target in the altered trajectory.

Comparing with the matching transport-instrumented cold control on exactly identical H and H2 grids, both saved H/H2 distributions had no negative cells and positive integrated densities. That control's saved H, H2 and mesh arrays were bit-identical to the earlier feasibility-audited cold control. Maximum absolute profile difference divided by the reference peak was: H density `7.38e-10`, temperature `4.28e-11`, particle flux `9.88e-10`, ionization `1.62e-9`, CX momentum `1.47e-9`, CX energy `9.04e-10`; H2 density `1.32e-9`, temperature `3.16e-8`, flux `1.48e-9`, atomic source `4.89e-9`, proton source `1.26e-8`, CX momentum `4.16e-9`, CX energy `2.13e-10`. These are changes, not accuracy estimates. The final normalized hydrogen-flux residual was `1.9765942e-6` versus `1.9765943e-6`, H2/H momentum mismatch `0.04614736227` versus `0.04614736227`, and H energy-flux-gradient diagnostic `0.00205343066` in both. The global energy balance remains unverified. Wall times were 169.5 s control and 237.0 s projection, of which 13.92 s was measured inside the projector; runs overlapped other work and are not controlled benchmarks, so the difference cannot be attributed solely to the method.

### Reproduction and verification

All commands use the C-Mod input/config and unchanged reaction physics recorded in each run's metadata. A simulation must use a fresh output directory:

```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:PYTHONPATH=(Get-Location).Path
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --checkpoint 78b6c39 --ion-rate amjuel --compute-errors --no-trace --transport-audit --output Results\num020_robustness\reproduce_baseline
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --checkpoint 78b6c39 --ion-rate amjuel --compute-errors --no-trace --transport-audit --atomic-energy-bins 0.03 --h-grid-factor 0.15 --shifted-projection-experiment --output Results\num020_robustness\reproduce_projection_cold
.\.venv\Scripts\python.exe scripts\num020_projection_study.py --capture-dir Results\num020_grid_feasibility\baseline_v2 --output Results\num020_robustness\reproduce_projection_slices
.\.venv\Scripts\python.exe scripts\num020_transport_comparison.py --output Results\num020_robustness\reproduce_spatial
.\.venv\Scripts\python.exe scripts\analyze_num020_prior_margins.py --runs Results\num015_normalization_assessment\fixed_tight --output Results\num020_robustness\reproduce_num015_margins.csv
.\.venv\Scripts\python.exe scripts\summarize_num020_grid_study.py --baseline Results\num020_grid_feasibility\bins_003_hf015 --variants Results\num020_robustness\reproduce_projection_cold --output Results\num020_robustness\reproduce_comparison --without-feasibility
```

The focused transport, compensation, no-op and feasibility run passed **23 tests**. Full `.venv` suite: **256 passed, 13 known failures, 17 warnings**, with all 48 regression snapshots passing; the seven new cases pass. The same 12 NUM-001 geometry and one NUM-015 normalization tests fail with the existing geometry arithmetic and interpolation-support warnings. All generated outputs are ignored under `Results/num020_robustness/`. No production method, grid convention, reference or tolerance was changed.

**Recommendation:** independently address NUM-021's both-direction guard, then pursue explicit moment-hull checks and a robust constrained compensation method for feasible targets, preserving the NUM-016 no-op and failing explicitly for infeasible moments. Validate active-set conditioning, near-boundary feasibility, shape effects, collision conservation, transport sources, and convergence on representative cases. Consider a positivity-preserving spatial integrator only after a separate variable-coefficient, conservative coupled analysis. Neither candidate is approved for production at this checkpoint.

## NUM-021: Two-Direction Spatial Positivity Guard

The original IDL checks only positive axial velocities ([`kinetic_h.pro`](../../IDL/kinetic_h.pro#L1054), [`kinetic_h2.pro`](../../IDL/kinetic_h2.pro#L1104)). The Python H and H2 spacing guards now include every nonzero positive and negative axial node. For each velocity/radial node and spatial point they compute \(d_{ijk}=2|v_{x,j}|/\alpha_{c,ijk}\), then use \(\Delta x_{\max,k}=\min_{i,j}(d_{ijk},d_{ij,k+1})\). This preserves the existing conservative both-endpoint implementation of manual Eq. (2.27), including equality; equality makes the associated attenuation zero. In particular, the positive-velocity attenuation numerator uses loss at the left/upstream point, and the negative-velocity numerator uses loss at the right/upstream point. Zero axial velocity is not part of either transport sweep. The transport scheme, reaction losses and collision operators were not changed.

Before the correction, the new asymmetric negative-direction cases failed for both solvers; they pass afterward. Tests also cover positive and negative upstream losses, a symmetric loss, nonuniform spatial cells, the equality boundary, excessive loss and zero loss. Focused transport and robustness tests: **17 passed**. Full `.venv` suite: **262 passed, 13 failed, 17 warnings**; all 48 regression snapshots pass without reference changes. The 13 individual failures and warning lines match the **256 passed, 13 failed, 17 warnings** baseline exactly; the six additional passing cases are the new spacing tests. The production guard correction and its tests are a separate local checkpoint from the ongoing NUM-020 compensation experiments.

## NUM-020: Compensation and Boundary Follow-up

The following experiments use production checkpoint `380cd93`; no production compensation, grid or regression reference was changed. The 0.03 eV H bin and H spatial factor 0.15 are diagnostic settings, not a proposed default. Ionization is AMJUEL and recombination Janev. In the comparison with the earlier `78b6c39` control, H and H2 `x`, `vr`, `vx`, `Tnorm` and `vth` arrays are bit-identical; the later NUM-021 guard passes in both directions. The H and H2 maximum transport ratios are 0.72449 and 0.42162, respectively.

**Trigger and small negatives.** The shifted experiment first runs existing compensation. Nonnegative outputs are returned unchanged; an output exactly equal to its input is also returned unchanged, preserving NUM-016's roundoff-aware no-op, even when the input is negative. Otherwise a negative output whose minimum is at least `-1e-12*max(abs(output))` is recorded but not projected. More negative outputs trigger a constrained projection using the *input* distribution and the desired moments. This `1e-12` classification is an experimental trigger, not proof of floating-point roundoff or a positivity guarantee.

Of 754,692 calls, 1,189 were projected, 24 needed BFGS initialization, 1,378 small-negative outputs were retained, and zero negative no-ops occurred. Of these 1,378, 996 are H collision-Maxwellian slices at indices 48–177 (`x=0.01010–0.01460 m`), and 382 are H2 slices at indices 8–41 (`x=0.00546–0.01043 m`). The largest `abs(minimum)/peak` is `1.0744e-35` for H and `5.5768e-14` for H2; the latter occurs at `x=0.0065372 m`. Maximum absolute negative particle weights divided by total absolute particle weights are `6.0701e-32` and `1.4834e-13`, respectively; corresponding absolute negative energy-weight fractions are `7.4501e-29` and `1.0760e-12`. The maximum absolute normalized signed momentum contribution of the negative cells is `3.4055e-15` for H2. These are **per-slice** moment components, not bounds on global solution error, and repeated spatial indices include distinct calls and iterations. The worst H2 input was positive; the existing correction introduced the negative while matching the specified velocity and energy moments. Its small magnitude alone does not establish its cause.

The projected-slice maximum normalized density/momentum/energy residual is `1.3323e-15`. Six iterations converge to final change `2.8496e-6`; the saved H and H2 distributions have no negative cells and both integrated densities are positive. Maximum change across reported density, temperature, flux, source and CX-transfer profiles is `3.158e-8` of the corresponding control peak. Final normalized hydrogen-flux residual is `1.9766e-6`, and H2/H momentum-transfer mismatch is `0.04615`; these are diagnostic residuals, not a demonstrated global energy closure. Measured calls to original compensation total 164.39 s, and the 1,189 projection calls total 14.56 s, or 8.86% of measured original-compensation time; their averages are 0.218 ms and 12.25 ms per call, respectively, but the populations of calls differ. Instrumentation, trigger tests and other overhead are excluded. Whole-run timings (286.8 s versus 169.5 s for the earlier control) were not controlled benchmarks.

**Mathematics and feasibility.** With normalized cell weights `p=f*volume/nb`, axial node `v`, energy node `q=vr**2+vx**2`, and target `(1,u,e)`, the L2 prototype minimizes `0.5*||p-p0||_2**2` subject to `p>=0`, `sum(p)=1`, `p@v=u`, `p@q=e`. In its scaled dual, `p=max(0,p0+A.T@lambda)` is the constrained optimizer's positive-part formula, not post-hoc clipping of a moment-corrected result. The residual is solved with a least-squares root and, when needed, a BFGS initial iterate. Returned candidates must pass separate `512*eps*max(1, abs(target), sum(abs(moment contributions)))` bounds for all three normalized moments. This finite numerical acceptance bound is not exact arithmetic or a guarantee of tiny *relative* error for very small moments.

For `vx[j-1]<=u<=vx[j]`, lower feasible energy is `vr[0]**2+(1-t)*vx[j-1]**2+t*vx[j]**2`, with `t=(u-vx[j-1])/(vx[j]-vx[j-1])`; the upper bound uses `vr[-1]` and the two extreme axial nodes. The revised prototype does not use the former `1e-10` absolute energy-hull allowance: a target outside the hull by more than `64*eps*max(abs(e),abs(bound),tiny)` is rejected; closer outside-energy cases are explicitly `boundary_indeterminate`, not clamped. It reports `nonconverged` rather than returning a solution if the solver or moment checks fail. This energy-bound uncertainty is not a rigorous interval-arithmetic proof, and out-of-range axial targets are classified directly. On the captured cold-grid remap target, at normalized gaps `(e-e_min)/(e_max-e_min)` of `1e-10`, `1e-12`, `1e-14`, and zero, results were respectively optimal, nonconverged, nonconverged, and optimal with an infinite active-Jacobian condition number. The `1e-12` and `1e-14` cases had conditions `1.74e32` and `1.08e36`; just-outside cases were rejected. A one-ULP-outside synthetic test returns `boundary_indeterminate`. The exact boundary result is therefore not evidence of robust behavior there.

**Shape and remapping.** On captured feasible identical grids, both L1 and L2 satisfy moments to numerical precision and remain nonnegative; captured baseline `fH2A`, `fSHA`, and one shifted target are explicitly rejected as infeasible. These are sampled slices, not a guarantee for every remap. For the cold-grid `fHM` slice, L1 versus L2 changes from the input have L1 norms 0.1626 versus 0.1931 and L2 norms 0.06699 versus 0.02223. Their changes in normalized `<vx**3>`, `<vx**4>`, `<(vr**2+vx**2)**2>` are `(0.05377,-0.09742,-0.48119)` versus `(0.05838,-0.10262,-0.47203)`; positive moment matching does not uniquely determine the distribution or its higher moments. For the captured cold `fH2A` slice, L1 and L2 have the same L1 distortion 0.4839 and L2 distortion 0.3072. The recorded production remap distributions are individual intermediate compensation steps, before the existing remap loop and final density rescaling; their displayed residuals must not be interpreted as final remap errors.

With the same `1e-12` trigger enabled in both pathways, the full cold run made 1,957 remap-compensation calls, of which 109 had small negative outputs left unchanged and **zero** triggered projection. Raw H and H2 outputs were bit-identical to the shifted-only run. This completed coupled run alone therefore does not demonstrate active remap projection.

In a second cold-grid run, `--remap-project-small` also triggered on every changed negative remap output while retaining the NUM-016 no-op. It projected 163 such outputs, all within the `1e-12` small-negative classification; the largest normalized moment residual of these projected slices was `2.443e-15`, and projection took 2.74 s in total. The shifted pathway projected 1,359 slices and retained 1,564 small negatives. The complete run converged in eight iterations with final change `6.138e-6`, no negative saved H or H2 cells, and positive H and H2 densities. Its spatial, velocity and normalization grids match the control bit-for-bit. The largest of the reported peak-scaled profile differences versus the six-iteration control is `2.399e-5` for H2 temperature; H2 CX momentum transfer changes by `2.221e-5` and H density by `2.175e-5`. The final hydrogen-flux residual is `5.745e-7` and H2/H momentum mismatch is `0.04608`. Different iteration histories and stopping errors confound attribution of these profile differences; there is no global energy-closure proof. The 362.1 s wall time overlapped other work and is not a controlled benchmark. Triggering on a tiny negative output can replace an *intermediate* partial remap correction by a full projection of the input, so it is not equivalent to changing only the tiny negative cells.

A separate baseline-grid process-local test that attempts projection for every non-no-op negative remap output stops on its second remap-compensation call with `Remap projection target infeasible; no result substituted`. This is the intended explicit diagnostic failure, not a completed simulation.

Reproduction (new output directories are required):

```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:PYTHONPATH=(Get-Location).Path
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --output Results\num020_compensation_followup\reproduce_both --checkpoint 380cd93 --ion-rate amjuel --compute-errors --no-trace --transport-audit --atomic-energy-bins 0.03 --h-grid-factor 0.15 --shifted-projection-experiment --remap-projection-experiment
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --output Results\num020_compensation_followup\reproduce_all_remap --checkpoint 380cd93 --ion-rate amjuel --compute-errors --no-trace --transport-audit --atomic-energy-bins 0.03 --h-grid-factor 0.15 --shifted-projection-experiment --remap-projection-experiment --remap-project-small
.\.venv\Scripts\python.exe scripts\investigate_num020_positivity.py --output Results\num020_compensation_followup\reproduce_baseline_remap --checkpoint 380cd93 --ion-rate amjuel --compute-errors --no-trace --remap-projection-experiment --remap-project-small
.\.venv\Scripts\python.exe scripts\num020_projection_followup.py --capture-dir Results\num020_grid_feasibility\bins_003_hf015 --output Results\num020_compensation_followup\reproduce_offline --small-negative-csv Results\num020_compensation_followup\reproduce_both\small_negative_slices.csv
.\.venv\Scripts\python.exe scripts\num020_projection_followup.py --capture-dir Results\num020_grid_feasibility\baseline_v2 --output Results\num020_compensation_followup\reproduce_baseline
.\.venv\Scripts\python.exe scripts\summarize_num020_grid_study.py --baseline Results\num020_robustness\cold_control --variants Results\num020_compensation_followup\reproduce_both --output Results\num020_compensation_followup\reproduce_comparison --without-feasibility
```

The ignored `Results/num020_compensation_followup/` contains raw outputs, per-slice and spatial CSVs, moment/shape CSVs, boundary and small-negative plots, profile plots, timing and transport audits. Reproducible diagnostic code is retained in [`num020_projection_followup.py`](../../scripts/num020_projection_followup.py), [`num020_projection_study.py`](../../scripts/num020_projection_study.py) and [`num020_shifted_experiment.py`](../../scripts/num020_shifted_experiment.py).

Focused compensation, remapping and transport tests: **32 passed**. Full `.venv` suite: **268 passed, 13 known failures, 17 existing warnings**, including all 48 regression snapshots. Failure and distinct warning identities match the NUM-021 baseline: 12 NUM-001 geometry cases and the unresolved NUM-015 normalization case. Six new diagnostic tests pass; no regression reference or existing tolerance changed.

**Recommendation:** retain explicit infeasibility reporting and NUM-016's no-op. Before considering a production change, develop a better-conditioned constrained solver with a defensible floating-point feasibility policy, characterize shape and higher moments, and test active shifted and remap correction with matched convergence, global conservation and representative grids. Do not select a default grid or silently change moments or clip cells.

## NUM-020: Final Compensation Algorithm Assessment

This assessment starts from `9023a2f` and reuses the captured baseline and 0.03 eV-bin C-Mod slices and completed same-grid runs. Production compensation, the NUM-016 no-op, the NUM-021 guards, and the default grids are unchanged. The new [`num020_certified_projection.py`](../../scripts/num020_certified_projection.py) is an offline experiment, not a production correction.

### Certified boundary experiment

Let `p0=f*volume/nb`, let the rows of `A` contain `1`, `vx`, and the actual binary64 node values `q=vr**2+vx**2`, and let `b=(1,u,e)`. The proposed L2 solution minimizes `||p-p0||_2**2/2` subject to `A@p=b` and `p>=0`. An interior probe suggests an active set `F`; **the requested target is never replaced by the probe**. The prototype solves `(A_F@A_F.T)@lambda=b-A_F@p0_F` and computes `p_F=p0_F+A_F.T@lambda` with exact rational arithmetic on the supplied binary64 values, then checks `p_F>=0` and `p0_i+A_i.T@lambda<=0` for every inactive node. These are sufficient primal/dual KKT conditions for the unique global L2 minimizer. A two-node hull face with unique feasible weights is solved directly, including cases with singular full-rank equations. The prototype rounds the certified weights to binary64 and checks their three moments again. A failed probe, unsupported or singular active set, failed KKT condition or failed rounded-result check returns no solution; none establishes infeasibility.

The discrete lower energy hull at fixed `u` interpolates the two neighboring axial energy nodes in the lowest radial row. The upper hull interpolates the two endpoint axial nodes in the highest radial row. The prototype checks the assumptions on rounded node convexity and the upper chord, and evaluates these bounds with exact rationals. A binary64 target outside them is **mathematically infeasible for those exact binary64 numbers**. That is not by itself proof that the underlying physical target is infeasible: errors in source quadrature, interpolation, normalization or rounding can straddle the hull. Such cases should be reported as input-uncertain near the boundary and recomputed at higher accuracy or on a different grid, not silently moved onto it.

At the captured cold `fH2A` lower hull, relative energy gaps of `1e-12` and `1e-14` previously returned `nonconverged`; the exact KKT method certifies both, with rounded energy residuals zero in this run and bounds of `1.51e-17`. At gaps `1e-6`, `1e-8`, and `1e-10`, both methods produce the same L2 solution to observed numerical precision. Across ten captured populations, the lower and upper hull were each probed at relative gaps `1e-12`, `1e-14`, and zero: of 60 binary targets, **53 were certified optimal**, five nominal zero-gap values rounded below the exact lower hull, and two feasible cases returned `uncertified_primal` (both from one baseline `fSHA` capture). The five rounded-outside values are only `0.034–0.272` ulp below their exact bounds; calling them definitely physically infeasible would be unjustified. The three originally infeasible baseline captures remain outside their discrete hulls. The method is a substantial boundary improvement, not a general-purpose solver: it cannot guarantee an appropriate probe or a nonsingular active set.

On 89 capture/target pairs solved by both methods, the largest absolute differences in normalized L2 distortion, `<vx**3>`, `<vx**4>`, and `<(vr**2+vx**2)**2>` were respectively `4.44e-12`, `1.91e-13`, `1.70e-11`, and `6.93e-11`. The new method is not a new objective or a shape-preserving guarantee. On 36 paired near-boundary timings, the median certificate/prior ratio was 1.07 (range 0.036–2.49); these single, overlapping diagnostic timings include direct exact-face solutions and are not controlled benchmarks. Exact arithmetic and probing should be rare fallbacks, not an unconditional replacement for the existing fast path. The certified method has not been run inside a coupled C-Mod simulation.

### Error scales and negative contributions

For `n` velocity cells, the existing NUM-016 accumulation scale is `gamma=(n+4)*eps/(1-(n+4)*eps)`. For a discrete moment with feature `phi` and target `t`, this study uses `gamma*max(abs(t),sum(abs(p*phi)))`; `phi` is respectively `1`, `vx`, and `q`. It is scale-aware even when signed momentum nearly cancels, unlike a fixed `max(1,...)` floor. It is an arithmetic accumulation bound for the calculated discrete moment, **not** an estimate of target, discretization or physical error. Target-moment uncertainty must be separately propagated from source moments and normalization, and solver tolerances must not silently absorb it.

For the H/H2 cold grids, `gamma` is `5.46e-14` / `7.59e-14`. Of the previously retained 1,378 small-negative slices, two H2 negative particle-weight fractions and four H2 negative energy-weight fractions exceed their respective accumulation scales; their maxima are 1.95 and 14.17 times the scale. None of the 996 H slices exceeds it. These comparisons do not prove that the smaller contributions are roundoff, nor that the larger contributions are physically significant. A scientific tolerance for discarding any negative population requires an independently approved particle, momentum and energy error budget; no such budget is established. Strict positivity requires a certified correction or an explicit failure, not a `1e-12` peak-based exemption.

The prior L2 method accepted five of the sampled lower/upper/captured cases with one or more moment residuals exceeding the above accumulation-scale check; all certified returned cases passed it. These checks are a proposed diagnostic acceptance policy, not a changed production tolerance. For a negative input that qualifies for NUM-016's existing no-op, the function must remain unchanged; a caller requiring positivity must explicitly report or handle the signed result rather than claim positivity or silently alter the no-op.

### Shape, cost and configurable grids

Prior same-grid cold C-Mod runs provide the coupled evidence: selective shifted projection preserves projected moments to `1.33e-15` normalized, changes reported profiles by at most `3.16e-8` of their control peaks, and leaves 1,378 small-negative slices unprojected. Projecting all changed negative remaps as well exercised 163 remap slices, reached eight rather than six iterations, and changed reported profiles by up to `2.40e-5` of control peaks. Different iteration histories confound attribution; neither test proves global energy closure. On the captured `fHM` slice, L1 versus L2 changes have L1 norms 0.1626 versus 0.1931 and L2 norms 0.06699 versus 0.02223, with different third/fourth moments. Positive moment matching alone does not determine the correct distribution shape or physically optimal norm. The earlier shifted experiment spent 14.56 s on 1,189 projections versus 164.39 s in 754,692 original compensation calls; timings include different call populations and exclude instrumentation overhead.

Existing options are practical investigative controls, not an automatic solution. [`kn1d.py`](../../KN1DPy/kn1d.py#L163) reads per-species `mesh_size`, `grid_fctr` and `extra_energy_bins_eV`; the latter is passed as `E0` to [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L143). For example, `[kinetic_h] extra_energy_bins_eV=[0.03]` with `grid_fctr=0.15` produced no infeasible `fH2A` or `fSHA` targets under the prior **tolerance-based** audit (378 each), compared with 54/54 for each at baseline; a 1 eV bin still left 35/63 `fH2A` targets infeasible. These are case-specific audits, not exact certificates for every target. The successful cold case required 827 instead of 59 H spatial nodes and its instrumented run took 308.5 s instead of 25.3 s; the 0.03 eV bin at the original 0.3 factor failed the existing spacing guard. H density changed by up to 1.419 baseline peak on common support. Insertion also changes grading and `Tnorm`, so these comparisons do not isolate an energy-bin effect or prove accuracy. Additional velocity resolution and per-species bins can be configured, but require convergence, coverage, feasibility and cost checks; no automatic/default grid choice is justified.

### Candidate production design and outstanding gates

1. Validate finite inputs, positive density and ordered nondegenerate grids. Preserve the existing NUM-016 moment-roundoff no-op exactly; if its unchanged result is negative, report that fact at the positivity-requiring caller.
2. Keep a cheap existing positive-result path, retaining any required remapping iterations and checking the final requested moments before acceptance. For a changed output with any negative value, use a moment-conserving nonnegative constrained solver rather than categorizing it as harmless solely by peak size.
3. Perform a scale-aware hull filter, with higher-precision/exact evaluation for close cases and source-moment uncertainty accounted for. Explicitly distinguish definitely outside the discrete hull, boundary-uncertain inputs and feasible targets. Never move a target or clip an output without a separately approved physical approximation.
4. For feasible targets use a robust active-set/convex-QP method, a certified face fallback near the hull, and explicit `nonconverged` or unsupported outcomes. Accept only finite nonnegative weights and independently verified density, momentum and energy residuals within documented accumulation and source-error budgets. The experimental probe-based fallback alone does not meet the general-solver requirement.
5. Before enabling any production default, establish acceptable source-error and shape/higher-moment budgets, complete general active-set boundary handling, run active shifted and remap paths at matched convergence on representative cases, and verify conservation, cost and grid/domain convergence. The observed H2/H momentum mismatch and absent global energy closure remain explicit limitations.

Reproduce the boundary tables with:

```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:PYTHONPATH=(Get-Location).Path
.\.venv\Scripts\python.exe scripts\num020_certified_projection.py --capture-dir Results\num020_grid_feasibility\bins_003_hf015 --output Results\num020_final_compensation\cold
.\.venv\Scripts\python.exe scripts\num020_certified_projection.py --capture-dir Results\num020_grid_feasibility\baseline_v2 --output Results\num020_final_compensation\baseline
```

The ignored `Results/num020_final_compensation/` retains per-capture boundary CSVs and a representative boundary plot; previous same-grid and grid-feasibility outputs are referenced above.

Verification: **38 focused tests passed**; the complete `.venv` suite reported **274 passed, 13 known failures, 17 existing warnings**, including all 48 regression snapshots. Individual failure and distinct warning identities match checkpoint `9023a2f`; the six additional passing cases exercise lower/upper hulls, multi-node KKT certificates and explicit nonconvergence/infeasibility distinctions.

## A03: HYDHEL H.1 Resonant Hydrogen Charge Exchange

- Implemented the standalone D. Reiter HYDHEL January 13, 2020 H.1 reaction 3.1.8 evaluator (printed p. 57 / PDF p. 68). The nine main, three low-energy, and three high-energy coefficients are transcribed at source precision in `KN1DPy/rates/hydhel/h1_cx_h0_data.py` and independently asserted in `tests/test_hydhel_h1_cx.py`.
- The fit is `ln(sigma/cm^2) = sum(a_i * ln(E_lab/eV)^i)` for 0.1–500,000 eV and `c0 + c1*ln(E_lab/eV) + c2*ln(E_lab/eV)^2` for the published low and high branches. The natural-log polynomial is exponentiated and converted from cm² to m² by `1e-4`. Source threshold is zero and `Mcross=1 amu`.
- The speed-kernel helper uses `E_lab[eV] = 0.5 * (1 amu) * g^2 / e` and returns `sigma(g)*g` in m³/s. It returns zero at zero speed while the cross section itself diverges as `E^-0.1713112`; the kernel tends to zero as `g^0.6573776`. The reference atomic mass unit is distinct from the existing `H_MASS`, the isotope mass `mu*H_MASS`, and the two-body reduced mass. At the same relative speed, the existing solver's H_MASS/legacy-eV mapping gives about 0.728% higher energy; no kinetic operator, Janev routine, or mesh convention was changed. HYDHEL provides p-H data only, not a deuterium-specific coefficient.
- HYDHEL's main coefficients match the existing Janev cross-section coefficients exactly. Within the shared 0.1 eV–20.1 keV fit interval the measured relative difference is zero for the evaluated grid. Janev's implementation clips outside that interval, so those clipped values are not interpreted as valid predictions. HYDHEL branch jumps calculated directly from the published precision are `+2.4767414e-6` at 0.1 eV and `-4.6228321e-8` at 500 keV.
- The source reports a maximum fit error of `2.25e-3`. Representative cross sections and plotted values span `1e-8`–`1e6 eV`; the low-energy asymptote, both polynomial boundaries, and high-energy branch are shown in the reproducible `scripts/plot_hydhel_h1_cx.py` outputs under ignored `Results/hydhel_h1_cx/`. The official Forschungszentrum Jülich Impressum permits scientific excerpt redistribution with attribution unless a specific contrary notice applies. No contrary note was found on the inspected HYDHEL cover or reaction page; the source PDF itself is not included.
- **Verification:** 62 focused tests passed, including 28 H.1 tests. The full `.venv` suite reported **302 passed, 13 existing failures, 17 existing warnings**, with all 48 regression snapshots passing. The 13 failures are the established 12 velocity-geometry validation cases and one energy-bin normalization assertion. Warning identities match the established baseline; no new H.1 warning or regression-reference change was observed. No solver integration was performed.
- **Open for future work at the H.1 checkpoint:** establish an approved mapping between `Mcross=1 amu` and the existing H/D kinetic energy normalization before any operator integration. Standalone H.2/H.3 evaluators have since been implemented; solver integration remains open in the A03 H.2/H.3 record below.

### A03 H.1 independent comparison follow-up

- Re-extracted the H.1 entry from the supplied PDF (PDF p. 68 / printed p. 57) and compared all nine main coefficients with the Janev literals in `KN1DPy/rates/janev/sigma_cx_h0.py`. All nine match exactly. The documented citations differ (Reiter HYDHEL 2020 versus Janev 1987, p. 250), but the HYDHEL entry gives no separate underlying experimental source; therefore perfect evaluator agreement is not independent scientific validation.
- Reviewed the original 28 H.1 tests. The coefficient arrays, branch values, direct polynomial references, unit conversion, and continuity checks are independent of production coefficient objects and use separately hard-coded source values/direct summation. The earlier fit-agreement assertion compared the two production evaluators; it now also checks each against the independent direct reference. Added one clipping test and three same-physical-speed cases at 0.1, 100, and 10,000 eV reference energies, bringing the H.1 test count to 32.
- Extended `scripts/plot_hydhel_h1_cx.py` with an actual-evaluator behavior plot over `1e-4`–`1e6 eV`. The HYDHEL and Janev curves call their respective production evaluators. A separate dotted line is an explicitly labeled, diagnostic unclipped-polynomial calculation. Added CSVs for evaluator behavior and same-relative-speed energy mapping.
- At reference energy 100 eV, representative `g=138,913.88 m/s` maps to 100.000 eV with HYDHEL `Mcross=1 amu`, but 100.727694 eV with existing `H_MASS` and `Q`; resulting cross sections are `3.1434441e-19 m²` and `3.1380475e-19 m²` (`-0.17168%`). This differs from the database-energy comparison, where identical coefficients yield zero difference for identical input energy.
- Focused H.1 plus existing atomic/CX tests: **66 passed**. No production source changed, so no additional full-suite run was performed. No H.2/H.3 work or solver integration was done; the H.1 checkpoint was committed only after this verification review.

## A03: HYDHEL H.2/H.3 Rate-Coefficient Verification

- Source: D. Reiter, HYDHEL January 13, 2020, reaction 3.1.8, H.2 printed p. 158 / PDF p. 169 and H.3 printed p. 165 / PDF p. 176. Independently transcribed nine H.2 and 81 H.3 coefficients into separate source-data modules and duplicated all coefficients as test references. H.2 is the stationary-H(1s) single-temperature fit; H.3 is the beam-Maxwellian double polynomial. Coefficients use natural logs of proton temperature and beam energy in eV; the published rate unit cm³/s is converted to m³/s by `1e-6`. H.3 rows are T powers and columns are beam-energy powers.
- No H.2/H.3 validity bounds or clipping rules are given in the source entries. Standalone evaluators do not clip, do not inherit Janev's `[0.1, 2.01e4] eV` limits, and do not scale inputs for an isotope. They accept positive finite real arguments, preserve scalar/array behavior, and use NumPy broadcasting for H.3. H.2 source errata explicitly gives proton mass for its temperature scale; H.3's beam-energy reference mass and frame are not explicit.
- Independent direct summation reproduces both evaluators to better than `4e-14` relative for tested source-polynomial cases. H.2 and H.3 at `Eb=0.1 eV` differ by no more than `0.000537%` over plotted `Tp=0.1–4000 eV`, consistent with the source's algebraic relationship to displayed precision.
- H.1 Maxwellian verification uses the H.1 `sigma(g)*g` kernel and integrates the normalized relative-speed distribution for a proton Maxwellian and neutral beam, with `vt=sqrt(2*e*Tp/amu)`, `vb=sqrt(2*e*Eb/amu)`, and `Eb=0.5*amu*vb^2/e`. Adaptive integration is split at the H.1 0.1 eV and 500 keV branch energies. The maximum relative quadrature error estimate is `2.99e-9`. With this equivalent-laboratory-energy convention, H.1-integrated rates differ from H.3 by at most `1.1361%` over `Tp=1–2000 eV` and `1.2989%` through 4000 eV. At `Tp=100 eV`, `Eb=100 eV`, rates are `5.12556e-14` and `5.10123e-14 m^3/s` (H.1 and H.3, respectively; `+0.4769%`). The source reports H.3 max/mean fit errors `1.1026%`/`0.3105%` but no domain; the slight maximum exceedance and H/D energy-frame uncertainty are not integration or polynomial implementation error.
- On the plotted `Tp=0.1–4000 eV` and `Eb=0.1, 1, 10, 100, 1000 eV` grid, H.3/Janev differences span `-3.6962%` to `+3.6597%`; the entire grid is within Janev's clipping interval. The comparison ranges are not stated HYDHEL validity limits. Reproducible plots and CSVs are written to ignored `Results/hydhel_h2_h3_cx/` by `scripts/plot_hydhel_h2_h3_cx.py`.
- Targeted validation at this checkpoint: **73 passed** across the H.1 and new H.2/H.3 evaluator tests. The full `.venv` suite reported **347 passed, 13 pre-existing failures, and 17 warnings**; all 48 regression snapshots passed. Failure identities are unchanged: the 12 established velocity-geometry validation cases and the energy-bin temperature-normalization assertion. Warning identities remain the existing geometry arithmetic and interpolation-boundary warnings; no new H.2/H.3 warning appeared. No regression references or tolerances changed.

## A03 follow-up: H.1 Maxwellian quadrature correction

- **Failure reproduced:** Integrating in unshifted \(x=g/v_t\in[0,\infty)\) let adaptive quadrature miss the displaced relative-speed peak. At \(T_p=0.1\) eV, \(E_b=1000\) eV (\(y=100\)), the previous result was \(1.703740629\times10^{-251}\) m³/s with reported error zero; the corrected result is \(7.661657937\times10^{-14}\) m³/s. At \(E_b=100\) eV the previous result \(2.322245094\times10^{-43}\) m³/s is corrected to \(4.367305941\times10^{-14}\) m³/s. Prior integration-error conclusions and plots are superseded.
- **Correction:** Set \(z=x-y\), use the stable density \(p_z=(y+z)e^{-z^2}[-\mathrm{expm1}(-4y(y+z))]/(\sqrt{\pi}y)\) for \(y>0\), and use \(4z^2e^{-z^2}/\sqrt{\pi}\) at \(y=0\). Integrate over \([-\min(y,12),12]\), with panels at most two thermal units wide and explicit points at \(z=0\), \(z=1\), and the transformed H.1 branch energies. The production H.1 evaluator is unchanged.
- **Independent verification:** A fixed-order Gauss-Legendre direct sum agrees with the adaptive result for the reproduced failures. Normalization is verified through \(y=1000\); 8-, 10-, and 12-sigma cutoffs agree to double precision for the \(y=100\) case. At \(T_p=100\) eV, the stationary-neutral rate is \(4.460044204\times10^{-14}\) m³/s and agrees with a separate direct Maxwellian integral; an \(E_b=10^{-8}\) eV drift changes it by \(1.75\times10^{-11}\) relative. At \(T_p=10^{-4}\) eV, \(E_b=1000\) eV, the rate \(7.661458899\times10^{-14}\) m³/s is within \(2.61\times10^{-8}\) relative of the finite-beam \(\sigma_v^{H.1}(v_b)\) limit. The largest estimated relative quadrature error on the regenerated comparison grid is \(1.099\times10^{-9}\).
- **Comparison domain/results:** Regenerated outputs cover \(T_p=0.1\)–4000 eV and beam energies 0.1, 1, 4.48, 10, 100, and 1000 eV; \(4.48\) eV is included as the molecular dissociation energy scale. Primary H.1 plots use \(y=\sqrt{E_b/T_p}\le10\); higher ratios are retained as numerical robustness data. The beam energy is relative to local ion flow, not neutral birth energy. H.1/H.3 differs by at most 1.1361% over 1–2000 eV and 1.2989% through 4000 eV in the displayed conditions. H.1/Janev differs by at most 4.0332% over 1–4000 eV. The H.3/Janev values remain a historical-fit comparison; the existing H.3 fit-error domain is unstated.
- **ADAS assessment:** Local files are ADF11 `scd12_h.dat` and `acd12_h.dat` (hydrogen, “SUMMERS ET AL 1996”; effective ionization/recombination coefficients versus \(n_e,T_e\), in cm³/s) and ADF15 `pec12_h_pju_h0.dat` (132 line-specific photon-emissivity blocks: 66 excitation and 66 recombination, versus \(n_e,T_e\)). None is a total resonant ground-state H CX coefficient versus relative energy; a meaningful HYDHEL/ADAS CX comparison is unavailable from the bundled data.
- Targeted H.1, H.2/H.3, and atomic-CX/Janev tests: **102 passed**. No full-suite or regression rerun was performed because only diagnostic code, tests, plots, and documentation changed. The previous full-suite baseline remains 347 passed, 13 known failures, 17 warnings, and 48 passing regression snapshots; this task did not alter references or tolerances.

## A03: HYDHEL H.1 full-CX solver integration

- `kinetic_h.cx_rate` accepts `"janev"` (default) or `"hydhel"`. HYDHEL H.1 is dispatched only through the full atomic `H_P_CX` operator. For normalized relative speed \(v_v\), the operator forms the physical speed \(g=v_{\rm th}v_v\), evaluates the independently verified \(\sigma(g)g\) kernel with its \(m_{\rm ref}=1\) amu convention, then divides by \(v_{\rm th}\) to retain the existing \(\sigma v_v\) matrix units. The zero-speed kernel is finite and exactly zero. The same model-aware kernel is used by the full-CX momentum diagnostic.
- At fixed ion temperature and normalized relative speed, `vth ∝ 1/sqrt(mu)`; therefore D's physical relative speed is \(1/\sqrt{2}\) of H's and the one-amu equivalent energy is exactly one half. The solver continues to use `mu * H_MASS` in the shifted ion Maxwellian and all physical momentum/energy terms. No isotope factor is applied again inside the H.1 evaluator. Transfer of p-H data to D is an explicit isotope approximation.
- H.3 is not dispatched into the simple operator. The H.3 source gives no validity interval or low-energy boundary treatment, and positive energies tending to zero produce extreme, inconsistent values: at \(E_b=0.01\) eV, relative differences from the true zero-beam H.1 Maxwellian average are +8668% at \(T=0.1\) eV, +866% at 1 eV, +1414% at 10 eV, and -58% at 100 eV; H.3 is not representable at \(E_b=10^{-6}\) eV for \(T=0.1\)–100 eV. H.2 versus the zero-beam H.1 average is +24.20% at 0.1 eV, +2.42% at 1 eV, +0.74% at 10 eV, -0.84% at 100 eV, -0.89% at 2000 eV, and -1.28% at 4000 eV. These comparisons establish the boundary concern, not the H.3 fit's published validity.
- With the existing 10-point C-Mod and MAST-U \(\mu=2\), zero-flow meshes, derived arguments are \(T_{\rm ref}=2.56\)–164.39 eV / \(E_{b,\rm ref}=2.64\)–2941.02 eV and \(T_{\rm ref}=4.96\)–282.18 eV / \(E_{b,\rm ref}=2.50\)–2590.92 eV, respectively. Across 25 paired quantile samples per case, H.3 differs from the peak-resolved H.1 Maxwellian average by -0.85% to -0.22% (C-Mod) and -1.03% to +0.18% (MAST-U). These example arguments are not source-established fit limits. The atomic mesh proxy follows the active operator: it uses the selected H.3 representation for HYDHEL, the DEGAS-2 Maxwellian coefficient only for simple DEGAS-2 CX, and the Janev coefficient for full DEGAS-2 CX because the full operator retains Janev's raw cross-section kernel. The molecular mesh similarly uses the selected `h2_rate` for its destruction estimate. These remain mesh proxies, not the full velocity-dependent operators.
- New focused checks cover configuration/default dispatch, unsupported simple-CX selection, nonzero plasma drift in neutral energy, physical H/D reference-energy scaling, zero-speed H.1 matrix construction, model-specific collision-matrix rebuilding, cached-frequency invalidation, particle conservation, and finite momentum/energy transfer. Focused atomic configuration/rate/CX and HYDHEL tests: **167 passed**. The full `.venv` suite reported **374 passed, 13 known failures, and 17 warnings**; failure identities match the established 12 velocity-geometry validation cases and energy-bin temperature-normalization assertion, warning identities match the prior geometry/interpolation warnings, and all 48 regression snapshots passed.

## A03: HYDHEL H.3 simple-CX and atomic mesh verification

- **Solver argument convention:** For physical species mass \(m_s=\mu m_{\rm H}\), physical ion temperature \(T_i\), and local neutral-ion relative speed \(g=|\mathbf v_n-\mathbf U_i|\), the H.3 fit receives \(T_{\rm ref}=T_i(1\ {\rm amu})/m_s\) and \(E_{b,\rm ref}=(1\ {\rm amu})g^2/(2e)\). Production obtains \(g\) from the raw normalized relative-velocity square and `vth`; it does not use `ErelH_P`, which is already clipped for Janev. Both converted arguments are then clipped to 0.1–20,100 eV in the solver-facing path. The H.3 standalone evaluator remains unchanged. This adopted interval is an implementation convention, not a source-established HYDHEL fit boundary.
- **H/D and flow checks:** Independent expected values using separately specified amu/eV constants verify H and D temperature scaling, reference energy scaling, nonzero plasma drift, zero-speed-to-0.1-eV clipping, and both clipping bounds. For equal physical ion temperature and normalized relative velocity, D's equivalent H.3 temperature and beam energy are each half the H arguments. Physical `mu*H_MASS` remains in the distributions and all reported moments. Cache tests verify the simple and full operator frequency caches are recalculated after `cx_rate` changes.
- **Operator checks:** With actual H.3 dispatch, the simple-CX gain and loss integrals agree to \(2\times10^{-14}\) relative in the synthetic conservation case. Nonzero drift and a non-Maxwellian neutral distribution produce finite, nonzero momentum and energy transfer diagnostics. Existing Janev simple-CX and default-model tests remain unchanged and pass.
- **Atomic mesh:** The H.3 mesh estimate converts the existing `minVr` physical-speed proxy and physical `Tifine` to 1-amu arguments before applying the adopted clipping convention. Tests prove H3 dispatch, no Janev CX rate call in that branch, H/D scaling, argument bounds, and invalid-model rejection. The zero-flow minimum-radial-speed estimate is a mesh refinement proxy only; it is not the full velocity-dependent collision operator. Molecular mesh rates are untouched.

## A03: Combined atomic hydrogen physics verification

- Compared A (Janev ionization/recombination/CX), B (ADAS ionization/recombination, Janev CX), C (AMJUEL ionization/recombination, Janev CX), and D (AMJUEL ionization/recombination, HYDHEL CX) in simple and full CX, on the existing C-Mod (200 input points) and MAST-U (376 points) examples. Each case used the supplied `mu=2`, mesh-resolution requests, collision settings, and physical profiles; only rate selectors and the simple/full switch changed. The coupled-density threshold was `1e-3`, maximum 100 generations.
- Thirteen of 16 solver runs completed and converged: all MAST-U cases (four outer iterations) and five C-Mod cases (five iterations). C-Mod simple D, full A, and full D stopped at generation 1 with `x mesh spacing is too large`; these have no valid solver outputs. C-Mod simple A/B/C results are comparable, but no C-Mod isolated HYDHEL comparison is available; full-CX A and D comparisons are incomplete. This is not a uniform HYDHEL-specific failure because the C-Mod full Janev reference also failed.
- Actual generated grids are retained as exact coordinate rows in `Results/atomic_hydrogen_physics_verification/mesh_coordinates.csv`. Atomic spatial node counts/domains were C-Mod A/B/C simple 64/62/59 over 0–0.0350/0.03019/0.02784 m; MAST-U A/B/C/D 217/206/204/193 over 0–0.74264/0.71422/0.70664/0.70664 m. H velocity dimensions were 10x20 and H2 dimensions 13x26; H2 meshes were unchanged within a device. Differences are peak-scaled on common spatial overlap; integrated quantities use each run's own spatial domain. Mesh and coupled-solver changes prevent interpreting profile differences as reaction-data-only effects.
- In the complete MAST-U C-to-D comparisons, maximum peak-scaled profile differences were 4.86% (simple) and 4.84% (full), both in ionization source; CX momentum and energy profiles differed by at most about 3.14% and 3.29%. Integrated CX momentum magnitude fell by 2.23%/1.26% and CX energy by 1.67%/0.91% (simple/full). The changed atomic node count (204 to 193) is part of these comparisons. MAST-U A-to-B and A-to-C profile maxima were about 31% in recombination source. The largest C-Mod simple A-to-B/A-to-C maxima were 55.6%/57.2% in recombination source. These are coupled responses, not local relative errors.
- In MAST-U integrated values, A-to-B ionization rose 12.7% (simple) / 12.8% (full) and recombination rose 50.4%; A-to-C ionization rose about 20.8%–21.0% and recombination about 49.5%. Exact signed integrals and units are in `integrated_reaction_quantities.csv`. All ADAS-reference CX cases use Janev CX; no ADAS CX benchmark is claimed.
- NUM-020 diagnostics found no nonfinite required output arrays, negative integrated densities, or negative H2 distribution cells in completed runs. Atomic-H distributions nevertheless had negative cells across all models: minima reached -1.69% (C-Mod) and -1.55% (MAST-U) of global absolute peak; maximum negative particle-weight fractions were 3.94% and 3.78%. Distributions were not clipped. All completed runs showed the existing `interp_fvrvxx` boundary warnings and the `SIGMA_EL_HH_HH` viscosity-cross-section warning.
- Reproduction: `scripts/compare_atomic_hydrogen_physics.py` runs all 16 cases and retains raw NPZ outputs, exact configurations, solver logs, input/profile CSVs, complete spatial/physical velocity coordinates, comparison CSVs, and PNG/PDF figures under the ignored Results directory. `--reuse-complete` reprocesses saved successful runs without repeating them. Focused validation: **221 passed** across atomic configuration/CX, ionization-recombination, atomic-rate, AMJUEL, and HYDHEL tests. No complete-suite rerun was performed; the preceding baseline remains 382 passed, 13 known failures, 17 warnings, and one optional-integration skip.
- **Clipping comparison:** `scripts/assess_hydhel_simple_cx_clipping.py` uses the independently verified peak-centered H.1 Maxwellian integration. It evaluates \(T_i=0.3,0.5,1,5,10\) eV and physical beam energies 0, 0.01, 0.1, and 1 eV for both H and D, maps each to the 1-amu reference convention, and compares clipped H.3 with H.1 at the true unclipped beam energy. The maximum absolute differences over each beam set are 9.73%, 5.75%, 2.44%, 0.86%, and 0.74% for H, and 17.52%, 11.49%, 5.75%, 0.97%, and 0.86% for D, respectively; the maximum occurs at zero beam in every case. The H.3 source's reported maximum fit error has no stated domain, so these independent-fit differences do not establish an out-of-validity error. Full values and quadrature error estimates are in ignored `Results/hydhel_simple_cx_clipping/clipping_assessment.csv`.
- **Range context:** The practical minimum physical plasma temperature used here is approximately 0.3 eV. A 300 K neutral population has \(k_BT\simeq0.0259\) eV, but neutral birth energy is not the operator's beam argument; \(E_b\) uses the instantaneous neutral velocity relative to local ion flow. No H.3 prediction for a room-temperature source population is claimed.
- **Configuration and suite:** Selection is propagated through `kn1d`, `kn1d_lite`, and the TORAX-facing source config. The optional TORAX test is skipped because `chex`, JAX, and TORAX are absent from this `.venv` and are not core dependencies. Focused core tests: **148 passed**. Complete suite: **382 passed, 13 known failures, 17 warnings, 1 optional-integration skip**; the 13 failures and 17 warning identities match the prior baseline, and all 48 regression snapshots pass. The skipped integration test does not alter the core test or runtime dependency set.

## A03 C-Mod Mesh-Spacing Failure Assessment and Direct Comparisons

### Instrumented failure points

- Added `scripts/assess_cmod_mesh_spacing_failures.py`. It reproduces the three failed C-Mod model/operator combinations with the original input, `mu=2`, collision flags, velocity grid and `grid_fctr=0.3`; a runtime subclass captures the arrays immediately before the unchanged production guard. It records both axial signs, each normalized loss and its physical rate `alpha*vth`, the offending spatial interval/endpoint, and exact solver/mesh model selectors. No production source, default or regression reference was changed.
- The guard is in `KineticH._test_grid_spacing`, called after `_compute_collision_frequency` forms `alpha_c = ionization + enabled CX + H-P/H-H2/H-H elastic losses + wall loss`. For each nonzero axial velocity it requires `dx <= min(2*abs(vx)/alpha_c)` over velocity cells and both interval endpoints. Recombination is a source and is not included in this loss sum.
- All three failures violate the positive direction as well as the negative direction. The limiting mirrored nodes have equal ratios to numerical precision, so NUM-021's added negative-direction check is not what exposes them. The original positive-only guard already detects the violation.

| C-Mod run at H `grid_fctr=0.3` | Failing check | x interval / limiting endpoint (m) | `dx` / allowed `dx` (mm) | `dx/allowed` | `vx` (km/s) | `vr` (km/s) | Total loss (10^6 s^-1) |
|---|---:|---|---:|---:|---:|---:|---:|
| Simple AMJUEL/HYDHEL | 2 | `[0, 0.004987687]`, right | 4.98769 / 4.78182 | 1.043052 | +/-15.45163 | 498.4158 | 6.462656 |
| Full Janev | 3 | `[0.002819656, 0.006832481]`, left | 4.01283 / 3.89172 | 1.031118 | +/-15.91305 | 530.7799 | 8.177899 |
| Full AMJUEL/HYDHEL | 2 | `[0, 0.004987687]`, right | 4.98769 / 4.81713 | 1.035406 | +/-15.45163 | 498.4158 | 6.415287 |

At those points, component frequencies (10^6 s^-1) are:

| Run | Ionization | CX | H-P elastic | H-H2 elastic | H-H elastic | Wall |
|---|---:|---:|---:|---:|---:|---:|
| Simple AMJUEL/HYDHEL | 0.258416 | 4.770810 | 1.432799 | 0.000579 | 0.000052 | 0 |
| Full Janev | 0.063032 | 4.591705 | 3.521438 | 0.000823 | 0.000900 | 0 |
| Full AMJUEL/HYDHEL | 0.258416 | 4.795289 | 1.360937 | 0.000593 | 0.000052 | 0 |

The density was evaluated at the solver's actual velocity-dependent state; the largest terms are the selected CX loss and H-P elastic scattering. Runtime capture confirms the corresponding selectors reached both atomic mesh creation and `KineticH`: simple HYDHEL uses AMJUEL ionization/recombination, HYDHEL CX and `SIMPLE_CX=True`; full Janev uses Janev for all three and `SIMPLE_CX=False`; full HYDHEL uses AMJUEL/HYDHEL and `SIMPLE_CX=False`. No model-propagation mismatch was found.

### Mesh estimator, provenance, and controlled refinement

- The atomic mesh estimator is not the later transport guard. It estimates `n*(ionization_rate + Maxwellian-averaged_CX_rate) + wall_loss`, then constructs `dx_max` using minimum radial speed, `0.8*grid_fctr`, and a `0.02*grid_fctr` cap. Its selected rates are model-aware, but it does not include the full velocity-dependent CX and elastic loss terms or use the local axial speed appearing in the guard. The sizeable omitted H-P elastic contributions above help explain why a mesh satisfying the proxy can narrowly fail the actual check; this is a mesh-estimator limitation, not evidence that dispatch is wrong.
- Historical source at `fa86f8a` contains the same spacing exception and checked positive axial velocities only. The prior NUM-020 historical record reports a C-Mod `grid_fctr=0.3` run stopping at this guard. This establishes that the guard/failure mechanism predates the atomic-data integration; the old run is not an exact reproduction of all current model selectors and does not attribute the HYDHEL-specific rate magnitudes to the old code.
- Repeating the three current cases while changing only the atomic H `grid_fctr` showed that **0.2, 0.15, and 0.1 all pass every audited spacing check**. At factor 0.2 the runs complete in 4–5 coupled iterations with final normalized H2 changes `2.77e-4`–`9.78e-4`. Atomic H spatial nodes at factors 0.2/0.15/0.1 are 79/104/155 for simple HYDHEL, 95/125/186 for full Janev, and 79/104/155 for full HYDHEL. H resolution remains 10x20 in velocity; the H2 resolution/configuration is unchanged. The full coordinate arrays and per-check histories are retained in ignored `Results/cmod_mesh_spacing_assessment/`.
- Against the factor-0.1 solution, maximum common-domain peak-scaled differences at factor 0.2 are 12.77% for simple HYDHEL, 16.15% for full Janev, and 12.70% for full HYDHEL, all in signed atomic flux. At factor 0.15 they are 5.24%, 3.63%, and 5.20%, respectively. These profiles are coupled and peak-scaled, not local errors. Passing the guard and outer iteration criterion does **not** establish spatial convergence.
- NUM-020 diagnostics on the refined successful runs find finite saved distributions, no negative integrated density points, positive integrated H/H2 densities, and no negative H2 distribution cells. Atomic H still has negative cells: minima range from -0.815% to -1.724% of the global absolute distribution peak; maximum negative particle-weight fractions are 2.02%–3.93%. These values are retained, not clipped. The captured warnings are the existing `interp_fvrvxx` support warnings at `max(Xa)` and, on finer meshes, `min(Vra)`, plus the `SIGMA_EL_HH_HH` viscosity-cross-section warning. No new warning identity was observed.

**Assessment:** No production guard or algorithm correction is indicated. The original C-Mod H grid request `0.3` is insufficient for these three evaluated cases; refinement to 0.2 resolves the discrete guard but leaves material profile sensitivity through 0.2. Before claiming converged C-Mod model comparisons, carry out the agreed scientific spatial/velocity convergence review and choose a justified resolution. No default was changed; the three failed outputs are not used in any comparison.

### Direct B-to-C and simple/full comparisons from saved outputs

- Added `scripts/analyze_atomic_hydrogen_pairwise.py`. It reads only successful, converged archives in the existing combined-results directory; no successful MAST-U simulation was rerun. It generates 500-point common-domain profiles, signed peak-scaled difference CSVs, integrated common-domain changes, pair-specific grid metadata, and PNG/PDF profile and difference figures. Signed atomic flux, CX momentum, and CX energy are plotted on linear axes. Peak scaling is `(candidate-reference) / max(pair profile peak magnitudes)`, not local relative error.
- Direct B-to-C comparisons are available for both CX operators on both devices. B and C both retain Janev CX; this is the ADAS-versus-AMJUEL ionization/recombination comparison, not an ADAS CX benchmark. In C-Mod the maximum profile differences are 24.15% (simple) and 24.02% (full), in atomic flux; CX momentum maxima are 20.85%/20.96% and energy maxima 18.53%/18.51%. In MAST-U the maximum is 11.38%/11.40% in ionization source; CX energy maxima are 9.87% and momentum maxima 7.64%/6.90%.
- Direct simple/full comparisons are available for C-Mod B and C, and MAST-U A, B, C, and D. The largest common-domain differences are 17.16% in CX momentum and 16.67% in CX energy among C-Mod B/C pairs, and 20.79% in CX momentum and 16.08% in CX energy among MAST-U A-D pairs. C-Mod full A (Janev) did not complete; C-Mod simple and full D (HYDHEL) did not complete. No missing case is extrapolated.
- The B-to-C meshes differ as recorded in `pair_grid_metadata.json`: C-Mod H x nodes 62 (ADAS) versus 59 (AMJUEL), with maxima 0.030194 m and 0.027840 m; MAST-U 206 versus 204, with maxima 0.714222 m and 0.706642 m. H velocity dimensions stay 10x20. Comparisons therefore include model-dependent mesh extent/grading and coupled-solver responses; not all differences are reaction-data-only. Exact signed profile/integral values and all grid dimensions are in ignored `Results/atomic_hydrogen_pairwise_comparisons/`.

### Reproduction and verification

```powershell
.\.venv\Scripts\python.exe scripts\assess_cmod_mesh_spacing_failures.py --grid-factors 0.3 0.2 0.15 0.1
.\.venv\Scripts\python.exe scripts\analyze_atomic_hydrogen_pairwise.py
```

The diagnostics and plots are generated under ignored `Results/` directories. Script compilation and execution passed. No production code, defaults, regression tolerances, remote references, or saved successful MAST-U runs were changed. The previous focused test baseline remains **221 passed**; no complete-suite rerun was needed for these analysis-only changes. Current GitHub synchronization and main-branch integration remain untouched.

## Final ADAS-to-AMJUEL Comparison

The direct B-to-C comparison is consolidated in [`adas_amjuel_atomic_comparison.md`](adas_amjuel_atomic_comparison.md). It reports all seven requested profiles, the locations and peak-scaled magnitudes of their largest differences, signed integrated values over pair-specific common domains, actual spatial/velocity grids, and the available simple/full CX context. Both B and C retain Janev CX; this is not HYDHEL CX validation. The figures, 500-point common-domain profile data, pairwise summary, and exact grid metadata remain in ignored `Results/atomic_hydrogen_pairwise_comparisons/`. These are post-processing results from saved runs only; no simulation was rerun.

## NUM-008: Cylindrical remapping

**Production status:** The approved correction is implemented. `_raw_velocity_projection` now defaults to π. The historical 2π coefficient remains available only as an explicit private `overlap_factor` diagnostic option. No thermal normalization, support, compensation, density policy or `correct=0` behavior was changed.

### Geometry, normalization and moments (N01 §§3–6)

Integrating `2πr dr dz` gives `π(r_hi²−r_lo²)(z_hi−z_lo)` on a positive intersection, zero otherwise. Both [IDL](../../IDL/interp_fvrvxx.pro#L161) and the [Python numerator](../../KN1DPy/interp_fvrvxx.py#L92) use twice this integral. The Python denominator is the destination's **normalized** annular volume. For `s = vth,b / vth,a`, its faces are scaled by `s` into source coordinates before intersection. For matching physical cells, the source-coordinate numerator is therefore `s³` times the destination volume (apart from the disputed factor). This is precisely the required transformation for `f(u) = vth³ F(vth u)`, not a missing Jacobian.

The private seam returns the actual matrix product on **source x planes**, not a separate model of it. The public path uses this product for spatial interpolation before targeting center moments. A direct comparison to `fb_on_xa` captured from the unmodified `e4f2849` routine on nonaligned grids at `s=0.5,1,2` gave max absolute difference **0**. Preserve divide-before-mask ordering as in the checkpoint. The public `correct=0` result is still all zeros, not the raw projection. The velocity center bounds do not filter individual raw weights, but can reject an entire public call before projection (see NUM-011); `x_bound` does restrict spatial interpolation.

The [independent oracle](../../scripts/num008_geometry.py) uses prescribed **physical faces**, piecewise-constant physical `F`, and physical destination volume before converting back to stored `f`. Neither faces nor expected moments are read from production helpers. The analytic hand checks include disjoint and touching intervals. Below: plane 0; densities in m⁻³. Cell errors compare `raw/2` with the destination-storage oracle. The [full geometry table](../../Results/num008_geometry/geometry.csv) gives both nonproportional planes, signed content errors and individual tolerances.

| Destination | s | Source | Retained | Raw | Raw/2 | Max cell error | /oracle peak | Relative content error after halving |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Identical | 1 | 499.513 | 499.513 | 999.026 | 499.513 | 1.78e−15 | 1.18e−16 | 0 |
| Nested | 1 | 499.513 | 499.513 | 999.026 | 499.513 | 1.78e−15 | 1.18e−16 | 1.14e−16 |
| Nonaligned radial | 1 | 376.991 | 376.991 | 753.982 | 376.991 | 5.33e−15 | 3.95e−16 | 0 |
| Nonaligned axial | 1 | 376.991 | 376.991 | 753.982 | 376.991 | 2.22e−15 | 1.85e−16 | 1.51e−16 |
| Smaller | 1 | 376.991 | 100.040 | 200.080 | 100.040 | 3.55e−15 | 3.68e−16 | 1.42e−16 |
| Larger | 1 | 376.991 | 376.991 | 753.982 | 376.991 | 1.78e−15 | 1.18e−16 | 0 |
| Matching physical cells | 2 | 499.513 | 499.513 | 999.026 | 499.513 | 1.42e−14 | 1.18e−16 | 0 |
| Partial physical domain | 2 | 376.991 | 100.040 | 200.080 | 100.040 | 2.84e−14 | 3.68e−16 | 1.42e−16 |
| Matching physical cells | 0.5 | 499.513 | 499.513 | 999.026 | 499.513 | 2.22e−16 | 1.18e−16 | 0 |
| Partial physical domain | 0.5 | 376.991 | 100.040 | 200.080 | 100.040 | 4.44e−16 | 3.68e−16 | 1.42e−16 |

The raw content error before halving is **+100% of the content in the intersection**, not necessarily +100% of the complete source. Across 20 planes the maximum peak-scaled cell error after halving is 5.02e−16 and the maximum relative retained-content error is 5.03e−16. The reference budget is `256 ε = 5.68e−14` relative to the peak or retained total: a conservative float64 allowance for face arithmetic and summation over at most 32 cells, not a physical error tolerance. No additional raw geometry discrepancy was detected on these meshes.

The [moment table](../../Results/num008_geometry/moments.csv) separates full and intersection-restricted source integrals, projected exact and center integrals, and implementation-minus-oracle differences. For hydrogen mass `m=H_MASS`, it lists `n`, `∫vz F d³v`, `m∫vz F d³v`, and `(m/2)∫v² F d³v` in SI. Exact cell averages use `(z0+z1)/2` and `(r0²+r1²)/2 + (z0²+z0 z1+z1²)/3`; the center rule instead evaluates the moment at the tabulated velocity. Even the correct projection changes exact momentum by up to +2.70% and exact energy by −3.76% to +8.34% relative to the retained source. Center energy is a further 2.29–10.15% below the projected exact energy on this matrix. These are **discretization effects**, not prefactor errors; conserving retained density does not conserve subcell moments.

### Compensation and the public return value (§§7–8)

For fixed per-particle targets the relevant scaling is **both** `f → c f` and `nb → c nb`. In exact arithmetic the current moments, their residuals and the NUM-016 accumulation bounds are unchanged. So are the normalized populations `f V / nb`, the strict relative `1e−6 × max(weight)` cutoff, zero mask, empty-second-radial-row negative allowance, sign choices, and positivity ratios `−correction/weight` for nonzero weights. The final multiplication by `nb` restores the amplitude. This is not a homogeneity claim for changing `f` alone with fixed `nb`, nor a bitwise guarantee at floating-point decision boundaries.

The [compensation/path driver](../../scripts/num008_compensation_paths.py) ran 12 compensation cases at `c=1,0.5,2,1e−8,1e8`, including four saved NUM-020 slices and synthetic targets on both sides of the nonnegative feasibility boundary. A parent-enforced two-second deadline applies per job, outside the retry loop. The [results](../../Results/num008_overlap/compensation_paths.json) record initial/final density and target residuals, limiter scales, retries, zeroed cells, branch counts, negativity, warnings and timing. Selected observations:

- At `c=0.5,2` the scale-adjusted distributions and limiter decisions matched the unit-amplitude results. No-op and genuine correction each took one call. One infeasible synthetic target took 11 limited steps before a twelfth call allowed negatives (`min s=0.04444`, negative density magnitude / input density 0.1516). No timeout in this matrix; this is not a bound on the production loop.
- At the strict cutoff, decimal scaling changes rounding. A feasible constructed tie took two calls at `c=1` (first `s=0.0006644`), but one at `1e−8` and `1e8`; at `1e8` the normalized shape difference was 4.26e−6 of peak. Thus mathematical homogeneity need not hold numerically for arbitrary scale factors.
- A target only 1.00e−12 above the exact lower energy bound was feasible, yet returned four negative cells in seven calls; the feasible near-upper case returned eight in eleven calls. A captured feasible `fHM` returned eight negative cells; `fH2A` and `fSHA` had targets **below** their exact lower bounds and returned signed outputs in one call. Feasibility is determined by the discrete hull, not by the legacy method's return code. `s=1` is not a certificate that the returned distribution is nonnegative, has the original density, or meets moments normalized by its **actual** density.

A separate comparison of the **public function** changed only the raw numerator. Linear spatial interpolation preserved the factor of two. Before rescaling, boundary tests compare values to `do_warn × peak`, so the factor alone did not change their results. A nonpositive slice density skips compensation; without positive cells, rescaling is skipped. On identical, resolution-changing, partial-domain, mixed zero-plane and all-zero examples the final distributions, density, momentum, energy and negative contributions had max absolute difference **0**. Warnings and retry behavior agreed. For the partial-domain case at `x=0`, π gave `38.04768` source → `34.87419` raw retained → `34.87886` compensated → `38.04768` final m⁻³. Restoring missing domain content is distinct from cancelling 2π; the policy belongs to NUM-009.

**Counterexample without underflow, negative cells, or optimizer failure.** Take a constant positive distribution on identical meshes with `0 ≤ vr ≤ 0.12` and `−0.12 ≤ vx ≤ 0.12` in normalized face coordinates. Their normalized volume is 0.01085734. The rescale guard compares an integrated slice density to the smallest positive *distribution value* over the output. Both paths fail `tot > min_tot`; neither rescales. In supported planes π returns 1 and 2π returns 2. The maximum final distribution, density and kinetic-energy differences were respectively **1**, **0.01085734 m⁻³**, and **2.03526e−23 J m⁻³** (100% of π). Physical axial momentum is zero by symmetry up to summation roundoff. The guard itself scales consistently here; it is the *absence* of rescaling, not a different branch choice, that exposes the raw error.

The exact counterexample grid is synthesized from `vr` and `vx` centers with four radial cells and eight axial cells, face limits `vr = 0.12` and `vx = ±0.12`, source and destination grids identical, and `f = 1` in all three spatial planes. `Tnorm = 1`, so normalized and physical velocity scales coincide in this test. The destination cell volume is `0.010857344210806323` per stored density unit; the integrated source/destination particle content is therefore one unit in the symmetric sum, for every plane, rather than a floating-point near-zero value. The raw π projection sums to `0.010857344210806325`; the raw 2π projection sums to `0.021714688421612647`. Compensation starts with moments already represented by the grid and performs a no-op in each plane (`s = 1`, no limiter, no clipped cells, no negative values). The result has minimum distribution value `1` for π and `2` for 2π, while `tot = 0.010857344210806323` and `0.021714688421612647`, respectively.

The rescale guard is `tot > min_tot`. It compares `min_tot` against the smallest *distribution value*, not against a fraction of the velocity-space volume. Here the threshold is `1` versus `0.010857344210806323`, or `2` versus `0.021714688421612647`; both conditions are false. The false condition is therefore primarily a threshold/guard design interaction with raw unit scaling. It is not triggered by compensation, a retry, the strict `1e-6` cutoff, positivity limiting, underflow or floating-point roundoff. The identical-grid geometry and its velocity scale are representable by the production mesh builder, but whether normal operating KineticMesh grids naturally reach this normalized-volume ordering remains unverified. It is a demonstrated numerical defect in the conditioning of the density-rescale guard, but the synthetic limiting-case production relevance is not established.

For a spatially uniform positive distribution `f=c`, with all positive cells retained, `tot = cV` and `min_tot=c`, where `V` is the destination normalized velocity-space volume. Therefore `tot > min_tot` reduces exactly to `V>1`. This is a separate NUM-009 density-rescaling concern: the guard's threshold depends on velocity-space units and the numerical size of the minimum positive distribution value, while the counterexample's `V<1` prevents rescaling. Ordinary production grids commonly cover normalized velocity space beyond unity in normalized-radius/axial extent, so production relevance is not established, and NUM-009 is not corrected here.

### Regression and representative simulations (§§9–10)

The complete suite was run twice with identical inputs and threads. With the default 2π coefficient: **410 passed, 13 failed, 17 warnings, 1 optional integration skip**. With π: the same counts and identities, **410 passed, 13 failed, 17 warnings, 1 skip**. The failures are 12 NUM-001 velocity-grid validation cases and the NUM-015 energy-bin normalization assertion. No snapshot was updated. All 48 snapshots passed; the maximum snapshot budget fraction was 2.11e-9 and no coefficient comparison produced a nonzero array difference. The `pi` result also identified the skip as missing optional `chex` and retained all 17 warning identities.

After the approved NUM-008 default correction, the focused remapping/moment set passed **28 tests** and the complete suite passed **411 tests**. The later NUM-009 seven-test diagnostic addition raised the complete count to **418 passed**, with the same 13 known NUM-001/NUM-015 failures, 17 warning identities and one missing-`chex` skip. No production rescaling or compensation algorithm changed and no snapshot file changed. The 48 individual regression snapshots were exercised by the suite and passed under their existing tolerances.

After implementation of the NUM-009 density-reliability guard, 42 focused NUM-009/remapping tests passed. The final complete suite passed **435 tests**, with the same 13 known NUM-001/NUM-015 failures, 17 warnings and one missing-`chex` skip. All 48 snapshots passed. The guard change introduced no snapshot or known-failure identity change.

Paired C-Mod and MAST-U runs covered the historical Janev model and AMJUEL/HYDHEL. The completed pairs used identical mesh, settings, initial conditions, reaction configuration and remap call counts. Their saved H/H2 grids, distributions, fluxes, transfer quantities, diagnostics and signed-moment arrays agreed bitwise (`max_abs = 0`, `peak_scaled = 0`). Iterations and warning counts matched. C-Mod Janev converged in five iterations; MAST-U Janev in four; MAST-U AMJUEL/HYDHEL in four. C-Mod AMJUEL/HYDHEL stopped in the existing NUM-022 mesh-spacing guard in both coefficient runs (H max spacing ratio 1.04305). A separate C-Mod grid-factor control converged in four iterations for both coefficients, with zero saved-field differences.

### Scientific conclusion and carry-forward

1. **Geometry:** Correct apart from the prefactor. The exact positive-overlap volume is π Δ(r²) Δvx.
2. **Uniformity:** The factor-two discrepancy was uniform on 10 geometries and 20 spatial planes, for s=1, 2 and 0.5. It was also uniform across identical, nested, nonaligned and partial domains.
3. **Jacobian:** Correct by source-level implementation; no additional Jacobian factor belongs in this operator.
4. **Raw retention:** Raw particle content is two times the independent reference before division or downstream normalization.
5. **Higher moments:** Projection truncation is a real partition/shape effect. Exact projected momentum differed up to 2.70% and energy -3.76% to +8.34% from common-domain source moments in the synthetic matrix. Center quadrature added 2.29–10.15% energy differences. These are not prefactor effects.
6. **Scaling:** The compensation operator is homogeneous for `c f, c nb` in exact arithmetic and matched for scales 0.5 and 2. It also matched at 1e-8 and 1e8 after ratio-independent amplitude rescaling in most synthetic cases, but relative/no-op cutoffs can break bitwise homogeneity at extreme or cutoff-tied scales.
7. **Cancellation:** A raw factor of two cancels when downstream compensation, rescaling and finite-domain policies linearly preserve the π/2π amplitude and the result is renormalized. Exact cancellation was observed on the tested public identity, resolution, partial, zero-plane and all-zero paths.
8. **Failures:** Cancellation fails when the final rescale guard is not exercised, as demonstrated by a positive small-volume identical-grid counterexample; partial-domain rescaling also replaces missing-domain content rather than proving prefactor cancellation.
9. **Simulations:** Changing 2π to π did not change any representative Janev or AMJUEL/HYDHEL output field, convergence, warnings or negative distribution metrics, aside from runtime differences.
10. **Regression:** No snapshot, warning, failure or convergence change.
11. **Recommendation:** Correct the prefactor. It is mathematically inconsistent and creates a raw conservation/counterexample dependency. Keep the change isolated: π only, then review NUM-009 policy separately and carry positivity/support findings forward.
12. **Carry-forward:** NUM-009 owns truncation and density restoration; NUM-011 owns center-bound warnings and public-grid rejection versus face overlap; NUM-014 remains open for retry termination and infeasibility; NUM-020 owns positivity and realizability.

### Completion matrix

| Section | Status | Supporting evidence |
|---|---|---|
| 3 Preliminary review | Complete | Working seam/diff and independent trace to the checkpoint |
| 4 Cylindrical oracle | Complete | `scripts/num008_geometry.py`, `Results/num008_geometry/geometry.csv`, remapping tests |
| 5 Normalization Jacobian | Complete | s=0.5,1,2 geometry table; storage convention source/implementation |
| 6 Density/momentum/energy | Complete | `Results/num008_geometry/moments.csv` |
| 7 Compensation homogeneity | Complete | `scripts/num008_compensation_paths.py`, `Results/num008_overlap/compensation_paths.json` |
| 8 2π vs π public paths | Complete | same path JSON and public counterexample |
| 9 C-Mod/MAST-U simulations | Complete | `scripts/compare_num008_simulations.py`, `Results/num008_simulations/`, refined control |
| 10 Default and π regressions | Complete | `Results/num008_regression/default.json`, `pi.json`, two pytest logs |
| 11 Consolidated assessment | Complete | this section |
| 12 Development records | Complete | this file, `technical_debt.md`, `development_log.md`; production and snapshots unchanged |

Reproduction:

```powershell
.\.venv\Scripts\python.exe -m scripts.num008_geometry
.\.venv\Scripts\python.exe scripts\num008_compensation_paths.py
.\.venv\Scripts\python.exe scripts\compare_num008_simulations.py
.\.venv\Scripts\python.exe scripts\compare_num008_simulations.py --refined-control
.\.venv\Scripts\python.exe -m scripts.num008_regression default
.\.venv\Scripts\python.exe -m scripts.num008_regression pi
.\.venv\Scripts\python.exe -m pytest -q
```

## NUM-009: Density renormalization and moment compensation

**Status:** Investigation complete; no production correction adopted. NUM-008 remains resolved with the π production overlap coefficient.

### Algorithm trace

The remapper performs a raw cylindrical velocity projection, spatially interpolates the result on source x planes, constructs per-plane target density and normalized mean axial velocity/energy, calls `compensate_distribution`, then optionally multiplies every destination distribution value by `tot_b[k]/tot`.

Before compensation:
- Particle density is \(\rho=\sum f\,\pi(r_+^2-r_-^2)\Delta v_x\).
- Axial first moment is \(\sum f\,v_x\,dV\).
- Momentum density is \(m\sum f\,v_x\,dV\).
- Kinetic-energy density is \((m/2)\sum f(v_r^2+v_x^2)dV\).
- `compensate_distribution` normalizes corrections by the current slice density `nb`, evaluates normalized mean axial velocity and energy, and returns a positivity limiter scale `s`.

Uniform rescaling `f→λf` transforms density, flux, momentum density and energy density by λ, but leaves mean axial velocity, mean normalized energy, pressure and temperature-like per-particle moments unchanged.

### Guard and normalization findings

Python and IDL use the same mathematically equivalent guard:

```text
ii = positive distribution cells
min_tot = min(fb[ii])
if tot > min_tot:
    fb *= target_density/tot
```

For a uniform positive distribution `f=c`, the condition becomes `cV>c`, or `V>1`, where `V` is the destination normalized velocity-space volume. Strict equality skips rescaling. The minimum is global across velocity cells, but each spatial plane is compared separately. Zero and negative values are excluded from the minimum; an all-zero or all-negative plane has no guard evaluation.

The volume and amplitude transformation is normalization invariant for equivalent physical distributions:

- `s=vth,b/vth,a`
- `V_b=V_a/s³`
- `f_b=s³f_a`
- physical density remains unchanged.

Independent synthetic results:

| Case | V or normalized volume | Amplitude | Guard result |
|---|---:|---:|---|
| Small constant | 0.010857344210806323 | 1e-12, 1, 1e12 | Skip |
| Strict equality | 1.0 | 1 | Skip |
| Large constant | 2.0 | 1 | Rescale |
| Zero-valued cells | 1.875/2.0 | 1 | Rescale |
| Signed positive net 0.5 | 2.0 | positive minimum 159 | Skip |
| Spatially nonuniform | 0.010857344210806323 | global minimum 1e-6 | Plane 0 rescale, plane 1 skip |

Normalization tests at s=0.5,1,2 produced destination volumes 16,2,0.25 and constant-distribution guard outcomes true,true,false. Physical density stayed exactly unchanged in the tested conversion.

### Truncation and stage errors

An independent explicit-face partial-domain case gave:

- Full source density: `276.4601535159018 m^-3`.
- Common-domain density: `93.05127459314298 m^-3`.
- Raw projected density: the same `93.05127459314298`.
- Excluded particle fraction: `66.3418856534091%`.
- Axial first moment over the common domain: `103161.03082967542 m^-2 s^-1`.
- Raw projected axial first moment: `86117.03443172906 m^-2 s^-1`.
- Exact common-domain energy: `2.96893903523435e-17 J/m³`.
- Raw projected exact energy: `2.8818439818742736e-17 J/m³`.
- Center-weighted projected energy: `2.604003849349812e-17 J/m³`.

Scaling to the common domain does not alter per-particle moments. Scaling to the full source density restores absolute density but also leaves a remaining difference in mean energy and does not restore excluded moments. This distinguishes physical velocity-domain truncation from projection discretization.

The retained NUM-008 partial-domain path gave source density `38.04768004934748`, raw `34.87419369626119`, compensated pre-rescale `34.87886232556105`, and final density `38.04768004934748`. The corresponding final momentum and energy were about `0.013385%` below source values. This demonstrates that final density agreement does not guarantee final moment agreement.

### Compensation and feasibility

Retained NUM-020 data show:

| Run | Stage | Unique targets | Infeasible | Negative final |
|---|---|---:|---:|---:|
| baseline_v2 | fH2A | 54 | 54 | 54 |
| baseline_v2 | fSHA | 54 | 54 | 54 |
| baseline_v2 | fHM | 416 | 0 | 99 |
| bins_1 | fH2A | 63 | 35 | 35 |
| bins_1 | fSHA | 63 | 0 | 0 |
| bins_1 | fHM | 312 | 0 | 0 |
| bins_003_hf015 | fH2A | 378 | 0 | 0 |
| bins_003_hf015 | fSHA | 378 | 0 | 0 |
| bins_003_hf015 | fHM | 260 | 0 | 0 |

The compensation retry and stopping behavior remains NUM-014/NUM-020 territory. `s>=1` only ends the remap loop; it is not proof of density, moment, positivity or realizability conservation.

### Retained representative call audit

The retained C-Mod/MAST-U outputs were reused; no representative solver pair was rerun.

- C-Mod Janev: 5 outer iterations, 15 projections, 5 calls at each of fHM/fH2A/fSHA.
- MAST-U Janev: 4 iterations, 12 projections, 4 calls per stage.
- MAST-U AMJUEL/HYDHEL: 4 iterations, 12 projections, 4 calls per stage.
- C-Mod AMJUEL/HYDHEL guard pair: 3 pre-iteration remaps and zero outer iterations.

The retained NUM-020 first-capture replay found rescaling on all 6 replayed fH2A planes and all 6 replayed fSHA planes. In those first captures, fH2A had 2–6 compensation calls per plane and fSHA had 3–4 calls per plane. Negative final slices remained in all replayed planes. These are captured slice results, not population-wide production guard-frequency measurements.

The velocity-support audit of saved final distributions found only `2.7–6.1%` common-domain fractions for H→H2 remapping and almost complete H2→H common support. Edge-weight fractions were small (`<2e-5` in the completed saved results), but this snapshot metric is not a per-call omitted-content measurement.

### Assessment and recommendation

The existing rescaling operator legitimately restores absolute source/target density when the chosen target is appropriate, but it is uniform and cannot restore higher moments or excluded-domain content. The guard is not scientifically justified as a general density criterion: it mixes distribution magnitude with velocity-space volume and can skip rescaling for a normalized volume below unity or a low-density spatial plane.

The global positive-minimum guard is now replaced in production with the density-reliability guard. NUM-009 remains open for its separate truncation and compensation/coverage questions:

1. full-source versus common-domain density targeting,
2. zero/negative destination handling,
3. normalization-independent scale guards,
4. explicit insufficient-coverage reporting.

NUM-009 also remains separate from:
- NUM-011 boundary-policy and center-versus-face support,
- NUM-014 retry bounds and infeasible-target reporting,
- NUM-020 positivity and realizability.

### Implemented NUM-009 density-rescaling replacement

A narrowly focused replacement guard is implemented only in `_density_rescale_decision`/the rescaling loop. It does not change the density target, moment compensation, positivity limits, retry loop or support policy.

For destination slice \(f\), cell volume \(dV\), and target density \(n_t\), the candidate first computes:

\[
n_c=\sum f\,dV,\qquad
A=\sum |f\,dV|
\]

Let \(n\) be the number of floating-point weighted terms and \(\gamma_n=n\epsilon/(1-n\epsilon)\). A candidate is **numerically reliable** only if:

1. `target` and `current` are finite.
2. `target >= 0`.
3. `current > 0` for positive target, or `current == 0` is handled explicitly.
4. \(|n_c|>\gamma_n A\), preventing cancellation-dominated signed densities.
5. The difference \(|n_t-n_c|\) is at the accumulated roundoff scale if it is to be considered already satisfied.
6. \(\lambda=n_t/n_c\) is finite and positive.
7. `lambda*f` is finite and has no nonzero-to-zero underflow.

The proposed outcomes are:

- Nonfinite target/current: `nonfinite`.
- Negative target: `invalid_negative_target`.
- Positive target, zero current: `impossible_zero_current`.
- Negative current: `invalid_negative_current`.
- Cancellation: `cancellation_unreliable`.
- Already satisfied within \(\gamma_n\max(|n_t|,|n_c|,A)\): no rescale.
- Finite positive scale: rescale.
- Infinite/overflowing product: `overflow`.
- Nonzero input underflowed to zero: `underflow`.
- Target zero: rescale by `lambda=0` only for a finite, reliable positive net density; reliable zero remains a no-op and negative/cancellation outcomes remain explicit failures.

This criterion removes normalized velocity-volume and minimum-distribution-value thresholds. It introduces no physical error budget: the only acceptance tolerance is floating-point accumulation error. Scientific limits on cancellation, particle coverage or distribution distortion remain separate approval questions.

The estimated relative density uncertainty is

\[
\delta n/n_c \approx \gamma_n A/|n_c|
\]

when signed cancellation is not present. This is a numerical-separation estimate, not a guarantee that all downstream quantities have that relative error. The target comparison uses \(\gamma_n\max(|n_t|,|n_c|,A)\), covering target magnitude and accumulated weighted terms. Weighted quadrature products and the summation are included in `A`; target interpolation and summation remain represented by the target magnitude but are not an independently stored error estimate.

Identically zero \(f\) has `A=0` and current `n_c=0`; positive target returns `zero_current`, while target zero is already satisfied. Signed arrays with exact or cancellation-dominated zero have negative entries and/or \( |n_c|\le\gamma_nA\), and return `cancellation_unreliable`, not identically-zero. Negative target/current and nonfinite values return explicit failure statuses. Every rejected required operation raises `DensityRescaleError` and cannot be converted into successful array return by warning filters. `correct=0` skips rescaling entirely.

After a scale is selected, the implementation recomputes scaled weighted density and requires it to agree with target within \(\gamma_n\max(|n_t|,|n_c,scaled|,A_{scaled})\). Overflow, underflow and nonfinite output return explicit statuses rather than being silently accepted.

Quantitative isolated comparison:

| Case | Existing guard | Candidate guard |
|---|---|---|
| Small π volume, f=1 | Skip | Already satisfied, no rescale |
| Small volume, 2π legacy f=2 | Skip | Rescale scale `0.5` to the full target |
| Strict equality V=1 | Skip | Already satisfied |
| s=0.5 physical density | Rescale | Already satisfied |
| s=1 physical density | Rescale | Already satisfied |
| s=2 physical density | Skip | Already satisfied |
| Cancellation-dominated signed density | Existing may rescale signed net | `cancellation_unreliable`, no rescale |
| Zero current, positive target | Existing no positive minimum/no rescale | `impossible_zero_current` |
| Negative/nonfinite target | Existing may continue unpredictably | Explicit invalid/nonfinite outcome |

Retained first-capture replay produced existing and candidate rescale decisions on all 12 fH2A/fSHA planes; scale factors agreed to floating-point precision. Thus the candidate preserves the captured ordinary positive remap behavior while fixing the small-volume and normalization-dependent cases.

No complete C-Mod or MAST-U solver replay was performed beyond the existing retained NUM-009 evidence. The 12 retained captured planes establish candidate behavior for those cases but do not prove a population-wide production guard-frequency change.

### NUM-009 rejection-status and failure policy assessment

The public `interp_fvrvxx` API remains an array return for successful calls. `_density_rescale_decision` raises `DensityRescaleError` for rejected required rescaling, with status, spatial plane and numerical context. Ordinary warning filters cannot suppress the exception.

| Status | Trigger | Distribution | Density target | Downstream continuation | Classification and recommendation |
|---|---|---|---|---|---|
| `already_satisfied` | Finite density difference is within accumulation tolerance | Finite, unchanged | Numerically satisfied | Safe for this remap operation | Continue |
| `rescale` | Finite positive scale passes post-scale density verification | Replaced by finite uniformly scaled values | Verified within accumulation tolerance | Safe only for positive net density and retained nonnegative/NUM-020 semantics | Continue |
| `zero_current` | Identically zero weighted density, positive target | Finite but unchanged zero | Not satisfied | Solver source/distribution may become zero while a positive target remains; false convergence risk | Raise or explicit hard failure |
| `invalid_target` | Negative or nonfinite target | Finite/infinite input not necessarily unchanged | Invalid | No scientific target exists | Raise |
| `invalid_negative_current` | Finite negative integrated density | Negative input may remain finite | Not satisfied | Negative source/density and normalization can propagate | Raise |
| `cancellation_unreliable` | Negative cells or cancellation with \(|n_c|\le\gamma_nA\) | Finite but uncertainty in net density | Unknown/not reliably satisfied | Must not continue as if particle content is known | Raise or require NUM-020/NUM-011 coverage policy |
| `nonfinite` | Nonfinite values or weighted-density reduction | May contain NaN/Inf | Unknown | Propagation creates nonfinite solver state | Raise |
| `invalid_scale` | Scale nonfinite or negative | Distribution unchanged | Not satisfied | Invalid scaling would be misleading | Raise |
| `overflow` | Uniform scale makes finite values nonfinite | Distribution unchanged | Not satisfied | No safe continuation; prevent solver propagation | Raise |
| `underflow` | Nonzero entry scales to signed/unsigned zero | Distribution unchanged | Potentially unreliable | Silent entry loss may break conservation | Raise |
| `density_not_reliable` | Post-scale density differs beyond accumulation tolerance | Only candidate scale is finite; distribution left unchanged | Not verified | Continuing as if target is met is unsafe | Raise |

`DensityRescaleError` is a `RuntimeError` subclass and cannot be suppressed by ordinary warning filters. It carries status, spatial plane, target/current density, absolute weighted sum and estimated relative bound where available. The public successful return remains an ndarray.

Recommended policy for the next approved production change:

- Raise `RuntimeError` or a NUM-009-specific `ValueError`/`NumericalDensityError` for `invalid_target`, `invalid_negative_current`, `cancellation_unreliable`, `nonfinite`, `invalid_scale`, `overflow`, `underflow`, `density_not_reliable`, and positive-target `zero_current`.
- Preserve the public array API for successful rescale and already-satisfied cases.
- For a zero target with identically zero weighted density, treat it as already satisfied. For a signed distribution with exact/accumulation-level zero net density, use `cancellation_unreliable`, not identically-zero handling.
- Keep negative individual cells with positive integrated density separate from NUM-009: a positive scale may amplify negative-cell magnitudes, but negative signs are compensation/positivity behavior under NUM-020. It should continue only according to an explicit NUM-020 policy, not be misreported as density uncertainty.
- Emit a separate warning for positive-density slices containing negative cells when only negativity, not density rescaling, is uncertain.

The accumulation bound covers the floating-point `f*dV` products, absolute weighted sum and weighted sum. It does not include target interpolation uncertainty, downstream transport, nonlinear compensation drift or physical velocity-domain truncation. For a reliable positive density, the estimated accumulated relative uncertainty is \(\gamma_n A/|n_c|\). It is a separation estimate, not a guarantee that momentum or energy moments have the same relative error.

### NUM-009 and NUM-020 relationship

NUM-020 is distinct but interacting:

- Negative velocity-distribution cells with positive integrated density are NUM-020 positivity defects. A positive density rescale preserves their signs and can amplify both positive and negative magnitudes.
- Negative integrated density is NUM-009 `invalid_negative_current` and should stop; it is also more severe evidence that the compensated distribution is outside a valid particle-density state.
- Positive integrated density with substantial signed cancellation is NUM-009 `cancellation_unreliable` even if NUM-020 reports negative cells. It is not a valid density scale until cancellation is resolved or bounded.
- Exact or identically zero integrated density with positive target is NUM-009 `zero_current` or `cancellation_unreliable`, not a successful density normalization.

Retained NUM-020 evidence establishes that negative distributions originated in moment compensation and allow-negative remapping, including H2-H2 shifted compensation and H2-to-H remapping. It does not demonstrate that the historical density-rescaling guard created the negative cells. The historical guard can amplify their absolute size when using scale factors other than one, but sign and origin predate the guard decision. The candidate rescale replay factors of about 0.500000 on retained positive-density slices reduce absolute negative contributions rather than create them.

Thus warning and continuation is currently a possible numerical-convergence hazard, but it is not established that NUM-009 was the causal source of the observed NUM-020 negative distributions.

### NUM-005 convergence implications

NUM-005 remains open. The coupled solver stops on normalized H2 density change. A rejected remap can leave a target density unmet, alter distribution moments and add warnings while the H2 density trend converges. Density-only stopping can therefore accept an iteration cycle whose reported density is not the intended target or whose signed/cancellation state is unresolved. NUM-009 rejection should be reported as a convergence-invalidating outcome rather than a warning ignored by the density criterion. NUM-005 requires independent residual/convergence evidence before it can be closed.

### Density-target recommendation

Retain the existing full-source density target during this stage:

- fHM remaps particle/distribution strength H→H2.
- fH2A remaps H2 particle/distribution strength H2→H.
- fSHA remaps an H-atom source strength, so absolute source density conservation is relevant to the coupled source equation.

Full-source restoration may be appropriate even when physical velocity coverage is incomplete, but it must not be interpreted as accurate distribution representation. Users need a separate coverage diagnostic with retained particle fraction and mean/energy moment losses. Those diagnostics belong partly to NUM-009 and coverage reporting, not to NUM-020 positivity.

### Completion matrix

| Section | Status | Evidence |
|---|---|---|
| 3 Algorithm trace | Complete | Source and IDL review |
| 4 Independent moments | Complete | Independent explicit-face and retained NUM-008 moments |
| 5 Density guard | Complete | `scripts/num009_density_moment_study.py`, guard and normalization tables |
| 6 Physical truncation | Complete | Retained NUM-008 partial-domain and new explicit-face quantities |
| 7 Moment compensation | Complete | Retained NUM-020 feasibility and negative-cell evidence |
| 8 Stage interaction | Complete | Partial-domain, scaling and compensated-before-rescale evidence |
| 9 Representative calls | Complete | `scripts/num009_remap_audit.py`, retained NUM-008/NUM-020 outputs |
| 10 Correction options | Complete | Recommendations above; no implementation |
| 11 Focused verification | Complete | NUM-009/NUM-020 and NUM-011 focused tests pass; complete suite 447 passes with 17 warnings |
| 12 Assessment records | Complete | This section and technical-debt/development-log updates |

## NUM-011: Interpolation boundaries and velocity coverage

**Status:** Face-preflight and optional coverage implementation complete; no universal field-specific spatial interpolation correction adopted. NUM-009, NUM-014, NUM-020 and NUM-022 remain separate.

### Active interpolation inventory

| Path | Quantity | Policy | Scientific assessment |
|---|---|---|---|
| `utils.interp_1d` | General wrapper | SciPy `interp1d` defaults: raise outside source domain | NaN is not inherited default; explicit bounds/NaN options are needed. |
| `KineticMesh` | Ti, Te, density, pipe diameter and fine mesh proxies | Linear extrapolation | Operational profile continuity may be justified, but nonnegative fields should not extrapolate through sign-changing values without field-specific validation. |
| `kn1d`: NuLoss/GammaHLim | Loss/limit quantities | Wrapper default raise | A destination outside the supplied profile should be an explicit error or separately bounded; no silent fill demonstrated. |
| `kn1d`: SpH2_hat/vxi | Molecular source and flow | Extrapolation | Source normalization preserves integrals but extrapolated negative source values could be unphysical. |
| `kn1d`: nHP/THP, SideWallH/GammaxH2 | H profiles and molecular/transport quantities | `np.interp(..., left=0,right=0)` | Zero fill is conservative for unsupported positive source/density fields, but zero temperature is not generally a density policy. |
| `interp_fvrvxx`: spatial x | Distribution density profile | Source-center-supported range; unsupported destination planes remain zero | Explicit support policy; density target is interpolated only over `x_bound`. |
| `interp_fvrvxx`: velocity faces | Cylindrical distribution | Face overlap in physical normalized coordinates | Correct cylindrical geometry; center bounds are preflight/warning metadata, not the overlap oracle. |

The original IDL remapper uses the same support boundary, velocity face-overlap and boundary warning structure. It does not report integrated omitted moments.

### Verified spatial behavior

Five focused NUM-011 tests passed.

- Exact source and destination boundaries returned exact values.
- In-domain nonuniform-grid linear interpolation was exact for the test profile.
- The wrapper default raised `ValueError` at -0.25 below x=0.
- Explicit NaN fill returned NaN outside and finite values inside.
- Linear extrapolation gave 3.5 at -0.25 and 0.5 at 1.25.
- Explicit zero fill and `np.interp(left=0,right=0)` agreed.
- Extrapolating `(1-x)` at 1.5 and 2.0 produced negative values.

No universal spatial defect was established. Extrapolation is not appropriate for every nonnegative source or density field; boundary/field policy belongs at each call site.

### Velocity warning limits

The existing criterion uses a boundary value relative to the global peak:

\[
|f_b(\text{boundary face})|>0.005 f_{b,\max}.
\]

Independent face-moment cases demonstrated:

| Case | Boundary/peak | Warning | Omitted density/momentum/energy |
|---|---:|---:|---:|
| Dense excluded axial tail | 1e-6/100 | False | 100%/100%/100% |
| Nearly complete constant domain | 1/1 | True | 0%/0%/0% |

Thus the warning can be both a false negative and a false positive for integrated coverage.

### Production relevance

Saved retained-state fractions:

| Retained case/stage | Geometric common fraction | Absolute common content fraction |
|---|---:|---:|
| C-Mod Janev fHM | 0.02657 | 0.973568 |
| MAST-U Janev fHM | 0.03943 | 0.858897 |
| MAST-U AMJUEL/HYDHEL fHM | 0.06039 | 0.865698 |
| C-Mod refined AMJUEL/HYDHEL fHM | 0.03212 | 0.754416 |

The fH2A/fSHA saved states are nearly complete common-domain support in the retained output. These are saved-state estimates, not per-call input snapshots.

No targeted solver rerun was needed. NUM-009 already established that restoring density can conceal this truncation and does not restore excluded higher moments.

### Recommended correction

No universal interpolation policy change is recommended.

Add diagnostics rather than changing boundary values:

- explicit field-specific policy metadata;
- source/destination radial and axial face bounds;
- signed and absolute retained particle fractions;
- signed and absolute axial-momentum fractions;
- exact and center-weighted kinetic-energy fractions;
- retained distribution warning and no-loss classification.

The existing 0.005 rule should remain a compatibility warning, not a loss threshold or error criterion.

### Center-preflight and integrated-coverage assessment

The public `_get_interpolation_bounds` implementation tests whether at least one destination center is within the source center range. It does not test radial/axial face overlap. In the controlled synthetic case, source radial faces `[0,1,2]` and destination radial faces `[1.5,1.7,2.0]` have a geometric intersection, but destination center `[1.6,1.8]` data do not enter the source center range `[0.5,1.5]`; the public preflight raises before `_raw_velocity_projection`. Axial grids have the same limitation.

This is a genuine generalized-grid preflight defect. It is not demonstrated in retained C-Mod/MAST-U completed remaps: every checked fHM/fH2A/fSHA stage had at least one destination center within the source center range in both radial and axial normalized coordinates. Genuinely disjoint face domains are distinct and can be handled through the face-supported zero projection plus NUM-009 density failure.

A minimal approved follow-up would replace the preflight semantic by face-based support detection:

1. Reconstruct source and destination radial/axial faces.
2. Determine each destination face interval with positive geometric intersection.
3. Preserve the destination spatial `x_bound` separately.
4. Use face support only for warning and diagnostic boundaries.
5. Keep `_raw_velocity_projection` as the source of truth for raw transfer.
6. Preserve `DensityRescaleError` and NUM-009 target semantics for unreachable or numerically impossible densities.

No production preflight change is adopted in this assessment.

The reusable coverage helper in `scripts/num011_interpolation_boundary_audit.py` reports:

- exact signed and absolute density;
- exact signed and absolute axial momentum;
- exact signed and absolute kinetic energy;
- exact and center-weighted source/retained densities and energies;
- signed and absolute retention fractions when denominators are nonzero.

It costs `O(N_source_cells*N_destination_cells)` for direct independent intersection enumeration, while the existing NUM-008 weight matrix can supply overlapping volume information at matrix cost. It is suitable for optional diagnostics or one-time validation, not unconditional per-iteration overhead. It should not introduce a loss threshold or automatic grid refinement.

### Implemented preflight and coverage interface

`interp_fvrvxx(..., coverage=True)` returns `(fb, coverage_report)`; ordinary calls preserve the ndarray return. The report is pre-compensation and pre-density-rescaling. It includes source/destination normalized velocity volumes, geometric overlap fractions in source/destination normalized coordinates, and per-source-x-plane exact signed/absolute density, axial-momentum and kinetic-energy retention plus center-weighted fields.

The preflight now uses `_positive_face_overlap` for independent radial and axial face intervals. A face has positive overlap only when `intersection_right > intersection_left`. Touching boundaries produce no overlap. No separate disjoint-domain exception is retained; manually disjoint grids can proceed to the NUM-009 density guard, where positive target/zero current is reported by `DensityRescaleError`. If face overlap exists but no source particles occupy it, the raw projection is valid but retained density is zero; NUM-009 target handling decides whether that is feasible.

The diagnostic is disabled unless `coverage=True`. It performs no additional overlap enumeration outside that option. Enabled cost is `O(Nvr*Nvx*Mbvr*Mbx)` for explicit face enumeration plus each spatial source plane's moment sums. The ordinary path retains the existing raw weight matrix and correction loop and has no added coverage loop.

### N03 conclusion

NUM-011 has no demonstrated universal need to change `interp_1d`, spatial zero/extrapolation/NaN policies or the 0.005 boundary warning. The justified corrections are:

1. face-based replacement of the center preflight;
2. face-integrated coverage diagnostics;
3. field-specific documentation of interpolation policy.

These are separate from NUM-009, NUM-014, NUM-020 and NUM-022.

### Admissibility reassessment

A 1,225-case sweep using `KineticMesh.create_vr_vx_mesh` found no radial or axial face-disjoint production-style pair. It found 40 pairs with face overlap but no destination center inside the source center range, concentrated in 1–100 eV-style extreme ratios. Reciprocal 1↔100 eV production-grid public remaps remained finite and density-conservative within `1e-10` relative tolerance. Thus the face preflight is a genuine generalized-grid correction, not a substitute for geometric disjointness tests.

### Task B continuous-domain and boundary-normalization correction

- `axial_indices` selects complete velocity cells. PCHIP integrates the contiguous face interval represented by selected cells consistently for slices, masks, and integer indices; noncontiguous or invalid selections are rejected. `axial_limits` is reserved for continuous PCHIP limits and cannot be combined with a cell selector. Center integration retains the selected-cell weighted sums and full-domain input layout.
- Incoming PCHIP boundary normalization uses the explicit physical interval `[0, vx_right_bound[-1]]`. It computes incoming density and physical flux from one reconstruction, scales incoming transport samples, then scales those raw moments without reconstructing the scaled parent. A missing smooth parent selects center normalization; explicit parent compatibility uses a relative comparison scaled by parent amplitude.
- Constant-distribution tests on symmetric no-zero-node, asymmetric, and zero-node grids match the analytic references `n = pi*rface^2*(right-left)` and `Gamma = pi*rface^2*(right^2-left^2)/2`. Explicit positive and negative physical domains sum to the full domain within `2e-12` absolute tolerance. The asymmetric grid's first positive-cell face is `0.25`; the zero-node grid's zero-centered cell spans `[-0.25, 0.75]`.
- Independent order-12 PCHIP quadrature on the retained grid gives original incoming flux `1.4859356352119964e18 m^-2 s^-1`, prescribed flux `1.9317163257755955e18 m^-2 s^-1`, scale `1.2999999999999998`, and independently integrated scaled-parent flux `1.9317163257755955e18 m^-2 s^-1`. Returned density is `1.4098325377362018e15` in the input distribution's density units. The returned samples' separate center-integrated incoming flux is `1.976109976561462e18 m^-2 s^-1`; it is not required to equal the PCHIP physical target.
- Actual `KineticH2` constructor tests cover explicit compatible parent, missing-parent center fallback, explicit center mode, and zero target. Parent compatibility passes/fails consistently at amplitude scales `1e-8`, `1`, and `1e8`.
- Focused verification: **9 passed**. The requested broader command completed with **155 passed, 5 warnings in 369.63 seconds**. The warnings were one SciPy interpolation warning and existing interpolation-boundary warnings; no test failed.

### Task D offline wall-Maxwellian assessment

- [`task_d_wall_maxwellian_assessment.py`](../../scripts/task_d_wall_maxwellian_assessment.py) reads the frozen Step 3C.2 C-Mod and MAST-U `KN1D_input.npz` and `H2_grid.npz` pairs, reproduces the production pressure-derived boundary flux and calls the existing `create_shifted_maxwellian`, center/PCHIP moment integration, normalization, and total-energy-flux functions. It does not invoke `kn1d`, either kinetic solver, or alter frozen results.
- Independent closed-form Maxwellian moments use the finite cylindrical domain bounded by the saved radial and axial cell faces, and separately the infinite domain. The full-domain finite/infinite difference is below displayed precision on these two 293 K cases. The physical incoming reference integrates over `[0, vx_right_bound[-1]]`; the saved positive-cell left face is exactly zero in both cases.
- The exact sampled Maxwellian's center incoming flux is 39.829% (C-Mod) and 39.864% (MAST-U) above the finite analytic incoming reference; PCHIP is 10.480% and 10.495% high. Full-domain exact-sample density errors are 11.580% center and 0.481% PCHIP for C-Mod, and 11.599% and 0.488% for MAST-U. These are integration/reconstruction errors on the frozen 13x26 velocity grids, not finite-domain tail effects.
- The production compensated parent changes the cylindrical-volume-weighted distribution L1 norm by 16.497% (C-Mod) and 16.577% (MAST-U) relative to the exact sampled Maxwellian at the same pressure-derived density. Its PCHIP incoming flux is about 15.0% below the exact sampled parent under the same PCHIP integration.
- For the production unit-center-density parent, center/PCHIP incoming normalization scales are `9.38029325e18` / `1.19906271e19` (C-Mod) and `2.89650632e16` / `3.70300721e16` (MAST-U), giving PCHIP-to-center scale ratios `1.27827849` / `1.27843919`. The normalized incoming-density ratios are smaller: `1.16445113` / `1.16463438`. Each method reaches its prescribed flux with its own convention; cross-evaluation differs by -21.77% for center-normalized parent under PCHIP evaluation and +27.83% for PCHIP-normalized parent under center evaluation. Order-12 independent integration of the production PCHIP reconstruction reproduces the normalized target within `2.81e-9` relative.
- The approximately 28% scale ratio is a boundary-normalization result, not a kinetic molecular-density result. Task D itself did not run the coupled solver; the subsequent Task E2 runs verified these normalization scales in all four production cases. See the E2 record below for coupled-run results.
- The packaged `KN1D_input.npz` byte hashes differ from the `input_sha256` values in the frozen metadata for both devices. The paired center/PCHIP archives agree on the velocity nodes and wall parameters used here, and the current `create_shifted_maxwellian.py` hash matches the frozen source hash. The archive/metadata hash discrepancy is recorded rather than treated as a verified byte-identical input snapshot.
- Outputs are retained in `Results/taskD_wall_maxwellian_assessment/`: the report, input/grid metadata, raw arrays, CSV moment/normalization tables, high-order quadrature validation, and seven figures. Reproduce from the repository root with `.\.venv\Scripts\python.exe scripts\task_d_wall_maxwellian_assessment.py`.

### Task E2 production boundary benchmarks

- The four frozen-configuration production cases were run once with `.\.venv\Scripts\python.exe scripts\benchmark_boundary_activation.py`. All converged below the `1e-5` threshold:

  | Case | Wall time | Solver time | Iterations | Final convergence delta |
  |---|---:|---:|---:|---:|
  | C-Mod center | 59.00 s | 57.66 s | 9 | `3.42424e-6` |
  | C-Mod PCHIP | 48.24 s | 46.84 s | 8 | `3.55895e-6` |
  | MAST-U center | 123.18 s | 121.79 s | 6 | `1.83384e-6` |
  | MAST-U PCHIP | 120.74 s | 119.43 s | 6 | `4.70361e-6` |

- The production normalization factors reproduce the Task D offline results: C-Mod center/PCHIP `9.380293248814051e18` / `1.1990627082459722e19` (ratio `1.278278489`); MAST-U center/PCHIP `2.8965063220384948e16` / `3.703007205319441e16` (ratio `1.278439193`). Each method's incoming flux matches its prescribed physical target to floating-point accuracy.
- The new center runs' distributions, source profiles, `QH_total`/`QH2_total` profiles, and convergence histories match the frozen center results to roundoff. Frozen `qxH_total`/`qxH2_total` fields are a material exception: their stored velocity-integral consistency errors are about `0.9997`–`0.99997`, while the new runs pass the same consistency check at about `2e-16`–`5e-16`. The original source corresponding to the frozen energy-flux fields is unavailable, so no historical cause is asserted; no comparison tolerance was changed.
- Every run emitted the same two `interp_fvrvxx.py` boundary warnings (nonzero `fb` at `max(Xa)` and `min(Vra)`). No run failed. Peak RSS was unavailable.
- Outputs and comparison tables are retained locally under ignored `Results/production_boundary_benchmarks/`: per-case final distributions, intermediate distribution checkpoints, convergence histories, timings, boundary diagnostics, wall particle-balance/source-adjustment histories, and the `taskd_boundary_validation.csv`, `center_frozen_comparison.csv`, `center_convergence_comparison.csv`, and `center_energy_flux_consistency.csv` comparisons. These generated results are intentionally not committed.
- The detailed center-versus-PCHIP scientific interpretation is recorded in Task E3 below.

### Task E3 offline four-way moment comparison

- [`e3_offline_moment_comparison.py`](../../scripts/e3_offline_moment_comparison.py) reads the saved C-Mod and MAST-U center-boundary and PCHIP-boundary distributions. It does not rerun either kinetic solver or alter the E2 inputs and artifacts.
- For each device and species (H/H2), both saved kinetic solutions are evaluated with center and PCHIP integration for density, particle flux, mean velocity, pressure, temperature, conductive heat flux, and total kinetic energy flux. The script reuses `_physical_moment_report`, `_pchip_h_final_moments`, and `_pchip_h2_final_moments`; the center path uses the shared production center integration interface.
- Recomputed center reports and PCHIP reports from the PCHIP-boundary runs match all corresponding saved production moment arrays. Twelve stored report groups (seven moments each) were compared; the largest scale-normalized maximum difference was `3.39192e-16`. The four PCHIP reports for center-boundary solutions were not stored by the original center runs and are explicitly marked `not_stored` in the validation table; those moments were computed offline from the saved distributions.
- `moment_summary.csv` reports unweighted spatial profile mean/minimum/maximum for each of the four combinations. Integration and kinetic-solution effects are reported separately as RMS and maximum absolute profile differences normalized by the largest absolute value among that metric's four profiles. The following entries are the largest normalized RMS over the seven moments for each device/species:

  | Device/species | Integration effect: center-boundary solution | Integration effect: PCHIP-boundary solution | Boundary-solution effect: center integration | Boundary-solution effect: PCHIP integration |
  |---|---:|---:|---:|---:|
  | C-Mod H | 2.9234% | 3.7362% | 8.5580% | 8.8954% |
  | C-Mod H2 | 9.4255% | 9.4258% | 11.0791% | 11.8814% |
  | MAST-U H | 4.2528% | 5.4379% | 15.3479% | 14.5594% |
  | MAST-U H2 | 12.0267% | 12.0192% | 14.8257% | 16.0189% |

- As one concrete four-way profile summary, the unweighted C-Mod H density means are `3.389494e16`, `3.156024e16`, `4.332168e16`, and `4.033763e16 m^-3`, ordered center-boundary/center integration, center-boundary/PCHIP integration, PCHIP-boundary/center integration, PCHIP-boundary/PCHIP integration. The corresponding total kinetic energy flux means are `2168.213`, `2212.660`, `2771.409`, and `2828.213 W m^-2`.
- The RMS and maximum effects are profile comparisons normalized per moment; integration and boundary-solution effects need not add independently. Their interaction is included in the CSV.
- Four spatial coordinate arrays and 112 four-way moment profile arrays are retained in `Results/production_boundary_benchmarks/E3_offline_moment_comparison/four_way_moment_profiles.npz`; the concise table, saved-output validation, and method metadata are in `moment_summary.csv`, `report_validation.csv`, and `metadata.json` in the same ignored directory. The output contains 28 summary rows and all 116 saved arrays were finite.
- Reproduce the offline comparison from the repository root with `.\.venv\Scripts\python.exe scripts\e3_offline_moment_comparison.py`. The default output directory is non-overwriting; use `--output-dir <new-path>` to retain a separate rerun.

### Task F2A PCHIP-consistent compensation prototype

- [`compensate_distribution_pchip`](../../KN1DPy/create_shifted_maxwellian.py) is an opt-in shared method taking a sampled distribution, velocity grid, physical thermal speed and mass, and target density, axial momentum, and total kinetic-energy density. It is not connected to `create_shifted_maxwellian` or remapping.
- The initial F2A prototype applied legacy center compensation (its A/B redistribution patterns and linear response) once to seed the shape. Subsequent corrections used a two-parameter exponential tilt in normalized axial velocity and squared speed. A finite-difference Jacobian is recomputed from full-space PCHIP moments at every Newton step; backtracking accepts only a reducing residual. Positive amplitude homogeneity then sets the requested PCHIP density without another reconstruction. The refinement below changes center seeding to an opt-in comparison path.
- Residuals are normalized by target thermal velocity and second-moment scales. The solver has a 30-step default cap, `1e-10` normalized tolerance, positivity-preserving shape updates for nonnegative inputs, a bulk-flow-energy feasibility check, and explicit errors for singular response, stalled line search, or nonconvergence. Diagnostics report accepted iterations, PCHIP reconstructions, final density scale, and normalized residuals.
- Focused tests use an asymmetric non-Maxwellian positive distribution at amplitudes `1e-12`, `1`, and `1e12`, verify all three PCHIP targets and nonnegativity, and reject a target below the bulk-flow energy. `tests/test_distribution_compensation.py`: **10 passed**.
- The saved Task D C-Mod and MAST-U stationary wall Maxwellians were each compared as exact sampled, existing center-compensated, and new PCHIP-compensated distributions under both methods. New compensation took 3 iterations and 16 PCHIP reconstructions in each case (0.0209 s C-Mod; 0.0201 s MAST-U). PCHIP-targeted density errors were at most `5.8e-16`; kinetic-energy errors were `3.3e-12` and `3.4e-12`; axial momentum remained at roundoff.
- The PCHIP-compensated distributions differ from the exact sampled Maxwellian by `17.4188%` (C-Mod) and `17.4713%` (MAST-U) in cylindrical-volume-weighted L1. Their PCHIP incoming fluxes remain `1.262%` and `1.241%` above the analytical targets; parallel temperature differs by `2.488%` and `2.510%`, perpendicular temperature by `-1.261%` and `-1.251%`, and incoming energy flux by `3.143%` and `3.144%`. Matching full-space targets does not force the half-space metrics to match.
- Results are retained under ignored `Results/f2a_pchip_compensation_assessment/`: `distributions_and_grids.npz`, full-space and incoming-half CSV tables, shape and timing tables, metadata, and a concise report. Reproduce from the repository root with `.\.venv\Scripts\python.exe scripts\f2a_pchip_compensation_assessment.py`; the default output directory refuses to overwrite an existing one.
- This is initial verification on stationary Maxwellians only. Shifted-Maxwellian behavior, broader arbitrary-distribution attainability, and production/remapping activation remain for later review; no production simulations were run.

### Task F2A refinement and grid convergence

- The PCHIP method now evaluates the original distribution before any center operation. If normalized velocity and energy residuals and relative density residual are within tolerance, it returns an unchanged copy. If only density differs, it applies the positive uniform factor `target_density / PCHIP_density`; both paths use one PCHIP reconstruction and zero solver iterations. Focused tests cover both cases.
- Center-seed ablation on the saved Task D grids: seeded solves took 3 iterations and 17 reconstructions per device; unseeded took 4 and 21. Seeded wall times were `0.0250/0.0229 s` (C-Mod/MAST-U), versus `0.0278/0.0284 s` unseeded, but seeded shape L1 changes versus the exact sample were worse: `0.17936/0.17994` versus `0.17574/0.17605`.
- The separate fixed-domain convergence study uses the Task D stationary D2 wall Maxwellians and a half extent of eight wall thermal standard deviations (`6220.68 m/s` for both devices), with `nvr = 6, 8, 12, 16, 24, 32, 48, 64, 96, 128` and `nvx = 2*nvr`. At the coarsest grid, uncompensated center/PCHIP density errors are `+8.993%/+0.01881%`; kinetic-energy errors are `+1.465%/+10.796%`. At `nvr=128`, they fall to `+0.01628%/+0.00008967%` for density and `+0.005423%/+0.0001526%` for kinetic energy. Center and PCHIP initial density scales move from `0.917494/0.999812` at `nvr=6` to `0.999837/0.9999991` at `nvr=128`.
- All successful compensated grid cases meet their method-specific full-space density, momentum, and kinetic-energy targets to floating-point or solver tolerance. At `nvr=128`, unseeded PCHIP compensation has relative density error below `1.2e-16`, characteristic-scaled momentum error below `6e-17`, and kinetic-energy error below `4.0e-13`; its shape L1 change is `5.82e-7`, compared with `9.92e-5` for center compensation and `9.67e-6` for the seeded PCHIP solve.
- Half-space metrics remain unconstrained by compensation. At `nvr=128`, unseeded PCHIP incoming flux, parallel temperature, perpendicular temperature, and energy-flux errors are `+1.04e-6`, `-2.58e-6`, `-1.94e-7`, and `+6.18e-7` relative. The corresponding center-compensated errors are `+2.16e-4`, `-4.57e-4`, `-5.45e-5`, and `+1.64e-4`.
- Across all 20 device/resolution pairs, the unseeded solve used no more iterations, ran faster, and had smaller shape L1 change than the seeded solve. Although seeding reduced iterations and time on the original Task D grids, its accuracy and refined-grid cost were worse. The center seed therefore remains available only through the explicit `use_center_seed=True` comparison option and is **disabled by default**.
- Focused compensation verification: **18 passed**. No solver simulations were run. Outputs are retained under ignored `Results/f2a_refinement_assessment/`: Task D seed-ablation results, uncompensated and compensated grid CSVs, finest-grid distributions, metadata, and report. Run from the repository root with `.\.venv\Scripts\python.exe scripts\f2a_refinement_assessment.py --output-dir Results\f2a_refinement_rerun` to preserve the existing output.

### Task F2B shifted-Maxwellian compensation

- `scripts/f2b_shifted_maxwellian_assessment.py` compares exact sampled, legacy center-compensated, and opt-in unseeded PCHIP-compensated distributions on the saved Task D C-Mod and MAST-U grids. Each device includes its saved stationary wall Maxwellian (verified array-identical to the regenerated sample), paired wall-temperature drifts of `+/-0.01 vth`, a colder `alpha=20` pair at `+/-0.1 vth`, and a broader `alpha=2` pair at `+/-0.5 vth`. No production solver or kinetic simulation is invoked.
- Full-space and both signed half-space moments are evaluated with center and PCHIP integration and compared with independently integrated finite-domain shifted-Gaussian references. The tables include density, axial momentum, total kinetic-energy density, mean axial velocity, directional temperatures, signed and magnitude particle/energy fluxes, integration timings, and relative analytical errors. Distribution changes use one amplitude-independent volume-weighted relative L1 metric.
- All 14 saved-grid PCHIP compensation cases converged in 4 iterations and 21 PCHIP reconstructions (`0.0205` to `0.0255 s` per solve). With PCHIP evaluation, the maximum absolute target errors were `3.5e-16` in density, `7.1e-12` in characteristic-scaled axial momentum, and `7.2e-11` in total kinetic energy. PCHIP compensation changed normalized distribution shape by `10.14%` to `31.52%` L1; matching the three full-space targets does not constrain the half-space metrics. Across saved-grid compensated PCHIP half-spaces, the maximum relative particle-flux, energy-flux, parallel-temperature, and perpendicular-temperature errors were `13.82%`, `15.54%`, `11.87%`, and `1.93%`.
- Fixed-domain refinement uses uniform `nvr=8, 12, 16, 24, 32, 48, 64, 96` grids and the C-Mod saved outer face (`4.030821 vth`), for the `alpha=20, drift=+0.1 vth` and `alpha=2, drift=-0.5 vth` cases. The cold case's PCHIP response is singular at `nvr=8` and `12`; at `nvr=12`, 40 SciPy PCHIP slope RuntimeWarning occurrences (`overflow encountered in divide`) accompanied the infinite-condition-number singular-response failure. These warnings and failures are retained explicitly, not treated as successful compensation. Both cases converge from `nvr=16` upward. The PCHIP density scale approaches unity with refinement: cold `1.10990` at `nvr=16` to `1.00027` at `96`; broad `1.07024` at `8` to `1.00000064` at `96`.
- The legacy center-compensated distribution was negative only in the coarsest `nvr=8` cold refinement case (minimum `-1.8567e18`); it was recorded without altering the existing center method. All successful PCHIP-compensated outputs remained nonnegative. The focused compensation suite reports **20 passed**. No production compensation activation, kinetic simulation, or benchmark overwrite occurred. Final generated arrays, analytical comparison tables, solver diagnostics, failures, warnings, metadata, and report are retained under ignored `Results/f2b_shifted_maxwellian_assessment_final2/`. Reproduce with `.\.venv\Scripts\python.exe scripts\f2b_shifted_maxwellian_assessment.py --output-dir Results\f2b_shifted_maxwellian_rerun`; specify a fresh output directory because existing destinations are never overwritten. Arbitrary non-Maxwellian attainability and broader robustness remain untested.

### Task F2C non-Maxwellian compensation

- `scripts/f2c_nonmaxwellian_assessment.py` assesses unequal-temperature/drift mixtures, asymmetric multipeaks, exact-zero support, a signed multipeak, and eight saved E2 slices (C-Mod/MAST-U, center/PCHIP solution, H/H2). Each saved slice is selected by maximum center-integrated density and projected through the existing raw remapping seam to a same-species velocity grid at twice the source resolution, with fixed domain extent. Targets are taken from the source distribution's center moments, except the separate zero-support impossibility case, whose positive-drift target is independently sampled.
- The PCHIP tilt now evaluates exponential weights only on the nonzero input support. This prevents irrelevant exponent overflow at samples that are identically zero; exact zeros remain unchanged. Tests cover a convergent correction with zeros and a target whose mean velocity (+0.8) exceeds the interpolation support limit (-0.6). Center compensation succeeds for that target, while multiplicative PCHIP reports a singular response and is classified as structurally unattainable by the preserved support.
- All eight successful PCHIP compensations (four synthetic and four saved H remaps) match full-space density, characteristic-scaled momentum, and kinetic energy to maximum absolute residuals `4.44e-16`, `4.54e-12`, and `4.25e-11`; shape L1 changes range from `0.57%` to `11.91%`. The four saved H2 PCHIP remaps failed with a singular nonlinear response and were retained as solver failures, not labeled mathematically unattainable. The assessment captured 188 SciPy PCHIP slope-division warnings. The center remaps all completed, with maximum target residuals `2.26e-5` in density, `1.94e-5` characteristic-scaled momentum, and `5.15e-4` in kinetic energy.
- Half-space metrics remain unconstrained: across successful PCHIP cases, relative particle-flux and total-energy-flux changes reached `33.52%` and `61.02%`; the saved H remaps alone reached `11.41%` incoming and `5.23%` outgoing particle-flux changes, and up to `15.36%` incoming and `61.02%` outgoing energy-flux changes relative to the raw projection.
- Run from the repository root with `.\.venv\Scripts\python.exe scripts\f2c_nonmaxwellian_assessment.py --output-dir Results\f2c_nonmaxwellian_assessment_rerun`; the runner refuses to overwrite an existing output directory. The accepted output contains `moment_metrics.csv`, `solver_summary.csv`, `failures.csv`, `warnings.csv`, `distributions.npz`, `metadata.json`, and `report.md` under ignored `Results/f2c_nonmaxwellian_assessment/`. Focused compensation tests report **23 passed**. No kinetic simulations were run, and production PCHIP compensation/remapping remains inactive. E2 coverage is limited to one selected spatial slice per device/method/species; H2 PCHIP singular-response failures remain unresolved.

### Task F2C remapping-grid resolution

- `scripts/f2c_remapping_resolution_assessment.py` repeats the saved E2 same-species remapping assessment on genuinely refined nonuniform destinations and exercises eight actual C-Mod/MAST-U `interp_fvrvxx(correct=1)` H↔H2 transfers using the saved source meshes and an overlapping spatial bracket. It reuses the saved uniform-grid stress results without modifying them. The runner refuses to overwrite an existing result directory.
- Refined destinations retain all source centers and physical velocity-domain faces; radial and axial node counts change from 10×20 to 21×41 for H and 13×26 to 27×53 for H2. The first radial center and axial zero-crossing interval are each halved. Same-species H2 raw-projection center-integration energy residuals against center-source targets fall from the prior uniform stress cases (+342.7% C-Mod, +628.1% MAST-U) to +38.6–38.9%; this is substantially improved, but still not negligible. Both center-source and PCHIP-source target moments are saved and evaluated with both integration methods.
- All eight refined same-species H2 PCHIP compensation target cases converge. PCHIP evaluation matches the selected source targets to near floating-point precision; target-preserving distribution-shape L1 changes are about 2.6–2.8% for PCHIP-source targets and 2.6–4.8% for center-source targets. Center compensation matches its center targets closely, while PCHIP evaluation of center-compensated outputs retains up to 3.1% energy residual. These comparisons separate integration-method effects from projection error.
- The 16 successful refined-grid PCHIP solves used 4–6 iterations and 21–31 reconstructions, taking `0.0297–0.0734 s`; the eight linear center solves took `0.00076–0.00639 s` (3–25 iterations). Eight actual H→H2 PCHIP solves used 4–5 iterations and 21–26 reconstructions in `0.0235–0.0463 s`; actual `interp_fvrvxx(correct=1)` center calls took `0.00103–0.00234 s`. The eight failing H2→H PCHIP solves returned singular-response errors in `0.0081–0.0187 s`.
- The actual cross-species H2→H raw projections remain problematic: against center-source targets, center-integrated kinetic-energy residuals are +956.8–957.1% for C-Mod and +7006.8–7009.4% for MAST-U. Each contains 128–150 exact zero samples on the destination grid. PCHIP compensation failed with an infinite-condition singular response in all eight H2→H target cases (two devices × two source solution modes × two target definitions). These are solver failures, not proven unattainable targets; the assessment does not clip or otherwise alter the distributions. H→H2 production center remaps were also captured; they contain signed samples, and the PCHIP compensator preserves rather than clips them.
- Output is under ignored `Results/f2c_remapping_resolution_assessment/`: `moment_metrics.csv`, `solver_summary.csv`, `failures.csv`, `warnings.csv`, `grid_resolution.csv`, `source_target_comparison.csv`, `uniform_grid_stress_summary.csv`, `distributions.npz`, `metadata.json`, and `report.md`. The retained uniform output under `Results/f2c_nonmaxwellian_assessment/` was not changed. The new grid-geometry/assessment test plus the existing compensation tests report **24 passed**. No warnings were captured, no kinetic simulations were run, and production PCHIP compensation/remapping remains inactive. The outstanding H2→H singular responses and large cross-species raw-projection energy errors remain limitations, not reasons to alter the compensation algorithm in this assessment.

### Task F2D1 PCHIP compensation feasibility

- Added the nonnegative-PCHIP necessary moment bound in
  `KN1DPy/distribution_integration.py` and apply it before the nonlinear
  exponential-tilt solve in `KN1DPy/create_shifted_maxwellian.py`. The axial
  lower bound is the convex envelope of \(x_i^2\) over the exact axial Gauss
  nodes at the requested mean. The radial lower bound is \(v_{r,0}^2/3\) for
  the nonnegative quadratic origin reconstruction, with the remaining radial
  quadrature outside that interval. Signed input behavior, center compensation,
  raw remapping, and production activation are unchanged.
- `scripts/f2d1_pchip_compensation_assessment.py` reuses saved E2 production
  configurations and F2A-F2C outputs. It captures all three actual transfers:
  `fH -> fHM`, `fH2 -> fH2A`, and `fSH -> fSHA`, with center and PCHIP source
  targets, actual center remap results, PCHIP residuals, shape changes,
  positivity counts, iterations, reconstructions, and timings. No kinetic
  simulations were run. Results are retained under
  `Results/f2d1_pchip_compensation_assessment_final/`.
- The bound classifies all eight actual H2-to-H targets as unattainable for a
  nonnegative destination PCHIP reconstruction: normalized target second
  moments are `0.002253-0.002519` (C-Mod) and `0.000379-0.000434` (MAST-U),
  below respective lower bounds `0.005285` and `0.006002`. The raw projections
  contain 150/128 zeros, and the unchanged center remap contains three
  negative samples per case. This resolves the earlier F2C singular-response
  uncertainty for these targets.
- All eight H-to-H2 PCHIP target solves converge in 4-5 iterations and 21-26
  reconstructions (`0.0212-0.0331 s`). Under PCHIP evaluation, maximum target residuals are
  `4.44e-16` in density, `1.90e-14` in characteristic-scaled momentum, and
  `1.74e-13` in kinetic energy. Shape L1 changes are `2.54%-10.81%`; the
  signed-input outputs retain 9-18 negative samples without clipping.
- All eight `fSH -> fSHA` target solves remain singular-response solver
  failures. Their targets are above the necessary second-moment bound, so this
  test does not prove infeasibility. Responses become singular after 2-3
  iterations and 15-20 PCHIP reconstructions (`0.0230-0.0402 s`). The remapped
  source distributions contain
  exact zeros despite strictly positive saved source samples. In the atomic
  solver, `fH2A` supplies molecular moments and the H:H2 elastic collision
  frequency; `fSHA` supplies the atomic kinetic source.
- Five representative saved F2A-F2C cases converge in 3-4 iterations and
  16-21 reconstructions. Their maximum absolute PCHIP target residuals are
  `2.22e-16` (density), `3.05e-12` (characteristic-scaled momentum), and
  `6.23e-11` (kinetic energy); amplitude-independent shape L1 changes span
  `1.07%-31.52%`. Focused verification:
  `.\.venv\Scripts\python.exe -m pytest tests\test_distribution_compensation.py tests\test_f2c_remapping_resolution_assessment.py -q`
  reports **26 passed**. An independent deterministic check of 100 positive
  sampled profiles found no violation of the necessary bound.
- The positivity bound is not sufficient to characterize all attainable
  PCHIP moments. Sparse `fSH` response failures remain unresolved. The new
  method has not been enabled in production Maxwellian construction or
  remapping.

### Task F2D2 atomic velocity-grid resolution

- Added `scripts/f2d2_velocity_grid_resolution_assessment.py`, an offline
  assessment using the unchanged `KineticMesh.create_vr_vx_mesh` constructor,
  saved E2 atomic temperature profiles and frozen energy-bin configuration.
  Reproduce with
  `.\.venv\Scripts\python.exe scripts\f2d2_velocity_grid_resolution_assessment.py --output-dir Results\f2d2_velocity_grid_resolution_assessment_verified`.
  It evaluates the saved `fH2 -> H` and `fSH -> H` projections for both
  center/PCHIP kinetic source solutions and both center/PCHIP source-moment
  targets, with unchanged CENTER and PCHIP compensation. No kinetic runs or
  compensation/grid-generation changes were made. Results are retained under
  `Results/f2d2_velocity_grid_resolution_assessment_verified/`.
- The tested `nvr` values are `10, 12, 16, 20, 24, 28, 32, 40, 48, 64, 80,
  96, 128`, with `nvx=2*nvr`. At `nvr=10`, generated velocity arrays match the
  saved E2 H grid exactly. The physical near-zero radial center / axial
  zero-crossing spacing tightens from `15.43 / 30.86 km/s` to `0.931 / 1.862
  km/s` for C-Mod and from `14.47 / 28.95 km/s` to `0.896 / 1.792 km/s` for
  MAST-U. The existing constructor's outer normalized axial face changes from
  about `3.796` to `3.524` as `nvr` increases; this roughly 7% domain change is
  retained and reported rather than rescaling constructor output.
- All four H2 source/target combinations first converge to nonnegative PCHIP
  distributions at tested `nvr=28` for C-Mod and `nvr=80` for MAST-U. The
  corresponding unchanged CENTER outputs are also all nonnegative at those
  resolutions. For `fSH`, all CENTER combinations are nonnegative by
  `nvr=12`, while PCHIP first succeeds for all four at `nvr=16`. A successful
  PCHIP solve has no negative samples; maximum absolute target residuals under
  PCHIP integration are `4.44e-16` in density, `4.99e-12` in
  characteristic-scaled axial momentum, and `8.91e-11` in kinetic energy.
  Successful PCHIP solves take 4-12 iterations and 21-66 reconstructions
  (`0.0236-0.900 s`); shape L1 changes reach `0.668`.
- Bound exclusion accounts for 34 of 70 failed PCHIP cases; the other 36 are
  singular-response solver failures. Passing the necessary bound is not
  sufficient: C-Mod H2 cases remain singular through `nvr=24`, and MAST-U H2
  cases through `nvr=64`. The `fSH` targets are not excluded by the bound, but
  their baseline and `nvr=12` responses are singular before converging at
  `nvr=16`.
- CENTER does not remain nonnegative at all tested resolutions: 66 successful
  CENTER outputs contain 190 negative samples in total, with negative
  integrated sample content reaching 51.4% of target density. The assessment
  captured 19 grouped SciPy PCHIP warnings (1,873 occurrences) about overflow
  in slope arithmetic while evaluating cases that include these extreme
  signed CENTER outputs. These diagnostics are retained in `warnings.csv`;
  they were not suppressed or treated as compensation success.
- Outputs include `grid_summary.csv`, `target_moments.csv`,
  `moment_metrics.csv`, `solver_summary.csv`, `resolution_summary.csv`,
  `failures.csv`, `warnings.csv`, `distributions.npz`, `metadata.json`, and
  `report.md`. The runner refuses to overwrite an existing output directory.
  Focused verification with
  `.\.venv\Scripts\python.exe -m pytest tests\test_distribution_compensation.py tests\test_f2c_remapping_resolution_assessment.py tests\test_production_velocity_grid.py -q`
  reports **27 passed**. The resolution thresholds are the lowest tested
  values, not a proof of global minimum resolution; the existing constructor
  also varies the outer face slightly with `nvr`.

### Task F3 PCHIP Maxwellian activation

- `create_shifted_maxwellian` now accepts the selected `distribution_integration`
  method. All 13 production construction call sites forward their configured
  method: five in `kinetic_h.py`, seven in `kinetic_h2.py`, and the molecular
  wall construction in `kn1d.py`. PCHIP construction targets unit density,
  physical axial momentum, and total kinetic energy; the historical CENTER
  calculation remains unchanged.
- The offline runner
  `scripts/f3_pchip_maxwellian_activation_assessment.py` compares exact
  sampled, CENTER-compensated, and PCHIP-compensated Maxwellians on the saved
  Task D grids and grids from the unchanged `KineticMesh.create_vr_vx_mesh`
  constructor (`nvr=10..128`). The C-Mod and MAST-U saved 13-node Task D grids
  succeeded for all seven shifted/stationary cases. All constructor-grid cases
  succeeded at `nvr=128`; the cold wall cases failed at lower tested
  resolutions. Of 140 PCHIP attempts, 92 succeeded and 48 failures were
  retained: 30 were below the necessary nonnegative-PCHIP second-moment
  bound, while the rest were singular-response or stalled-line-search failures.
- For successful PCHIP outputs, maximum PCHIP-integrated full-space residuals
  were `4.44e-16` in density, `1.18e-11` in characteristic-scaled momentum,
  and `8.82e-11` in total kinetic energy; successful distributions had no
  negative samples. The amplitude-independent shape L1 change had median
  `5.71e-4` and maximum `0.315`. Median construction time was `0.0407 s` for
  PCHIP and `0.000766 s` for CENTER. Results include both integration methods,
  full and positive/negative half-space density, particle flux, directional
  temperatures, energy fluxes, shapes, timings, warnings, failures and sampled
  distributions.
- The three full-space constraints do not guarantee accurate half-space
  quantities. At constructor `nvr=128`, PCHIP-integrated positive/negative
  half-space values for PCHIP-compensated distributions still differed from
  finite-domain analytical references by up to `47.7%` in density, `22.3%` in
  particle flux, `47.1%` in parallel temperature, `14.2%` in perpendicular
  temperature, and `18.1%` in total kinetic-energy flux. These are diagnostics,
  not compensation targets; additional resolution analysis is needed before
  treating cold-wall half-space quantities as accurate.
- The constructor-grid runs recorded 6,285 SciPy `RuntimeWarning` occurrences
  from PCHIP slope arithmetic (overflow in divide/add); successful outputs
  remained finite, nonnegative, and within the moment residuals above. These
  warnings are retained in the assessment rather than suppressed. PCHIP
  activation does not add automatic grid refinement or a CENTER fallback:
  insufficient grids can raise `PchipCompensationError`, so resolution remains
  an operational limitation.
- Focused verification:
  `.\.venv\Scripts\python.exe -m pytest tests\test_distribution_compensation.py -q`
  reports **28 passed**, including a direct equality check against the
  historical CENTER compensation calculation. No kinetic simulations were
  run. Reproduce the offline assessment with
  `.\.venv\Scripts\python.exe scripts\f3_pchip_maxwellian_activation_assessment.py`.
  Results are retained under
  `Results/f3_pchip_maxwellian_activation_assessment/`; the earlier uniform
  fixed-domain run is retained separately as
  `Results/f3_pchip_maxwellian_uniform_grid_stress/`.

### Task H PCHIP integration and performance audit

- H1 forwards the selected integration method to H/H2 internal distribution
  density and generation moments, final H/H2 physical moment compilation,
  source density, half-space boundary diagnostics, and the H/H2 moment-cache
  calculations. Collision-weighted RHS, collision-frequency, transfer and
  wall-loss reductions remain direct CENTER sums. Atomic boundary normalization
  remains CENTER-only. The default is still CENTER.
- Focused verification command:
  `..\\.venv\\Scripts\\python.exe -m pytest tests\\numerics\\test_distribution_integration.py tests\\numerics\\test_velocity_moments.py tests\\test_distribution_compensation.py tests\\numerics\\test_mesh_remapping.py -q`
  reports **68 passed**. This includes independent analytical velocity-moment
  tests, existing CENTER behavior, PCHIP integration/compensation tests, and a
  new check that nonnegative moment-bound calls reuse cached grid data. No full
  kinetic simulations were run, so coupled-solver convergence with internal
  PCHIP moments was not evaluated.
- The focused audit runner is
  [`h_pchip_performance_audit.py`](../../scripts/h_pchip_performance_audit.py).
  Its same synthetic workloads were run before and after the cache change; CSVs
  and arrays are retained in the ignored directories
  `Results/h_pchip_performance_audit_before/` and
  `Results/h_pchip_performance_audit_after/`. The only numerical optimization
  was to share cached `PCHIPGridData` with the nonnegative second-moment bound
  calculation. Its warm call fell from repeated grid construction to about
  0.007–0.023 ms (nvr 16–128); first-call setup remained about 0.24–2.55 ms.
- For grouped PCHIP moments, before/after medians (ms, nvr 16/32/64/128) were
  `2.02/2.87/9.46/47.03` and `2.89/1.97/8.83/45.02`, respectively. Timing
  variability dominates small differences; no broad integration speedup is
  claimed. PCHIP compensation retained 4 iterations and 21 reconstructions at
  all audited resolutions; runtime changes were mixed (40.4/53.8/187 ms after,
  versus 35.6/74.5/142 ms before). Two-plane PCHIP Maxwellian timing was
  41.9/47.4/155 ms after versus 60.7/63.9/222 ms before; CENTER remained
  approximately 0.7–2.4 ms. PCHIP remapping was 56.9/289.9/2814 ms after
  versus 68.4/233.1/2969 ms before (nvr 16/32/64). These components include
  compensation and, for remapping, raw projection; timing variation is not
  attributed to the small cache change.
- Post-change remapped distributions are bit-identical to baseline for all six
  center/PCHIP cases (maximum absolute and relative difference zero). The
  corrected remapping momentum residual uses a characteristic scale and is
  about `3.6e-18` to `1.75e-18` after, rather than a misleading relative error
  normalized by near-zero net axial flux. Density and energy residuals are
  unchanged. The output arrays in the after directory are reproduced, not
  frozen references.
- Remaining limitations: full PCHIP coupled-solver execution was intentionally
  not run; performance measurements are synthetic and noisy; no general
  optimization was attempted. Existing coarse-grid compensation limitations
  recorded under F2D/G remain unchanged.

### Task I1 C-Mod full PCHIP kinetic verification (blocked at remap compensation)

- Used the saved C-Mod production profiles and AMJUEL ionization / Janev
  recombination setup. The comparison settings were H `mesh_size=40`, H2
  `mesh_size=32`, H grid factor `0.15`, H2 grid factor `0.3`, and truncation
  `1e-5`; both methods used identical settings and all existing collision
  flags. The H grid factor was reduced after the first H=32/H2=32 CENTER run
  stopped at the existing `x mesh spacing is too large` guard. No collision,
  transport, compensation or normalization algorithms were otherwise changed.
- The matching CENTER run completed in `763.46 s` solver time, 5 outer
  iterations, final delta `2.3278e-6`. Saved grid dimensions were H `40 x 80`
  over 551 spatial points and H2 `39 x 78` over 157 spatial points. Both
  distributions were finite and had zero negative samples/negative integrated
  particle content. The normal boundary warnings were the two existing
  remapping extent warnings (`min(Vra)` and `max(Xa)`). Grids, distributions,
  profiles, errors, boundary diagnostics, wall-balance history and audit counts
  are retained under `Results/i1_cmod_full_pchip/center_h40/`.
- The first PCHIP attempt exposed a genuine H1 wiring defect: selected
  integration calls passed `method="pchip"` but not their velocity
  differentials, causing `ValueError: PCHIP integration requires vdiff
  velocity-cell boundaries` at H2 iteration density. Both kinetic classes now
  retain their `VSpace_Differentials` instance and pass it to selected moment
  calls. A focused production-result test was added; the distribution,
  velocity-moment, compensation and remapping focused suite reports **69
  passed**.
- With that wiring defect fixed, PCHIP H2 construction completed its first
  coupled pass (31 H2 shifted-Maxwellian calls) and the run reached the
  production `fH2 -> fH2A` remapping compensation at
  `KN1DPy/interp_fvrvxx.py:653`. On destination H grid `40 x 80`, the PCHIP
  compensation response was singular (`condition=inf`). The saved projected
  input was nonnegative (minimum zero, zero negative samples). The captured
  target inputs were density `6.266972100539706e18`, axial moment
  `2.708693049951547e17`, and half total-second-moment `1.8630360831944307e17`.
  With the solver's required normalization, target mean velocity is
  `0.0029334896141` and target second moment per density is `0.0002738788820`;
  the grid lower-bound components are `0.0000564291966` (axial) and
  `0.0001627320919` (radial), summing to `0.0002191612883`, below the target.
  Thus the implemented global nonnegative-grid bound does not rule out the
  target. Exact replay fails at iteration 3 after 21 PCHIP reconstructions.
  Pre-compensation PCHIP moments and exact captured targets are in
  `pchip_h40_capture/failed_pchip_compensation.npz`.
- The remap uses the historical piecewise-constant raw velocity projection in
  both CENTER and PCHIP modes. PCHIP currently changes moment integration and
  compensation, not source reconstruction or the raw projection. PCHIP-based
  source reconstruction and direct remapping are separate investigations to
  complete before reconsidering compensation.
- Replay diagnostics: the first two finite-difference Jacobians have condition
  numbers about `13.11` and `34.58`, followed by `607.35`; the next energy
  response column is exactly zero. Newton updates grow to approximately
  `(-109.7,-852.9)`, `(-12.56,-1220)`, and `(-7.86,-42067)`. Sampled positive
  support contracts from 627 values to as few as 28, with 51 SciPy slope
  arithmetic overflow warnings. This is a degenerate solver trajectory, not
  proof of target infeasibility under continuous PCHIP reconstruction.
- The unreachable duplicate return was removed, and radial interior/outer
  quadrature evaluations are reused when deriving the reference velocity and
  integrating subsequent moments. Cached versus fresh results matched exactly
  in the captured case. The focused integration, velocity-moment, compensation
  and remapping suite passed: **69 tests**.
- Deferred: atomic PCHIP boundary normalization; positivity safeguards; explicit
  grid-adequacy checks; and performance optimization. Do not resume the coupled
  PCHIP run until the captured compensation singularity is resolved and
  independently verified.
- At H `mesh_size=32` / actual destination grid `32 x 64`, PCHIP remapping
  stopped earlier with a proved nonnegative-grid bound failure: target second
  moment per density `0.0002740037` versus bound sum about `0.00035556`. At H
  `mesh_size=40`, the failure changed to singular response. The nvr=32 failure
  and matching runs remain under `Results/i1_cmod_full_pchip/`.
- Boundary diagnostics were captured before the failure. CENTER requested and
  used center normalization with factor `1.07598863579e19`; its center incoming
  flux was `3.49321953697e21`, while the PCHIP reconstruction of that same
  center-normalized boundary was `3.21962162729e21`. PCHIP requested/effectively
  used PCHIP normalization with factor `1.13424247155e19`; its PCHIP incoming
  flux was `3.49321953697e21` (prescribed `3.49321953697e21`), while center
  integration of the PCHIP-normalized samples gave `3.80136645185e21`.
- The H=40 PCHIP attempt stopped after `333.31 s` with overflow warnings in
  SciPy's PCHIP slope construction; it did not produce final coupled profiles
  or distributions. Runtime is not comparable to the completed CENTER run,
  which completed the coupled solve. CENTER audit counted 420,672 center
  compensation calls; PCHIP reconstruction counts at the failed remap were
  unavailable because the nonlinear solver exited by exception. The failure
  outputs, configuration, grids, H2 diagnostics, logs and audit records are
  retained. No MAST-U run was started. I1 full production verification is
  therefore **blocked**, not accepted; do not infer physical-profile or
  convergence equivalence from these incomplete pairs.

### Task G PCHIP remapping activation

- `interp_fvrvxx` now accepts a trailing
  `distribution_integration="center"|"pchip"` option, defaulting to CENTER for
  positional/API compatibility. PCHIP mode calculates source density, axial
  momentum, and total-energy targets with PCHIP, applies the shared
  `compensate_distribution_pchip` solver on the destination grid, and uses
  PCHIP for the final density check/rescale. CENTER retains its prior moment,
  compensation, and density-rescale branches.
- `kn1d` forwards the selected method at all three production transfers:
  `fH -> fHM`, `fH2 -> fH2A`, and `fSH -> fSHA`. Discrete transport, collision
  operators, internal kinetic moments, raw projection, velocity normalization,
  and spatial interpolation were not changed.
- Focused synthetic remapping tests verify CENTER default/equivalent output
  and PCHIP conservation of density, axial momentum, and total kinetic energy
  against source PCHIP moments on a refined fixed-domain grid. The focused
  command
  `.\.venv\Scripts\python.exe -m pytest tests\numerics\test_mesh_remapping.py tests\numerics\test_num009_density_rescaling.py tests\test_distribution_compensation.py -q`
  reports **73 passed**.
- `scripts/g_pchip_remapping_activation_assessment.py` applies both
  integrations to saved C-Mod/MAST-U CENTER/PCHIP distributions for all three
  transfers, using a representative overlapping spatial location. It saved
  24 cases, source planes, raw projections and remapped distributions under
  `Results/g_pchip_remapping_activation_assessment/`. Sixteen cases completed;
  eight PCHIP cases failed explicitly on the unchanged production grids.
  `H2 -> H` failed in all four saved cases because target second moments are
  below the nonnegative PCHIP grid lower bound. `fSH -> H` failed in all four
  because the nonlinear response was singular; these cases are solver failures,
  not proven unattainable targets. `H -> H2` PCHIP cases completed with
  density residuals at or below `2.7e-16`, momentum residuals at or below
  `2.5e-15`, and energy residuals at or below `2.7e-15`. Their remapped
  distributions retain negative samples from the signed inputs; no clipping or
  fallback was added. CENTER and PCHIP remaps are therefore not yet
  interchangeable on the current production grids, and users selecting PCHIP
  may receive the explicit compensation failure for the H2/H or source paths.
- Run the offline transfer assessment with
  `.\.venv\Scripts\python.exe scripts\g_pchip_remapping_activation_assessment.py`.
  It does not run kinetic simulations and refuses to overwrite an existing
  output directory. Remap runtime, target residuals, minimum samples, negative
  counts, shape change, errors, arrays, and metadata are retained in the output.
