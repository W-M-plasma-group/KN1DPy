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
- **Results:** Focused run on 2026-12-09: **3 passed, 1 failed in 0.42 seconds**. Uniform and nonuniform formulas, valid-grid properties, and energy-bin insertion/conversion pass. A2-05 fails when energy bins are present: with `Ti=[1,4]`, `E0=[1.5,2.5]`, production returns `Tnorm=2.25`; the method documentation specifies the mean of `Ti`, `2.5`.
- **Outstanding issues:** NUM-007 remains open for cutoff/truncation quantification. New issue NUM-015 records that positive energy bins currently affect `Tnorm`; whether this is intended is pending formal decision. ARCH-001 continues to constrain species generalization.
- **Completion status:** Partially verified. A2-01 through A2-04 pass the focused analytical cases; A2-05 is blocked by the normalization discrepancy. A2 is not closed; do not begin A3.

### A3: Numerical Quadrature

- **Objectives:** Verify cylindrical velocity quadrature on prescribed finite-domain distributions, independently of collision and reaction rates. A3 was assessed together with A4 and A5 as one moment-recovery activity.
- **Production components:** `VSpace_Differentials` supplies cell measures; [`KineticH2._compute_iteration_results`](../../KN1DPy/kinetic_h2.py#L588) calculates density, flux, mean velocity, pressure, and temperature from the distribution using these measures.
- **Analytical references:** Exact separable integrals of a drifting three-dimensional Maxwellian over a cylinder `0 <= vr <= R`, `vx_left <= vx <= vx_right`, using radial measure `2*pi*vr dvr` and analytic error-function axial integrals. The reference explicitly includes finite-domain truncation.
- **Verification requirements:** Stationary and drifting Maxwellian moment recovery plus fixed-physical-domain refinement. The test holds the physical domain fixed while refining center-sampled quadrature; it does not duplicate A1 cell-geometry checks.
- **Test location:** [`tests/numerics/test_velocity_moments.py`](../../tests/numerics/test_velocity_moments.py), shared with A4 and A5.
- **Results:** Focused run on 2026-12-09: **4 passed in 0.04 seconds**. Production density, flux, mean velocity, pressure, and central temperature matched the finite-domain reference; density, flux, and temperature errors decreased over the tested refinement sequence.
- **Outstanding issues:** The integration and moment formulas remain embedded in species-specific code (ARCH-003). Fixed angular integration NUM-010 is not exercised by these collision-free cases.
- **Completion status:** Completed for the tested `KineticH2` molecular moment path. Atomic H result compilation and full solver constructor normalization remain blocked by physics coupling and are not claimed verified.

### A4: Distribution Functions and Moments

- **Objectives:** Verify stationary and drifting prescribed Maxwellians, including separation of thermal temperature from directed motion.
- **Production components:** [`KineticH2._compute_iteration_results`](../../KN1DPy/kinetic_h2.py#L588). Reference distributions are constructed directly from the physical Maxwellian formula, not with [`create_shifted_maxwellian`](../../KN1DPy/create_shifted_maxwellian.py).
- **Analytical references:** Finite-domain Gaussian integrals provide density, flux, mean velocity, central second moment, pressure, and temperature. Directed drift is excluded from central thermal temperature.
- **Verification requirements:** Recover stationary and drifting quantities and demonstrate velocity-grid refinement against the same finite-domain reference.
- **Test location:** [`tests/numerics/test_velocity_moments.py`](../../tests/numerics/test_velocity_moments.py), combined with A3 and A5.
- **Results:** Focused run on 2026-12-09: **4 passed in 0.04 seconds**. The tested molecular solver result path recovered density, flux, mean velocity, pressure, and central temperature.
- **Outstanding issues:** The test does not exercise atomic H `_compile_results`, `create_shifted_maxwellian`, collision operators, or the full solver constructor. Their rate-coupled paths remain blocked for this isolated activity. See ARCH-002 and ARCH-003; truncation policy remains NUM-007.
- **Completion status:** Completed for the selected collision-free molecular moment path; atomic and collision-operator moment verification remains blocked/not started.

### A5: Normalization and Dimensional Consistency

- **Objectives:** Verify physical moments remain consistent under equivalent normalized representations and supported hydrogen/deuterium mass factors.
- **Production components:** The test invokes [`KineticH2._compute_iteration_results`](../../KN1DPy/kinetic_h2.py#L588), which applies `vth`, `mu`, and the molecular mass factor to moments. Constants are in [`common/constants.py`](../../KN1DPy/common/constants.py#L3).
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
- **Outstanding issues:** MAST-U/C-Mod `max(Xa)` and `min(Vra)` warnings indicate interpolation-support truncation, independent of the corrected limiter. Their independent moment impact remains unquantified. NUM-008 and NUM-009 remain separate hypotheses; NUM-011 and NUM-014 remain open.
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
