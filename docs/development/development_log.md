# KN1DPy Development Log

This log records significant development decisions and checkpoints. New entries are appended chronologically; prior entries are not rewritten to erase history.

## 2026-12-09: Numerical Verification Baseline and A1 Checkpoint

### Repository recovery

- Recovered the `velocity-moments` development branch at base commit `bb22c87`.
- At the start of this checkpoint, Git reported five previously developed, untracked numerical modules: `tests/test_maxwellian_moments.py`, `tests/test_production_velocity_grid.py`, `tests/test_velocity_cutoff_convergence.py`, `tests/test_velocity_space_quadrature.py`, and `tests/test_velocity_temperature_sensitivity.py`. They remain untracked and were not evaluated against the new systematic specification during this checkpoint.
- The full regression run was blocked in the active `.venv`: `test_regression.py` requested the `snaptolshot` fixture, which was unavailable. The project Pixi test metadata declares `snaptol`; this checkpoint did not install or change dependencies. See ENV-001 in [`technical_debt.md`](technical_debt.md).

### Development decisions

- Redesign numerical verification systematically rather than extend the previous numerical tests incrementally.
- Long-term objectives are improved numerical robustness and future extension beyond hydrogenic species to helium and argon.
- Complete numerical verification before developing new atomic or molecular reaction physics. Atomic cross-section and molecular reaction-data accuracy remain outside the current verification scope.
- Complete the production numerical architecture audit before implementing package tests. The audit identified coupling between physics setup and numerical transport, solver loops without outer iteration caps, species-specific moment calculations, and other items recorded in [`technical_debt.md`](technical_debt.md).
- Complete A1 velocity-space geometry before starting A2 velocity-grid generation.
- Defer production-code corrections until verification requirements and development priorities are formally established. A1 tests preserve justified failures rather than weakening them to match current behavior.

### A1 result

- Added `tests/numerics/test_velocity_geometry.py` for uniform/nonuniform geometry, origin boundary, cylindrical cell and domain volumes, axial symmetry, independent `vmag_squared`, zero-axial-center geometry, malformed inputs, and characterization of inputs unsupported by the current implementation.
- Focused run with the existing repository `.venv` interpreter: **13 passed, 12 failed, 8 warnings in 0.60 seconds**. The passing cases verified the valid-grid geometry requirements, squared velocity magnitude, zero axial velocity as valid geometry, and unsupported-input characterization.
- Failures record missing malformed-grid and dimensionality validation: the implementation accepts duplicate, nonmonotone, nonpositive, and nonfinite centers, while empty or undersized inputs can leak `IndexError`. The proposed `ValueError` contract is not currently documented and requires formal adoption. One-sided axial grids are mathematically constructible but unsupported by the class’s positive/negative index assumptions. Zero axial velocity is valid for geometry but rejected by downstream transport solvers.
- Outstanding validation issue: NUM-001. No production code was changed.

### Checkpoint state

- **Branch:** `velocity-moments`.
- **Base/current commit at checkpoint:** `bb22c87`; no commit was created.
- **Test status:** A1 module run as recorded above. The existing regression suite remains blocked by the missing `snaptolshot` fixture in the active environment. Previous untracked numerical modules have not yet been assessed against the new specification.
- **Outstanding blockers:** A1 input-validation contract needs adoption; NUM-001 remains open. The active regression environment blocker is ENV-001. Broader numerical and architectural issues are listed in [`technical_debt.md`](technical_debt.md).
- **Next action at A1 checkpoint:** A2 velocity grid generation verification.

## 2026-12-09: A2 Velocity Grid Generation Checkpoint

### Verification decision

- Prioritize a compact set of scientifically meaningful numerical tests over exhaustive checks of implementation details. Use detailed debugging and characterization when a correctness result or observed failure justifies it.
- Keep fundamental numerical requirements distinct from implementation choices. Do not duplicate A1 geometry checks; test generated-grid properties needed to establish A2 correctness.

### A2 result

- Added `tests/numerics/test_velocity_grid_generation.py`, exercising the actual `KineticMesh.create_vr_vx_mesh` method using small synthetic temperature profiles.
- Analytical uniform (`nv=4`, `Ti=[2,2.2]`) and nonuniform (`nv=2`, `Ti=[1,4]`) reference grids passed. Generated radial centers are finite, positive, ordered; axial centers are finite, ordered, and mirrored. Energy-bin insertion and `v0=sqrt(E0/Tnorm)` passed for the selected analytical case.
- Focused run with the existing `.venv` interpreter: **3 passed, 1 failed in 0.42 seconds**. The temperature-normalization test expected the documented mean of the original ion temperature profile (`2.5`) with `E0=[1.5,2.5]`; production returned `2.25` because positive energy-bin values are included in the mean. Recorded as NUM-015. This confirms implementation behavior and a discrepancy with the method documentation; intended scientific semantics remain to be decided.
- No production changes were made. A2 remains partially verified and open. A3 has not started.

### Checkpoint state

- **Branch:** `velocity-moments`, base/current commit `bb22c87`; no files staged or committed.
- **A2 test status:** 3 passed, 1 failed, 0 warnings; failure tracked under NUM-015.
- **Outstanding blockers:** NUM-001, NUM-007, and NUM-015 remain open; the regression environment blocker ENV-001 remains. The five earlier untracked numerical test modules have not been evaluated against the new systematic specification.
- **Next action:** Resolve the A2 temperature-normalization contract and its verification before closing A2. Do not proceed to A3.

## 2026-12-09: Combined A3-A5 Velocity-Moment Verification

### Scope decision

- Combine A3 numerical quadrature, A4 distribution functions and moments, and A5 normalization/dimensional consistency into one compact scientific verification activity because their analytical Maxwellian cases share the same finite-domain velocity integrals.
- Keep the cases focused on stationary/drifting Maxwellians, supported H/D mass factors, equivalent physical distributions under different reference temperatures, and one fixed-domain refinement sequence. Defer exhaustive branch and malformed-input characterization.
- Schedule A6 spatial grid generation together with Package B interpolation/remapping in the next phase. Neither A6 nor B was started here.

### Verification result

- Added `tests/numerics/test_velocity_moments.py`. The tests construct physical Maxwellians independently, transform them to normalized coordinates, and invoke production `KineticH2._compute_iteration_results` with a minimal synthetic solver state and zero rate table.
- The analytical reference integrates the Gaussian exactly over the finite cylindrical domain, including truncation. It supplies density, flux, mean velocity, central thermal temperature, and pressure. Refinement keeps the physical domain fixed.
- Focused run with the existing `.venv` interpreter: **4 passed in 0.04 seconds**. Stationary and drifting moments, H2/D2 mass-factor scaling, normalization invariance, and density/flux/temperature error reduction passed.
- The tested path is the molecular result-moment calculation (`mass=2*mu*H_MASS`). Atomic H `_compile_results`, full solver-constructor normalization, and collision-operator moment effects were not tested: those paths are embedded in physics-coupled solver setup. This limitation is cross-referenced under ARCH-002/ARCH-003 rather than given a duplicate issue. NUM-015 remains open; this activity does not determine whether energy bins should affect `Tnorm`.
- No production changes were made. A1/A2 tests and previous untracked numerical modules were not modified or evaluated.

### Checkpoint state

- **Branch:** `velocity-moments`, base/current commit `bb22c87`; no files staged or committed.
- **Test status:** Only `tests/numerics/test_velocity_moments.py` was run: 4 passed in 0.04 seconds.
- **Outstanding blockers:** NUM-001, NUM-007, NUM-015 and ENV-001 remain open; ARCH-002/ARCH-003 document blocked independent atomic/constructor paths. Previous five untracked numerical modules remain unevaluated under the systematic specification.
- **Next action:** Plan the combined A6 spatial-grid and Package B interpolation/remapping verification. Do not begin either until analytical references and requirements are established.

## 2026-12-09: Combined A6 and Package B Remapping Checkpoint

### Verification result

- Added `tests/numerics/test_mesh_remapping.py` with four cases: linear spatial interpolation; identity remapping; coarse-to-fine drifting-Maxwellian remapping; and remapping across equivalent physical domains with different `Tnorm` values.
- The tests exercise production `utils.interp_1d`, `interp_fvrvxx`, its moment-correction path, `VSpace_Differentials`, and `KineticH2._compute_iteration_results` for physical-moment assessment. Finite-domain Gaussian references and the A3-A5 physical Maxwellian method are reused. Exact density conservation is distinguished from finite-resolution distribution/moment error.
- Focused run with the existing `.venv` interpreter: **2 passed, 2 failed, 4 warnings in 0.32 seconds**. Linear interpolation passed. Coarse-to-fine remapping preserved density to roundoff, remained nonnegative, improved the piecewise-constant coarse reconstruction's distribution error, and met the cutoff-derived moment error budget. Identity and changed-normalization remaps produced NaNs in the default correction path, with divide-by-zero/invalid warnings from `compensate_distribution`; recorded as NUM-016.
- NUM-008 and NUM-009 remain suspected, not confirmed. The failures occur during correction; intermediate overlap weights were not investigated. Full `KineticMesh.__init__` spatial grid generation remains blocked because it computes extent and spacing from physical rates (ARCH-004); only the independent linear spatial interpolation path was tested.
- No production changes were made. A6 and B are partially verified; Package C and atomic physics work have not started.

### Checkpoint state

- **Branch:** `velocity-moments`, base/current commit `bb22c87`; no files staged or committed.
- **Test status:** Only `tests/numerics/test_mesh_remapping.py` was run: 2 passed, 2 failed, 4 warnings in 0.32 seconds.
- **Outstanding blockers:** NUM-001, NUM-007, NUM-015, NUM-016, ENV-001, ARCH-002 through ARCH-004, and suspected remapping issues NUM-008/NUM-009 remain open. Prior numerical modules remain unevaluated under the systematic requirements.
- **Next action:** Investigate NUM-016's correction-path nonfinite behavior and decide whether `KineticMesh` needs a rate-independent spatial-grid interface before extending A6/B coverage. Do not proceed to Package C.

## 2026-12-09: Package C Kinetic Transport Checkpoint

### Verification result

- Added `tests/numerics/test_kinetic_transport.py` with four cases covering collisionless propagation, pure absorption, constant source and combined source/loss, and spatial refinement.
- The tests invoke the actual `KineticH` and `KineticH2` coefficient builders and zero-generation directional sweeps using small synthetic solver states with collision/rate evaluation disabled. H₂'s generation accumulator and dependent moment refresh are stubbed; its production coefficient construction and directional transport loops remain under test.
- Positive-velocity inflow is prescribed at the left endpoint; negative-velocity inflow is zero at the right endpoint, matching the solver interface. The pure-absorption test confirms the trapezoidal attenuation factor `(1-eta/2)/(1+eta/2)` and verifies that the production mesh-spacing safeguard rejects a representative `eta>2` case. Constant source agrees with its exact linear solution; combined source/loss agrees with the exact discrete recurrence, and continuum solution errors decrease for 8, 16, and 32 spatial intervals.
- Focused run with the existing `.venv` interpreter: **4 passed in 0.08 seconds**.
- A no-collision H₂ harness attempt with `fH2_iterate=False` did not terminate because the outer loop lacks an exit branch when iteration is disabled. The run was stopped; this directly supports existing NUM-003. The final H₂ harness activates its convergence guard and stubs generation accumulation to avoid exercising that unrelated loop.
- No production changes were made. Full collision-generation operators, rate-dependent setup, and integrated physical solver behavior remain unverified under Package C.

### Checkpoint state

- **Branch:** `velocity-moments`, base/current commit `bb22c87`; no files staged or committed.
- **Test status:** Only `tests/numerics/test_kinetic_transport.py` was run: 4 passed in 0.08 seconds.
- **Outstanding blockers:** NUM-002 through NUM-004 remain open; NUM-003 now records the no-iteration H₂ hang. NUM-001, NUM-007, NUM-015, NUM-016, ENV-001, ARCH-002 through ARCH-004, and suspected NUM-008/009 remain open. Collision-generation and integrated solver requirements are not verified.
- **Next action:** Package C's zero-generation transport verification is complete with blocked collision-generation requirements. Do not proceed to Package D or atomic physics in this task.

## 2026-12-09: Package D Solver-Convergence Assessment

### Assessment result

- Reviewed the H and H₂ collision-generation loops, species outer seed iterations, coupled `kn1d` iteration, density-change criteria, generation caps, and diagnostic exposure.
- The generation loops check `max_gen` and raise when another generation remains significant. This does not bound the H/H₂ outer seed loops or the coupled H/H₂ loop. H₂'s outer loop only checks convergence when `fH2_iterate` is true; a no-iteration path can therefore remain unbounded (NUM-003). The coupled loop updates `SI` and only exits on a density-change criterion (NUM-004).
- Convergence checks use normalized density changes; no solver-independent governing-equation residual is returned for comparison. Numerical diagnostics are coupled to `compute_errors` and `debrief` flags (NUM-005/NUM-006/NUM-012).
- No `tests/numerics/test_solver_convergence.py` was created and no Package D test was run. A meaningful test would require either physical collision/rate setup or substantial stubbing of collision generations and solver state, which would bypass the convergence mechanism under assessment. No potentially unbounded pytest process was launched during this assessment.
- No production changes were made. NUM-002 through NUM-006 and ARCH-002 were cross-referenced/updated; no duplicate debt item was added.

### Checkpoint state

- **Branch:** `velocity-moments`, base/current commit `bb22c87`; no files staged or committed.
- **Test status:** No Package D test module created or run; no test result is claimed.
- **Outstanding blockers:** NUM-002, NUM-003, NUM-004, NUM-005, NUM-006 and ARCH-002 prevent meaningful independent solver-control verification. A6/B remain closed as activities with documented deficiencies; NUM-016 remains open.
- **Next action:** Establish a rate-independent iteration-operator interface, expose independent residuals, and add explicit outer/coupled iteration caps with defined nonconvergence outcomes before creating bounded Package D verification. Do not proceed to Package E or atomic physics.

## 2026-12-09: Package E Global Particle-Balance Check

### Verification result

- Reused the Package C synthetic transport harness for one integrated conservation requirement; no separate solver or transport recurrence was implemented.
- The new `tests/numerics/test_particle_balance.py` runs actual H/H₂ zero-generation transport and independently compares the boundary flux difference with the spatially trapezoidal integral of prescribed source minus calculated loss. This matches the endpoint-averaged transport stencil's discrete spatial integration.
- The single focused test passed: **1 passed in 0.06 seconds**. Execution was bounded by a 30-second external subprocess timeout.
- This result verifies only the synthetic constant source/loss balance. It does not verify production balance diagnostics, collision-generation conservation, or a full coupled physical case. No new technical-debt issue was identified.
- No production changes were made. Atomic physics and Package E expansion remain out of scope.

### Checkpoint state

- **Branch:** `velocity-moments`, base/current commit `bb22c87`; no files staged or committed.
- **Test status:** Only `tests/numerics/test_particle_balance.py` was run: 1 passed in 0.06 seconds with the external timeout configured to 30 seconds.
- **Outstanding blockers:** Package D remains blocked by NUM-002 through NUM-006 and ARCH-002. Package E is partially verified only for synthetic global particle balance. NUM-016 remains open; other prior deficiencies are unchanged.
- **Next action:** Consolidate the numerical verification suite and determine priorities for blocked solver-control and remapping work. Do not start atomic physics in this checkpoint.

## 2026-12-10: A03.1 and A03.2 Atomic Verification Checkpoint

### Work completed

- Completed A03.1 repository, configuration, collision-call-site, and numerical-deficiency audits.
- Added four atomic test modules:
  - `tests/test_atomic_reaction_coefficients.py`: legacy Janev, COLLRAD, Johnson-Hinnov, and ADAS coefficient behavior.
  - `tests/test_atomic_configuration.py`: ion/recombination/CX configuration dispatch and effective defaults.
  - `tests/test_atomic_ionization_recombination_operators.py`: isolated production ionization and recombination operator verification.
  - `tests/test_atomic_cx_baseline.py`: simple/full CX conservation, unit, density, isotope, and representative baseline behavior.
- The four modules contain 55 passing targeted tests.
- Restored ENV-001 by installing the already declared `snaptol==0.0.5` dependency in `.venv`; `snaptolshot` is now registered.

### Verified baseline

- Complete suite: **169 passed, 15 failed, 0 errors**.
- The 15 failures match the previously recorded numerical baseline:
  - NUM-016: two remapping failures.
  - NUM-001: eleven proposed grid-validation failures and two dimensionality failures.
  - NUM-015: energy-bin temperature-normalization failure.
- The remaining full-suite numerical failures are not new A03 regressions.

### CX clarification

- Simple-CX normalized sink/source integral for the synthetic `ni=2e18`, `nH=1e18`, `Kcx=5e-14`, `vth=100` case is `1e21` before physical conversion.
- Multiplying by `vth=100` gives the physical volumetric rate `1e23 m^-3 s^-1`.
- Full-CX baseline values remain separate normalized/physical operator quantities and do not imply equivalence with the simple mode.
- `RxHCX` uses `Rx_coef = mu*m_H*vth` and is physical momentum transfer per volume per length, with units \(\mathrm{N\,m^{-2}}\).
- `EHCX` uses `E_coef = 0.5*mu*m_H*vth**2` and is physical volumetric energy transfer, with units \(\mathrm{W\,m^{-3}}\).
- The synthetic baselines use prescribed coefficients. They are not values obtained from the actual Janev reaction functions.

### Scientific limitations

- JH and ADAS tests characterize bundled data; published independent reference values were not available for every coefficient.
- The Maxwellian-CX 9x9 fit is characterized against bundled behavior, not independently validated against its original Janev reference.
- The implementation H/D conventions are verified, but the original collision-data convention for projectile versus center-of-mass energy remains subject to source-reference verification.

### Recorded implementation concerns

- `KineticMesh` uses Janev for its initial atomic estimate and also falls back to Janev for `"adas"` in the refined estimate, while the kinetic solver uses ADAS SCD/ACD. This is tracked as NUM-017.
- `_init_sig_cx` is called unconditionally during atomic solver initialization, including when CX is disabled or simple CX is selected. This is tracked as NUM-018.

### Next implementation scope

- Preserve existing operators and default configurations.
- Introduce AMJUEL ionization, then AMJUEL recombination, then HYDHEL CX.
- Retain both CX modes.
- Do not perform a scientific comparison of simple and full CX.
- Address numerical deficiencies separately only where justified.
- Defer helium, general species dependence and Z to A04.

## 2026-12-14: A03.4a.2–3 AMJUEL H.4 Hydrogen Ionization

- Added a reusable NumPy AMJUEL H.4 evaluator, separate reaction data/metadata, and a hydrogen ionization wrapper for Reiter (January 13, 2020), H.4 reaction 2.1.5 (Sawada–Fujimoto), transcribed from PDF p. 167 / printed p. 135.
- The fit uses natural logarithms, density scaled by \(10^{14}\,\mathrm{m^{-3}}\), coefficient order `[temperature_power, density_power]`, and converts \(\mathrm{cm^3\,s^{-1}}\) to \(\mathrm{m^3\,s^{-1}}\). Temperatures are accepted only in the documented 0.1–20,000 eV range; density outside \(10^{14}\)–\(10^{22}\,\mathrm{m^{-3}}\) uses the source's corona/LTE boundary fit. Zero density therefore uses the corona limit without taking `log(0)`.
- Added source-coefficient checks, asymmetric synthetic-polynomial tests, independent direct double-sum references over the full documented temperature range, scalar/array/broadcasting, density limits, and invalid-input coverage.
- Independently parsed PDF page 167's three coefficient blocks and verified all 81 values and their `[temperature_power, density_power]` ordering exactly against the implementation data.
- Verification with `.venv`: new AMJUEL tests plus the four existing atomic modules **78 passed**; complete suite **192 passed, 15 failed, 21 warnings**. The 15 failures match the established baseline exactly (NUM-016: 2 remapping, NUM-001: 12 geometry/shape validation, NUM-015: 1 temperature-normalization); no regression-environment errors or new failures.
- No ADAS, Johnson–Hinnov, or Lyman-opaque variant was substituted. AMJUEL data was not copied outside the workspace or pushed; redistribution remains unresolved.

## 2026-12-14: A03.4a Scientific Comparison and Runtime Audit

- Confirmed the source PDF is only referenced as scientific provenance: the 9×9 coefficient array and fixed reaction metadata are constructed once at module import. The evaluator performs vectorized NumPy evaluation without file access, PDF parsing, added dependencies, or extra caching. The tests and verification script require no AMJUEL PDF.
- Added `scripts/verify_amjuel_h4.py`, a standalone module using existing project rate functions, NumPy, and Matplotlib. It evaluates AMJUEL, ADAS SCD, Johnson–Hinnov, COLLRAD, and Janev at \(n_e=10^{19}\,\mathrm{m^{-3}}\), with 1–4000 eV temperature coverage; it also checks the direct 81-term reference and AMJUEL density limits. No script is collected by pytest.
- The generated scientific outputs are retained locally under ignored `Results/amjuel_h4_verification/`: four PNG/PDF figure pairs, four CSV datasets, and `scientific_summary.md`. Model differences are distinct database/model results (up to 75.78% in this comparison); they are not evaluator error. Johnson–Hinnov is clipped above its 810.981 eV knot ceiling. The maximum production-versus-direct-sum numerical difference is \(3.317\times10^{-9}\%\).
- Restored Matplotlib 3.11.2 into `.venv`; it was already declared in `pyproject.toml`. No dependency manifest changed. Focused evaluator and atomic verification remains 78 passing tests (23 AMJUEL plus 55 existing atomic tests); the complete-suite baseline remains 192 passes and the same 15 known numerical failures, with no regression environment errors.
- Evaluator checkpoint is ready for its separate commit before solver integration. The AMJUEL recombination choice for a future `ion_rate="amjuel"` solver setting still requires explicit approval because the existing configuration couples ionization and recombination selection.

## 2026-12-14: A03.4a.4–5 AMJUEL Solver Integration

- After standalone checkpoint `191bcf1e3f5003dfddf39b2270e42ba2e214dd43`, the user approved Janev radiative recombination when `ion_rate="amjuel"` is selected. This keeps recombination explicit while AMJUEL recombination remains unimplemented; existing `adas`, `jh`, `collrad`, and `janev` dispatch is unchanged.
- Added `"amjuel"` to the `kinetic_h` configuration option and top-level rate validation. `KineticH._init_sigv` now passes electron density and temperature to AMJUEL for ionization, then continues through the existing `ne * coefficient / vth` ionization operator. Recombination uses Janev as approved.
- Tests verify configuration propagation, model dispatch, exact electron-density/temperature propagation, normalized ionization coefficient and density factors, selected Janev recombination, and legacy dispatches.
- No collision operator, spatial mesh generation, or mesh rate estimator was changed. The mesh estimator continues its existing Janev behavior pending a later spatial-mesh task.
- Verification with `.venv`: **80 atomic/evaluator tests passed**; full suite **194 passed, 15 failed**. The 15 failures are the same baseline numerical failures (NUM-016: 2 remapping, NUM-001: 12 geometry/shape validation, NUM-015: 1 normalization); no new failures or regression environment errors.
- Solver integration was committed separately as `2cb508e`; it was not pushed.

## 2026-12-14: A03.4a.5 AMJUEL Spatial Mesh Integration

- Added AMJUEL H.4 ionization to both atomic-hydrogen mesh rate estimates: the initial estimate receives the input density and electron-temperature profiles, and the refined estimate receives their interpolated local profiles. Existing non-AMJUEL dispatch is unchanged, including the ADAS refined-estimator Janev fallback; NUM-017 is not corrected here.
- Added a targeted test that verifies AMJUEL is selected for both estimates and receives the expected coarse and refined profiles. README configuration guidance now describes the mesh behavior.
- Verification with `.venv`: **81 atomic/evaluator tests passed**; full suite **195 passed, 15 failed, 21 warnings**. The failures match the established baseline (NUM-016: 2 remapping, NUM-001: 12 geometry/shape validation, NUM-015: 1 normalization); no new failures or regression-environment errors. Regression snapshot/reference files were not modified.
- Solver integration is committed separately as `2cb508e`; the mesh implementation, tests, and documentation are scoped to this checkpoint. AMJUEL recombination and charge exchange are not implemented.
- Documentation review records the reaction provenance, fit equation conventions, units, validity and dispatch behavior. NUM-017 is sequenced after integrated ionization verification; NUM-016 before extensive integrated comparisons; NUM-015 before HYDHEL charge-exchange integration.

## 2026-12-14: NUM-017 ADAS Mesh Consistency

- Confirmed both atomic mesh estimates previously used Janev while the kinetic ionization operator used ADAS SCD. The targeted regression test failed before the production change with Janev selected at both estimates.
- Added the minimal ADAS dispatch in the initial and refined atomic mesh rate estimates. Each now uses ADAS SCD with its local electron density (m^-3) and temperature (eV); the solver and mesh-generation algorithm are unchanged. Other model dispatch paths are preserved.
- The targeted test verifies ADAS selection and exact propagation of input and interpolated profiles. Atomic/evaluator tests: **81 passed**. Complete suite: **195 passed, 15 failed, 21 warnings**; the failures are the established baseline only (NUM-016: 2 remapping, NUM-001: 12 geometry/shape validation, NUM-015: 1 normalization). Regression references were not changed.
- Compared the MAST-U case using identical input profiles, ADAS solver coefficients, and collision configuration. Baseline Janev-mesh and corrected ADAS-mesh runs both converged in 4 coupled iterations. Corrected mesh generation changed the atomic mesh from 217 nodes over 0–0.742645 m to 206 nodes over 0–0.714222 m; the molecular mesh remained 147 nodes over 0–0.615179 m. Peak-scaled maximum differences on the common domain were 3.6731% for atomic neutral density, 3.8503% for atomic ionization source, 0.68699% for atomic neutral flux, 0.1423% for molecular neutral density, and 0.146% for molecular neutral flux. These are mesh/discretization and coupling responses to consistent coefficient selection, not a change to the kinetic ionization model or an independent accuracy estimate.
- Both runs emitted the pre-existing `interp_fvrvxx.py` boundary warnings at `max(Xa)` and `min(Vra)`. No new nonfinite outputs or convergence failures were observed.
- Added the reproducible staged comparison utility at `scripts/compare_num017_adas_mesh.py`. PNG/PDF figures, CSV data, logs, metadata, raw outputs, and the scientific summary are retained under ignored `Results/num017_adas_mesh_comparison/`.
- NUM-017 is resolved by the approved correction, committed as `502bd93d02e46e2458d66c289430407e6e83d304`. NUM-015 and NUM-016 are unchanged.

## 2026-12-14: A03.4b.1–3 AMJUEL H.4 Hydrogen Recombination

- Verified the local AMJUEL PDF title page identifies D. Reiter's January 13, 2020 version. PDF p. 173 / printed p. 141 identifies unsuffixed H.4 reaction 2.1.8, H+ + e -> H(1s), as effective hydrogenic recombination including radiative and three-body contributions. It cites Sawada and Fujimoto, J. Appl. Phys. 78(5) (1995), p. 2913 ([7]); it is distinct from the Lyman-opaque and radiative-only variants.
- Independently extracted the table's three E-index blocks and verified all 81 values in T-index-row/E-index-column order against the stored 9×9 matrix. The source gives 0.1–20,000 eV and 1e8–1e16 cm^-3 fit limits (1e14–1e22 m^-3), a maximum relative fit error of 9.31%, and a mean relative fit error of 0.745%.
- Added separate reaction data/metadata and a standalone recombination wrapper around the existing H.4 evaluator. The rate uses natural logarithms, density scaled by 1e14 m^-3, coefficient order `[temperature_power, density_power]`, and returns m^3/s. The source-defined low-density extension uses the corona boundary; the existing evaluator clips above the fit interval to its upper density boundary. Out-of-fit temperatures and invalid/nonfinite inputs are rejected. No PDF access or new dependency is required at runtime.
- The standalone evaluator is not connected to solver configuration or recombination dispatch. Existing operator and collision code are unchanged.
- Added independent direct-sum, coefficient, unit-conversion, scalar/array/broadcasting, density-boundary, temperature-limit, and invalid-input tests. The NUM-017 configuration test was strengthened from a fallback-presence assertion to verifying ADAS calls and profile propagation at both estimates; it replaced, rather than removed, that test case. AMJUEL and atomic tests: **104 passed** (81 established plus 23 new recombination cases).
- Complete suite: **218 passed, 15 failed, 21 warnings**. The 15 failures match the established baseline: NUM-016 (2), NUM-001 (12), and NUM-015 (1). No regression references changed and no new failures were observed.
- Added `scripts/verify_amjuel_h4_recombination.py`; it uses local AMJUEL coefficients and existing model APIs, not the AMJUEL PDF. At n_e=1e19 m^-3 over 1–4000 eV, the maximum production-versus-direct-sum numerical difference is 3.867e-9%. Relative differences from AMJUEL reached 7.39% for ADAS ACD, 83.57% for Janev, and 836.8% for Johnson–Hinnov; model differences are not evaluator error. Johnson–Hinnov data clips above 810.981 eV in the plotted range.
- PNG/PDF figures, CSV datasets, and a scientific summary are retained under ignored `Results/amjuel_h4_recombination_verification/`. The comparison follows the returned-value convention used by the kinetic solver, but the existing JH method docstring labels its output m^-6 s^-1 while the solver uses it as a rate coefficient in a density-product source. This unit-description discrepancy remains an open scientific question.
- NUM-015, NUM-016, regression references, solver configuration, and collision operators were not modified. The source PDF was not committed.

## 2026-12-14: A03.4b.4 AMJUEL Recombination Solver Integration

- Added optional `kinetic_h.recomb_rate` selection for Janev, ADAS, Johnson–Hinnov, or AMJUEL. When omitted, the legacy mapping remains unchanged: JH ionization selects JH recombination, ADAS selects ADAS recombination, and Janev/COLLRAD/AMJUEL ionization selects Janev recombination.
- Added AMJUEL H.4 reaction 2.1.8 dispatch using the local electron density and temperature. The existing normalized recombination coefficient `ne * coefficient / vth`, density factors, and recombination enablement are unchanged. Johnson–Hinnov is initialized when explicitly selected for recombination.
- Added configuration and dispatch tests for all independent models, verified the AMJUEL input profiles and normalized coefficient, and exercised the AMJUEL coefficient through the existing recombination source operator.
- Recorded the Johnson–Hinnov unit-description/solver-usage discrepancy as open issue NUM-019. No Johnson–Hinnov numerical behavior was changed.
- Verification with `.venv`: **113 atomic/AMJUEL tests passed**; the complete suite finished with **227 passed, 15 failed, 21 warnings**. The failures match the established baseline: NUM-016 (2), NUM-001 (12), and NUM-015 (1). No new failures or regression-reference changes were observed.

## 2026-12-14: A03.4b.5 Integrated AMJUEL Recombination Verification

- Committed the approved solver integration as `6f481429181c1de2395a96305d63d6a4e9526698`. The reproducible comparison script remains uncommitted for review.
- Compared Janev and AMJUEL H.4 2.1.8 recombination using the existing MAST-U and colder C-Mod inputs. Both configurations explicitly fixed ionization to AMJUEL H.4 2.1.5; scripts assert that the only configuration difference is `kinetic_h.recomb_rate`. Runtime capture verified the selected recombination option, coefficient, normalization, and physical recombination-source identity.
- The source is D. Reiter's January 13, 2020 AMJUEL H.4 reaction 2.1.8 (PDF p. 173 / printed p. 141), an effective radiative-plus-three-body fit citing Sawada and Fujimoto [7]. Input temperatures were within 0.1–20,000 eV and all solver-mesh densities were within 1e14–1e22 m^-3; no AMJUEL density boundary points were clipped.
- Both models converged with finite outputs: MAST-U completed 4 coupled iterations (final normalized changes 3.72594e-4 Janev, 3.81639e-4 AMJUEL); C-Mod completed 5 (5.27551e-4 Janev, 5.28656e-4 AMJUEL). The maximum dispatch, normalized-rate, and recombination-source identity errors were zero.
- In MAST-U, the peak-scaled recombination-source difference was 30.641%, while differences were 0.10075% in atomic neutral density, 0.27131% in ionization source, 0.40609% in net recombination-minus-ionization source, and 0.24052% in atomic neutral flux. In C-Mod, the recombination-source difference was 56.054%; the corresponding neutral-density, ionization-source, net-source, and atomic-flux differences were 0.0059779%, 0.012272%, 0.044644%, and 0.0060594%. These are model-response comparisons, not accuracy estimates.
- Atomic and molecular meshes were identical within each pair: MAST-U 204 atomic / 147 molecular nodes; C-Mod 59 atomic / 52 molecular nodes. No mesh-generation or collision behavior was changed.
- Runs captured interpolation-bound warnings at `max(Xa)` and `min(Vra)` from `interp_fvrvxx.py`, plus the `SIGMA_EL_HH_HH` momentum-transfer-as-viscosity warning. The generated PNG/PDF figures, five CSV datasets per case, logs, metadata, raw NPZ outputs, and scientific summary are retained under ignored `Results/amjuel_integrated_recombination/`.
- NUM-019, NUM-015, and NUM-016 were not investigated or changed; regression references were not changed.

## 2026-12-15: NUM-016 Distribution Remapping Investigation

- Reproduced the two existing NUM-016 tests with `.venv`: **2 failed, 4 runtime warnings**. No production code, regression references, or solver settings were changed.
- Instrumentation traced the NaNs to `compensate_distribution`: for the failing no-op correction, the limiter ratio array is all signed negative zero. Taking its reciprocal produces `s=-inf`; the subsequent `s*correction` evaluates `-inf*0` and returns NaNs. The identity remap has 288 invalid velocity cells at the first spatial location; the equivalent-normalization remap has 288 invalid cells at each of its three locations. Particle density, flux, mean velocity, pressure, and temperature moments are nonfinite at affected locations.
- An in-memory diagnostic applying only the `s=1` no-limiter guard made both outputs finite and nonnegative. However, the existing low-weight cutoff still changed identity flux/mean velocity by approximately 1.31e-6 and pressure/temperature by 1.88e-6; the normalization case's pressure/temperature changed by approximately 7.84e-6. A separate temporary roundoff no-op diagnostic passed the strict identity and normalization distribution/moment references. These checks do not modify repository production code; the no-op tolerance needs a scale-derived error bound before implementation.
- The MAST-U and C-Mod `max(Xa)` / `min(Vra)` warnings are emitted by the later interpolation-support boundary checks, with the solver's 0.5% threshold. They indicate non-negligible distribution values at boundaries where out-of-support values are zeroed. The recorded simulations converged with finite outputs; the warnings are not the cause of the signed-zero limiter failure, but their independent particle/energy-moment impact remains unquantified.
- **Proposed correction for review:** use scale one when the maximum negative-correction ratio is not positive, and preserve the original distribution when the requested moment adjustment is only floating-point roundoff (or make the cutoff bookkeeping-only). Retain the current limiter for genuine corrections. Verify strict identity and equivalent-normalization references, a real positivity-limited case, finite particle/energy moments, and separately quantify support-truncation warnings before extensive integrated comparisons.
- At this investigation checkpoint, NUM-016 remained open pending approval and implementation. NUM-015, NUM-019, regression references, and the branch were not changed.

## 2026-12-15: NUM-016 Distribution Remapping Correction

- Updated `compensate_distribution` to return the original slice when target/current moment differences are within a scale-aware floating-point accumulation bound. The bound uses `gamma_n = n*eps/(1-n*eps)`, with `n` equal to the velocity-space term count plus four arithmetic operations, scaled by the absolute contribution sum and target/current magnitudes. This treats cancellation near zero mean velocity appropriately without introducing a physical tolerance.
- Added a positivity-scale helper that returns one when the maximum negative-correction ratio is not greater than one, avoids division by zero, and raises explicitly for nonfinite ratios. For genuine corrections, the existing compensation and limiting algorithms remain unchanged.
- **Exact limiter expressions and reasoning:** The original limiter, with `ii = np.nonzero(weighted_dist)`, was `s = min(1 / np.max(-correction[ii] / weighted_dist[ii]), 1)`. Let `r_i = -correction_i / weighted_dist_i` over nonzero weighted entries. Positivity requires `weighted_dist_i + s*correction_i >= 0`, so only positive `r_i` constrain `s`, with `s <= 1/max(r_i)`. The corrected helper returns `1.0` for an empty active set or `max(r_i) <= 1.0`, raises `FloatingPointError` if any active ratio is nonfinite, and otherwise returns `1.0/max(r_i)`. For a positive maximum above one this is the original scale; for a nonpositive maximum the old reciprocal could be negative infinity at signed zero.
- **Exact no-op tolerance expressions:** With `eps = np.finfo(float).eps`, `n = f_slice.size + 4`, and `gamma_n = (n*eps)/(1-n*eps)`, the implementation computes:

  ```text
  vx_scale = abs(vth/nb) * sum(abs(dvr_vol[:,None] * f_slice * (vx*dvx)[None,:]))
  vx_tolerance = gamma_n * max(abs(vx_moment), abs(target_vx), vx_scale)
  energy_scale = abs(vth**2/nb) * sum(abs(dvr_vol[:,None] * f_slice * vmag_squared * dvx[None,:]))
  energy_tolerance = gamma_n * max(abs(energy_moment), abs(target_energy), energy_scale)
  ```

  The input is returned unchanged only when both absolute target/current residuals are within their respective tolerances and the moments and tolerances are finite. `eps` is NumPy's machine precision for Python `float` on this runtime: binary64, `2.220446049250313e-16`. The accumulation count is the number of velocity-space terms (`f_slice.size`) plus four scalar operations used in moment scaling. `gamma_n` is the standard forward-error factor for a finite floating-point accumulation; the absolute-contribution scales bound cancellation sensitivity, and the target/current magnitudes scale the comparison itself.
- **Density and near-zero-flow handling:** `vx_moment` and `energy_moment` are computed per `nb`, the caller's density normalization. The tolerance scales use the same `1/nb` and `1/nb`-equivalent `vth**2/nb` factors. Returning the input slice does not renormalize density: the existing `interp_fvrvxx` density rescaling and `create_shifted_maxwellian` normalization remain in their original call sites. Near zero mean flow, the signed sum can cancel toward zero while the sum of absolute contributions stays finite; that latter scale keeps the tolerance tied to rounding in the actual velocity-space reduction rather than to an arbitrary absolute velocity.
- **Genuine corrections:** Residuals outside either bound follow the existing coefficient construction and correction loop. The weighted-distribution cutoff, correction vectors, `nb` normalization, and density treatment are unchanged. The new limiter gives exactly the previous scale for an active positive constraint (`max(r_i)>1`); all other finite ratios correctly leave the scale at one.
- Added direct coverage for near-zero flow, no-op preservation of density/flux/momentum/pressure/energy, genuine moment corrections, positivity-limited corrections, invalid limiter ratios, and the shifted-Maxwellian caller. Existing identity and equivalent-normalization remap tests pass unchanged; their tolerances were not relaxed.
- Focused compensation/remapping/Maxwellian moment suite: **15 passed**. Complete suite: **234 passed, 13 failed, 17 warnings**. All 13 failures are the remaining established baseline (NUM-001: 12 geometry tests; NUM-015: 1 normalization test); both NUM-016 failures now pass. No regression snapshots were updated.
- Repeated the existing MAST-U and C-Mod comparisons before and after the code change with AMJUEL ionization fixed and Janev/AMJUEL recombination selections unchanged. All four runs per stage converged with finite outputs: MAST-U 4 iterations for both selections; C-Mod 5 for both. The final normalized changes were unchanged (MAST-U 3.72594e-4 Janev / 3.81639e-4 AMJUEL; C-Mod 5.27551e-4 / 5.28656e-4). Input profiles, solver electron density/temperature, meshes, and all raw H, H2, and mesh NPZ arrays were identical before and after.
- Existing interpolation-support warnings at `max(Xa)` and `min(Vra)` remain present, along with the viscosity cross-section warning. They are reported in the comparison outputs and were not suppressed or corrected.
- Human-readable PNG/PDF figures, profile/mesh CSVs, run metadata, logs, raw outputs, and scientific summaries are retained under ignored `Results/num016_remapping_correction/{before,after,comparison}/`. The reproducible analysis is `scripts/compare_num016_remapping_effect.py`.
- NUM-016 was committed as `c2eb6daba9416b83144b1af2bc517d23c4f00891`. NUM-015, NUM-019, and regression references were not changed by the correction.
