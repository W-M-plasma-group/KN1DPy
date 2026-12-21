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

## NUM-015 Energy-Bin Normalization Investigation

- Reproduced `tests/numerics/test_velocity_grid_generation.py::test_energy_bins_do_not_change_ion_temperature_normalization` with `.venv`: **1 failed**. For `Ti=[1,4]` and `E0=[1.5,2.5]`, `create_vr_vx_mesh` returns `Tnorm=2.25`; the test's documented profile mean is `2.5`, an absolute difference of `0.25`. With no E0 bins, the same profile returns `2.5`.
- The mesh method documents `Tnorm` as the average of `Ti`; its `E0` comment says to add velocity bins corresponding to target energies. `kn1d_lite` constructs E0 from component energies/velocities and user-configured additional energy bins. The pre-move helper already concatenated positive E0 values before calculating the mean, so this is historical implementation behavior that conflicts with the documented normalization definition; no scientific rationale for treating energy targets as temperature samples was found.
- Runtime evaluation for atomic hydrogen gave `vth=20761.678 m/s` at the augmented `Tnorm=2.25`, versus `21884.731 m/s` at the profile mean `2.5`. The ratio is `sqrt(0.9)=0.948683`; fixed normalized velocities therefore map to lower physical speeds and 10% lower energies. The requested E0 target velocities remain physically unchanged because `sqrt(E0/Tnorm)*sqrt(2*Q*Tnorm/(mu*H_MASS))` cancels Tnorm. E0 values outside the Ti range can additionally affect the existing minimum/maximum-based mesh grading.
- The atomic operator's normalized ionization/recombination frequencies divide `ne*sigv` by `vth` and multiply by `vth` in the operator/source terms, so that explicit normalization cancels for fixed rate coefficients. In contrast, CX relative energies and cross-section matrices depend on `vth**2` times normalized relative-speed squares; dimensionful flux, pressure, and heat-flux moment prefactors also depend on `vth`, `vth**2`, and `vth**3`. The initial spatial-mesh estimates use the same scale. These are code-path implications; no integrated simulation was run to quantify their combined effect.
- **Proposed minimal correction:** calculate `Tnorm` from the ion-temperature profile, applying the existing temperature cutoff to that profile, before appending E0 values. Keep E0 insertion and existing mesh grading unchanged for this correction; separately document whether E0 should affect min/max grading. Verify Tnorm invariance under E0 changes, profile-only Tmax behavior, exact physical energy of inserted bins, grid validity, normalized CX inputs, and solver convergence.
- No production code, tests, regression references, solver settings, or generated outputs were changed during this investigation. NUM-015 remains open for review; NUM-019 and NUM-001 were not addressed.

## NUM-015 Thermal-Normalization Correction and Verification

- Implemented the approved correction in `KN1DPy/kinetic_mesh.py`. The original expression formed `Ti_aug = concatenate(Ti, E0[E0 > 0])`, applied `Ti_aug = Ti_aug[Ti_aug < Tmax]` when `Tmax > 0`, then set `Tnorm = nanmean(Ti_aug)`. The corrected expression forms `Ti_profile = asarray(Ti)` and `Ti_for_grid = concatenate(Ti_profile, E0[E0 > 0])`; for `Tmax > 0`, it independently applies the same strict `< Tmax` filter to each array, then sets `Tnorm = nanmean(Ti_profile)`. `minTi` and `maxTi` still come from `Ti_for_grid`, so the existing energy-bin insertion and mesh grading are unchanged.
- This separates the physical temperature normalization from requested energy-grid targets: E0 values are velocity locations, not additional ion-temperature samples. In eV, `Tnorm = mean(Ti_profile)` and `vth = sqrt(2 Q Tnorm / (mu m_H))`; each inserted coordinate remains `v0 = sqrt(E0/Tnorm)`, giving `0.5 mu m_H (v0 vth)^2 / Q = E0`. The existing cutoff excludes profile points equal to or above `Tmax`. Whether E0 should also affect the `minTi`/`maxTi` grading remains open and was not changed.
- Kept the original NUM-015 assertion and tolerance unchanged. Added coverage for three E0 sets, the profile cutoff, correct inserted-bin physical energies for H/D, and H/D velocity scaling. The focused run of velocity-grid, production-grid, temperature-sensitivity, ionization/recombination-operator, and both CX baseline tests passed: **32 passed**; the independent velocity-moment module passed **4 tests**. `py_compile` and `git diff --check` also passed.
- Full suite against the established **234 passed / 13 known failures** baseline: **213 passed, 41 failed, 17 warnings**. The original NUM-015 test now passes; all seven added tests pass. The 12 existing NUM-001 malformed-grid failures remain. The other 29 failures are expected regression snapshot mismatches after the physical normalization change: C-Mod (`nH2`, `nHP`, `TH`, `TH2`, `GammaxH2`, `SH`, `SP`, `qxH_total`, `qxH2_total`); DIII-D and MAST-U (`nH2`, `nHP`, `TH`, `TH2`, `GammaxH`, `GammaxH2`, `SH`, `SP`, `qxH_total`, `qxH2_total`). No reference files were updated. The 17 warnings comprise existing divide-by-zero/invalid arithmetic in NUM-001 malformed-grid cases and interpolation-support warnings at `max(Xa)`/`min(Vra)`; no regression-environment error occurred.
- Repeated MAST-U and C-Mod with AMJUEL ionization, each with Janev and AMJUEL recombination, before and after the correction. The standard configs have no configured atomic E0 bins; H2 uses its built-in `[0.003, 0.01, 0.03, 0.1, 0.3, 1, 3] eV` targets. A controlled MAST-U variant added atomic `[20, 100, 500] eV` targets, all within the input Ti range. All 12 solver runs converged in 4 MAST-U or 5 C-Mod iterations and had finite recorded outputs; final normalized changes were below `5.3e-4` for the `1e-3` truncation criterion. Each run retained the existing two interpolation-bound warnings and the momentum-transfer-as-viscosity warning.
- In the standard cases, atomic-H `Tnorm`, velocity coverage and cell counts were unchanged. Molecular-H2 `Tnorm` changed from `21.0884` to `22.0623 eV` in MAST-U (+4.62%) and `18.9753` to `21.4442 eV` in C-Mod (+13.01%); its maximum physical speed rose by 2.28% and 6.31%, respectively, with 13 radial and 26 axial velocity cells unchanged. Across the standard outputs, peak-scaled profile/moment changes were at most 1.26% (MAST-U H2 heat flux) and 1.56% (C-Mod H2 temperature). In the controlled MAST-U atomic-bin case, atomic-H `Tnorm` changed from `166.1015` to `165.4012 eV` (-0.422%), with `vth` decreasing 0.211%. Peak-scaled changes included 1.60% in `nH`, 4.59% in `Sion`, 14.55% in the net atomic source, 3.41% in atomic CX momentum transfer, and 2.31% in atomic CX energy transfer. Atomic spatial-mesh nodes changed from 205 to 206 with unchanged extent; the H2 spatial mesh was unchanged. Per-field profile, flux, source, moment, CX, grid and convergence data are in the comparison summary and CSV files.
- Reproducible script: `scripts/compare_num015_thermal_normalization.py`. Human-readable PNG/PDF figures, CSV data, logs, metadata, raw solver outputs and summary are retained under ignored `Results/num015_thermal_normalization/`; the summary is `Results/num015_thermal_normalization/comparison/scientific_summary.md`. The figures were inspected for readable axes, units, legends and before/after distinctions. Boundary-support warnings remain distinct from the thermal-normalization correction and were not suppressed.
- Proposed commit subject: `Correct thermal normalization with inserted energy bins`.
- Proposed commit body:
  - `Resolve NUM-015 by computing Tnorm from the cutoff-filtered ion-temperature profile rather than mixing in positive E0 velocity targets. Preserve E0 insertion and the existing E0-augmented min/max mesh grading.`
  - `Verify the unchanged original test, E0/count/cutoff invariance, H/D inserted-bin energies and velocity scaling; the focused grid, moment, atomic-rate and CX run passes 32 tests.`
  - `Compare MAST-U and C-Mod before/after with AMJUEL ionization and Janev/AMJUEL recombination, including a controlled [20, 100, 500] eV atomic-bin case. All runs converge with finite outputs; profile, source, flux, CX and physical-grid results are recorded under ignored Results/.`
  - `The full suite is 213 passed, 41 failed, 17 warnings: 12 established NUM-001 failures and 29 changed regression snapshots; no references were updated. Existing interpolation-support warnings remain. Whether E0 should affect min/max grid grading remains open.`
- NUM-015 changes remain uncommitted for review. NUM-001 and NUM-019, collision operators, regression references, branch selection and remote state were not changed.

## NUM-015 Regression-Impact Assessment

- Reproduced the 29 changed regression snapshots by running the exact three `tests/test_regression.py` input cases with the unchanged `tests/input/config.toml` and comparing all 48 `KN1DResults` fields to their existing JSON snapshots. Test tolerance is `rtol=1e-3`, `atol=1e-3`, with element-wise bound `atol + rtol*abs(reference)`. All arrays have matching one-dimensional shapes and float64 runtime/reference representations. The changed arrays are dimensionful profile outputs: C-Mod (9): `GammaxH2`, `SH`, `SP`, `TH`, `TH2`, `nH2`, `nHP`, `qxH2_total`, `qxH_total`; DIII-D and MAST-U (10 each): those fields plus `GammaxH`.
- Quantified every field against its reference, including absolute and relative maxima, out-of-tolerance element counts, and maximum tolerance ratios. Ratios range from 1.11291 (`DIII-D qxH_total`) to 179.771 (`MAST-U GammaxH`); the largest relative maximum is 166.717% for `MAST-U qxH2_total`, at values near zero. The per-case mesh, units, array lengths and all 48 numeric results are in ignored `Results/num015_thermal_normalization/regression_impact/regression_impact_summary.md` and `snapshot_differences.csv`; current result arrays and logs are retained by case.
- Confirmed the source of the legacy behavior directly in the local IDL implementation: [`create_vrvxmesh.pro`](../../IDL/create_vrvxmesh.pro#L54-L62) appends positive E0 targets to `_Ti`, applies Tmax to that augmented array, and computes `Tnorm=total(_Ti)/n_elements(_Ti)`. The prior Python implementation does the same for finite inputs. The profile-only correction therefore diverges from both the historical implementation and the snapshots, rather than merely repairing a Python/IDL inconsistency.
- The regression snapshots contain dimensionful densities, temperatures, sources, particle fluxes, and energy fluxes; they do not contain normalized velocity coordinates. The existing MAST-U/C-Mod before/after study shows the separate grid changes: standard H2 `Tnorm` rises 4.62% in MAST-U and 13.01% in C-Mod, with maximum physical speeds rising 2.28% and 6.31%; atomic-H grids are unchanged in those standard cases. The controlled MAST-U atomic E0 case changes atomic `Tnorm` by -0.422%, keeps inserted target energies physically invariant, and changes the atomic spatial mesh by one node. The exact profile/source/flux/CX changes remain in the earlier NUM-015 comparison summary and CSVs.
- Checked normalization call paths: both atomic and molecular mesh construction use the shared `create_vr_vx_mesh`, including initial-rate estimates and final spatial meshes. `KineticH`, `KineticH2`, `kn1d`, `kn1d_lite`, and the shifted-Maxwellian helper use the same thermal-speed factor `sqrt(2 Q Tnorm/(mu m_H))`; no second mean-normalization formula or inconsistent factor was found. Standard regression inputs have no configured atomic E0 bins, but the molecular mesh has built-in E0 targets, which explains the direct molecular normalization changes and coupled atomic profile changes.
- Existing before/after logs provide final normalized global hydrogen-flux residuals of `1.17e-4` to `6.93e-4` before and `1.30e-4` to `6.92e-4` after; final H2/H momentum-exchange residuals range from `2.66%` to `4.07%` before and `2.72%` to `4.19%` after. Detailed per-operator particle/energy diagnostics were disabled in those runs, and the saved outputs contain no global energy-closure residual. Energy conservation therefore remains unquantified.
- Scientifically coherent: the algebraic E0 insertion formula preserves physical target energy while moving the normalized coordinate, and the resulting dimensionful grid and output changes follow the shared Tnorm scaling. Unresolved: whether separating E0 from Tnorm is scientifically preferable to the matching IDL/Python convention; the regression changes are measured but are not independent validation of a scientific improvement. Further scientific review, plus diagnostic-enabled particle/energy balance verification, is necessary before final approval or reference updates. The separate question of E0 effects on min/max grid grading remains open.
- No production code, tests, snapshots, tolerances, or branch state were modified for this assessment. NUM-015 remains uncommitted; no regression reference update is proposed at this checkpoint.

## NUM-015 Normalization-Convention Scientific Assessment

- Compared the actual legacy mesh method from commit `938bbc0` with the provisional profile-only method on the existing C-Mod case, preserving previous results. AMJUEL ionization, Janev recombination and collision flags were identical. H2 base `nv=6,12,18,24` was varied while atomic `nv=10` remained fixed. An adaptive-spatial sweep was followed by a fixed-spatial study using the existing legacy `nv=6` meshes; the latter removes spatial-mesh variation without modifying production mesh grading. Detailed diagnostics were enabled, and a separate fixed-spatial repeat tightened the simulation stopping criterion to `1e-5`.
- All eight tight runs met the outer iteration criterion, with finite saved diagnostics, but this is not evidence that the physical solution is converged or positive. The `nv=18`/`nv=24` peak-scaled H2 density changes are 7.37% legacy and 7.08% profile; H2 CX energy-transfer changes are 15.19% and 14.61%. Legacy/profile H2 temperature differences decrease from 1.56% at `nv=6` to 0.238% at `nv=24`, whereas their H2 CX energy-transfer differences increase from 0.089% to 1.47%. No consistent numerical advantage is established.
- Fixed-mesh maximum H2 radial node speeds are 149.217 km/s legacy and 158.628 km/s profile. Finite-volume outer boundaries and node spacings vary with resolution, and the two physical domains are different. Small in-domain high-speed edge weights are not bounds on omitted-tail or CX errors; convergence to a common-domain solution remains unverified. Wall half-Maxwellian speed errors are approximately 16–17% through `nv=18` and 8.55–9.31% at `nv=24`, where a new lower-speed base node appears. This is a plausible discretization sensitivity, not an established cause.
- Final global hydrogen-flux residuals are `4.17e-6`–`1.36e-5`; H2/H momentum mismatch drops from 4.11–4.23% at `nv=6` to 1.31–1.36% at `nv=24`. Operator-specific particle, momentum and energy diagnostics, as well as CX integral comparisons, are tabulated in the retained assessment. The detailed runs do not provide global energy closure. Existing interpolation-support and viscosity warnings remain.
- The atomic distributions contain negative values under both conventions, including at the location of peak H density: the maximum local quadrature-weighted negative fraction is 3.46–4.21% of absolute weight. Negative H values were also present in the previously retained baseline runs; their cause was not investigated. This finding and the unresolved velocity-resolution/domain sensitivity limit the scientific assessment.
- Verified saved AMJUEL ionization and Janev recombination frequencies in all eight tight runs. The targeted velocity-grid test file passed **11 tests**; the full suite was not rerun for this assessment.
- Reproducible scripts [`assess_num015_convergence.py`](../../scripts/assess_num015_convergence.py) and [`summarize_num015_convergence.py`](../../scripts/summarize_num015_convergence.py), detailed methods, commands, PNG/PDF figures, CSVs, logs and raw outputs are retained under ignored `Results/num015_normalization_assessment/`. NUM-015 remains provisional and uncommitted. No production code, regression references, test tolerances, collision models or mesh-grading algorithms were changed for this assessment.

## NUM-015 Scientific Assessment Checkpoint

- The scientific assessment found no demonstrated numerical advantage for either normalization. Restored the original augmented-mean production implementation and corrected its docstring; insertion, cutoff and min/max grading match the pre-experiment production code and the local IDL convention. NUM-015 remains open as a numerical-method assessment, not a confirmed implementation defect.
- Preserved the profile-only implementation independently in [`num015_normalization_experiment.py`](../../scripts/num015_normalization_experiment.py). The resolution study and earlier before/after comparison now explicitly select the archived legacy method or the isolated experiment, without editing production code. Repeating C-Mod `nv=6` in both workflows reproduced all previously saved H, H2 and mesh arrays bit-for-bit for both conventions; prior outputs were not overwritten.
- Kept the original profile-only NUM-015 production assertion and tolerance unchanged; its expected failure now explicitly represents an unadopted scientific requirement. The three bin-invariance parametrizations and one cutoff check test the isolated experimental method instead of asserting production behavior. The H/D energy and scaling checks remain production tests, and an additional test verifies the restored augmented mean with cutoff.
- The complete `.venv` suite returned **242 passed, 13 failed, 17 warnings**. Against the 234-pass/13-failure pre-NUM-015 baseline, all eight newly added cases pass and the same 12 NUM-001 plus one NUM-015 tests fail. All 48 regression snapshots pass, including the previously changed 29; no references or tolerances were changed. The warnings comprise the existing geometry arithmetic and interpolation-support warnings. JUnit evidence is retained in ignored `Results/num015_normalization_assessment/checkpoint_full_suite.xml`.
- Registered the observed atomic negativity separately as **NUM-020**. Across the tightly converged fixed-spatial C-Mod runs, the minimum H distribution is -1.481% to -1.811% of its maximum absolute value; 0.415–0.449% of all saved velocity-space/spatial cells are negative. At `x=0.0033028283 m`, where H density is 100% of its peak, 8.5–9.0% of velocity cells are negative and their local quadrature-volume-weighted fraction of absolute distribution is 3.456–4.203%. Baseline runs also contain negative values; cause and moment impact remain unverified. Complete per-run metrics are in ignored `Results/num015_normalization_assessment/checkpoint_analysis/negative_values.csv`.
- The existing scientific findings, mathematical expressions, IDL provenance and all 29 historical regression-impact values are retained in [`numerical_verification.md`](numerical_verification.md) and the earlier log entries. Scientific PNG/PDF figures, CSVs, raw runs and summaries remain under ignored `Results/`; no generated outputs are proposed for commit.

## Energy-Target Provenance

- The original [`IDL kn1d.pro`](../../IDL/kn1d.pro#L176) passes molecular `Eneut=[0.003,0.01,0.03,0.1,0.3,1.0,3.0] eV` to the H2 mesh and passes no E0 to the atomic mesh. The IDL mesh routines forward E0 to `Create_VrVxMesh` for both preliminary and final grids ([H2](../../IDL/create_kinetic_h2_mesh.pro#L52), [H](../../IDL/create_kinetic_h_mesh.pro#L54)). Current [`kn1d.py`](../../KN1DPy/kn1d.py#L186) retains those seven H2 targets, merges configured H2 targets, and passes configured atomic targets or `[0.0]` if none. The zero sentinel is not inserted as a positive-energy target.
- The separate atomic-only [`kn1d_lite.py`](../../KN1DPy/kn1d_lite.py#L148) defaults to a 3 eV monoenergetic incoming-neutral component, converts supplied component velocities to energies, or in advanced mode uses the smallest positive supplied boundary velocity; configured atomic target bins are merged. These values represent incoming boundary populations, not an additional fixed atomic target in the full `kn1d` solver.
- The sources do not label each molecular E0 target with a particular physical process. Relevant modeled populations include room-temperature wall molecules at `293 K` (`Twall` approximately 0.02525 eV; [`IDL kn1d.pro`](../../IDL/kn1d.pro#L224)) and Franck–Condon atomic products of molecular reactions. The independently defined source table lists R2 H2 dissociation products at 3.0 eV mean (2–4.25 eV) and R3 at 0.3 eV mean (0–0.55 eV), among other channels ([`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L1129), [`IDL kinetic_h2.pro`](../../IDL/kinetic_h2.pro#L1850)). Their numerical overlap with E0 values is suggestive only; the source does not establish a one-to-one assignment or developer intent.
- Three distinct mechanisms are visible in [`create_vrvxmesh.pro`](../../IDL/create_vrvxmesh.pro#L54): positive E0 values are appended before the augmented mean sets `Tnorm`; the same augmented min/max affect the base-grid grading; and each positive target is explicitly inserted at `sqrt(E0/Tnorm)`. The comments derive grading and describe energy-bin insertion but do not explain why E0 enters the mean. Accommodating non-Maxwellian populations is a plausible hypothesis, not a documented rationale for the augmented mean. The source defines E0 using the `mu*m_H` velocity normalization; molecular kinetic energy at that speed uses twice that mass.

## NUM-020 Distribution-Positivity Investigation

- Reproduced C-Mod atomic negativity with AMJUEL ionization/Janev recombination and confirmed both integrated densities remain positive. At peak H density the minimum distribution is -1.698% of its global absolute peak; 8.5% of local velocity cells, 17.588% of their velocity-space volume, and 3.953% of the absolute quadrature-weighted particle distribution are negative. Across all saved H cells 0.415% are negative. The two weighted fractions have different denominators. H2 has no negative saved cells in this baseline.
- Instrumentation first detects negligible shifted-Maxwellian roundoff, then a substantial negative H2-H2 collision Maxwellian generated by moment compensation. H2 and its atomic source are nonnegative when output by the molecular solver, but both become negative when remapped to the atomic grid. The first atomic first-flight negative is produced from that negative remapped source; its incoming distribution is zero and its transport coefficient positive. Trace and no-trace saved H, H2 and mesh arrays agree bit-for-bit.
- Independent positive-weight feasibility calculations show that the remapped source's target energy, `3.263867 eV`, is below the atomic grid's minimum `4.972194 eV`, even before imposing its nearly zero mean velocity. The captured H2 target is `0.067811 eV` on the same reference scale. Exact energy conservation and nonnegative cells are impossible for those captured remaps on the existing grid. In contrast, the captured negative H2 collision Maxwellian has a feasible target, so unbounded moment compensation produces negativity unnecessarily in that example.
- At peak H density, negative cells contribute `-1.61822e16 m^-3` to density, `-2.49720e20 m^-2 s^-1` to particle flux, `-8.35375e-7 kg m^-2 s^-1` to axial momentum density, `-0.0128913 Pa` to axial momentum flux, and `-0.0465568 J m^-3` to kinetic energy. These are signed components, not independent estimates of the error in the physical solution.
- Identical-physics Janev runs at `fa86f8a`, `2e0a72c`, `c2eb6da` and `0f8c3ad` produce identical H, H2 and mesh arrays; negativity predates atomic development. ADAS runs before/after NUM-017 give minimum/peak -1.381%/-1.422% on different atomic meshes. No IDL execution was performed. Spatial refinement changes the AMJUEL minimum/peak from -1.698% to -1.028%; increasing both velocity resolutions to 12 leaves only -1.25e-36 relative atomic negativity. The meshes and normalization also change, so this is sensitivity evidence, not an isolated convergence proof.
- On the current implementation at `grid_fctr=0.1`, selecting AMJUEL rather than Janev ionization changes the minimum/peak from -1.337% to -1.028% while changing the atomic mesh from 186 to 172 points; this is not a fixed-grid comparison. All numeric saved H, H2 and mesh fields were finite across the nine reported runs.
- The proposed correction must preserve positivity and feasible moments and explicitly handle unrealizable moments through grid refinement or an approved, quantified approximation; do not clip. Existing support warnings and the separate transport-coefficient positivity condition remain relevant. No production code, references, tolerances or collision settings were changed.
- Full suite: **242 passed, 13 known failures, 17 warnings**; all 48 regression snapshots pass. Reproducible scripts [`investigate_num020_positivity.py`](../../scripts/investigate_num020_positivity.py), [`summarize_num020_positivity.py`](../../scripts/summarize_num020_positivity.py), and [`analyze_num020_feasibility.py`](../../scripts/analyze_num020_feasibility.py), detailed verification record, and ignored `Results/num020_positivity/` retain configurations, raw output, figures, CSVs and scientific assessment. NUM-020 remains open for review.

## NUM-020 Grid Feasibility and Positive Compensation

- At checkpoint `04f61a7`, independently integrated the first atomic and molecular source moments and reconstructed all eight H-producing molecular channels. The first atomic target is `3.263867 eV` versus a baseline H-grid minimum of `4.972194 eV`; the first molecular target is `0.067811 eV` on the reference-mass scale, or `0.135622 eV` physical molecular energy. Correct mass and normalization conventions are verified, not the cause.
- Audited the complete coupled simulations. Baseline `fH2A` and `fSHA` targets are each 54/54 infeasible; with 1 eV added they are 35/63 and 0/63; with 0.03 eV and a separately refined atomic spatial grid they are both 0/378. Nevertheless feasible shifted-Maxwellian calls still produce negative values. The unmodified 0.03 eV / 0.3 mesh fails its existing spatial-grid check; the successful 0.15 case costs about 308.5 s versus 25.3 s baseline and has materially different physical outputs. Neither case proves convergence or scientific superiority.
- Offline constrained L1 redistribution recovers nonnegative, density/momentum/energy-conserving solutions for the tested feasible slices and explicitly rejects infeasible ones; a simple positivity-limited correction leaves nonzero moment residuals. This is diagnostic evidence, not a production-ready algorithm or accepted change in grid policy.
- Detailed source provenance, feasibility equations, isolated insertion/grading/normalization tests, physical profile changes, conservation limitations, runtime warnings, commands and exact failure identities are in [`numerical_verification.md`](numerical_verification.md). Generated figures, CSVs, captures and logs remain ignored in `Results/num020_grid_feasibility/`. The retained scripts and focused tests provide reproducibility without altering production.
- Focused tests: **15 passed**. Full suite: **249 passed, 13 known failures, 17 warnings**, including all **48 regression snapshots passing**. The seven added tests pass; the 12 NUM-001 and one NUM-015 failure identities and existing warnings are unchanged. NUM-020 remains open for scientific review; production algorithms, default grids, references and tolerances are unchanged.

## NUM-020 Transport and Compensation Robustness

- Verified manual Section 2.2.6 and both source implementations. Mesh loss estimates omit parts of the later summed loss; both solvers check their computed loss every internal iteration, but only at positive axial velocities. A controlled asymmetric-loss test demonstrates that negative-direction attenuation can be negative while the guard passes; registered **NUM-021**. The existing IDL has the same positive-only check.
- Complete two-direction audits found no negative attenuation in the standard or 1 eV C-Mod runs. The 0.03 eV / 0.3 H-grid case violated the checked condition and was rejected; the successful finer grid passed in both directions. Prior NUM-020 trace attributes the first atomic negative to a signed remapped source, not a negative transport coefficient. The final positive-direction checks in the retained NUM-015 comparison were also within bounds; negative-direction histories are unavailable.
- A scaled constrained L2 dual projection conserves feasible slice moments to roundoff in sampled cases, rejects infeasible cases and offers a distinct shape/cost trade-off from L1 redistribution. The controlled same-grid cold C-Mod experiment corrected 1,189 substantial negative shifted slices, converged in six iterations and changed peak-scaled physical profiles by at most `3.16e-8` among the reported fields. It leaves remapping unchanged and is not an approved production correction. The baseline-grid experiment stopped explicitly at an infeasible target.
- Documented the scalar positivity/conservation/accuracy comparison of trapezoidal, backward-Euler and exponential transport, including its limitations; no mesh redesign or spatial solver change is proposed as an automatic fix. Detailed equations, counts, conservation diagnostics, commands and limitations are in [`numerical_verification.md`](numerical_verification.md); generated CSVs, figures, metadata and logs remain ignored in `Results/num020_robustness/`.
- Focused tests: **23 passed**. Full suite: **256 passed, 13 known failures, 17 warnings**, with **48 regression snapshots passing**. Production algorithms, NUM-016 behavior, normalization, default grids, references and tolerances are unchanged.

## NUM-021 Two-Direction Guard Correction

- Updated the atomic and molecular existing spacing checks to include negative as well as positive nonzero axial velocities, using `2*abs(vx)/alpha_c` and the existing minimum over both spatial endpoints. Equality, source/collision terms and the trapezoidal transport discretization remain unchanged. The original IDL positive-only implementation is documented as provenance and was not changed.
- Asymmetric negative-direction guard cases failed before and pass after the correction. Focused transport/robustness tests: **17 passed**; the complete suite: **262 passed, 13 known failures, 17 existing warnings**, including all **48 regression snapshots passing**. Failure and warning identities match the 256-pass baseline exactly; six new spacing cases pass. No references or tolerances changed.

## NUM-020 Compensation Follow-up

- The 1,378 previously unprojected small negative shifted slices were instrumented: maximum H2 negative particle and energy weights were `1.48e-13` and `1.08e-12` of the respective absolute per-slice weights. This classification does not establish roundoff or bound global errors. NUM-016 no-ops remain unchanged.
- The diagnostic projector now explicitly rejects outside-hull targets, reports machine-near energy-boundary ambiguity, and uses an explicit floating-point residual bound. Captured feasible remap cases work offline, but numerical failure near the hull and singular active Jacobians show that the method is not production-ready. L1 and L2 yield different distribution shapes and higher moments.
- A six-iteration same-grid cold C-Mod run preserves projected moments to `1.33e-15` normalized residual; maximum reported peak-scaled profile change is `3.16e-8`. The selective remapping trigger did not activate in that run. Reproducible experiments, costs, physical limitations, figures and data are recorded in [`numerical_verification.md`](numerical_verification.md). Production compensation, default grids, references and tolerances remain unchanged.
- An all-negative remap experiment actively projected 163 small-negative slices, preserving moments to `2.45e-15`; it converged in eight iterations with maximum reported peak-scaled profile change `2.40e-5`. Differing stopping errors limit attribution. The baseline grid explicitly stops on an infeasible remap target. Focused tests: **32 passed**; full suite: **268 passed, 13 unchanged failures, 17 unchanged warnings**, with all 48 snapshots passing.

## NUM-020 Final Compensation Assessment

- An experimental exact-rational active-set primal/KKT certificate solves the captured cold `fH2A` boundary targets at relative gaps `1e-12` and `1e-14`, where the previous dual solver did not converge. Among 60 near-hull cases across ten captures, 53 certify, five nominal boundary inputs round just outside the exact binary64 hull and two feasible cases remain uncertified. This is not a general production solver or proof that physically uncertain inputs are infeasible.
- Per-moment NUM-016 accumulation scales identify two H2 small-negative particle contributions and four energy contributions exceeding their respective scales; neither exceeding nor falling below that scale establishes physical significance or numerical cause. Existing cold-grid controls can make the audited targets feasible, but change grading and normalization, greatly increase spatial cost and do not establish convergence.
- Recommend a positive fast path, unchanged no-op, scale-aware hull and residual checks, robust constrained optimization with certified boundary fallback and explicit infeasible/uncertain/nonconverged outcomes. Shape, global energy closure and an approved negative-contribution budget remain open. Details and commands are in [`numerical_verification.md`](numerical_verification.md). Focused tests: **38 passed**; full suite **274 passed, 13 unchanged failures, 17 unchanged warnings**, including 48 snapshots.

## 2026-12-17: A03 HYDHEL H.1 Cross-Section Checkpoint

- Completed the standalone HYDHEL H.1 reaction 3.1.8 cross-section evaluator from D. Reiter's January 13, 2020 data (printed p. 57 / PDF p. 68). Added source metadata and all 15 published coefficients, the low/main/high natural-log branches, cm²-to-m² conversion, and the separate `sigma(g)*g` zero-speed limit. Package exports are H.1-only; no H.2/H.3 import, solver dispatch, kinetic operator, Janev routine, or mesh change was made.
- Verified the source `ELABMIN=0.1 eV`, `ELABMAX=500,000 eV`, `Eth=0`, and `Mcross=1 amu`. The energy axis is `E_lab = 0.5*(1 amu)*g^2/e`; this reference mass is not the physical H/D isotope mass or the p-H reduced mass. Existing solver `H_MASS` and legacy eV conversion differ by about 0.728% in energy at fixed relative speed. Existing Janev energy clipping is 0.1–20.1 keV; its main polynomial coefficients exactly match the HYDHEL H.1 main coefficients.
- On the shared range the two fits return identical values on the 900-point comparison grid. Branch continuity jumps are `+2.4767414e-6` at 0.1 eV and `-4.6228321e-8` at 500 keV. The low asymptote diverges in sigma as energy tends to zero, while `sigma*g` tends to zero. A reproducible figure/CSV script stores the comparison, low-energy kernel, representative values, and boundary calculations in ignored `Results/hydhel_h1_cx/`.
- The official Forschungszentrum Jülich Impressum permits excerpts for scientific use with source attribution unless a particular contrary notice applies; no contrary note was seen on the inspected HYDHEL source pages. Attribution and source page information accompany the local data, and the PDF was not copied into the repository.
- Focused H.1 plus existing atomic/CX tests: **62 passed**. Full `.venv` suite: **302 passed, 13 existing failures, 17 existing warnings**; all 48 regression snapshots pass. Failures are the 12 established velocity-geometry validation cases and the energy-bin normalization assertion. No new failure, warning, or regression-reference change was observed. Syntax checks and `git diff --check` passed.
- The approved H.1 checkpoint is locally committed after scientific review on `velocity-moments`, starting from `e572de8`; it was not pushed. The H/D speed-to-energy mapping should be reviewed before any future solver integration; H.2/H.3 remain out of scope.

## 2026-12-17: A03 HYDHEL H.2/H.3 Rate Evaluators

- Added standalone H.2 and H.3 reaction 3.1.8 rate-coefficient evaluators from D. Reiter's January 13, 2020 HYDHEL source (printed pp. 158 and 165 / PDF pp. 169 and 176). Source coefficient arrays and provenance are separate from evaluation logic. H.2 uses a nine-term natural-log proton-temperature polynomial; H.3 uses the published 9×9 natural-log temperature/beam-energy polynomial with temperature powers in rows and beam-energy powers in columns. Both convert cm³/s to m³/s.
- The source supplies no validity bounds or clipping rules for these fits. The evaluators require positive, finite, real database arguments and do not clip or apply isotope scaling. Their documentation distinguishes mathematical polynomial evaluation from physical fit validity. H.3's temperature mass and beam-energy frame/reference mass remain partly unstated in the source.
- Independent tests compare all 90 coefficients against separate source transcriptions, direct polynomial sums, H.3 orientation, units, scalar/array behavior, broadcasting, invalid inputs, no inherited Janev clipping, and the H.2/H.3 relation at \(E_b=0.1\) eV. Across the plotted 0.1–4000 eV interval H.2/H.3 differ by at most 0.000537% at that beam energy.
- Added reproducible comparisons of H.2/H.3, H.3/Janev, and the verified H.1 \(\sigma(g)g\) kernel Maxwellian-averaged over protons with the equivalent 1-amu beam-energy convention. The maximum relative adaptive-quadrature error estimate is \(2.99\times10^{-9}\). H.1-integrated rates and H.3 differ by at most 1.1361% over 1–2000 eV, increasing to 1.2989% through 4000 eV; H.3/Janev differences span -3.6962% to +3.6597% over the plotted beam/temperature values. The H.3 entry reports 1.1026% maximum and 0.3105% mean relative fit errors without stating a domain; this comparison does not establish a validity range.
- Figures and CSVs are generated by `scripts/plot_hydhel_h2_h3_cx.py` under ignored `Results/hydhel_h2_h3_cx/`. No kinetic solver, mesh, physical constants, Janev code, defaults, or regression references were changed. H/D mapping, H.3 beam-energy mass/frame, and source-supported fit ranges remain open for scientific review.
- Targeted validation: **73 passed** across H.1 and H.2/H.3 tests. The full `.venv` suite reported **347 passed, 13 pre-existing failures, and 17 warnings**; all 48 regression snapshots passed. Failure and warning identities match the established baseline: the 12 velocity-geometry validation cases, energy-bin temperature-normalization assertion, and geometry/interpolation warnings. No new H.2/H.3 warning or failure was introduced.

## A03 follow-up: corrected H.1 Maxwellian quadrature and ADAS inventory

- Corrected the comparison diagnostic after reproducing a displaced-peak miss in the original integral: at \(T_p=0.1\) eV and \(E_b=1000\) eV it reported \(1.70374\times10^{-251}\) m³/s with zero estimated error, instead of \(7.66166\times10^{-14}\) m³/s. The new integration uses \(z=x-y\), a bounded \([-\min(y,12),12]\) domain, panels no wider than two thermal units, and explicit H.1 branch-boundary splits.
- Independent fixed-order Gauss-Legendre comparisons, normalization through \(y=1000\), 8/10/12-sigma convergence, the stationary-target direct-integral limit, and the cold-ion finite-beam limit all pass. Regenerated plots/CSVs include 4.48 eV (molecular dissociation scale); primary H.1 comparisons are shown only for \(y\le10\), while extreme drift ratios remain in the robustness CSV. Neutral energy is defined relative to local ion flow, not birth energy.
- The corrected H.1/H.3 maximum difference is 1.1361% over the displayed 1–2000 eV range and 1.2989% through 4000 eV. H.1/Janev differs by at most 4.0332% over 1–4000 eV within the displayed drift-ratio condition. Janev remains a historical reference, not a preferred physical model.
- The local ADAS inventory contains ADF11 SCD/ACD ionization/recombination data (header reference Summers et al. 1996) and ADF15 line-specific excitation/recombination photon-emissivity data. No total resonant ground-state hydrogen CX dataset with beam/relative-energy dependence is present; an ADAS CX comparison requires separate dataset selection.
- Targeted H.1, H.2/H.3, and atomic-CX/Janev tests: **102 passed**. No full-suite or regression-snapshot rerun was performed because the change is limited to diagnostic integration, tests, figures, and documentation. No production evaluator, kinetic solver, mesh, default, or regression reference changed.

## A03: HYDHEL H.1 full atomic CX integration review checkpoint

- Added `kinetic_h.cx_rate` with `"janev"` as the unchanged default and `"hydhel"` selecting the verified HYDHEL H.1 \(\sigma(g)g\) kernel in the full atomic `H_P_CX` collision matrix. The kernel is evaluated at physical relative speed `g = vth * v_v` and divided by `vth` to preserve the existing normalized-velocity matrix units. Its one-amu reference energy is applied inside the H.1 speed evaluator, including zero speed; collision-matrix quadrature, gain/loss, and physical momentum/energy calculations are unchanged. Cache tags force matrix and frequency recomputation when the selected rate model changes.
- Confirmed the isotope mapping against `vth² = 2 e Tnorm / (mu H_MASS)`: H.1 receives physical `g` and maps it using 1 amu, while the ion Maxwellian and physical moments retain `mu * H_MASS`. The same normalized relative velocity gives half the H.1 reference energy for D as for H at equal temperature. This reuses the hydrogen fit for deuterium as an equivalent-relative-velocity approximation, not a D-specific fit.
- H.3 simple-CX dispatch is deliberately blocked pending scientific review. At zero beam energy, H.2 differs from the H.1 Maxwellian average by 24.20% at 0.1 eV, 2.42% at 1 eV, 0.74% at 10 eV, and about 0.9% at 2000 eV. H.3 at 0.01 eV departs by hundreds to thousands of percent from the zero-beam limit in low-temperature cases and is not representable at 1e-6 eV for representative temperatures. No clipping, H.2 fallback, or extrapolation policy was introduced.
- Existing C-Mod/MAST-U deuterium mesh arguments span \(T_{\rm ref}=2.56\)–282.18 eV and \(E_{b,\rm ref}=2.50\)–2941.02 eV; paired samples differ from H.1 Maxwellian averages by at most 1.04%. These are example comparisons, not source-established H.3 validity limits. The atomic mesh refinement estimator still uses its Janev CX proxy and requires a model-consistency decision before integrated verification.
- Final focused atomic configuration/rate/CX and HYDHEL tests: **167 passed**. The full `.venv` suite reported **374 passed, 13 known failures, and 17 warnings**; the 13 failures are the established 12 velocity-geometry validation cases and the energy-bin temperature-normalization assertion. Warning identities match the previous baseline, and all 48 regression snapshots passed. Solver-integration changes remain uncommitted.

## 2026-12-17: A03 HYDHEL H.3 Simple-CX and Atomic Mesh Integration

- Committed the reviewed full H.1 CX integration separately as `eda61f88539a3bf4b9e99c8c3f5fd8bc144ecc98`; Janev remains the default. The accepted full-CX commit records 167 focused passes, the previous 374/13/17 complete-suite baseline, and 48 passing regression snapshots.
- Enabled H.3 in the existing simple atomic CX pathway. The solver converts physical ion temperature and drift-relative neutral speed to 1-amu equivalent H.3 arguments, then clips each argument to the approved 0.1–20,100 eV interval. This is the adopted Janev-consistency convention, not a source-published HYDHEL validity range. The standalone H.3 polynomial, simple gain/loss operator, normalization, collision formulation, isotope mass in physical moments, and Janev default are unchanged.
- Propagated the `cx_rate` selection through `kn1d`, `kn1d_lite`, the atomic `KineticMesh`, and the TORAX-facing source configuration. The atomic mesh refinement proxy uses H.3 with equivalent mass/energy arguments when selected, retaining its existing minimum-radial-speed, zero-plasma-flow estimate; molecular mesh rates and refinement algorithms are unchanged.
- The reproducible low-energy comparison script writes 40 H/D cases to ignored `Results/hydhel_simple_cx_clipping/clipping_assessment.csv`. Against peak-resolved H.1 Maxwellian averages, the maximum absolute difference over physical beam energies 0, 0.01, 0.1, and 1 eV occurs at zero beam. At physical \(T_i=0.3\) eV it is 9.73% for H and 17.52% for D; it falls to 0.74% and 0.86% at 10 eV. These comparisons quantify the approved approximation and do not assert source fit validity.
- Focused atomic CX/configuration/HYDHEL tests: **148 passed**. The optional TORAX wrapper test is skipped in this `.venv` because `chex`, JAX, and TORAX are not installed or declared as core dependencies; no dependency was added. Full suite: **382 passed, 13 known failures, 17 warnings, 1 optional-integration skip**. The 13 failures remain the 12 established velocity-geometry validation cases and the energy-bin temperature-normalization assertion; warning identities match the prior baseline, and all 48 regression snapshots pass.
- The simple-CX, mesh, documentation, and diagnostic-script changes are left uncommitted for scientific review. No molecular CX, default, regression reference, global physical constant, or remote branch was changed.

## A03: Combined atomic hydrogen physics verification

- Added `scripts/compare_atomic_hydrogen_physics.py` to run the four requested ionization/recombination/CX configurations on both supplied C-Mod and MAST-U inputs, separately with simple and full CX. It loads the existing input/config files, applies only the selected atomic rate models and `SIMPLE_CX` switch, retains exact JSON run configs/logs/raw NPZ archives, and can reuse completed runs. The 16 attempted runs used `mu=2`, the original collision flags and resolution requests, `truncate=1e-3`, and `max_gen=100`.
- **Runs:** All eight MAST-U cases converged in four iterations (final normalized H2-density change `1.32e-4`–`3.93e-4`). Five C-Mod cases converged in five iterations (`5.29e-4`–`7.56e-4`). Three C-Mod runs failed on the first generation with `Exception: x mesh spacing is too large`: simple HYDHEL, full Janev, and full HYDHEL. Thus C-Mod's simple A/B/C comparisons are available, but its full A/D references and the C-to-D comparisons are not; the full B/C outputs are retained without assigning them an unrequested contrast. The Janev full-CX failure means these runs do not establish that the C-Mod failure is HYDHEL-specific.
- Recorded each successful run's actual spatial and physical velocity-grid coordinates in `mesh_coordinates.csv`, with dimensions/domains/normalization temperatures in `mesh_summary.csv`. Atomic x-node counts changed with the selected mesh proxy: C-Mod simple A/B/C = 64/62/59 (domains 0–0.0350/0.03019/0.02784 m); MAST-U A/B/C/D = 217/206/204/193 (domains 0–0.74264/0.71422/0.70664/0.70664 m). Velocity dimensions remained H `10x20` and H2 `13x26`; H2 spatial grids were model-invariant within each device. Profile comparisons use common spatial overlap; integrated quantities use each run's own grid/domain. Results include all profiles, figures, per-run logs, and diagnostics under ignored `Results/atomic_hydrogen_physics_verification/`.
- In MAST-U, the peak-scaled maximum common-domain profile difference for isolated C-to-D CX selection was at most 4.86% (ionization source; CX momentum about 3.1%, CX energy about 3.29%), while integrated CX momentum magnitude changed 1.26% (full) / 2.23% (simple) and integrated CX energy changed -0.91% / -1.67%. Because the mesh changes from 204 to 193 atomic nodes, these are coupled model-plus-grid responses, not fixed-grid operator-only effects. MAST-U A-to-B and A-to-C largest profile differences were recombination-source differences of about 31%; the C-Mod simple A-to-B/A-to-C maxima were about 55.6%/57.2%. The ADAS cases use Janev CX and are not an independent CX benchmark.
- **NUM-020 and warnings:** No nonfinite saved density, flux, source, CX momentum, or CX energy values and no negative integrated H/H2 densities were found in completed runs. H2 distributions had no negative cells. Negative atomic-H distribution cells persist across Janev, ADAS, AMJUEL, and HYDHEL; the minimum was -1.69% of global absolute peak in C-Mod and -1.55% in MAST-U. Maximum negative particle-weight fractions were 3.94% and 3.78%, respectively; maxima are retained without clipping. Every completed run reported the existing `interp_fvrvxx` boundary warnings and `SIGMA_EL_HH_HH` momentum-transfer-as-viscosity warning; no model-specific new warning identity was observed.
- Focused atomic configuration/CX, ionization-recombination, rate-data, and HYDHEL tests: **221 passed**. The complete suite was not rerun because this checkpoint changes only a comparison script and records; the preceding full-suite baseline remains 382 passed, 13 known failures, 17 warnings, and one optional-integration skip. Script syntax and `git diff --check` pass. The local branch remains unpushed and unmerged.

## A03 Follow-up: C-Mod Spacing Failures and Direct Comparisons

- Added `scripts/assess_cmod_mesh_spacing_failures.py` to reproduce and instrument the three C-Mod `grid_fctr=0.3` failures and run controlled H-grid refinements at 0.2, 0.15, and 0.1. The unchanged guard rejects all three cases at both positive and negative mirrored axial velocities; the positive-direction condition already violates the bound, so NUM-021 did not cause these failures.
- Captured exact interval/endpoint, axial and radial velocity, actual total collision frequency, ionization/CX/elastic/wall contributions, selected solver models and mesh selectors. The model-aware mesh proxy omits later elastic and velocity-dependent losses; the selected model itself propagates consistently. Historical `fa86f8a` records establish the same C-Mod mesh-guard failure predates atomic-data integration, though its configuration is not identical to all current rate selectors.
- Factors 0.2, 0.15, and 0.1 pass every tested guard. Against factor 0.1, maximum common-domain peak-scaled profile differences at factor 0.2 are 12.70–16.15%, and at factor 0.15 are 3.63–5.24%; completion is not treated as convergence. Refined runs retain NUM-020 atomic-distribution negativity (minimum -0.815% to -1.724% of global peak; maximum negative particle-weight fraction 2.02–3.93%), while H2 outputs remain nonnegative and all distributions/densities are finite with positive integrated densities.
- Added `scripts/analyze_atomic_hydrogen_pairwise.py` to generate direct B-to-C and simple/full comparisons from saved, converged archives without rerunning MAST-U. B-to-C is ADAS-versus-AMJUEL ionization/recombination with Janev CX. C-Mod pairs exist for B/C in both operators; MAST-U pairs exist for A-D. C-Mod full A and both simple/full D are unavailable. Common-domain peak-scaled profile, integral, and linear signed-transfer figures are saved under ignored `Results/atomic_hydrogen_pairwise_comparisons/`.
- No production algorithm/default was changed. The new scripts compile and complete successfully; output and exact settings are retained under ignored `Results/cmod_mesh_spacing_assessment/` and `Results/atomic_hydrogen_pairwise_comparisons/`. Existing focused test baseline remains **221 passed**; no complete-suite rerun was performed. Changes remain local and uncommitted for review; no remote refs or main branch were modified.

## A03 Final ADAS-to-AMJUEL Comparison

- Consolidated the direct C-Mod and MAST-U B-to-C profiles for simple and full CX from the completed archives. Both configurations use Janev CX; ADAS is the preferred external ionization/recombination comparison and Janev remains the historical implementation reference. The report distinguishes these comparisons from HYDHEL CX validation.
- Reported peak-scaled common-domain differences and extrema locations for atomic/molecular neutral density, atomic flux, ionization/recombination, and CX momentum/energy. C-Mod's largest differences are 24.15% simple / 24.02% full in atomic flux near 3.29 mm; MAST-U's are 11.38% / 11.40% in ionization source near 0.610 m. Included signed integrated quantities and mesh/normalization differences.
- Reused simple/full CX profiles for available pairs (C-Mod B/C; MAST-U A-D); no C-Mod simulations or any MAST-U simulations were rerun. Figures and CSVs remain ignored under `Results/atomic_hydrogen_pairwise_comparisons/`. Full results are in [`adas_amjuel_atomic_comparison.md`](adas_amjuel_atomic_comparison.md).
- Scientific documentation is committed before Git integration. No production code, rates, defaults, or regression references changed.

## A03 Local `origin/main` Integration Review

- Merged incoming `origin/main` (`73d5eb0`, from common ancestor `bb22c87`) locally into `velocity-moments` without committing. Preserved the exact pre-merge checkpoint `bdcbd870` at tag `a03-pre-main-merge-bdcbd87`; fetched refs remained unchanged at `origin/main` `73d5eb0` and `origin/velocity-moments` `635724a`.
- Reconciled conflicts in `kinetic_h.py` and `kn1d.py`, and semantically reviewed `utils.py` and `kinetic_h2.py`. Preserved AMJUEL/HYDHEL/Janev behavior, added the incoming DEGAS-2 dispatch and 50-iteration cap, retained Johnson–Hinnov package data, and propagated model selections to matching mesh estimates and supported interfaces.
- Focused verification: **80 passed, 1 skipped**. Full suite: **397 passed, 13 known failures, 17 warnings, 1 skipped**, with no new failures or warnings against baseline. All **48 regression snapshots passed**. Optional TORAX runtime tests remain skipped because `chex` is unavailable; DEGAS-2 physical tables remain licensed and unavailable for coefficient-level validation.
- Detailed incoming hashes, conflict decisions, verification, and limitations are recorded in [`main_integration_review.md`](main_integration_review.md). Finalized the local merge as `b6aa19b` with both parents preserved. After fetching, the branch is 30 ahead/0 behind `origin/velocity-moments` and 28 ahead/0 behind `origin/main`; the worktree is clean. No push, rebase, or `main` checkout occurred.

## 2026-12-18: N01 - NUM-008 scientific review

- Built on the private raw-projection seam and preliminary equal-normalization tests (400 passes versus 397 at the branch checkpoint). The physical-face oracle now covers ten geometries, reciprocal thermal-speed changes, partial retention, and exact versus center moments. It confirms a factor of two, not a missing normalization Jacobian.
- End-to-end cancellation is conditional. A constant distribution on a small identical velocity domain retains the full factor of two in final density and energy. Elsewhere final normalization can hide truncation. Positive rescaling by two did not change compensation decisions in the tested cases; nonbinary scaling at a cutoff tie did.
- Four converged coefficient pairs (including one explicitly refined control) showed zero differences across the saved scientific arrays. The unrefined C-Mod AMJUEL/HYDHEL pair hit the same NUM-022 guard twice. Both coefficient suites: 410 passed, 13 established failures, 17 warnings, one optional skip; all 48 snapshot arrays agreed exactly between coefficients.
- [Quantitative assessment, reproduction commands and completion matrix](numerical_verification.md#num-008-cylindrical-remapping). The coefficient-only correction is approved and implemented. No change to reference data, support, compensation, density policy or `correct=0`. No commit, merge or push.

## 2026-12-18: N01.3 - NUM-008 approved correction

- Changed `_raw_velocity_projection` from a 2π default to π only. The private `overlap_factor` argument retains explicit 2π and π characterization options.
- Updated direct oracle tests, compensation comparisons and 2π/π run drivers. Existing 48 regression references remain unchanged.
- [NUM-008 assessment](numerical_verification.md#num-008-cylindrical-remapping) records the independent correction, counterexample and carry-forward issues.
- Verification: 28 focused remapping/quadrature/moment/compensation tests pass; complete `.venv` suite is 411 passed, 13 known NUM-001/NUM-015 failures, 17 warnings and 1 optional skip. All 48 snapshots passed. The 2π legacy option remains private and explicit; no snapshot or production policy outside NUM-008 changed.

## 2026-12-18: N02 - NUM-009 density renormalization investigation

- Independently derived density, axial-first, momentum and energy scaling. Uniform rescaling scales absolute moments but leaves mean velocity and mean energy unchanged.
- Verified that Python and IDL use the same global positive-minimum guard; for uniform `f=c`, strict `tot>min_tot` reduces to normalized velocity volume `V>1`.
- Investigated zero, negative, signed, small-volume, nonuniform-plane and s=0.5/1/2 normalization cases. The guard can skip rescaling at strict equality and for low-density nonuniform planes.
- Quantified partial-domain effects: 66.34% of source particles were excluded in the synthetic common-domain case, and the retained NUM-008 partial-domain path restored full density but not full momentum/energy.
- Retained NUM-020 evidence remains significant: baseline fH2A and fSHA targets were all infeasible; fHM feasible targets still produced negative final distributions in 99 sampled targets.
- Historical NUM-009 diagnostic verification: 33 NUM-009/NUM-020 focused tests passed. Complete suite: 418 passed before production guard implementation.
- Reused C-Mod/MAST-U call counts and NUM-020 traces; no solver rerun was needed. Recommends no NUM-009 production correction yet. NUM-011/NUM-014/NUM-020 remain separate.
- Developed and implemented the density-reliability guard based on finite target/current densities, accumulation roundoff, signed cancellation reliability and finite scale/underflow/overflow checks. It resolves the small-volume 2π counterexample and was normalization-invariant in s=0.5/1/2 tests. Retained fH2A/fSHA replay found 12/12 candidate rescale decisions agreeing with existing replay scales. Rejected operations report RuntimeWarning and leave the slice unchanged.
- Final density-rescaling exception verification: 68 NUM-009/remapping/NUM-020 focused tests passed; the standalone NUM-009 file has 25 passing tests. Complete suite 436 passed, 13 known NUM-001/NUM-015 failures, 17 warnings, 1 optional skip, all 48 snapshots passing. `correct=0` remains silent and all-zero.

## 2026-12-18: N02 - NUM-009 failure-policy review

- Reviewed every `_density_rescale_decision` rejection status and the `kn1d.py` fHM/fH2A/fSHA call chain. Warning-only continuation is suppressible and cannot guarantee that the prescribed density target is met.
- Recommended a follow-up production policy: raise for invalid/nonfinite/negative/cancellation/overflow/underflow/density-verification failures; retain successful array returns only for already-satisfied or verified positive rescaling. Keep negative individual cells under NUM-020, not NUM-009.
- Distinguished exact zero net density from signed distributions with cancellation. Documented \(\delta n/n_c\approx\gamma_nA/|n_c|\) and that this is numerical uncertainty, not a guarantee for moments or momentum/energy.
- Confirmed NUM-005 density-only convergence can be misleading after an unmet density target or unresolved signed state.
- Retained NUM-020 evidence does not establish density-rescale guard causality for negative distributions. Positive rescaling can amplify existing signed contributions but does not create negative signs.
- Updated historical NUM-008 compensation instrumentation for the new rescale anchor and smoke-tested the 10-case pi/legacy geometry script successfully.

## 2026-12-21: N03 - NUM-011 interpolation boundaries and coverage

- Verified `interp_1d` defaults and explicit policies: default raises outside domain, explicit NaN uses bounds/NaN options, linear extrapolation and endpoint zero fill are distinct field behaviors.
- Verified exact boundaries and in-domain linear interpolation. Linearly extrapolating `(1-x)` creates negative values beyond x=1.
- Demonstrated false-negative and false-positive boundary warnings using independent face moments. The 0.005 global-peak warning is not an omitted-density/momentum/energy metric.
- Reused retained C-Mod/MAST-U fHM support fractions; no targeted simulation rerun was needed.
- Added 5 focused NUM-011 tests and `scripts/num011_interpolation_boundary_audit.py`. No production interpolation policy or target changed.
- Final implementation follow-up: face preflight and `coverage=True` diagnostics were implemented. A 1,225-production-style-grid sweep found no face-disjoint radial/axial pair and 40 face-overlap/center-gap pairs concentrated in extreme 1–100 eV ratios. Reciprocal public remaps preserved density within `1e-10`.
- Added production face support and optional `coverage=True` result. `_face_support_bounds` supplies face-based warning support; `_positive_face_overlap` is diagnostic only, and no redundant `VelocityDomainOverlapError` is used. Coverage reports exact face source/retained density, axial momentum and energy, absolute counterparts and center-weighted fields before compensation/rescaling.
- Final focused NUM-011 suite: 10 passed. Complete suite after restoration of historical center-range warning support: 447 passed, 13 known NUM-001/NUM-015 failures, 17 warnings, 1 optional skip, all 48 snapshots passing. The face preflight is implementation-complete, while the historical boundary warnings remain unchanged.
- Admissibility sweep: 1,225 production-style grid pairs found no face-disjoint radial or axial pair and 40 face-overlap/center-gap pairs, concentrated in extreme 1–100 eV-style ratios. Reciprocal 1↔100 eV public remaps were finite and density-conservative within `1e-10`.
- Follow-up: the public velocity-center preflight is a genuine generalized-grid defect: face overlap existed with zero destination-center overlap in the synthetic radial/axial cases. Retained C-Mod/MAST-U completed remaps had center overlap for every checked fHM/fH2A/fSHA stage, so production relevance remains case-dependent. The face preflight and optional coverage implementation are retained for this checkpoint; no field-specific interpolation policy or target was changed.
