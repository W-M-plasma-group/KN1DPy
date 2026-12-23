# Numerical Development Issue Register

This is the permanent register for numerical verification and architecture issues. Identifiers are stable and must never be reused. Issues remain in the register after closure. Current statuses are open unless explicitly resolved below. All dates use ISO format. “Resolution commit” is `None` until a change has been merged or committed and its verification evidence recorded.

Evidence classifications:

- **Confirmed by testing**: directly reproduced by a recorded test run.
- **Confirmed implementation limitation**: directly visible behavior or structural limitation in production code; not necessarily a numerical defect.
- **Suspected defect requiring verification**: plausible numerical consequence not yet independently demonstrated.
- **Architectural improvement**: design limitation or proposed isolation work, not a confirmed incorrect result.
- **Environment or documentation issue**: reproducibility or written guidance mismatch.

## NUM Issues

### NUM-001: Velocity-grid input validation is missing

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; A1 verification complete with deficiencies.
- **Evidence classification:** Confirmed by testing; confirmed implementation limitation.
- **Production source location:** [`make_dvr_dvx.py`](../../KN1DPy/make_dvr_dvx.py#L50), [`make_dvr_dvx.py`](../../KN1DPy/make_dvr_dvx.py#L62), [`make_dvr_dvx.py`](../../KN1DPy/make_dvr_dvx.py#L88).
- **Related verification requirements:** A1 A07; A2 grid-generation validation; downstream H/H2 grid compatibility.
- **Description and evidence:** A1 focused run on 2026-12-09 completed with 13 passed, 12 failed, and 8 warnings in 0.60 seconds. Empty radial centers raise `IndexError`; singleton radial centers and singleton axial centers do not have enough neighboring centers for the current endpoint extrapolation. Duplicate, decreasing, nonpositive, nonmonotone, and duplicate axial centers, and NaN/infinite radial or axial centers, are not consistently rejected. Duplicate/degenerate widths can lead to division-by-zero warnings; nonfinite values can propagate. Two-dimensional inputs raise `IndexError` rather than an informative dimensionality error. These are observed facts from A1, not evidence that every resulting finite value is otherwise meaningful.
- **Invalid geometry vs unsupported inputs vs downstream restrictions:** Radial centers must describe positive, strictly ordered radial cell centers; duplicates, decreasing order, nonpositive centers, and nonfinite coordinates do not define the intended cylindrical mesh and should be rejected. Axial duplicate/nonmonotone/nonfinite centers likewise fail to define ordered, finite cells. Empty/singleton inputs cannot support the implementation’s two-center end extrapolation. A one-sided axial grid can have mathematically defined cell faces, but this component unconditionally indexes both positive and negative axial subsets and therefore does not support it. `vx=0` is mathematically valid for cell geometry and passed the geometry check; both transport solvers separately reject a zero axial center and require positive and negative velocities, an even `vx` count, and symmetry ([H](../../KN1DPy/kinetic_h.py#L1522), [H](../../KN1DPy/kinetic_h.py#L1558), [H2](../../KN1DPy/kinetic_h2.py#L1861)).
- **Proposed resolution:** Formally adopt an input contract before changing production code. Candidate contract: 1-D finite arrays; at least two strictly increasing radial centers, all positive; at least two strictly increasing axial centers. Separately decide whether this geometry class should support one-sided `vx`; do not conflate that geometry decision with transport’s need for both signs. Reject invalid inputs with documented `ValueError` messages. Preserve zero `vx` in geometry if supported; keep solver-specific restrictions in solver validation.
- **Closure criteria:** Adopt and document the contract; add deterministic validation before indexing/arithmetic; verify invalid inputs raise the documented exception; verify mathematically valid zero-`vx` geometry; verify unsupported one-sided geometry has documented behavior; rerun A1 and A2 requirements and record passing evidence.
- **Resolution commit:** None.

### NUM-002: Atomic outer iteration has no iteration cap

- **Date identified:** 2026-12-09
- **Priority:** Critical
- **Status:** Open; pending solver-control verification.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L390), [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L462).
- **Related verification requirements:** D solver control and convergence; E integrated behavior.
- **Description and evidence:** The outer seed iteration is `while True` and exits on a density-change criterion when iteration is enabled. `max_gen` bounds collision generations, not this outer loop.
- **Potential consequences:** A case that does not meet the criterion may run indefinitely or consume unbounded computation.
- **Proposed resolution:** Add an explicit outer-iteration limit, history, and explicit nonconvergence outcome.
- **Closure criteria:** A controlled nonconvergent production iteration terminates at the configured cap and reports nonconvergence; a controlled convergent case terminates at the expected criterion. Any test that could enter this loop must have an external timeout until an internal cap is implemented.
- **Resolution commit:** None.

### NUM-003: Molecular outer iteration has no iteration cap

- **Date identified:** 2026-12-09
- **Priority:** Critical
- **Status:** Open; pending solver-control verification.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L411), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L492).
- **Related verification requirements:** D solver control and convergence; E integrated behavior.
- **Description and evidence:** The molecular seed loop uses `while True`; its density-change termination check exists only inside `if fH2_iterate`, with no `else: break`. A synthetic no-collision run with `fH2_iterate=False` did not terminate during Package C harness development and had to be stopped. `max_gen` limits collision generations, not this outer loop. The C harness therefore enabled the convergence guard and stubbed generation accumulation to exercise the production zero-generation sweep.
- **Potential consequences:** Nonconvergent molecular iteration has no iteration-count bound.
- **Proposed resolution:** Add an explicit outer-iteration limit, history, and explicit nonconvergence outcome.
- **Closure criteria:** Controlled convergent/nonconvergent cases terminate and report correctly at the criterion or cap. Tests must have an external timeout until the missing non-iteration exit/cap is fixed.
- **Resolution commit:** None.

### NUM-004: Coupled solver has no iteration cap

- **Date identified:** 2026-12-09
- **Priority:** Critical
- **Status:** Open; pending solver-control verification.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kn1d.py`](../../KN1DPy/kn1d.py#L318), [`kn1d.py`](../../KN1DPy/kn1d.py#L408).
- **Related verification requirements:** D solver control and convergence; E integrated behavior.
- **Description and evidence:** The coupled H/H2 loop is `while True` and exits when normalized H2 density changes satisfy `truncate`. No coupled-loop maximum is visible.
- **Potential consequences:** A coupled case that does not reach the density threshold can run indefinitely.
- **Proposed resolution:** Add a coupled iteration cap and explicit convergence status/history.
- **Closure criteria:** Synthetic or controlled coupled cases demonstrate both bounded convergence and bounded nonconvergence. Tests must have an external timeout until the coupled-loop cap is implemented.
- **Resolution commit:** None.

### NUM-005: Density-only stopping may permit false convergence

- **Date identified:** 2026-12-09
- **Priority:** Critical
- **Status:** Open; pending investigation.
- **Evidence classification:** Suspected defect requiring verification.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L462), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L492), [`kn1d.py`](../../KN1DPy/kn1d.py#L404).
- **Related verification requirements:** D solver control and convergence; C transport residuals; E integrated behavior.
- **Description and evidence:** Inner and coupled stopping conditions use maximum normalized density change. This does not directly bound distribution-function change, other moments, or the transport residual. Package D review found no clean rate-independent production iteration interface exposing these metrics for independent comparison. No false-convergence case has been demonstrated; this remains a risk, not a confirmed defect.
- **Potential consequences:** Solver could meet its density criterion while other numerical quantities remain materially unconverged.
- **Proposed resolution:** Compare density stopping with distribution, flux/moment, and equation-residual criteria on controlled problems; adopt a documented criterion that matches the required outputs.
- **Closure criteria:** After an iteration operator/residual interface exists, synthetic cases quantify the relationship between the current density metric and independent residuals; accepted tolerances are formally documented and tested.
- **Resolution commit:** None.

### NUM-006: Numerical diagnostics may divide by zero

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; pending zero-scale investigation.
- **Evidence classification:** Suspected defect requiring verification.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L1300), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L1631), [`kn1d.py`](../../KN1DPy/kn1d.py#L384).
- **Related verification requirements:** A3 quadrature; A4 moments; C balances; D convergence.
- **Description and evidence:** Several normalized residuals divide by a maximum magnitude, and the coupled source adjustment divides by `dEHdSI`. There is no universal zero-denominator guard at these sites. Solver diagnostics are additionally gated by both `compute_errors` and `debrief` (related to NUM-012), limiting independent convergence-residual verification. Whether physically valid or intended degenerate cases reach zero has not been systematically established.
- **Potential consequences:** Diagnostics or solver updates may yield NaN/Inf or misleading residuals for zero-source or degenerate cases.
- **Proposed resolution:** Enumerate denominators, define zero-scale semantics, and add explicit finite/zero handling where required.
- **Closure criteria:** Synthetic zero and near-zero cases have finite, documented outcomes; ordinary nonzero reference cases preserve expected results.
- **Resolution commit:** None.

### NUM-007: Fixed normalized velocity cutoff has unquantified truncation error

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; awaiting A2/A4 cutoff verification.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L240).
- **Related verification requirements:** A2 velocity grid generation; A4 distribution functions and moments; A5 normalization.
- **Description and evidence:** The production velocity-grid builder uses a fixed normalized `vmax=3.5`. The implementation fact is confirmed; the magnitude and operating envelope of truncation error are not yet established by the systematic suite. Task D's saved C-Mod and MAST-U 293 K molecular wall Maxwellians have negligible finite-face versus infinite-domain analytic differences at the recorded precision, because their Gaussian tails decay well before the outer faces. This bounds only these narrow wall distributions; it does not resolve cutoff error for broader, hotter, or drifting distributions.
- **Potential consequences:** High-temperature, drifting, or otherwise broad distributions may have unresolved tails and biased moments.
- **Proposed resolution:** Measure cutoff sensitivity against analytical finite-domain references and representative synthetic distributions; decide whether cutoff should be configurable or profile dependent.
- **Closure criteria:** Document a verified range of cases and error bounds using adopted criteria, or implement and verify an improved cutoff policy.
- **Resolution commit:** None.

### NUM-008: Raw cylindrical remapping overlap coefficient

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Resolved in the production overlap seam; scientific review and correction completed.
- **Evidence classification:** Independent analytic integral and controlled numerical comparisons. See the [NUM-008 assessment](numerical_verification.md#num-008-cylindrical-remapping).
- **Production source location:** [`_raw_velocity_projection`](../../KN1DPy/interp_fvrvxx.py#L92); [destination annular measure](../../KN1DPy/make_dvr_dvx.py#L57); [legacy IDL numerator](../../IDL/interp_fvrvxx.pro#L161).
- **Related verification requirements:** B interpolation and distribution remapping; A3 quadrature.
- **Description and evidence:** Integrating `2πr dr dvx` over an intersection gives `π(r_hi²−r_lo²) Δvx`, not `2π(r_hi²−r_lo²) Δvx`. The stored distribution is per normalized velocity volume: the use of scaled destination faces already supplies the cubic coordinate Jacobian. Do not add another thermal-speed factor.
- **Production resolution:** `_raw_velocity_projection` now defaults to `π`, while retaining `overlap_factor=2π` as a private, explicit historical diagnostic option. Both [IDL](../../IDL/interp_fvrvxx.pro#L161) and the original Python implementation used `2π`.
- **Potential consequences:** The raw intermediate is wrong even when the final distribution agrees. Cancellation requires downstream operations to preserve the relative scaling and to apply density normalization.
- **Resolution:** Change only the private seam and public default numerator coefficient to π. Explicit 2π remains available for historical characterization. Do not bundle support, density policy, moment feasibility, or positivity changes.
- **Closure criteria:** Independent overlap-volume cases establish exact cell contributions and conservation behavior; any discrepancy is resolved and documented.
- **Resolution commit:** None.

### NUM-009: Density renormalization may conceal remapping errors

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; quantitative guard, truncation and compensation-stage behavior established; scientific policy recommendation pending approval.
- **Evidence classification:** Confirmed masking of a raw coefficient error and restoration of truncated content, not a conclusion that matching full source density is always undesirable.
- **Production source location:** [`interp_fvrvxx.py`](../../KN1DPy/interp_fvrvxx.py#L248), [`interp_fvrvxx.py`](../../KN1DPy/interp_fvrvxx.py#L257).
- **Related verification requirements:** B interpolation and distribution remapping; A3 quadrature; A4 moments.
- **Description and evidence:** After projection/correction, the code interpolates source density and rescales destination distributions. Python and original IDL both use one global minimum positive distribution value and `tot > min_tot` per spatial plane. For a constant positive distribution `f=c`, the guard reduces to `cV>c`, or `V>1`, where `V` is normalized destination velocity-space volume. At strict equality, it skips rescaling. All-zero and all-negative distributions do not enter the guard. A global minimum may be much larger than a low-density plane, preventing that plane from rescaling. Thermal normalization changes `V_b = V_a/s³` and `f_b=s³f_a`; the production grid examples s=0.5,1,2 preserve physical density while the guard outcomes are true, true,false for constant distributions. The production relevance of volumes below one is not established.
- **Density guard and failure handling resolved:** `_density_rescale_decision` replaces the positive-minimum threshold with target/current finiteness, roundoff-scaled already-satisfied detection, signed-cancellation separation, finite positive scale/overflow/underflow checks and a post-rescale density check. `correct=0` skips rescaling. Rejected required rescaling raises `DensityRescaleError` with status, spatial plane, target/current density and reliability context; ordinary warning filters cannot suppress it. Negative individual cells with reliable positive integrated density remain NUM-020 data, not NUM-009 exceptions. NUM-009 remains partially open for velocity-domain truncation, coverage reporting and distribution-fidelity questions.
- **NUM-008 connection:** In the partial-domain comparison, π retained 34.8742 of 38.0477 m⁻³ at the first supported plane; after compensation 34.8789 remained, and uniform density rescaling restored 38.0477. Final momentum and energy were about 0.0134% below the full source. In the small-volume identical-grid counterexample, π and 2π retained 0.0108573442 and 0.0217146884 density units, respectively; compensation was a no-op and both guard branches skipped rescaling. This demonstrates incomplete historical cancellation and a separate guard limitation, not sufficient evidence that ordinary production grids are affected.
- **Potential consequences:** A density-only remap check could pass while distribution shape or flux/energy moments are wrong.
- **Proposed resolution:** Verify projection, moment compensation, and density correction as separate stages on synthetic distributions.
- **Closure criteria:** Independent tests report pre/post-correction density and moment errors and demonstrate which invariants each stage preserves.
- **Resolution commit:** None.

### NUM-010: Angular quadrature uses a fixed five-point rule

- **Date identified:** 2026-12-09
- **Priority:** Medium
- **Status:** Open; pending convergence study.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L114), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L124).
- **Related verification requirements:** C redistribution/transport; E integrated numerical verification.
- **Description and evidence:** Both solvers fix `ntheta=5` and construct their angular samples and equal weights in class attributes. Accuracy versus angular resolution has not been quantified independently.
- **Potential consequences:** Angular integration error may affect collision redistribution and conservation.
- **Proposed resolution:** Add a controlled angular quadrature refinement study using synthetic smooth integrands and conservation invariants.
- **Closure criteria:** Establish convergence and an accepted angular integration error, or replace the rule with a verified alternative.
- **Resolution commit:** None.

### NUM-011: Interpolation boundary policies are inconsistent

- **Date identified:** 2026-12-09
- **Priority:** Medium
- **Status:** Preflight and optional coverage implementation complete; field-specific spatial policy and per-call instrumentation remain open. Pending scientific review of the implementation.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`utils.py`](../../KN1DPy/utils.py#L241), [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L118), [`kn1d.py`](../../KN1DPy/kn1d.py#L251).
- **Related verification requirements:** A6 spatial grid generation; B interpolation and remapping; E integration.
- **Description and evidence:** `interp_1d` does not default to NaN fill; SciPy `interp1d` defaults raise `ValueError` outside the source domain. NaN requires explicit `bounds_error=False, fill_value=np.nan`. Call sites use linear extrapolation where continuous physical profiles are needed, and `np.interp(..., left=0, right=0)` or zero arrays where unsupported sources are intended to contribute zero. NUM-008 established that center-derived `x_bound` selects spatial planes, face overlap determines raw velocity retention, and center ranges feed warnings or can reject a public remap. For source `vr=[0.5,1.5]` and destination `[1.6,1.8]`, face overlap exists but no destination center lies in the source center range, so the public preflight raises. This is a separate boundary-policy issue, not evidence that face overlap is wrong.
- **NUM-011 finding:** No universal spatial interpolation defect was demonstrated. Endpoint values and in-domain nonuniform-grid linear interpolation pass. Extrapolation can become negative for a nonnegative but linearly decreasing profile, so extrapolation is not universally valid for density/source-like quantities. `nHPA`, `THPA`, `SideWallH`, `nHP`, `Sion` and similar endpoint-zero paths should retain field-specific semantics; temperature and source fields require special care rather than automatic NaN or zero assumptions.
- **Velocity-warning finding:** The warning criterion compares boundary distribution values to `0.005*global_peak`. Independent face moments demonstrate both a small-boundary false negative and a large-boundary false positive. It is not an omitted particle/momentum/energy metric. Saved C-Mod/MAST-U evidence shows H→H2 fHM truncates substantial geometric source support while absolute content retained is often high, whereas fH2A/fSHA common support is nearly complete. These are final-distribution-state estimates, not per-call loss measurements.
- **Production implementation:** `_face_support_bounds` replaces only the velocity-center preflight. It preserves the public array API and spatial `x_bound`/`interp_1d` behavior. `_positive_face_overlap` is used as a diagnostic only. `_velocity_coverage` is available only with `coverage=True` and returns exact-face, pre-compensation source/retained moments plus center-weighted comparisons without changing ordinary array returns. No separate disjoint-domain exception is retained; disjoint/unreachable density cases fall under NUM-009 `DensityRescaleError` where positive target density meets zero current density.
- **Preflight finding:** Synthetic source radial/axial faces can overlap while no destination center lies inside the source center range, so the public `_get_interpolation_bounds` center preflight can reject a geometrically valid projection. Retained C-Mod/MAST-U H/H2 saved meshes showed at least one center overlap for every completed fHM/fH2A/fSHA stage checked. Thus the defect is genuine for generalized grids but not observed in retained representative meshes.
- **Integrated warning finding:** Independent face moments demonstrate false-negative and false-positive boundary-warning cases. The 0.005 global-peak rule measures boundary distribution value, not omitted particle/momentum/energy. The retained C-Mod/MAST-U fHM geometric common fractions were 2.657%, 3.943%, 6.039% and 3.212% in available Janev/AMJUEL saved comparisons, but absolute content retention was high, so geometry alone is not a numerical defect criterion.
- **Admissibility sweep:** 1,225 production-style grid pairs from the existing `create_vr_vx_mesh` constructor found no radial or axial face-disjoint pair; 40 pairs had face overlap while no destination center lay in the source center range. All 40 occurred in extreme 1–100 eV-style temperature ratios. Reciprocal 1↔100 eV public remaps were finite and density-conserving within `1e-10` relative tolerance.
- **Verification:** 10 NUM-011 tests pass. The complete suite reports 447 passes, 13 known NUM-001/NUM-015 failures, 17 warnings, 1 optional skip and all 48 snapshots. Historical center-range boundary warning support is restored; no warning is suppressed solely to change the warning count. No snapshot or regression reference changed.
- **Potential consequences:** Boundary behavior may vary across fields or call paths and affect conservation or endpoint values.
- **Proposed resolution:** Inventory field-specific boundary semantics and make policies explicit at call sites or through named options.
- **Closure criteria:** Synthetic in-domain and out-of-domain cases verify documented behavior for every policy used in transport/remapping paths.
- **Resolution commit:** None.

### NUM-012: Error diagnostics depend on verbosity

- **Date identified:** 2026-12-09
- **Priority:** Medium
- **Status:** Open; pending diagnostics API design.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L186), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L198).
- **Related verification requirements:** C transport residuals and balances; E integrated verification.
- **Description and evidence:** Both classes assign `self.compute_errors = (compute_errors and debrief)`, coupling diagnostic computation to the debrief/verbosity flag.
- **Potential consequences:** Callers may request diagnostics but receive none unless they also enable verbose output; machine-readable numerical verification is harder.
- **Proposed resolution:** Separate diagnostic computation and result exposure from logging/verbosity.
- **Closure criteria:** Diagnostics can be requested without printing; values are returned in a stable result object and tested on synthetic balances.
- **Resolution commit:** None.

### NUM-013: H2 solver default distribution construction is suspect

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; pending direct API verification.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L344).
- **Related verification requirements:** C kinetic transport; E integrated verification.
- **Description and evidence:** When `fH` is omitted, `run_procedure` assigns `np.arange((nvr, nvx, nx))`, passing a tuple as the `arange` limit rather than constructing a zero array with the expected 3-D shape. This source expression is present; its public-path behavior has not been included in the new systematic verification.
- **Potential consequences:** The default argument path may raise before solving or provide a value with an unintended shape.
- **Proposed resolution:** Confirm the call behavior and replace the default with an explicitly shaped zero distribution if that is the intended contract.
- **Closure criteria:** A direct call omitting `fH` reaches the solver with shape `(nvr,nvx,nx)` and produces the documented zero-seed behavior.
- **Resolution commit:** None.

### NUM-014: Remapping compensation retry loop is unbounded

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; pending infeasible-target investigation.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`interp_fvrvxx.py`](../../KN1DPy/interp_fvrvxx.py#L221), [`create_shifted_maxwellian.py`](../../KN1DPy/create_shifted_maxwellian.py#L7).
- **Related verification requirements:** B remapping; D solver control.
- **Description and evidence:** The remapper repeatedly calls `compensate_distribution` in `while True` until its returned scalar `s >= 1`. There is no retry cap or infeasible-target outcome. The time-bounded [NUM-008 study](numerical_verification.md#num-008-cylindrical-remapping) observed multiple limiter retries and returns with signed distributions, including infeasible targets. Return of `s=1` does not certify density, positivity or realizability. The sampled cases returned; this does not prove termination in general.
- **Potential consequences:** Infeasible or numerically unreachable moment targets could stall a remap indefinitely.
- **Proposed resolution:** Establish attainable-target conditions; add a bounded iteration strategy and explicit failure result if needed.
- **Closure criteria:** Feasible and infeasible synthetic targets terminate deterministically, preserve documented constraints, and report nonconvergence explicitly.
- **Resolution commit:** None.

### NUM-015: Temperature-normalization convention requires scientific assessment

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open numerical-method assessment; legacy IDL-compatible convention restored. Neither convention has demonstrated superior numerical accuracy.
- **Evidence classification:** Confirmed convention and numerical sensitivity; scientific requirement unresolved, not a confirmed implementation defect.
- **Production source location:** [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L238).
- **Related verification requirements:** A2-04 energy-bin insertion; A2-05 temperature normalization; A5 normalization and dimensional consistency.
- **Sequencing constraint:** Resolve before HYDHEL charge-exchange integration.
- **Description and evidence:** Reproduced the unchanged `test_energy_bins_do_not_change_ion_temperature_normalization`: `Ti=[1,4]`, `E0=[1.5,2.5]` returns `Tnorm=2.25`, while the asserted profile mean and no-bin result are `2.5`; the assertion fails by `0.25`. Production concatenates positive `E0` values to `Ti` before `np.nanmean`. The test asserts a profile-only scientific requirement that has not been adopted; it is retained unmodified as an explicit known failure. The former docstring described `Tnorm` as the average of `Ti` without explaining the augmentation; current documentation records the legacy convention.
- **Normalization impact:** For atomic hydrogen (`mu=1`) in this reproduction, the augmented mean gives `vth=20761.678 m/s` rather than `21884.731 m/s`, a ratio of `sqrt(2.25/2.5)=0.948683` (5.13% lower). At a fixed dimensionless velocity coordinate, physical speed scales as `sqrt(Tnorm)` and kinetic energy as `Tnorm` (10% lower here). The inserted target coordinate is `v0=sqrt(E0/Tnorm)`, so its physical speed `v0*vth=sqrt(2*Q*E0/(mu*H_MASS))` remains at the requested energy; in this example the two E0 target speeds agree to roundoff despite their different dimensionless coordinates. The existing `minTi`/`maxTi` mesh grading also uses the augmented array, so targets outside the plasma-temperature range can change the base-grid spacing independently of the normalization effect.
- **Potential consequences:** With the normalized distribution held fixed, the explicit flux, pressure, and heat-flux moment prefactors scale as `vth`, `vth**2`, and `vth**3`; the example ratios are approximately `0.9487`, `0.9`, and `0.8538`. The solver's normalized ionization and recombination frequencies divide `ne*sigv` by `vth`, while their operator/source terms multiply by `vth`, so that explicit normalization cancels for fixed plasma rates and density. CX relative energies and cross-section matrices depend on `vth**2` times normalized relative-speed squares. Integrated impacts were measured in the retained comparisons.
- **Profile-only experiment:** Used `Tnorm=nanmean(Ti_profile)` after the profile's `Tmax` cutoff while retaining E0 in the separate min/max grading array. This was an experiment, not an accepted correction, and is preserved independently in [`num015_normalization_experiment.py`](../../scripts/num015_normalization_experiment.py). Production now again uses the IDL-compatible augmented mean.
- **Verification:** The historical experiment passed the original assertion but changed 29 regression snapshots; the full experimental suite had **213 passed, 41 failed, 17 warnings**. Following restoration, the complete suite has **242 passed, 13 failed, 17 warnings**: the 12 established NUM-001 failures and the unchanged unresolved NUM-015 assertion. All 48 regression cases, including all 29 previously changed, pass without reference updates. Relative to the pre-NUM-015 baseline of 234 passed and 13 failed, eight added cases pass: four explicitly exercise the isolated profile-only experiment, and four test legacy normalization or physical energy/isotope behavior.
- **Integrated verification:** Standard MAST-U and C-Mod cases have no configured atomic extra bins; the molecular mesh still receives its built-in E0 targets. The controlled MAST-U run adds atomic `[20, 100, 500] eV` bins. All before/after runs converged with finite outputs. The two interpolation-support warnings and the viscosity cross-section warning remain. Detailed numerical changes and figures are recorded in the NUM-015 development-log entry and ignored `Results/num015_thermal_normalization/`.
- **Regression-impact assessment:** Re-ran the three existing regression cases against unchanged snapshots: **29 of 48** dimensionful, one-dimensional float64 output profiles exceed `rtol=atol=1e-3` (C-Mod 9, DIII-D 10, MAST-U 10). All shapes match; per-field absolute/relative errors, tolerance ratios and classifications are in ignored `Results/num015_thermal_normalization/regression_impact/snapshot_differences.csv` and `regression_impact_summary.md`.
- **Legacy implementation check:** The locally available IDL routine appends positive E0 targets to `_Ti`, applies Tmax to that augmented array, and computes `Tnorm=total(_Ti)/n_elements(_Ti)` ([`create_vrvxmesh.pro`](../../IDL/create_vrvxmesh.pro#L54-L62)). Thus the profile-only correction deliberately diverges from both IDL and the previous Python implementation; the regression snapshots match the legacy behavior. This evidence does not establish whether the legacy convention is scientifically preferred.
- **Diagnostics and consistency:** The existing before/after logs provide global hydrogen-flux residuals (1.17e-4 to 6.93e-4 before; 1.30e-4 to 6.92e-4 after) and cross-species H2/H momentum residuals (2.66-4.07% before; 2.72-4.19% after). Detailed per-operator particle/energy diagnostics were disabled, and no global energy-closure diagnostic is recorded. The shared mesh function is used for both species and initial/final meshes; solver and Maxwellian thermal-speed expressions consistently use `sqrt(2 Q Tnorm/(mu m_H))`. Molecular H2 has built-in E0 targets, so standard-case normalization changes are an expected cross-species effect of the shared correction, not a separate formula mismatch.
- **Convention/resolution assessment:** A diagnostic-enabled C-Mod study compared both implementations at H2 `nv=6,12,18,24`, with fixed atomic resolution and separately fixed spatial meshes. Both converge in the outer iteration, but physical H2 profiles are not demonstrably velocity-converged: the `nv=18` to `nv=24` density change is 7.37% legacy and 7.08% profile, and CX energy-transfer change is 15.19% and 14.61% (peak-scaled). Neither convention shows a consistent numerical advantage. The two physical velocity domains differ, and edge-cell weights do not bound truncation error; common-domain convergence remains unverified. Atomic distribution values are negative under both conventions at the peak-density location, with maximum local quadrature-weighted negative fractions of 3.46–4.21%; this also occurs in the retained baseline runs. Detailed diagnostics and limitations are recorded in the NUM-015 development log and ignored `Results/num015_normalization_assessment/final_assessment/`.
- **Closure criteria:** Adopt a scientifically justified normalization requirement; investigate velocity resolution, finite-domain truncation and the separate NUM-020 positivity issue; assess conservation and agreement on controlled common physical domains; decide separately whether E0 should affect `minTi`/`maxTi` grading. Before HYDHEL CX integration, verify normalized reaction frequencies and physical CX energies under the adopted convention. Do not update references without approval.
- **Resolution commit:** None.

### NUM-016: Remapping correction returns nonfinite distributions

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Resolved; correction and verification complete.
- **Evidence classification:** Confirmed by testing.
- **Production source location:** [`interp_fvrvxx.py`](../../KN1DPy/interp_fvrvxx.py#L221), [`create_shifted_maxwellian.py`](../../KN1DPy/create_shifted_maxwellian.py#L152), [`create_shifted_maxwellian.py`](../../KN1DPy/create_shifted_maxwellian.py#L154).
- **Related verification requirements:** B identity remapping and normalization remapping; A3-A5 physical moment preservation. NUM-008 and NUM-009 are related hypotheses, not confirmed by this result.
- **Sequencing constraint:** Resolve before extensive integrated scientific comparisons. A single representative model comparison does not constitute that broader verification.
- **Description and evidence:** The original failures came from a signed `-0.0` maximum limiter ratio: its reciprocal became `-inf`, and `-inf * 0` generated NaNs. The identity case affected all 288 velocity cells at its first spatial point; the changed-normalization case affected all 288 cells at all three points, making density, flux, mean velocity, pressure, and temperature moments nonfinite there. The correction now returns the original slice when moment residuals are within a scale-derived accumulation bound and applies the positivity scale only when the maximum ratio exceeds one. Nonfinite limiter ratios raise `FloatingPointError`.
- **Tolerance rationale:** The no-op bound uses `gamma_n = n*eps/(1-n*eps)`, with `n` equal to the velocity-space term count plus four arithmetic operations. It is scaled by the absolute sum of the moment contributions and the target/current moment magnitudes, so cancellation near zero flow does not make the bound vanish. It represents floating-point accumulation error, not a physical or fit tolerance.
- **Verification:** The focused compensation/remapping/Maxwellian moment run passed **15 tests**, including identity and normalization remapping, near-zero flow, genuine correction and positivity limitation. The complete suite passed **234 tests**; the **13 failures** are the remaining known NUM-001 geometry cases (12) and NUM-015 normalization case (1), with both former NUM-016 failures passing. MAST-U and C-Mod before/after simulations converged with finite results; every raw H, H2 and mesh NPZ array compared bit-identical, and their meshes and iteration diagnostics were unchanged.
- **Boundary-warning relationship:** The MAST-U and C-Mod `max(Xa)` and `min(Vra)` warnings come from `_test_bounds` after the correction step. With `do_warn=0.005`, they indicate a non-negligible value at the edge of the interpolation support, where values beyond support are set to zero. The recorded simulations converged with finite outputs. These truncation warnings are distinct from the signed-zero limiter failure, though their independent particle/energy-moment impact remains unquantified.
- **Potential consequences:** The confirmed limiter failure contaminates all distribution moments at affected spatial samples and can propagate NaNs into solver calculations. Separately, interpolation-support truncation may alter particle and energy moments when warned boundary values are non-negligible.
- **Resolution:** The signed-zero case returns a finite distribution with scale one; genuine corrections retain the existing algorithm, including nonnegative output when limited. Identity and equivalent-normalization references pass without changing tolerances. The MAST-U/C-Mod support warnings remain documented and were not suppressed or corrected.
- **Resolution commit:** `c2eb6daba9416b83144b1af2bc517d23c4f00891`.

### NUM-017: ADAS mesh estimate falls back to Janev

- **Date identified:** 2026-12-10
- **Priority:** Medium
- **Status:** Resolved; correction approved and verification complete.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L87), [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L153), [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L962).
- **Related verification requirements:** A03.2 ionization configuration verification and A03 database integration.
- **Description and evidence:** The original implementation used Janev `sigmav_ion_h0` for both `"adas"` mesh estimates even though `KineticH._init_sigv` selects ADAS SCD. A targeted test reproduced the mismatch before the fix (`['janev', 'janev']`). The current worktree dispatches ADAS SCD at both estimates and verifies the input and interpolated density/temperature profiles. A representative MAST-U before/after comparison completed successfully; see the 2026-12-14 development-log entry.
- **Potential consequences:** Mesh extent and optical-depth scaling can differ from the coefficient used by the kinetic operator.
- **Proposed resolution:** Correct the ADAS mesh estimates to use ADAS SCD without changing the operator or unrelated legacy model behavior.
- **Closure criteria:** A coefficient-switch test demonstrates ADAS SCD selection in both mesh estimates and alignment with the solver path, with any deliberate mesh-only approximation documented.
- **Sequencing constraint:** Satisfied; representative integrated ionization verification was completed before this correction.
- **Resolution commit:** `502bd93d02e46e2458d66c289430407e6e83d304`.

### NUM-018: Full-CX matrix is initialized when CX is disabled or in simple mode

- **Date identified:** 2026-12-10
- **Priority:** Low
- **Status:** Open; optimization/lazy-initialization pending.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L892), [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L1028).
- **Related verification requirements:** A03.2 CX baseline verification and future HYDHEL integration.
- **Description and evidence:** `_init_static_internals` calls `_init_sig_cx` unconditionally. The full `SIG_CX` matrix is therefore constructed if `H_P_CX=False` and even when `SIMPLE_CX=True`.
- **Potential consequences:** Unnecessary work and an unnecessary cross-section evaluation in configurations that do not use the full matrix.
- **Proposed resolution:** Make full-matrix initialization conditional on full-CX activation, if future profiling or HYDHEL loading behavior establishes that it is needed.
- **Closure criteria:** Disabled/full-CX mode tests confirm that cross-section evaluation occurs only in the full-CX path; simple-CX behavior remains unchanged.
- **Resolution commit:** None.

### NUM-019: Johnson–Hinnov recombination coefficient units are undocumented consistently

- **Date identified:** 2026-12-14
- **Priority:** Medium
- **Status:** Open; scientific unit verification required.
- **Evidence classification:** Confirmed documentation and usage discrepancy.
- **Production source location:** [`johnson_hinnov.py`](../../KN1DPy/rates/johnson_hinnov/johnson_hinnov.py#L158), [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L1010).
- **Related verification requirements:** AMJUEL recombination integration and future cross-model scientific comparisons.
- **Description and evidence:** `Johnson_Hinnov.jhalpha_coef` documents its return as `m^-6 s^-1`, while the kinetic solver stores that value as a recombination coefficient and uses it in `Internal.Rec = ne * coefficient / vth`, followed by the density-product recombination source. This is a confirmed inconsistency between the method's stated units and the solver's usage; the correct interpretation of the original Johnson–Hinnov data has not been independently established.
- **Potential consequences:** Johnson–Hinnov recombination source magnitudes and cross-model comparisons may use an incorrect unit interpretation.
- **Proposed resolution:** Trace the tabulated quantity and any required density scaling to the original Johnson–Hinnov source, independently verify dimensions and representative values, then update the method documentation or solver conversion as justified.
- **Closure criteria:** Source provenance establishes the returned quantity's units; a numerical check verifies any conversion; focused rate and operator tests demonstrate dimensionally consistent source behavior.
- **Resolution commit:** None.

### NUM-020: Negative atomic distribution values in integrated C-Mod runs

- **Date identified:** 2026-12-15
- **Priority:** High
- **Status:** Open; principal mechanisms and signed moment contributions established, correction not yet implemented.
- **Benchmark baseline:** C-Mod and MAST-U standard/instrumented AMJUEL/Janev runs at existing grids completed. Standard and instrumented final H/H2 arrays are exactly equal in each case; MAST-U uses 204 H and 147 H2 spatial planes, while C-Mod uses 59 and 52. Peak RSS could not be established from the Windows child process API and is explicitly unavailable.
- **Evidence classification:** Confirmed by instrumented C-Mod runs, historical comparison, and independent positive-moment feasibility calculations; a general error bound is not established. [NUM-008](numerical_verification.md#num-008-cylindrical-remapping) replayed both feasible and infeasible captures. Correcting the raw prefactor is not a positivity fix: binary rescaling reproduced the signed output, and targets inside the nonnegative hull can still yield negative cells.
- **Related verification requirements:** Distribution positivity; velocity and spatial convergence; particle, momentum and energy moments. NUM-015, NUM-016 and interpolation-support warnings are related contexts, not established causes.
- **Evidence:** In the tightly converged fixed-spatial C-Mod study, H2 `nv=6,12,18,24` and H `nv=10` were run under both normalization conventions. The atomic distribution minimum divided by its maximum absolute value ranges from -1.811% to -1.481%; 0.415–0.449% of all saved atomic velocity-space/spatial cells are negative. At `x=0.0033028283 m`, where local H density equals its spatial peak, 8.5–9.0% of velocity cells are negative and the maximum local quadrature-volume-weighted negative fraction is 3.456–4.203% of the absolute distribution weight. For legacy `nv=6`, these values are -1.698%, 0.415% overall, 8.5% locally and 3.953% weighted; profile-only gives -1.481%, 0.424%, 8.5% and 3.456%. Definitions, all eight runs and reproducible analysis are in the NUM-015 verification record and ignored `Results/num015_normalization_assessment/checkpoint_analysis/negative_values.csv`. The prior legacy and profile `nv=6` runs also contain negative values.
- **Historical origin:** With identical Janev ionization/recombination, C-Mod inputs and `grid_fctr=0.1`, every saved H, H2 and mesh array is bit-identical at pre-atomic `fa86f8a`, pre-NUM-016 `2e0a72c`, post-NUM-016 `c2eb6da`, and current `0f8c3ad`. Thus the observed negative H distribution predates atomic development and was not introduced or amplified by those changes in this comparison. With ADAS, NUM-017 changes the atomic mesh and the minimum/peak from -1.381% to -1.422%; it is not the origin. IDL has the same explicit negative-allowance branch and an unbounded shifted-Maxwellian correction, but IDL was not executed.
- **Mechanisms:** The first substantial negative observed in the AMJUEL run is produced by `assume_pos=True` moment compensation in the H2-H2 collision shifted Maxwellian; the captured target is feasible on its grid. Subsequently, positive H2 and atomic-source distributions become negative during H2-to-H remapping when the second radial row is empty and `allow_neg=True` disables the positivity limiter. The first atomic first-flight negative comes from the already-negative remapped source; the corresponding incoming distribution is zero and the transport coefficient is positive. Other positivity problems in other cases remain possible.
- **Moment infeasibility:** At the captured remap location, the atomic-source target `Tnorm*<vr^2+vx^2>=3.263867 eV` is less than the minimum nonnegative value `4.972194 eV` on that H grid; the H2 remap target is `0.067811 eV` on the same grid. Nonnegative weights cannot match these targets exactly. A linear-program feasibility check confirms both are infeasible, while the first negative shifted-Maxwellian target is feasible. Exact positivity and exact target moments cannot generally both be demanded on the unchanged coarse grid.
- **Measured impact:** At the peak H density in the baseline AMJUEL case, negative cells contribute `-4.292%` of the signed density, `-30.17%` of signed particle flux/axial momentum, `-3.054%` of axial momentum flux, and `-10.53%` of kinetic energy. These are signed contributions to this numerical distribution, not estimates of physical-solution error. Both integrated densities stay positive; H2 has no negative saved cells in the baseline, and only roundoff-scale negative cells in the `nv=12` comparison.
- **Proposed direction:** Add a realizability check and a positivity-preserving, density/moment-conserving redistribution when the discrete moment target is feasible, including shifted Maxwellians and remapping. Where it is not feasible, refine or extend the low-speed grid, or explicitly report and scientifically approve a bounded moment mismatch; do not silently clip or claim exact conservation. The transport step's separate nonnegative-coefficient condition also requires verification. This is a proposal, not an implemented correction; feasibility, conservation, convergence, warnings, runtime cost and regression impact need tests.
- **Verification:** Full suite **242 passed, 13 known failures, 17 warnings**; all 48 regression snapshots pass without reference updates. Instrumented and uninstrumented H, H2 and mesh arrays are bit-identical. Detailed methods, commands, signed moments, resolution sensitivity, IDL comparison and limitations are in the NUM-020 numerical verification record and ignored `Results/num020_positivity/`.
- **Grid-feasibility follow-up:** Independent first-source integration confirms the original `3.263867 eV` atomic target and `4.972194 eV` minimum; the molecular energy scale is also correct. All audited baseline `fH2A` and `fSHA` remap targets are infeasible, while an experimental 0.03 eV atomic bin and finer H spatial grid render all audited targets feasible in that run. Feasible shifted-Maxwellian calls still generate substantial negative values, so grid coverage alone is insufficient. The cold-bin solution has large physical-profile changes and approximately twelvefold instrumented cost; no default grid or accuracy conclusion is approved.
- **Prototype and remaining work:** An offline constrained redistribution achieves positivity and density/momentum/energy matching on sampled feasible slices and reports infeasible slices explicitly; a simple positivity-limited correction fails exact moment preservation. Develop a robust and efficient constrained correction with explicit infeasibility handling, then assess low-speed-grid policy, conditioning, spatial/velocity/common-domain convergence, downstream transport and global conservation. Do not silently clip or relax moments. Detailed evidence, all-call counts, conservation limits and reproduction commands are in the NUM-020 grid-feasibility verification section.
- **Follow-up verification:** Seven diagnostic tests added; complete suite **249 passed, 13 known failures, 17 warnings**, with all 48 regression snapshots passing. No production algorithm, default mesh, reference or tolerance changed.
- **Transport and compensation follow-up:** Both-direction audits found positive transport attenuation in the standard and 1 eV C-Mod runs; the intentionally under-refined 0.03 eV mesh violated the spacing condition and was rejected. The first traced NUM-020 atomic negative remains attributable to an already-negative remapped source, not a negative spatial attenuation factor. A selective same-grid L2 shifted-Maxwellian projection corrected 1,189 substantial negative slices and preserved their target moments to `1.33e-15` normalized residual; the baseline grid explicitly produced an infeasible target. Remapping was unchanged, and the experiment does not establish a general solution. See the transport-robustness verification record; the distinct one-direction guard limitation is NUM-021.
- **Compensation-boundary follow-up:** The 1,378 shifted slices previously described as small include H2 negative particle and energy weights up to `1.48e-13` and `1.08e-12` of their absolute per-slice weights. This does not prove roundoff or bound global errors. Strict hull checking now reports ambiguous near-boundary targets explicitly; feasible near-boundary examples can still fail to converge, with active-set conditioning up to `1e36` or singular. Captured feasible remap slices admit positive L1 and L2 solutions but exhibit differing higher moments. A full cold-grid all-negative-trigger run projected 163 small-negative remaps, converged in eight iterations, and changed reported profiles by up to `2.40e-5` of their control peaks; unequal iteration histories limit attribution. A baseline-grid run stopped explicitly on an infeasible remap. Preserve NUM-016 no-op behavior and do not adopt the diagnostic trigger or solver as a production guarantee.
- **Final assessment:** An exact-rational active-set primal/KKT fallback resolves previously nonconvergent captured near-hull cases and differentiates exact binary64 infeasibility from optimizer failure, but leaves two sampled feasible boundary cases uncertified and cannot certify uncertainty in source moments. Scale-aware accumulation checks do not replace a physical budget for negative contributions. Configurable energy bins and spatial refinement can accommodate audited cold-grid targets in one case but have substantial cost and alter the grid/normalization. A general conditioned solver, accepted error budgets and coupled conservation/convergence verification remain required before production adoption.
- **Closure criteria:** Agree on handling of unrealizable targets, implement and independently verify positivity and conservation when feasible, quantify any explicitly accepted moment mismatch when infeasible, and verify velocity/spatial/domain convergence and collision/source behavior.
- **Resolution commit:** None.

### NUM-021: Spatial positivity guard omits negative velocity direction

- **Date identified:** 2026-12-15
- **Priority:** High
- **Status:** Resolved by the both-direction spatial positivity guard correction.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L1636), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L1945); corresponding original IDL checks are [`kinetic_h.pro`](../../IDL/kinetic_h.pro#L1054) and [`kinetic_h2.pro`](../../IDL/kinetic_h2.pro#L1104).
- **Evidence:** Both guards examine only `vx_pos`, even though the total collision loss may depend on signed velocity. With a one-cell asymmetric nonnegative loss, both guards pass while the negative-velocity transport coefficient is negative. The standard and 1 eV C-Mod audits did not exhibit this violation; the synthetic counterexample does not establish an observed C-Mod regression.
- **Potential consequences:** A negative-direction distribution can become negative from transport even with positive incoming values and sources, without triggering the intended guard.
- **Resolution:** Check every nonzero positive and negative axial velocity, using `2*abs(vx)/alpha_c` at each spatial endpoint and the minimum endpoint bound for each cell. The existing transport discretization, loss terms, explicit failure, and acceptance of equality remain unchanged; zero axial velocity remains outside the transport sweep. The IDL source only checks positive velocities and was not modified.
- **Verification:** Asymmetric negative-direction tests failed before and pass after the change. Focused transport/robustness tests cover symmetric and asymmetric loss, both upstream directions, nonuniform spacing, zero loss and the equality boundary; full-suite results are recorded in the NUM-021 verification entry.
- **Resolution commit:** NUM-021 guard correction checkpoint.

### NUM-022: Atomic mesh proxy does not bound complete kinetic transport loss

- **Date identified:** 2026-12-17
- **Priority:** Medium
- **Status:** Open; deferred numerical improvement. The existing kinetic guard remains authoritative and aborts when its transport condition is violated.
- **Evidence classification:** Confirmed difference between the mesh-spacing estimate and the later velocity-dependent kinetic loss; no production transport step was allowed to proceed past a failed guard.
- **Related verification requirements:** Atomic spatial mesh construction, reaction-model consistency, transport positivity, and spatial convergence. NUM-021 is resolved and is not reopened by this item.
- **Production source locations:** Atomic mesh proxy in [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L157); complete atomic loss assembly in [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L776); authoritative two-direction spacing check in [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L1720).
- **Evidence:** On the C-Mod example at the supplied H `grid_fctr=0.3`, the simple AMJUEL/HYDHEL, full Janev, and full AMJUEL/HYDHEL cases reach `dx/Max_dx` ratios of 1.043052, 1.031118, and 1.035406. The actual kinetic loss includes ionization, selected CX, H-P/H-H2/H-H elastic scattering, and wall loss; the mesh proxy estimates density-weighted ionization and a Maxwellian-averaged CX rate plus wall loss, then uses the minimum radial speed and a fixed safety/cap formula. At the limiting cells, H-P elastic contributions are 1.36–3.52e6 s^-1 and are absent from that atomic proxy. Runtime instrumentation confirms the selected atomic ionization and CX models are passed consistently to mesh construction and the kinetic operator. The historical guard failure mechanism is recorded at `fa86f8a`; NUM-021 did not introduce the current failures because the positive-velocity condition also fails.
- **Potential consequences:** A model-aware mesh can still fail the complete transport-resolution condition and stop before solving. Treating the mesh proxy as a bound would misstate solver admissibility. Refinement to factors 0.2, 0.15, and 0.1 passes these three cases, but at 0.2 the maximum profile difference from 0.1 is 12.70–16.15%, so passing alone does not establish convergence.
- **Proposed resolution:** Compare the estimator with the complete kinetic loss across supported atomic models and collision settings. Then assess a validated pre-solve refinement or estimator that provides a justified margin against the actual transport condition, without changing defaults or physical models until its cost, convergence, and model dependence are scientifically reviewed. Preserve the existing explicit guard failure.
- **Closure criteria:** Demonstrate consistent estimator/guard behavior across representative profiles, rate models, and enabled loss channels; verify refinement and spatial/velocity convergence; quantify runtime and profile sensitivity; preserve the explicit guard and existing defaults unless separately approved.
- **Resolution commit:** None.

## ARCH Issues

### ARCH-001: Particle mass is restricted to hydrogen/deuterium

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; species-extension design pending.
- **Evidence classification:** Confirmed implementation limitation.
- **Production source location:** [`constants.py`](../../KN1DPy/common/constants.py#L3), [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L1554), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L1897).
- **Related verification requirements:** A5 normalization; future helium/argon work.
- **Description and evidence:** Mass formulas use `H_MASS` and multiplier `mu`; solvers restrict `mu` to 1 or 2. This encodes hydrogen/deuterium assumptions.
- **Potential consequences:** New atomic species cannot be represented by an explicit species mass and corresponding model through the current contract.
- **Proposed resolution:** Define species metadata with mass and relevant model parameters, then separate neutral mass from molecule/ion assumptions.
- **Closure criteria:** Dimensionless and dimensional scaling is verified for more than the existing hydrogenic mass options without altering current results outside adopted tolerances.
- **Resolution commit:** None.

### ARCH-002: Numerical transport is coupled to atomic physics

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Open; numerical-core boundary pending design.
- **Evidence classification:** Architectural improvement.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L18), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L27), [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L4).
- **Related verification requirements:** A6, C, D, E.
- **Description and evidence:** Solver and mesh modules import or construct rate models alongside transport, collision, and grid logic. There is no general public source/loss/redistribution interface for rate-independent transport verification.
- **Potential consequences:** Analytical transport cases require constructing internals or invoke physical rate setup, making component isolation and future species extension harder.
- **Proposed resolution:** Extract rate-independent numerical kernels and inject physical coefficients through explicit arrays/interfaces.
- **Closure criteria:** Synthetic transport and redistribution inputs run through stable numerical interfaces without loading atomic or molecular reaction coefficients; existing scientific workflows remain separately testable.
- **Resolution commit:** None.

### ARCH-003: Moment calculations are embedded in species-specific solvers

- **Date identified:** 2026-12-09
- **Priority:** Medium
- **Status:** Partially resolved in Step 2A; collision-only and conservation moments remain intentionally embedded.
- **Evidence classification:** Architectural improvement.
- **Production source location:** [`KineticH._compile_results`](../../KN1DPy/kinetic_h.py#L601), [`KineticH2._compute_iteration_results`](../../KN1DPy/kinetic_h2.py#L617).
- **Related verification requirements:** A3 quadrature; A4 moments; A5 units.
- **Description and evidence:** Density, flux, temperature, pressure, and energy integrals were implemented within the H and H2 solver classes with species-specific scaling. The combined A3-A5 activity independently verified `KineticH2._compute_iteration_results` using synthetic zeroed rate state; Step 2A production runs exercised the full H/H2 constructors and result paths against frozen references, but did not add an independent analytical test of atomic H results.
- **Inventory evidence:** The focused [distribution integration inventory](distribution_integration_inventory.md) identifies 35 individual-distribution integration operation classes across density, first/second moments, sources, compensation and remapping. `VSpace_Differentials` centralizes geometry weights; the Step 2A raw-sum helper now consolidates the applicable operations.
- **Potential consequences:** Duplicated formulas can drift and are harder to validate independently.
- **Proposed resolution:** Factor out common weighted-moment kernels while keeping species-specific dimensional prefactors explicit.
- **Step 2A result:** `integrate_center_distribution` centralizes raw center-weighted integrals for applicable H/H2, boundary, compensation, and remapping paths. Independent signed-array tests and exact C-Mod/MAST-U production comparisons passed. Collision-frequency/target calculations, conservation diagnostics, and exact-face coverage remain separate by design; see the inventory mapping.
- **Step 2A.2 / 2B update:** The low-level center sum is named `integrate_center_distribution`. `integrate_distribution_moments` is a method-neutral grouped moment boundary for center/PCHIP, with PCHIP backend implemented but not solver-selected.
- **Named-interface production status:** Applicable H/H2, Maxwellian, remapping, wall and source-density moments use `integrate_distribution_moments`. Omega, coefficient-weighted, charge-exchange, elastic-transfer, conservation and exact-face operations remain center-only. C-Mod/MAST-U final arrays match the original and latest accepted center-only benchmarks exactly.
- **Step 3A:** `PCHIPDistribution` provides the accepted production reconstruction and grouped moments, but PCHIP is not activated in solver call sites. Signed distribution behavior preserves samples without clipping or renormalization; boundary limiter behavior for signed values follows the accepted positive-node bound. NUM-020 and compensation redesign remain unresolved.
- **Step 3A.6–3A.8 cleanup:** Reference Gauss-Legendre rules are cached once per order; transformed radial/axial and domain quadrature state is reused from `VSpace_Differentials`. Distribution reconstruction remains local to each PCHIP call. Origin/outer radial moments are vectorized and only requested moments are accumulated.
- **Steps 3B/3C.1:** Public activation includes post-convergence H/H2 final physical moments and molecular boundary normalization only when an explicitly supplied smooth parent is compatible with incoming samples. The option accepts `center` or `pchip`, defaults to `center`, and propagates through direct arguments or `[numerical]` TOML. Missing molecular parents use center boundary normalization; discrete transport, wall accounting, convergence, compensation, remapping, collisions, and internal kinetic moments remain center-based.
- **3C.2:** The original center H/H2 total energy-flux expressions were correct; the fourth-power regression came from a recent attempted correction. The restored expression is `0.5*n*m*U**3 + 2.5*p*Q*U + Q*pi_xx*U + qx`. The molecular PCHIP boundary path uses the explicit smooth parent when supplied and compatible; otherwise it falls back to center normalization. C-Mod PCHIP boundary activation changed outer iterations from 9 to 8, while MAST-U remained at 6.
- **3C.2:** Total energy flux was corrected to `vx**3` directed kinetic transport. Boundary PCHIP remains a smooth-parent operation, not a reconstruction of a zeroed half-distribution. C-Mod PCHIP boundary activation changed kinetic distributions and reduced outer iterations from 9 to 8; MAST-U remained at 6 iterations. Boundary PCHIP and center/PCHIP profile arrays are retained separately.
- **Final 3C.2 status:** The final four benchmark runs are under `Results/step3c2_boundary_activation_final/`, with corrected reporting profile arrays under `Results/step3c2_reporting_corrected_final/`. Frozen benchmark files remain unchanged.
- **Task A status:** Shared total energy-flux reporting is corrected and verified against independent center/PCHIP direct integrals. Saved C-Mod H/H2 tests read the single simulation isotope from `KN1D_input.npz`. A fourth-power expression is retained only inside a scale-aware failure test.
- **Remaining closure criteria:** Verify any additional distribution moments intended for later integration methods without changing the excluded collision and conservation paths.
- **Resolution commit:** None.

- **Task B boundary correction (2026-12-23):** Resolved selector semantics by separating selected velocity-cell faces from explicit continuous PCHIP limits; restored analytic positive/negative half-space integration through zero; changed boundary normalization to one unnormalized reconstruction plus linear scaling; made explicit-parent compatibility amplitude-relative; and verified center fallback and zero-target behavior through the actual `KineticH2` constructor. The requested broader suite completed with 155 passed and 5 warnings. No remapping, compensation, velocity-grid, collision, or accepted wall-balance changes were made.
-
### ARCH-006: Optional PCHIP integration requires a separate moment-compensation architecture

- **Date identified:** 2026-12-22
- **Priority:** High
- **Status:** Limited production activation implemented and verified; PCHIP-consistent compensation architecture remains open.
- **Evidence classification:** Confirmed dependency audit and mathematical limitation study.
- **Production source locations:** [`make_dvr_dvx.py`](../../KN1DPy/make_dvr_dvx.py#L45), [`create_shifted_maxwellian.py`](../../KN1DPy/create_shifted_maxwellian.py#L22), [`interp_fvrvxx.py`](../../KN1DPy/interp_fvrvxx.py#L150), [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L389), [`kinetic_h2.py`](../../KN1DPy/kinetic_h2.py#L398).
- **Evidence:** Production moment integrals are fixed-linear sums using `dvr_vol*dvx`. Shifted-Maxwellian and remapping compensation constructs correction coefficients from those sums. PCHIP reconstruction is distribution-dependent and nonlinear; PCHIP moments cannot be substituted into center-derived correction coefficients.
- **Implemented interface and scope:** `distribution_integration="center"|"pchip"` is available through direct arguments or `[numerical]` TOML and defaults to `center`. PCHIP is active for final H/H2 physical moments and H2 molecular boundary normalization only when an explicit compatible smooth parent is available; the missing-parent boundary path falls back to center. Discrete transport, coupled wall particle accounting, convergence, collision calculations, compensation, remapping, and internal kinetic moments remain center-based.
- **Refactoring status:** The shared raw-moment interface and fixed-geometry separation are implemented. PCHIP-consistent compensation and density restoration still require a separate architecture; do not substitute PCHIP moments into center-derived correction coefficients.
- **Staged plan:** (1) shared moment interface/tests, (2) center/PCHIP final-moment selection, and (3) compatible-parent boundary normalization are implemented and verified. PCHIP compensation/remapping remains unimplemented; collision, transport, and internal-moment activation is not part of the accepted scope.
- **Stop condition:** Keep the accepted limited activation scope. Do not extend PCHIP to compensation, remapping, collision/transport operations, or internal kinetic moments without an independently verified conservation and convergence design. NUM-020 remains open.
- **Resolution commit:** None.

### ARCH-004: Spatial grid generation depends on physical reaction rates

- **Date identified:** 2026-12-09
- **Priority:** Medium
- **Status:** Open; grid/rate separation pending.
- **Evidence classification:** Architectural improvement.
- **Production source location:** [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L44), [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L77), [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L134).
- **Related verification requirements:** A6 spatial grid generation; future species extension.
- **Description and evidence:** `KineticMesh.__init__` selects species-specific rate functions to estimate extent and adaptive spacing. A synthetic rate profile is not a direct constructor input.
- **Potential consequences:** Spatial-grid algorithm cannot be verified independently of reaction physics and is harder to generalize to helium/argon.
- **Proposed resolution:** Extract a pure grid builder accepting a prescribed rate/attenuation profile and explicit spacing policy.
- **Closure criteria:** Manufactured rate profiles reproduce analytically predicted grid behavior; production wrappers supply physical rates without changing numerical policy.
- **Resolution commit:** None.

### ARCH-005: Low-energy treatment for Maxwellian-averaged CX rates is shared by clipping

- **Date identified:** 2026-12-17
- **Priority:** Low
- **Status:** Deferred; cross-database comparison pending.
- **Evidence classification:** Architectural improvement; not a confirmed numerical defect.
- **Production source location:** [`kinetic_h.py`](../../KN1DPy/kinetic_h.py#L1300), [`kinetic_mesh.py`](../../KN1DPy/kinetic_mesh.py#L150).
- **Related verification requirements:** Future simple-CX database consistency and physical rate-domain assessment.
- **Description and evidence:** Simple-CX models use database rates as functions of ion temperature and neutral beam energy. Janev historically clips these arguments to 0.1–20,100 eV; the approved HYDHEL H.3 path adopts the same interval. The source gives no H.3 validity bounds. Against the H.1 Maxwellian integration, the clipped H.3 rate differs by up to 9.73% for H and 17.52% for D over the specified low-temperature/low-beam comparison conditions, with the largest differences at zero beam. These comparisons do not establish an H.3 fit error or a production numerical defect.
- **Proposed research:** Assess alternative treatments of low-energy and out-of-range Maxwellian-averaged charge-exchange rate coefficients across all supported simple-CX databases. Compare clipping with physically consistent Maxwellian averaging, considering accuracy, robustness, and computational cost.
- **Closure criteria:** Compare supported simple-CX models on scientifically approved conditions, quantify runtime costs and edge behavior, and select/document any shared policy without changing defaults or weakening conservation and robustness requirements.
- **Resolution commit:** None.

## ENV Issue

### ENV-001: Active regression environment lacks the `snaptolshot` fixture

- **Date identified:** 2026-12-09
- **Priority:** High
- **Status:** Resolved in the active `.venv`; 2026-12-10.
- **Evidence classification:** Environment or documentation issue.
- **Production source location:** [`pyproject.toml`](../../pyproject.toml#L42); fixture use in [`test_regression.py`](../../tests/test_regression.py#L26).
- **Related verification requirements:** Regression suite execution; E integrated verification.
- **Description and evidence:** The selected repository `.venv` package inventory lacked `snaptol`, and the focused regression run reported fixture `snaptolshot` not found. Pixi test metadata declares `snaptol >=0.0.5`. This establishes a blocker in the active environment, not that every configured environment is broken.
- **Potential consequences:** Regression snapshots cannot run in the selected environment; suite results are incomplete.
- **Resolution:** Installed the already declared `snaptol==0.0.5` in the repository `.venv`. The `snaptolshot` fixture is now registered and the snapshot suite executes.
- **Verification evidence:** 2026-12-10 complete suite result: 169 passed, 15 known numerical failures, 0 fixture/environment errors.
- **Resolution commit:** None; no commit created in this checkpoint.

## DOC Issue

### DOC-001: `kn1d_lite` subprocess documentation references a missing wrapper

- **Date identified:** 2026-12-09
- **Priority:** Low
- **Status:** Open; documentation/API decision pending.
- **Evidence classification:** Environment or documentation issue.
- **Production source location:** [`kn1d_lite.md`](../kn1d_lite.md#L42), [`kn1d_lite.md`](../kn1d_lite.md#L68).
- **Related verification requirements:** None; user documentation consistency.
- **Description and evidence:** Documentation describes `run_kn1d_lite.py` and gives a path to it; no such wrapper was found in the repository file inventory. The `kn1d_lite` Python function exists separately.
- **Potential consequences:** Users following the subprocess instructions may not find the referenced script.
- **Proposed resolution:** Confirm whether a wrapper is intended; then update documentation to match the supported interface or add the wrapper in a separately authorized task.
- **Closure criteria:** Documented subprocess path points to an existing supported script, or the obsolete instructions are removed/rewritten.
- **Resolution commit:** None.

## Package E Evidence Note

On 2026-12-09, [`test_particle_balance.py`](../../tests/numerics/test_particle_balance.py) passed a bounded synthetic H/H₂ zero-generation particle-balance check. The independent balance calculation does not exercise the production normalized diagnostic denominators in NUM-006, collision-generation conservation, or the coupled physical solver. No new debt identifier was warranted; NUM-006, ARCH-002, and Package C's blocked requirements remain open.
