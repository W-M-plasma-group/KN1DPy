# Distribution Integration Inventory (Step 1A)

**Branch:** `numerical-robustness`

**Starting HEAD:** `f78c9b55bebfc3edab3bca9f0e9ff5dfba9b4122`

**Scope:** individual H/H2 velocity distributions. Collision operators, angular/collision kernels, velocity-grid construction, remapping face-overlap geometry, transport discretization and `dvr_vol/dvx` geometry construction are excluded except where an individual distribution moment feeds those stages.

## 1. Integration architecture

There is no common public distribution-moment function. The shared low-level product is `VSpace_Differentials`:

- cylindrical radial weight: `dvr_vol[i] = pi*(rR[i]^2-rL[i]^2)`
- axial weight: `dvx[j] = vxR[j]-vxL[j]`
- cell weight: `volume[i,j] = dvr_vol[i]*dvx[j]`
- normalized radial/axial second moment arrays are `vr^2+vx^2`

This is a shared weight provider, not a shared distribution integrator. Individual density/flux/temperature integrations are independently written in H and H2 solver classes and in remapping/compensation code.

The fixed linear moment pattern is:

\[
M_m(f,k)=\sum_i dvrVol_i \sum_j f_{ij,k} w_m(j) dvx_j
\]

with weights `1`, `vx`, `vx^2`, `vr^2`, or `vr^2+vx^2-vx_mean²`, depending on the quantity.

## 2. Consolidated inventory

| ID | Source | Distribution | Integral | Implementation | Equivalent operations | Normalization | Downstream use | Execution stage | Frequency |
|---|---|---|---|---|---|---|---:|---|---|
| D1 | `kn1d.py:263-270` | Molecular wall `fh2BC` | \(\int f Wdv\); \(\int f v_x dv\) | Inline `np.sum(dvr_vol*(fh2BC @ dvx))` | `fh2BC` vbar/Twall checks D2 | Raw half-Maxwellian density/flux and wall boundary moments | Boundary pressure/flux, wall-flux initialization, profile normalization | Setup, once | Once per run |
| D2 | `kn1d.py:303-317` | Molecular wall Maxwellian `fh2BC` | Density/mean speed/central temperature | Inline in `kn1d.py` | D1, H2 boundary checks | Raw and centered wall temperature | Validates wall thermal speed/Twall | Setup, optional `compute_errors` | Once per run |
| D3 | `kinetic_h.py:389-390` | Atomic `fH[:,:,k]` | \(n_H(k)=\int f_H dv\) | Inline fixed weights | H4/H16/H26/H32 | Raw density | Initial nH, outer iteration seed | H initialization | One spatial plane each initialization |
| D4 | `kinetic_h.py:483-484` | Atomic first-flight `fHG[:,:,k]` | \(\int f_{HG}dv\) | Inline fixed weights | H16 generation density D16 | Raw density | `NHG[:,0]`, transport generation | H first-flight generation | One plane each outer pass |
| D5 | `kinetic_h.py:499-501` | Atomic final `fH[:,:,k]` | \(n_H(k)=\int f_H dv\) | Inline fixed weights | D3/D4 | Raw density | Converged outer iteration and results | H outer iteration | Once per spatial plane/outer pass |
| D6 | `kinetic_h.py:610-612` | Atomic `fH[:,:,k]` | \(\int f v_x dv\) | Inline fixed weights | D13/D18/D24 | Raw flux; divide by nH for mean | `GammaxH`, `VxH`, species motion | H result/iteration moments | One plane per final and selected inner pass |
| D7 | `kinetic_h.py:625-627` | Atomic `fH[:,:,k]` | \(\int f(v_r^2+(v_x-V_x)^2)dv\) | Inline fixed weights | H12/H14/H19 | Pressure/temperature numerator | `pH`, `TH` | H final result compilation | One plane per final pass |
| D8 | `kinetic_h.py:634-646` | Atomic `fH[:,:,k]` | Flux, axial/radial stress and heat moments | Inline fixed weights | H15/H20/H25 | Raw pressure/stress/heat | `piH_xx/yy/zz`, `qxH` | H result compilation | One plane per final pass |
| D9 | `kinetic_h.py:665-690` | Atomic RHS `C`, collision/source terms | Density, momentum, energy integrals | Inline fixed weights | H21/H22/H23 | Raw source rates and moments | `QH`, `RxH`, `NetHSource`, wall/source outputs | H result compilation | One plane per final pass |
| D10 | `kinetic_h.py:738-748` | Atomic `fH[:,:,k]` | Density-normalized mean velocity and species collision moments | Inline fixed weights | D6/D7/D26/D27 | Mean velocity and normalized `Omega` numerators | Elastic collision frequencies | H `_compute_omega_values` | One plane per outer pass/collision call |
| D11 | `kinetic_h.py:769-782` | Atomic `fH[:,:,k]` and generated collision distributions | Density-normalized axial/radial moment quantities | Inline fixed weights | D27/D28 | Normalized perpendicular/parallel moment | H-H elastic frequency | H omega calculation | Once per H-H elastic check |
| D12 | `kinetic_h.py:875-878` | H-H, H-P, H-H2 source distributions `fH` | Mean velocity and random energy | Inline fixed weights | D13/D14 | Density-normalized target moments | `_compute_mh_values` target generation | Atomic collision generation | Per spatial plane per collision call |
| D13 | `kinetic_h.py:927-929` | Atomic wall/boundary distribution | Boundary flux | Inline fixed weights | D1/D6 | Raw boundary flux | Boundary scaling ratio | H boundary initialization | Once per setup |
| D14 | `kinetic_h.py:987-988` | Atomic Maxwellian | Density/temperature initialization target | `create_shifted_maxwellian` fixed compensation | D17/H18 | Distribution normalization | `fi_hat` initialization | Atomic static init | Once |
| D15 | `kinetic_h.py:1420-1432` | Atomic Maxwellian test distribution | Density/mean speed | Inline fixed weights | D2/D6 | Mean speed error test | Optional velocity moment error | H diagnostic | Once per solver diagnostic |
| D16 | `kinetic_h.py:582-582` | Atomic iterative generation `fHG[:,:,k]` | Density | Inline fixed weights | D4/D5 | Raw density | Generation density `NHG` | H generation loop | One plane per generation |
| D17 | `kinetic_h.py:1473-1497` | Atomic final distribution vs collision distributions | Density, `vx^m`, total `vr²+vx²` moments | Inline fixed weights | D18/D28 | Raw moments | Final collision conservation errors | H final error diagnostics | Three moments x planes/selected collisions |
| D18 | `kinetic_h2.py:398-399` | Molecular `fH2[:,:,k]` | \(n_H2(k)=\int f_{H2}dv\) | Inline fixed weights | D19/D20/D23 | Raw density | H2 initialization and iteration | H2 initialization/outer pass | One plane each |
| D19 | `kinetic_h2.py:498-498` | Molecular first-flight `fH2G[:,:,k]` | Density | Inline fixed weights | D18/D20 | Raw density | Generation `NH2G[:,0]` | H2 first flight | One plane per outer pass |
| D20 | `kinetic_h2.py:623-645` | Molecular `fH2[:,:,k]` | Density, flux, mean velocity, pressure, temperature | Inline fixed weights | D18/D21/D22 | Density, density-normalized moments | `_compute_iteration_results`, nH2, VxH2, TH2 | H2 inner/outer iteration | Every outer pass and after generations |
| D21 | `kinetic_h2.py:684-695` | Molecular final `fH2[:,:,k]` | Stress, heat flux, radial/axial moments | Inline fixed weights | D20/D22/D25 | Raw pressure/stress/heat | Final H2 outputs | H2 result compilation | One plane per final pass |
| D22 | `kinetic_h2.py:710-732` | Molecular RHS and source distributions | Density, momentum, energy integrals | Inline fixed weights | D23/D24/D25 | Source/transfer moments | `QH2`, `RxH2`, loss, wall and elastic/CX outputs | H2 result compilation | One plane per final pass |
| D23 | `kinetic_h2.py:597-598` and `:598` | Molecular generation `fH2G[:,:,k]` | Density | Inline fixed weights | D19/D20 | Raw density | Generation density/convergence | H2 generation loop | One plane per generation |
| D24 | `kinetic_h2.py:786-831` | Molecular `fH2[:,:,k]`/generated distributions | Mean velocity, normalized moment, elastic frequencies | Inline fixed weights | D20/D22/D25 | Density-normalized moment | H2-P/H/H2 elastic frequencies | H2 omega calculation | Per plane/collision |
| D25 | `kinetic_h2.py:942-945` | H2 source `fH2G[:,:,k]` | Mean velocity and random energy | Inline fixed weights | D20/D24 | Density-normalized target moments | H2-H2 collision Maxwellian target | H2 collision generation | Per plane/generation |
| D26 | `kinetic_h2.py:1084-1098` | Molecular/H atomic diagnostic Maxwellians | Density/mean speed | Inline fixed weights | D2/D15 | Raw diagnostic moments | Optional velocity error | H2 diagnostic | Once per diagnostic |
| D27 | `kinetic_h2.py:1113-1123` | Atomic source `fSH[:,:,k]` | Density and normalized source energy distribution | Inline fixed weights plus `dvr_vol_h_order` | D9/D10 | Raw source density; normalized source energy profile | Atomic H source outputs | H2 `_compute_h_source` | One plane per source update |
| D28 | `kinetic_h2.py:1245-1248` | Molecular wall boundary distribution | Boundary flux | Inline fixed weights | D1/D13 | Raw flux | Molecular wall boundary scaling | H2 boundary initialization | Once |
| D29 | `kinetic_h2.py:1729-1753` | H2 final vs each collision distribution | Density, \(vx^m\), total \(vr²+vx²\) moments | Inline fixed weights | D17/D22/D25 | Raw moments | Collision conservation diagnostics | H2 final error test | Three moments x planes/x selected collision |
| D30 | `create_shifted_maxwellian.py:66-69, 90-94` | One `f_slice` Maxwellian | Density-normalized first/second moments | Inline fixed weights | D31 | Raw density divided by `nb`; physical mean/energy | Compensation no-op/correction coefficients | Maxwellian and remapping compensation | Once per slice/correction retry |
| D31 | `create_shifted_maxwellian.py:278-283` | Shifted Maxwellian before/after compensation | Density normalization | Inline fixed weights | D30/D32 | Unit density for final output | Maxwellian constructor output | Shifted-Maxwellian initialization | Once per spatial plane |
| D32 | `interp_fvrvxx.py:462-487` | Source `fa[:,:,k]` | Density, mean vx and mean energy | Inline fixed weights | D30/D33 | Density-normalized source moments | Destination remap target moments | Remapping, per spatial plane | Once per supported destination plane |
| D33 | `interp_fvrvxx.py:491-504` | Destination `fb[:,:,k]` | Density and pre/post compensation moments | Inline fixed weights | D30/D34 | Raw density, normalized targets | Remapping compensation and density rescale | Remapping, per plane | Once per plane and retry |
| D34 | `interp_fvrvxx.py:508-556` | Source/destination density profile | Density and post-rescale density | Inline fixed weights | D18/D20/D3/D5 | Raw density and density target | NUM-009 rescale and final output | Remapping final stage | Once per plane |
| D35 | `interp_fvrvxx.py:180-238` | Source/destination and overlap distributions | Coverage density/momentum/energy | Exact-face diagnostics plus center sums | D32/D33 | Raw and retention fractions | Optional coverage output | Remapping coverage diagnostic | Only `coverage=True` |

Unspecified repeated call sites:

- D17/D29 are executed in `_compute_final_errors` only when `compute_errors=True`; otherwise no result-moment conservation diagnostics are accumulated.
- Generation D16/D23 execution count depends on `igen`, outer passes and convergence; it is not one fixed count.
- D30 is invoked by shifted Maxwellians and remapping compensation; exact retry count is NUM-016/compensation-dependent.
- D35 is outside ordinary remapping overhead and runs only with `coverage=True`.

## 3. Execution order

1. `kn1d.py`: construct H/H2 meshes and wall molecular Maxwellian.
2. Boundary wall density/flux/moment checks D1-D2.
3. Initialize H/H2 boundary distributions and source profiles.
4. Main coupled loop:
   1. remap H→H2 (`interp_fvrvxx`);
   2. run H2 first flight and outer/generation iteration:
      - H2 density D18/D19;
      - H2 generation density D23;
      - H2 collision/source moments D20/D24/D25;
      - outer convergence D20;
   3. remap H2→H and H2 source→H (`interp_fvrvxx`);
   4. run H first flight and outer/generation iteration:
      - H density D3/D4/D5;
      - H generation density D16;
      - H collision/source moments D6-D12;
      - outer convergence D5;
   5. interpolate wall/source quantities back onto H2 mesh;
   6. adjust SpH2/SH2 and evaluate coupled wall-flux convergence.
5. Final `_compile_results` calls:
   - H2 D20-D22/D23-D29;
   - H D6-D17.
6. Optional `_compute_final_errors` recomputes conservation moments D17/D29.

## 4. Benchmark checkpoints

| Checkpoint | Source | Retain | Inventory |
|---|---|---|---|
| BC1 molecular wall seed | `kn1d.py:263-270` | `vr,vx`, faces, `TnormM`, `fh2BC`, density/flux | D1-D2 |
| BC2 H2 first-flight | `kinetic_h2.py:497-500` | `fH2G`, density array, generation index, grid metadata | D19/D23 |
| BC3 H2 individual generation moments | `_run_generations` and `_compute_mh_values` | `fH2G`, `NH2G`, `VxH2G`, `TH2G`, collision Maxwellians | D20/D24/D25 |
| BC4 H2→H remap source | `kn1d.py:385-390` | `fH2A/fSHA`, source density/momentum/energy targets, raw/rescaled distributions | D32-D34 |
| BC5 H first-flight | `kinetic_h.py:483-484` | `fHG`, `NHG[:,0]`, grid metadata | D4/D16 |
| BC6 H individual generation moments | `_run_generations` and `_compute_mh_values` | `fHG`, `NHG`, `VxHG`, `THG`, generated Maxwellians | D12/D13/D17 |
| BC7 H→H2 remap | `kn1d.py:375-380` | `fHM`, source/target moments, raw/projection/rescale slices | D32-D34 |
| BC8 before/after compensation | `create_shifted_maxwellian.py:62-282` | `before`, `after`, `target_vx`, `target_energy`, `nb`, `vth`, scale | D30/D31 |
| BC9 coupled outer convergence | `kn1d.py:430-450` | `nH2_saved/nH2`, flux error, wall-source adjustment | D18/D20/D34 |
| BC10 final physical moments | H/H2 `_compile_results` | Density, flux, pressure, heat flux, momentum/energy transfer, source moments | D6-D29 |

Full snapshots are needed at BC2, BC3, BC5, BC6 and BC8; BC1/BC4/BC7/BC9/BC10 may use retained distributions plus scalar moment summaries.

## 5. Consolidation assessment

1. **No suitable common distribution integrator exists.** `VSpace_Differentials` is geometry-only. Fixed moment expressions are duplicated inside H/H2/compensation/remapping.
2. **Genuine duplicates:** H/H2 density, flux, total random-energy, pressure, source and stress expressions share the same pattern but differ by molecular prefactors and centered coordinates.
3. **Refactor candidate:** a small shared raw-moment helper can cover:
   - density
   - normalized axial flux
   - radial second moment
   - axial second moment
   - total random-energy moment
   - arbitrary \(vx^m\) moments
4. **No consolidation is justified for:** `dvr_vol/dvx` geometry, remapping face-overlap weights, collision matrices, transport coefficients or spatial discretization.
5. **PCHIP reuse:** one distribution reconstruction can supply density and all moment integrals on the same face domain. It must not replace linear sums inside collision matrices or use center-derived compensation coefficients.
6. **Existing code to reuse:** `VSpace_Differentials`, `_density_rescale_decision`, `_raw_velocity_projection`, `compensate_distribution`, remapping target interpolation and H/H2 `_compute_iteration_results`.

## 6. Lifecycle reuse and minimum moments

### Lifecycle classifications

| Distribution/lifecycle | Classification | Evidence and safe reuse |
|---|---|---|
| Molecular wall `fh2BC` | A, B | Constructed once in `kn1d.py:263-270`; density/flux and wall-Maxwellian moments can share one raw-moment calculation. |
| H2/H first-flight `fH2G/fHG` | D at construction, then A for its generation | Generation arrays are constructed from boundary/transport coefficients; after the generation sweep is complete, density/flux/energy moments can be reused only by that immutable generation snapshot. |
| H2/H accumulated `fH2/fH` | D between generations; C under uniform source scaling | Outer iterations replace accumulated distributions. Uniform scaling of one spatial slice permits scale reuse, but not cross-spatial or shape-changing reuse. |
| Shifted Maxwellian `before` | B, C | `create_shifted_maxwellian.py:69-94` currently calculates density, axial flux and total random energy before compensation. Uniform amplitude scaling leaves normalized moments unchanged. |
| Shifted Maxwellian `after` | D | Compensation changes cell values and moments; no prior compensated moment can be reused as if the shape were unchanged. |
| Remap source `fa[:,:,k]` | B | `interp_fvrvxx.py:470-487` calculates density, mean axial velocity and mean energy. Additional PCHIP moments could use the same reconstruction if a reconstruction interface is added. |
| Remap destination `fb[:,:,k]` | D during compensation, B before final rescaling only | The distribution changes on every compensation retry. Before compensation, raw moments can be retained; after each shape-changing correction, reintegrate. |
| Final H/H2 result distributions | A | Once `_compile_results` receives the final `fH/fH2`, density/flux/stress/heat moments may share raw moments if no array modification follows. |
| Optional coverage distribution | F | Coverage instrumentation is currently pre-compensation and source/retained moments are exact-face sums. It is separate from ordinary fixed-weight moments. |

### Independent raw moments

The minimum reusable raw set is:

- \(N=\sum f\,dV\)
- \(F_x=\sum v_x f\,dV\)
- \(R_2=\sum v_r^2 f\,dV\)
- \(X_2=\sum v_x^2 f\,dV\)

All in-scope quantities can derive from these where the source distribution is the same:

- mean axial velocity: \(F_x/N\)
- mean radial squared velocity: \(R_2/N\)
- mean axial squared velocity: \(X_2/N\)
- pressure/temperature: use the species prefactor and \(R_2+X_2-F_x^2/N\), but preserve the existing molecular prefactor and directed-flow subtraction.
- heat flux: requires the same raw moments evaluated with \(v_x-v_xmean\) and \(v_r^2+v_x^2\); this is algebraically expressible from raw \(N,F_x,R_2,X_2,E_3\), where \(E_3=\sum(v_r^2+v_x^2)v_xf\,dV\).
- source/transfer momentum and energy: distribution-specific integrals of \(C f\), `Alpha*f` or `m_sums*f` cannot be derived only from raw moments of `f` unless the coefficient field is constant or separately represented.

Algebraic conversion of `R2+X2-Fx²/N` is valid in exact arithmetic, but may suffer cancellation for cold distributions with large directed velocity. Implementations should compare residuals using the raw moments directly when cancellation is significant.

## 7. Grouped moment and benchmark strategies

Recommended moment groups:

- **Group M0 density-only:** boundary initialization, positive-density gates and density-only diagnostics.
- **Group M4:** density, axial flux, radial second moment and axial second moment. This covers mean velocity, pressure and basic energy.
- **Group MHeat:** M4 plus the third raw moment \(E_3=\sum(v_r^2+v_x^2)v_xf\,dV\) for heat flux.
- **Group MSource:** source/transfer coefficient field plus density/momentum/energy integrals for a particular RHS `C`.
- **Group MConservation:** M4/MHeat plus collision-distribution moments for final conservation diagnostics.

Full-space and partial-space moments should share reconstruction coefficients but not one quadrature result: each has a distinct integration interval. The reconstruction evaluation can be reused, while the final weighted sum or integration must respect the selected interval.

## 8. Scaling reuse and isolated benchmark

Center quadrature is linear and permits direct scaling:

\[
M(a f)=aM(f)
\]

For positive scalar amplitude `a`, raw density/flux/second moments scale by `a`; normalized moments are unchanged. PCHIP should be homogeneous for nonnegative samples, so the same raw-moment scaling applies, provided the boundary quadratic and adjacent Hermite segments are reconstructed from scaled samples; verification must confirm endpoint slopes scale consistently.

Benchmark strategies:

- A density only
- B M4 raw moments together
- C full KN1DPy moment group MHeat/MSource
- D separate density/flux/second-moment calls
- E one reconstruction followed by separate moment integrations
- F reuse of M4 and MHeat already calculated before a shape change
- G scale a previously calculated moment set after positive amplitude normalization
- Partial/full-space comparison with shared reconstruction coefficients

The small benchmark should report median, P10/P90, reconstruction count, moment-integration count and incremental array/memory cost.

## 9. Benchmark requirements for C-Mod and MAST-U

Instrument or retain, when practical:

- `distribution_integration_calls`
- `unchanged_distribution_reintegrations`
- `moments_requested`
- `shape_changed_count`
- `amplitude_scaled_count`
- `reconstruction_count`
- `moment_integration_count`
- `runtime_ms` by D-ID
- `memory_bytes` for coefficients/reconstruction temporaries

Distinguish source-established call frequency from measured runtime. Do not extrapolate isolated benchmark timings to coupled-solver speedup.

## 6. Lifecycle reuse and benchmark findings

### Distribution lifecycle reuse

| Distribution/lifecycle | Classification | Reason |
|---|---|---|
| Molecular wall seed `fh2BC` | A/B | Constructed once; density/flux/wall temperature moments can share one fixed-weight moment call. |
| H/H2 first-flight generation `fHG/fH2G` | D then A | First-flight construction changes generation distribution; after completion, density/flux/energy moments can be reused within that generation snapshot. |
| H/H2 accumulated distributions | D between outer passes | Outer iterations reshape the full distribution; no prior moment set is reusable after an in-place update. |
| Shifted Maxwellian input `before` | B/C | Current compensation computes density and first/second moments. Uniform scaling permits moment scaling; shape-changing compensation requires reintegration. |
| Shifted Maxwellian `after` | D | Compensation changes the sample shape. |
| Remap source `fa` | B | Density, mean velocity and mean energy are calculated once per spatial plane and used as remap targets; additional PCHIP moments could reuse the same reconstruction. |
| Remap destination `fb` | D between correction retries | Compensation may change each slice between retries; reuse only before the first shape-changing correction. |
| Final H/H2 distributions | A | Once `_compile_results` receives a final distribution, density/flux/stress/heat/source moments can share raw moments if no subsequent array modification occurs. |

### Independent raw moments

The minimum common raw moment set is density, axial flux, radial second moment and axial second moment:

\[
N,\quad F_x,\quad R_2=\langle v_r^2\rangle N,\quad X_2=\langle v_x^2\rangle N.
\]

Heat flux also requires a third moment such as
\[
E_3=\int(v_r^2+v_x^2)v_x f\,dV.
\]
Source terms containing coefficient fields `C`, `Alpha` or `m_sums` require the coefficient-weighted integral separately; they cannot be derived solely from moments of `f`.

Centered moments can be derived from raw moments:

\[
\langle v_x\rangle=F_x/N,\quad
\langle v_x^2\rangle_c=X_2/N-(F_x/N)^2,\quad
\langle v_r^2\rangle_c=R_2/N.
\]

These algebraic conversions preserve exact meaning but can cancel for cold populations with strong directed flow.

### Preliminary benchmark

The existing isolated 13x26 benchmark now exports:

- center density-only
- center M4
- PCHIP density-only
- PCHIP M4
- uniform positive scaling of M4
- PCHIP versus center median/P10/P90

Representative warmed PCHIP M4 timing was approximately `1.15 ms`; center M4 remained much faster. The benchmark excludes file loading, plotting and independent verification.

### Refactoring recommendation

The smallest justified interface is a raw-moment object with:

- `density`
- `axial_flux`
- `radial_second`
- `axial_second`
- optionally `third_energy_flux`

No automatic caching or reconstruction retention is justified globally. Reuse is limited to the interval from distribution construction to the next in-place modification. PCHIP reconstruction coefficients may be retained within a spatial slice and moment group, but not across all generations or spatial planes unless the distribution is unchanged.

## 7. Remaining unresolved questions

- Exact call count and runtime cost of each D-ID per coupled iteration require instrumentation.
- PCHIP-consistent density-normalized moments are not yet defined for compensated/source distributions.
- Source-moment integrals in collision operators and remapping must be tested before replacing their fixed weights.
- Partial-space and boundary-tail moments need PCHIP face-domain semantics.
- Convergence criteria use fixed-weight densities and must retain center weights or adopt a separately verified PCHIP moment policy.

## 8. Deliverables and status

- Lifecycle inventory: this document.
- JSON lifecycle/benchmark report: `Results/num020_quadrature_comparison/quadrature_comparison.json`.
- Lifecycle benchmark JSON: `Results/num020_quadrature_comparison/lifecycle_benchmark.json`.
- Lifecycle benchmark CSV: `Results/num020_quadrature_comparison/lifecycle_benchmark.csv`.
- Reproducibility NPZ: `Results/num020_quadrature_comparison/pchip_reproducibility.npz`.
- Moment CSV: `Results/num020_quadrature_comparison/moments.csv`.
- Performance CSV: `Results/num020_quadrature_comparison/performance.csv`.
- Positivity CSV: `Results/num020_quadrature_comparison/positivity.csv`.

- Production benchmark manifest: `Results/production_distribution_benchmarks/benchmark_manifest.json`.
- Standard/instrumented equivalence: `Results/production_distribution_benchmarks/equivalence.csv`.
- Production timing: `Results/production_distribution_benchmarks/performance.csv`.
- Distribution lifecycle: `Results/production_distribution_benchmarks/distribution_lifecycle.csv`.
- D-ID integration calls: `Results/production_distribution_benchmarks/integration_calls.csv`.
- Snapshot manifest: `Results/production_distribution_benchmarks/snapshot_manifest.csv`.
- Compensation/remapping/convergence/moment summaries: `compensation.csv`, `remapping.csv`, `convergence.csv`, `moments.csv` under `Results/production_distribution_benchmarks/`.

This task establishes lifecycle reuse and moment grouping only. It adds no production instrumentation or PCHIP integration implementation.

## 9. Steps 1B-1E production benchmark establishment

- C-Mod standard runtime: `22.422 s`; instrumented runtime: `37.031 s`; solver elapsed `21.395/36.030 s`; coupled iterations `9`.
- MAST-U standard runtime: `48.230 s`; instrumented runtime: `83.688 s`; solver elapsed `47.269/82.587 s`; coupled iterations `6`.
- Peak RSS was unavailable from the Windows benchmark process API; neither run has an inferred peak-memory value.
- Standard and instrumented final H/H2 arrays were exactly equal for both cases.
- C-Mod final H has minimum `-2.5299513872975728e17` and `0.415254%` negative-cell fraction. MAST-U final H has minimum `-416440882346153.75` and `0.254902%` negative-cell fraction. H2 remains nonnegative in both.
- Instrumented compensation calls: C-Mod `90927` general compensation events, MAST-U `212789`.
- C-Mod remap compensation events: fH2A `243`, fSHA `180`, fHM `1609`; MAST-U: fH2A `2719`, fSHA `3264`, fHM `1687`.
- C-Mod H2/H collision-generation instrumentation counts: H2 generation input `84`, H atomic generation update `49880`; MAST-U: H2 generation input `41`, H atomic generation update `126266`.
- Benchmark artifacts include `benchmark_manifest.json`, `equivalence.csv`, `performance.csv`, `integration_calls.csv`, `snapshot_manifest.csv`, `moments.csv`, `compensation.csv`, `remapping.csv`, `convergence.csv`, `benchmark_summary.png`, standard/instrumented raw NPZ files and H/H2 grid files.

## 10. Readiness assessment

The benchmark is sufficient for **Step 2A inventory and equivalence testing**, but it is not yet sufficient for PCHIP-production compensation validation.

Ready now:
- exact standard-versus-instrumented final-array equivalence;
- retained C-Mod/MAST-U H/H2 distributions and grids;
- compensation and remapping event captures;
- negative-distribution locations and counts;
- runtime and instrumented-call baselines.

Not yet established:
- exact per-D-ID call counts for every inner/outer lifecycle state;
- PCHIP-consistent moment targets and compensation coefficients;
- PCHIP partial-space and boundary-tail moments;
- physical peak-memory measurement;
- source-moment integrals inside collision operators.

## 11. Step 2A center weighted-integral refactor

`KN1DPy.distribution_integration.integrate_distribution` centralizes the fixed
center-weight operation on one 2-D velocity slice:

```python
np.sum(radial_weights * (distribution @ axial_weights))
```

The helper returns a raw scalar integral only. Callers still select the
distribution, radial and axial moment weights, integration domain, physical
prefactors, and any normalization. This keeps centered moments directly
integrated, preserves signed values, and avoids substituting normalized
moments or cached/algebraically derived moments.
The helper is center-only in Step 2A; a later reconstruction method must
receive its velocity-grid context at this shared boundary. No method selector
or reconstruction was added here.

| Inventory IDs | Step 2A disposition |
|---|---|
| D1-D9 | Consolidated; D9 output-source moments use the helper, but RHS construction is unchanged. |
| D10-D12 | Retained: collision-frequency and collision-target moment calculations. |
| D13-D16 | Consolidated, including boundary fluxes and optional diagnostic moments. |
| D17 | Retained: final collision-conservation diagnostics are excluded. |
| D18-D23 | Consolidated in H2 density, iteration/result and source moment paths; source/RHS construction is unchanged. |
| D24-D25 | Retained: collision-frequency and collision-target moment calculations. |
| D26-D28 | Consolidated, including diagnostic source moments and the molecular boundary flux. |
| D29 | Retained: final collision-conservation diagnostics are excluded. |
| D30-D34 | Plain raw/normalized moments consolidated in compensation and remapping. Retain `np.nansum` initialization and NUM-009 float64/absolute-sum rescale safeguards. |
| D35 | Retained: exact-face coverage and center diagnostic sums use a distinct domain/geometry. |

The `np.nansum` used for initial shifted-Maxwellian normalization remains
separate to preserve its NaN-handling semantics. NUM-009 density rescaling
decisions and error bounds also retain their explicit float64 accumulation,
absolute-sum estimates, and reliability checks; they are not plain raw moment
reductions. Collision operators, collision matrices, their weighted moments,
and transport/remapping geometry were not changed. No PCHIP mode or
reconstruction was introduced.

Independent signed synthetic tests compare the helper with the original
expressions for full-space, partial-space, flux, radial/axial moments,
directly centered moments, and total-energy moments. Focused tests passed:
`test_distribution_integration.py` (3), `test_velocity_moments.py` (4),
`test_distribution_compensation.py` and `test_mesh_remapping.py` (23 total).
An independent check against retained C-Mod/MAST-U H/H2 distributions compared
2,509 raw, flux, centered, and partial-domain integrals exactly, including the
retained negative H samples.

The four frozen standard/instrumented production configurations were rerun
under `Results/production_distribution_benchmarks/step2a/`; existing benchmark
files were not overwritten. For both cases and modes, all NPZ file/key sets,
array shapes, dtypes, and values matched the frozen outputs exactly: 151 arrays
per standard run and 187 per instrumented run, with no nonfinite array values.
All four first-compensation checkpoints, audit counts, and convergence traces
also matched; audit call-site line numbers shifted by one where the new import
was added. Iterations and final normalized changes were C-Mod `9` and
`3.4242369788026055e-06`, MAST-U `6` and `1.8338428790638025e-06`.
Instrumented H2/H generation counts and atomic generation updates were C-Mod
`84`/`439` and `49,880`, MAST-U `41`/`317` and `126,266`. The retained
`first_compensation_fH2A`, `first_compensation_fSHA`,
`first_compensation_fHM`, and `first_compensation_shifted` checkpoints matched
exactly. H negative particle integrals/fractions were C-Mod
`-2.129272507411861e16`/`-0.0104254` and MAST-U
`-2.2260379223024728e15`/`-0.0202673`; H2 values were zero.

| Case | H negative minimum / cell fraction | H2 negative minimum / cell fraction | Baseline solver s | Step 2A solver s | Change |
|---|---:|---:|---:|---:|---:|
| C-Mod | `-2.5299513872975728e17` / `0.415254%` | `0` / `0%` | `21.3952` | `28.2448` | `+32.0%` |
| MAST-U | `-4.1644088234615375e14` / `0.254902%` | `0` / `0%` | `47.2685` | `59.7393` | `+26.4%` |

The standard solver times are the benchmark runner's internal elapsed times.
The timing increase was measured but not profiled; performance optimization is
outside Step 2A. Negative H diagnostics, including signed particle integrals,
were unchanged.

## 12. Step 2A.2 / 2B distribution-moment completion

The center low-level operation was renamed
`integrate_center_distribution` to make its center-quadrature contract explicit.
A second entry point, `integrate_distribution_moments`, provides one
method-neutral call for named moments of an unchanged 2-D distribution. It
currently accepts `method="center"` and `method="pchip"`; PCHIP is explicit
and is not selected by production call sites. The original distribution samples,
`vr`, `vx`, geometric weights, moment names, full/partial axial domains,
centered reference velocity, and raw integrals are all explicit inputs or
outputs.

Supported center raw moments are density, axial flux, radial second moment,
axial second moment, directly centered axial second moment, total random
energy, and axial energy flux. The interface supports grouped requests and
partial axial domains. Independent tests also cover recalculation after a
shape-changing distribution update and positive-amplitude scaling.

Verified reuse was retained in two small locations:

- `kn1d.py` reuses one `fh2BC` axial integral for `vbarM` and `UxHMax`.
- `interp_fvrvxx.py` retains source density in `density_a` for the
  remapping target pass and later `tot_a` construction.

Collision and coefficient-weighted integrals remain on
`integrate_center_distribution` directly and were not routed through the
method-neutral moment interface.

The frozen C-Mod/MAST-U standard and instrumented configurations were rerun
in `Results/production_distribution_benchmarks/step2a2_2b_final/`. Every NPZ
file/key set, shape, dtype, and value matched both the original frozen
benchmarks and accepted Step 2A arrays exactly. No nonfinite entries were
produced. Convergence, iteration counts, audit counts, and instrumented
first-compensation checkpoints matched exactly.

Two repeated final standard timing samples were collected per case with the
same thread environment:

| Case | Original baseline | Step 2A | Final completed | Final repeated samples | Median |
|---|---:|---:|---:|---:|---:|
| C-Mod | `21.3952 s` | `28.2448 s` | `21.8900 s` | `24.3874 s`, `29.4003 s` | `26.8938 s` |
| MAST-U | `47.2685 s` | `59.7393 s` | `61.7186 s` | `51.4174 s`, `56.7518 s` | `54.0846 s` |

Runtime variability remains unresolved; no performance optimization was
performed. The final C-Mod standard run was 2.3% above the original baseline;
the final MAST-U standard run was 30.6% above baseline. MAST-U repeated
timings were closer to, but still above, baseline.

## 13. Named moment interface production connection

Full-domain moment calls now retain the original 2-D distribution object and
velocity arrays; no `np.arange` or distribution slicing is performed. Partial
calls slice the distribution and matching velocity/differential arrays only
when the requested domain is not full.

| Production area | Named moment interface use | Deliberately retained center-only operations |
|---|---|---|
| H result compilation | Density/flux, total random energy, centered axial moment, radial moment and heat-flux moments | Boltzmann `C`, charge-exchange, elastic-transfer and wall-loss coefficient integrals |
| H2 result compilation | Density/flux, total random energy, centered stress moments and heat flux | Boltzmann `C`, coefficient-weighted transfer, wall loss and conservation integrals |
| H/H2 moment caches | Base density/axial flux and subsequent directly centered random energy | Collision-frequency and collision-target moments |
| Shifted-Maxwellian construction | Density, axial flux and random energy used for compensation/normalization | The compensation correction and coefficient construction algorithms themselves |
| Remapping | Source density, axial flux and random energy targets; destination density | `_raw_velocity_projection`, overlap geometry, NUM-009 safeguards and exact-face coverage |
| Wall initialization | Molecular and atomic wall density/axial flux | No collision or compensation algorithm changes |

The interface accepts `VSpace_Differentials` as velocity-grid context, including
the existing face boundaries and center geometry. PCHIP consumes the same
original distribution and grid context; production call sites still default to
center quadrature.

Exact C-Mod/MAST-U comparisons for the named-interface run:

| Case | Standard arrays exact | Instrumented arrays exact | Standard runtime |
|---|---:|---:|---:|
| C-Mod | 151/151 | 187/187 | `30.4496 s` |
| MAST-U | 151/151 | 187/187 | `73.0997 s` |

The run had no differing NPZ array values against the original frozen results
or `step2a2_2b_final`. C-Mod remained 9 iterations and MAST-U 6 iterations;
the negative H and H2 distributions and all instrumented checkpoints matched.

## 14. Step 3A production PCHIP backend

`PCHIPDistribution` in `KN1DPy/distribution_integration.py` transfers the
accepted `LimitedFacePCHIP` reconstruction without an investigation-script
dependency. It uses the supplied `VSpace_Differentials` faces and the
established axial-first PCHIP, gradient-limited quadratic axial boundaries,
radial PCHIP/Hermite reconstruction, analytical radial-origin integration,
Gauss-Legendre tensor integration and cylindrical Jacobian.

`integrate_distribution_moments(method="pchip")` reconstructs one distribution
and returns grouped fundamental or additional moments. Center remains the
default and is unchanged. PCHIP is not installed in or selected by production
solver call sites.

Partial axial domains use physical face boundaries for contiguous node
domains. Noncontiguous domains are rejected rather than silently mapped.
Full-domain calls use the original distribution directly. Multiple requested
moments share one reconstruction.

Signed distributions are interpolated as supplied. The accepted
gradient-limited boundary rule uses a zero positive-derivative bound when a
signed/node value is not positive, but applies no clipping or renormalization;
origin and outer boundary integrals may reflect signed reconstructions. Existing
retained C-Mod signed H slices reconstruct as finite PCHIP moments.

Experimental comparison: the production PCHIP four-moment result matched
`LimitedFacePCHIP(f,vr,vx,vdiff).moments()[:4]` on the retained grid within
`2e-12`. Production sample reproduction passed the existing `2e-12`/`2e-12`
node reference. Partial positive/negative domain densities were complementary
to the full-domain density.

Warmed isolated production timing on the retained grid:

| Request | Median complete call |
|---|---:|
| Density only | `0.8678 ms` |
| Four fundamental moments | `1.0069 ms` |
| All seven moments | `1.0814 ms` |
| Four separate calls | `3.7113 ms` |

Before cleanup, the measured warmed complete-call medians were approximately
density `5.8017 ms`, four moments `5.9199 ms`, all seven `6.0732 ms`, and
separate four requests `28.0542 ms`. The cleaned four-moment P10/P90 was
`0.9692/1.0502 ms`; density-only P10/P90 was `0.8348/0.9189 ms`.

Each complete grouped call reconstructs once. Four separate calls reconstruct
four times. The cleaned implementation also caches reference Gauss-Legendre
nodes/weights and grid-domain transforms per `VSpace_Differentials` instance.
Repeated full-domain grid setup was `0.0031 ms`; first grid setup was
`0.1346 ms`. Isolated axial reconstruction median was `0.2829 ms`, grid plus
axial setup `0.2871 ms`, radial reconstruction `0.8315 ms`, and grouped four-
moment integration `1.3509 ms`. Timings are not production-solver
extrapolations.

The cleaned implementation reproduced all four accepted experimental moments
exactly (maximum absolute difference `0.0`) on the retained grid. It also passed
asymmetric/nonseparable, partial-domain, signed-distribution, and positive/
negative flux tests.

Final focused verification passed 59 center/PCHIP, compensation, remapping
and velocity-moment tests. PCHIP may now be selected through `distribution_integration="pchip"` for final
reporting only. Existing production kinetic calculations remain center-based;
PCHIP-derived H/H2 densities, fluxes, mean velocities, pressures, temperatures,
stress and heat-flux fields are appended as separate `*_pchip` outputs.

### 3C.2 boundary correction status

The molecular wall boundary remains center-normalized in the solver. PCHIP
boundary normalization is limited to a full underlying Maxwellian and does not
use an artificial negative-half discontinuity. C-Mod/MAST-U PCHIP boundary runs
produce changed kinetic distributions; C-Mod also reduced from 9 to 8 coupled
iterations. MAST-U remained at 6 iterations. Corrected center `qxH_total` and
`qxH_total` and `qxH2_total` retain the original center directed term
`0.5*n*m*U**2` inside the parentheses that are multiplied by `U`, i.e. the
equivalent aggregate term `0.5*n*m*U**3`. A recent attempted fourth-power
implementation was incorrect and has been removed; this is not a collision or
conservation correction.

## 15. 3C.2 reporting and boundary correction

Total H/H2 energy-flux reporting uses
`0.5*n*m*vx**3 + 2.5*p*Q*vx + Q*pi_xx*vx + qx`. The previous
`0.5*n*m*vx**2` term was an output/reporting error and did not alter collision
or conservation feedback. Center and PCHIP reporting now share physical
conversion formulas; mass, units and reference velocity remain explicit.
Center and PCHIP reference velocity derive consistently from method-local
density and axial flux. Zero/nonfinite density raises an explicit error.

Molecular PCHIP boundary normalization uses a full underlying Maxwellian when
available, reconstructs the positive half, and scales the positive incoming
flux. The solver representation remains positive-only. The actual normalized
PCHIP boundary flux was within about 0.25–0.76% of the target on the retained
C-Mod/MAST-U grids. Atomic boundary normalization remains center-only.
C-Mod PCHIP boundary activation changed convergence from 9 to 8 outer
iterations; MAST-U remained at 6 iterations. Corrected profile arrays are saved
separately from historical benchmark outputs.

## 16. Step 3B / 3C.1 initial production activation

The public `kn1d` and `kn1d_lite` entry points accept
`distribution_integration="center"|"pchip"`. The default is `center`. A
`[numerical] distribution_integration = "center"` TOML setting is also supported;
a direct argument overrides the TOML value. Unsupported names raise `ValueError`.

Selected integration now reaches the H and H2 internal density and generation
profiles, iteration-result densities/fluxes/pressures, moment caches, source
density, and final half-space boundary-flux reporting. Result compilation uses
the selected method for density, flux, random energy, stress, heat flux and
source moments. The default remains CENTER, preserving the historical summation
path and public result semantics; explicit PCHIP changes these physical moments
throughout the coupled solver.

Collision coefficients and distributions, coefficient-weighted transfer and
wall-loss integrals, and other RHS reductions remain direct center sums. The
atomic boundary normalization calculation is also retained as a center-only
operation. It is intentionally not included in the selected physical moment
integration path. The remaining direct `integrate_distribution_moments` calls
in `_compute_fh_moments` and `_compute_fh2_moments` now forward the selected
method because they calculate physical species moments used in the coupled
solver; collision-weighted reductions are not changed.

H1 targeted verification: the focused distribution-integration, velocity
moment, compensation and remapping test set passes (68 tests). PCHIP validation
uses the existing independent analytical moment tests; CENTER remains the
default and its focused tests pass. Full kinetic simulations were not run as
part of Task H, so coupled PCHIP convergence and production-wide performance
remain unverified here.

H2 baseline and post-change component timings, numerical comparison, and
limitations are recorded in
[`numerical_verification.md`](numerical_verification.md#task-h-pchip-integration-and-performance-audit).
The standalone grid-data cache reuse optimization is covered by a focused test;
post-change remapped arrays are bit-identical to baseline for all six synthetic
center/PCHIP workloads. Benchmark timings are noisy and should not be treated
as a general speedup claim.

| Case | Center | PCHIP | Difference |
|---|---:|---:|---:|
| C-Mod | `25.6371 s` | `31.3754 s` | `+22.38%` |
| MAST-U | `71.2803 s` | `69.3755 s` | `-2.67%` |

These are isolated full-solver measurements, not PCHIP optimization or
speedup claims.

Profile arrays and figures are retained under
`Results/step3b_3c1_activated/<case>/pchip/`:
`H_pchip_comparison.npz`, `H2_pchip_comparison.npz`, and
`pchip_profile_comparison.png`. The C-Mod/MAST-U center and PCHIP kinetic
distributions, center result profiles, iterations and convergence histories
remain identical; PCHIP profiles are separate reporting quantities.

## 16. Initial PCHIP activation benchmark

Public selection is available through `distribution_integration="center"|"pchip"`
on `kn1d`/`kn1d_lite`, or through `[numerical] distribution_integration`.
The default remains `center`.

Activation is post-convergence only: PCHIP appends `*_pchip` H/H2 density,
particle flux, mean velocity, pressure, temperature, stress and heat-flux fields.
It does not replace the center fields used by the kinetic solver.

| Case | Center s | PCHIP s | PCHIP difference |
|---|---:|---:|---:|
| C-Mod | `25.6371` | `31.3754` | `+22.38%` |
| MAST-U | `71.2803` | `69.3755` | `-2.67%` |

For both cases, center/PCHIP distribution arrays and convergence histories were
identical, as were iteration counts (C-Mod 9, MAST-U 6). Activated center arrays
matched frozen and accepted center references exactly. PCHIP profile arrays and
comparisons are retained under `Results/step3b_3c1_activated/`.

### 3C.2 reporting correction and boundary status

The center and PCHIP total-energy reporting now use the directed term
`0.5*n*m*vx**3`, with enthalpy, stress and conductive heat flux retained. This
does not alter kinetic distributions or collision/conservation feedback.

Molecular PCHIP boundary normalization uses a full underlying Maxwellian when
available and scales the incoming half-space without changing the solver-facing
negative-vx population. When no full Maxwellian is available, boundary
normalization remains center-based rather than reconstructing an artificial
half distribution. C-Mod boundary activation changed convergence from 9 to 8
iterations; MAST-U remained at 6. Corrected comparison artifacts are retained
separately under `Results/step3c2_reporting_corrected/`.

Corrected final benchmark runs are retained under
`Results/step3c2_boundary_activation_final/`. Center/PCHIP kinetic distributions
differ in the boundary-activated PCHIP runs; center runs differ from frozen
references only in corrected total energy-flux reporting fields. C-Mod PCHIP
converged in 8 iterations, MAST-U in 6. Corrected comparison arrays are under
`Results/step3c2_reporting_corrected_final/`.

### Task E2 production verification

The four production cases were run with
`.\.venv\Scripts\python.exe scripts\benchmark_boundary_activation.py`.
All converged below `1e-5`; runtimes, normalization factors, and the frozen
center energy-flux consistency discrepancy are recorded in
[`numerical_verification.md`](numerical_verification.md#task-e2-production-boundary-benchmarks).
Per-case distributions, intermediate checkpoints, convergence histories,
boundary diagnostics, and wall particle-balance histories remain locally in
the ignored `Results/production_boundary_benchmarks/` directory.

### Task E3 offline four-way moments

The saved center/PCHIP-boundary distributions were each evaluated with both
center and PCHIP physical-moment reporting for H and H2. The comparison script,
four-way profiles, summary table, and production-report validation are
documented in
[`numerical_verification.md`](numerical_verification.md#task-e3-offline-four-way-moment-comparison);
the generated files remain locally in the ignored
`Results/production_boundary_benchmarks/E3_offline_moment_comparison/`
directory.

### Task F2A PCHIP compensation prototype

`KN1DPy.create_shifted_maxwellian.compensate_distribution_pchip` is an
explicitly called, opt-in compensation API. It evaluates original PCHIP
moments first, returning unchanged samples when all targets match and using
uniform amplitude scaling when only density differs. Otherwise it solves the
nonlinear PCHIP moment response with damped finite-difference Newton updates.
The optional center A/B seed is disabled by default: it helped runtime on the
saved Task D grids, but across the fixed-domain resolution study the unseeded
solve was faster, used no more iterations, and had smaller shape error. The
function is not called by production Maxwellian construction or remapping;
center compensation and remapping behavior remain unchanged.

The stationary C-Mod and MAST-U assessments, focused tests, output tables,
and current limitations are recorded in
[`numerical_verification.md`](numerical_verification.md#task-f2a-pchip-consistent-compensation-prototype).
The refinement and grid-convergence results are recorded in
[`numerical_verification.md`](numerical_verification.md#task-f2a-refinement-and-grid-convergence)
and retained under `Results/f2a_refinement_assessment/`.

### Task F2B shifted-Maxwellian verification

The opt-in method was assessed without changing its production activation scope.
The offline runner uses the saved Task D C-Mod and MAST-U distributions and
finite-domain analytical references for shifted Gaussians. It compares exact,
center-compensated, and PCHIP-compensated distributions with both integration
methods, including both signed axial half-spaces. The uniform fixed-domain
refinement cases retain their singular coarse cold-grid failures and captured
SciPy warnings. Commands, quantitative results, generated output files, and
remaining limitations are recorded in
[`numerical_verification.md`](numerical_verification.md#task-f2b-shifted-maxwellian-compensation).
The local result directory is
`Results/f2b_shifted_maxwellian_assessment_final2/`.

### Task F2C non-Maxwellian compensation

The shared opt-in compensator was tested on synthetic mixtures, asymmetric and
signed distributions, exact-zero support, and representative saved E2 H/H2
slices. Saved distributions were raw-projected to same-species velocity grids
with twice the radial resolution and unchanged domain extent; source center
moments supplied the conservation targets. Exponential tilts are now evaluated
only on the nonzero input support, preserving exact zeros without evaluating
irrelevant weights there.

Eight PCHIP solves converged and matched full-space density, characteristic-
scaled momentum, and kinetic energy within `4.44e-16`, `4.54e-12`, and
`4.25e-11` maximum absolute residual. Four saved H2 solves failed with a
singular response and 188 grouped SciPy slope-division warnings; they remain
solver failures rather than proven unattainable targets. A separate positive-
drift target outside a zero-truncated distribution's interpolation support was
demonstrably unattainable by multiplicative compensation, while the center
method completed. Unconstrained half-space particle and total-energy flux
changes reached `33.52%` and `61.02%`.

Focused compensation tests: **23 passed**. No kinetic runs or production PCHIP
remapping activation occurred. The runner, output list, quantitative results,
and limitations are recorded in
[`numerical_verification.md`](numerical_verification.md#task-f2c-non-maxwellian-compensation);
retained arrays and tables are under
`Results/f2c_nonmaxwellian_assessment/`.

### Task F2C remapping-grid resolution

The follow-up offline assessment retained all original nonuniform velocity
nodes and physical domain faces while halving the near-zero radial spacing and
axial zero-crossing interval. Same-species H2 PCHIP compensation converged for
all eight center/PCHIP solution and source-target combinations. Representative
actual H2-to-H production remaps still had singular PCHIP compensation
responses; no production compensation or kinetic simulations were run. Full
results and limitations are recorded in
[`numerical_verification.md`](numerical_verification.md#task-f2c-remapping-grid-resolution),
with outputs under `Results/f2c_remapping_resolution_assessment/`.

### Task F2D1 positive-PCHIP compensation feasibility

The shared PCHIP compensator now performs a necessary feasibility preflight for
nonnegative input distributions. For the actual axial Gauss nodes \(x_i\), the
axial second moment at prescribed mean \(\bar{x}\) is bounded below by the
piecewise-linear convex envelope of \(x_i^2\). The radial origin reconstruction
is \(f(r)=a+c r^2\) on \([0,v_{r,0}]\); nonnegativity gives a radial second
moment lower bound \(v_{r,0}^2/3\), while all remaining radial quadrature nodes
have \(r\ge v_{r,0}\). The sum of these bounds is checked against the requested
normalized total second moment. This is a necessary, not sufficient, condition;
it does not classify signed inputs or every sparse-support failure.

The offline runner is `scripts/f2d1_pchip_compensation_assessment.py`; retained
tables and distributions are under
`Results/f2d1_pchip_compensation_assessment_final/`. It evaluates the three
saved production transfers `fH -> fHM`, `fH2 -> fH2A`, and `fSH -> fSHA`,
including center-compensated production outputs and center/PCHIP source targets,
then rechecks selected saved F2A-F2C distributions. Production PCHIP
compensation and remapping remain inactive.

The preflight identifies all eight actual H2-to-H target definitions as
unattainable for a nonnegative PCHIP reconstruction: C-Mod target second
moments are `0.002253-0.002519` against a bound of `0.005285`, and MAST-U
targets are `0.000379-0.000434` against a bound of `0.006002`. The raw
destination projections have 150 exact zeros for C-Mod and 128 for MAST-U;
the existing center remap creates three negative samples per case. All eight
H-to-H2 PCHIP solves converge in 4-5 iterations and 21-26 reconstructions,
with runtimes `0.0212-0.0331 s`, PCHIP-evaluated residuals below `1.74e-13`,
and normalized shape L1 changes `2.54%-10.81%`. Outputs retain 9-18 negative
samples because the H source distributions are signed; no clipping occurs.
All eight `fSH -> fSHA` target cases still produce singular solver responses;
their targets are not excluded by the necessary bound, so they remain
unresolved solver failures rather than proven unattainable cases. Each response
becomes singular after 2-3 iterations and 15-20 PCHIP reconstructions
(`0.0230-0.0402 s`). `fH2A` feeds
the atomic solver's molecular moments and H:H2 elastic collision-frequency
calculation; `fSHA` is passed separately as the atomic kinetic source.

The five selected F2A-F2C saved cases converge in 3-4 iterations and 16-21
reconstructions. PCHIP-evaluated target residuals are at most `2.22e-16` in
density, `3.05e-12` in characteristic-scaled momentum, and `6.23e-11` in
kinetic energy; normalized shape L1 changes range from `1.07%` to `31.52%`.
Focused compensation/remapping tests report **26 passed**. A separate
deterministic check of 100 positive sampled profiles found no violation of the
derived lower bound. The remaining limitation is that this bound cannot
resolve the `fSH -> fSHA` singular responses.

### Task F2D2 atomic-grid resolution

The offline runner `scripts/f2d2_velocity_grid_resolution_assessment.py` uses
the unchanged production velocity-grid constructor and saved E2 atomic
temperature/configuration inputs to test `nvr=10` through `128`. It repeats
`fH2 -> H` and `fSH -> H` remapping and compensation for both saved kinetic
solution modes and both source integration targets; production simulations
and algorithm changes are excluded. Results, including distributions,
moments, convergence, failures and numerical warnings, are retained under
`Results/f2d2_velocity_grid_resolution_assessment_verified/`.

All four H2 target/source combinations first have nonnegative PCHIP and CENTER
outputs at `nvr=28` for C-Mod and `nvr=80` for MAST-U. For fSH, the corresponding
thresholds are `nvr=16` for PCHIP and `nvr=12` for CENTER. Passing the
necessary positive-PCHIP bound did not guarantee solver convergence: H2
responses remained singular after the bound passed, while fSH was not bound-
excluded but remained singular on the two coarsest grids. CENTER outputs had
negative samples in 66/208 successful cases; the most negative integrated
sample content reached 51.4% of target density. The grid constructor's outer
normalized axial face shifts about 7% over the tested resolutions; this is
reported rather than corrected by altering its grid mathematics. Detailed
metrics, exact limitations, warnings and the 27-test focused verification are
recorded in
[`numerical_verification.md`](numerical_verification.md#task-f2d2-atomic-velocity-grid-resolution).

### Task F3 PCHIP Maxwellian activation

The configured integration method is passed through all production
`create_shifted_maxwellian` call sites in `kinetic_h.py`, `kinetic_h2.py`, and
`kn1d.py`. CENTER retains its previous normalization and compensation sequence;
PCHIP uses `compensate_distribution_pchip` to match density, axial momentum,
and total kinetic energy using the nonlinear PCHIP moment response. PCHIP
compensation remains limited to Maxwellian construction; remapping is unchanged.

The F3 assessment compares analytical finite-domain references and physical
full-/half-space moments on saved Task D grids and constructor-generated
resolutions. It retained 48 failed PCHIP attempts on insufficient or
ill-conditioned grids; all tested constructor cases succeeded at `nvr=128`.
Successful outputs conserve the three requested full-space moments to
`4.44e-16` density, `1.18e-11` characteristic-scaled momentum, and
`8.82e-11` energy, with no negative samples. The assessment command, warning
counts, timings, saved arrays and detailed limitations are in
[`numerical_verification.md`](numerical_verification.md#task-f3-pchip-maxwellian-activation)
and `Results/f3_pchip_maxwellian_activation_assessment/`.
The full-space targets do not enforce half-space moments: even at `nvr=128`,
PCHIP-integrated half-space errors against finite analytical references reach
`47.7%` in density and `22.3%` in particle flux, so the cold-wall directional
moments remain resolution-limited.

### Task G PCHIP remapping activation

The configured method now reaches all three production `interp_fvrvxx` paths:
`fH -> fHM`, `fH2 -> fH2A`, and `fSH -> fSHA`. PCHIP mode uses PCHIP source
moments, nonlinear PCHIP destination compensation, and PCHIP density
renormalization; CENTER remains the default and keeps its existing path.

The offline G assessment compares both integration methods on saved CENTER and
PCHIP C-Mod/MAST-U distributions, without rerunning the kinetic simulations.
All four `H2 -> H` PCHIP cases explicitly report targets below the
nonnegative-grid second-moment bound, and all four `fSH -> H` PCHIP cases report
a singular nonlinear response. These failures are retained without clipping,
target relaxation, or CENTER fallback. The `H -> H2` PCHIP cases conserve the
selected three moments to solver tolerance but retain negative samples present
in signed inputs. Full details, exact outputs, tests, and reproduction command
are recorded in
[`numerical_verification.md`](numerical_verification.md#task-g-pchip-remapping-activation)
and `Results/g_pchip_remapping_activation_assessment/`.
