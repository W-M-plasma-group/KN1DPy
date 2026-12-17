# A03: `origin/main` integration review

## Checkpoint and incoming changes

The local `velocity-moments` branch was clean at pre-merge checkpoint
`bdcbd870ab0d3bdacc4f56e5712b81160f0fc445`. The annotated local tag
`a03-pre-main-merge-bdcbd87` preserves this checkpoint. The common ancestor
with `origin/main` is `bb22c87210f64a899ee3f17719b150fb193985e2`.

The refreshed remote heads are `origin/main` at
`73d5eb04b7565b4f0e05900b3b1f8d073469e005` and `origin/velocity-moments` at
`635724a6adf79597e583ede91268bfe1c2d70899`. Before the local merge, the
development branch was 26 commits ahead and 0 behind its remote, and 27 ahead
and 3 behind `origin/main`. The fetch showed no new remote changes since the
previous assessment.

The incoming commits were:

- `6c4333cdb956e56f7adc1bc70a6441f24a0d836a`: cap the outer H/H2 iteration
  loop at 50 iterations by default and warn if the cap is reached.
- `aabc6a8a6aab6ef0eac9511219a8dc7b25987e82`: add DEGAS-2 ionization, simple
  CX, H2 reaction, and elastic momentum-transfer selections and the local
  export/runtime code.
- `73d5eb04b7565b4f0e05900b3b1f8d073469e005`: package the existing
  Johnson–Hinnov `.npz` coefficient file.

The incoming commits contain no test changes. They add no runtime dependency.
DEGAS-2 rate tables remain licensed and are not present in the repository.

## Reconciliation

Git reported textual conflicts in `KN1DPy/kinetic_h.py` and
`KN1DPy/kn1d.py`. The other overlapping changes in `KN1DPy/utils.py` and
`KN1DPy/kinetic_h2.py` merged textually but required semantic reconciliation.

- **`kinetic_h.py`:** Preserved AMJUEL ionization and independent recombination,
  HYDHEL H.1 full-CX and clipped H.3 simple-CX, and all Janev defaults. Added
  DEGAS-2 ionization, simple-CX and proton–hydrogen elastic dispatch. Full
  DEGAS-2 CX intentionally uses the Janev cross-section kernel because the
  exported DEGAS-2 input is a Maxwellian-averaged rate, not a raw cross
  section. Model-aware CX matrix/frequency invalidation remains active for
  Janev, HYDHEL, and DEGAS-2.
- **`kn1d.py`:** Combined AMJUEL and DEGAS-2 rate validation with existing
  recombination/CX validation and the incoming `max_iter=50` limit. Janev
  remains the default. The selected simple/full CX mode and H2 rate now reach
  the mesh estimator.
- **`utils.py`:** Kept the pre-existing positional `KHConfig` field order,
  including `recomb_rate` and `cx_rate`; appended the new H2 and elastic
  selectors. Rewrote dictionary conversion with keyword arguments so these
  model fields cannot shift positional values.
- **`kinetic_h2.py`:** Preserved the incoming DEGAS-2 effective channel
  replacements and zeroed the Janev channels already included in combined
  rates. Retained the local solver behavior and the unchanged Janev default.
- **`kinetic_mesh.py`:** Added the matching atomic and molecular mesh-rate
  representations without changing the existing mesh construction algorithm.
  DEGAS-2 ionization and H2 loss coefficients are used in both mesh estimates.
  The DEGAS-2 CX proxy is used only for simple CX; full CX uses the Janev
  proxy, matching the actual full operator. Existing H/D per-amu conventions
  are preserved. The legacy initial COLLRAD/Johnson–Hinnov mesh estimate
  remains Janev, as required by its existing regression test.
- **Configuration propagation:** `kn1d`, `kn1d_lite`, and the TORAX-facing
  source preserve existing CX selections and can pass DEGAS-2 CX/elastic
  options. The TORAX source still defaults to Janev.
- **Packaging:** The built wheel contains
  `rates/johnson_hinnov/jh_bscoef.npz` and does not contain DEGAS-2 `.npz`
  tables. Those remain ignored/unbundled and are loaded only when selected.

No collision-matrix gain/loss equations, physical moments, single-isotope
conventions, ADAS/AMJUEL/HYDHEL options, or regression references were
discarded. No scientific simulation comparisons were rerun.

## Verification

Focused `.venv` checks for atomic dispatch, CX cache invalidation, mesh
selection, H2 channel replacement, missing licensed data, and the iteration
cap: **80 passed, 1 skipped**. The optional TORAX test is skipped because
`chex` is not installed; TORAX callback/runtime behavior therefore remains
untested here. Pylance reported no syntax errors in the modified Python files
and verified all 11 `KineticMesh` and both `calc_kn1d_lite` call sites against
their updated signatures.

The isolated wheel check passed. A first wheel attempt in the Dropbox-backed
workspace hit an access-denied lock while writing generated metadata; retrying
from a temporary local source copy succeeded. This verifies package contents
only; it is not a scientific validation of Johnson–Hinnov coefficient values
or solver results.

The complete `.venv` suite reported **397 passed, 13 failed, 17 warnings,
1 skipped**. This is 15 additional passing test cases compared with the
established pre-merge baseline of **382 passed, 13 known failures, 17
warnings, 1 optional-integration skip**. The same 13 numerical failures
remain: 12 velocity-geometry validation cases and the energy-bin temperature
normalization assertion. There are no additional failures or warnings. All
48 regression snapshots passed.

The DEGAS-2 dispatch tests use controlled coefficients because licensed
DEGAS-2 table files are not available in this environment. Full numerical
validation of those physical tables requires an authorized local export.

## Git state

The merge was finalized locally in commit
`b6aa19b463a4ec3dcef32da3538385d5ee5cf13c`, with parents
`bdcbd870ab0d3bdacc4f56e5712b81160f0fc445` and
`73d5eb04b7565b4f0e05900b3b1f8d073469e005`. The pre-merge tag remains the
recovery point. After fetching, the branch is 30 commits ahead and 0 behind
`origin/velocity-moments`, and 28 ahead and 0 behind `origin/main`. The
worktree is clean. No push, rebase, or checkout of `main` occurred; generated
Results outputs and licensed DEGAS-2 data are excluded.
