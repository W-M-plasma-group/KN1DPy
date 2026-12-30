# C-Mod numerical robustness studies

This page documents the reproducibility package in `reproducibility/cmod/`. It describes simulation inputs and code provenance, not a scientific technical report.

## Study purposes and implementation versions

- **V2c (H0–H4):** hybrid-PCHIP velocity-grid refinement and sensitivity. This study used the accepted **J8d** solver state.
- **V2d (C0–C4):** CENTER grid-refinement comparison against the corresponding V2c configured meshes. This study also used **J8d**.
- **V2e (H2–H4):** repeat of successful hybrid cases to record the corrected, selected-method particle-conservation diagnostics and verify that diagnostics do not alter physical outputs. This study used **J9**.

The reproducibility inputs are self-contained under `reproducibility/cmod/`: each case has its physical profile arrays in `run_configuration.json`, TOML settings, resolved settings, case metadata, and instrumented execution script. The three small CENTER baseline NPZ files used by the V2c/V2d comparison and plotting stages are under `reference/center/`. V2e compares outputs against V2c generated in the same Results tree; run V2c before V2e when regenerating the V2e comparison.

## Environment and rate data

The project requires Python 3.12 or newer, NumPy 2.1+, SciPy 1.14+, Matplotlib 3.5+, and tomli-w 1.0+. From a clone, install the package in an isolated environment:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e .
```

On POSIX systems, use `python3.12 -m venv .venv`, then `.venv/bin/python -m pip install -e .`.

The effective database selections recorded in the per-case `resolved_configuration.json` files are:

- Atomic ionization and recombination: ADAS. Recombination follows the configured `ion_rate="adas"` because `recomb_rate` is unset.
- Atomic charge exchange and elastic scattering: Janev.
- Molecular inelastic reactions, elastic scattering, and the enabled simple H2+ charge-exchange path: Janev.

Janev rate implementations are packaged as Python data/code. The ADAS ADF11 `scd12_h.dat` and `acd12_h.dat` and ADF15 `pec12_h_pju_h0.dat` are not redistributed; the repository's ADAS modules retrieve them from the documented Open-ADAS URLs on first use and cache them in `KN1DPy/rates/adas/`. Network access to `open.adas.ac.uk` is therefore required on first execution if those files are not already present. No local Dropbox input is required. The inline C-Mod profiles in each case JSON are the physical input snapshot.

## Running the studies

Run from the repository root. The launcher refuses to overwrite an existing study directory; choose a new `--results-root` to keep prior outputs untouched.

```powershell
.\.venv\Scripts\python.exe scripts\reproduce_cmod.py V2c
.\.venv\Scripts\python.exe scripts\reproduce_cmod.py V2d
.\.venv\Scripts\python.exe scripts\reproduce_cmod.py V2e
.\.venv\Scripts\python.exe reproducibility\cmod\V2e\analyze_v2e.py
```

For V2e's offline comparison, V2c must already have been generated in the same Results root. Each study writes outputs under `Results/<study-directory>/<case>/`; launcher logs and `reproduction_run_summary.json` preserve process status. Instrumented per-case scripts save physical outputs, distribution snapshots, diagnostics, and (for applicable studies) comparison plots. They locate the repository by searching parent directories for `pyproject.toml`; configuration inputs are read from their packaged case directory, and outputs are written beneath the selected Results root. If you select a non-default root with `--results-root`, set `KN1DPY_CMOD_RESULTS_ROOT` to that same directory before running the V2e analysis command.

To reproduce the historical V2c/V2d solver state from a clone of the committed J9 tree, check out the recorded base `536cc3f08a647165e859124fed45006e4e9156d4` in a separate worktree and apply `reproducibility/cmod/provenance/j8d_worktree.patch` there. Run V2c and V2d in that worktree. The patch hash, base commit, instrumentation-script hashes, and reference-data hashes are recorded in `reproducibility/cmod/provenance/provenance.json`. The committed branch code is the J9 state for V2e; the historical patch is not needed for V2e.

The V2c/V2d scripts retain their historical diagnostic definitions. V2e's `analyze_v2e.py` reintegrates the saved, accumulated gain/loss distributions with CENTER and PCHIP, reports the corrected separate-integral residual, and separately records the integral of the gain-minus-loss distribution because hybrid integration is nonlinear. It also compares the physical model output NPZ arrays with V2c.

## Expected coarse-grid failures

The following are the observed, expected first two coarse-grid failures; the launcher continues to later cases:

- V2c H0 and H1: `PchipCompensationError` during Maxwellian compensation (H0 exceeded the 30-iteration limit; H1's line search stalled).
- V2d C0 and C1: `RemappingCompensationError` at spatial plane 0 after the CENTER remap compensation retry limit (100) was reached.

These are recorded numerical outcomes, not packaging or launcher failures. Do not change mesh settings to suppress them when reproducing the accepted study.

## Configured versus generated velocity grids

`mesh_size` is a grid-generation input, not a promise that the resulting number of velocity nodes equals that value. The accepted V2d grid audit compared each CENTER case to its V2c hybrid counterpart. Actual radial/axial velocity-node counts were:

| Pair | Configured H / H2 mesh sizes | CENTER atomic (vr, vx) | Hybrid atomic (vr, vx) | Molecular (vr, vx), both methods |
|---|---:|---:|---:|---:|
| C0 / H0 | 6 / 3 | 6 / 12 | 10 / 20 | 10 / 20 |
| C1 / H1 | 8 / 4 | 8 / 16 | 12 / 24 | 11 / 22 |
| C2 / H2 | 10 / 6 | 10 / 20 | 14 / 28 | 13 / 26 |
| C3 / H3 | 14 / 12 | 14 / 28 | 18 / 36 | 19 / 38 |
| C4 / H4 | 20 / 19 | 20 / 40 | 24 / 48 | 26 / 52 |

For every pair, spatial node counts matched exactly. Molecular velocity nodes matched exactly between CENTER and hybrid; atomic velocity-node counts differed by four radial and eight axial nodes, and the generated atomic coordinate arrays were not equal. These accepted differences are preserved; this package does not change the grid-generation algorithm or configured mesh values.
