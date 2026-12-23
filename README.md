# KN1D

KN1D is a 1D-space, 2D-velocity kinetic neutrals code developed by B. LaBombard (MIT PSFC). KN1DPy is a Python translation of the original IDL code (the original IDL version is also included in the `IDL/` directory of this repository).

This translation was written by Nicholas Brown at William & Mary (njbrown@wm.edu), and is now maintained by Jamie Dunsmore at MIT (jduns@mit.edu).

A comprehensive description of the algorithm can be found in this [PSFC report (LaBombard, 2001)](https://library.psfc.mit.edu/catalog/reports/2000/01rr/01rr003/01rr003_full.pdf).

---

## Getting Started

### Installation

KN1DPy requires Python ≥ 3.12. If your system Python is older (common on HPC clusters), [uv](https://docs.astral.sh/uv/) is the easiest way to install a newer version without admin access.

Three install options are available:

**Option 1 — pip (recommended for most users)**

Works with your existing Python environment and integrates easily with other packages.

```bash
git clone https://github.com/W-M-plasma-group/KN1DPy.git
cd KN1DPy
pip install -e .
```

**Option 2 — pixi (recommended if you use conda-based environments)**

[pixi](https://pixi.sh) manages a self-contained conda environment. Useful if you need conda-forge packages alongside KN1DPy.

```bash
curl -fsSL https://pixi.sh/install.sh | bash
cd KN1DPy
pixi install
pixi shell
```

**Option 3 — pixi with locked environment (for exact reproduction of reference results)**

A `pixi.lock` file pinning the exact environment used to generate the reference outputs is provided in `lock_files/`. Follow the same steps as Option 2, but after `cd KN1DPy` and before `pixi install`, copy the lock file to the repo root:

```bash
cp lock_files/pixi.lock .
```

### Running your own case

The example run scripts (e.g. `examples/C-Mod/run_cmod_test_python.py`) can be used as templates. The inputs are loaded from a `.sav` file, but any format (`.pkl`, `.npz`, etc.) can be used — just read the data into numpy arrays and pass them directly to `kn1d()`. See [Inputs](#inputs) for a full description of the required arguments.

---

## Examples

Three example cases are provided in the `examples/` directory: **C-Mod**, **MAST-U**, and **DIII-D**. Each includes input files, run scripts for both Python and IDL, pre-computed output files, and scripts for comparing and plotting the results.

> **Note:** The Python version will only reproduce the IDL results exactly when run using the `config.toml` that is saved alongside each set of outputs in `examples/<device>/python_output/`. 

All commands must be run from the **KN1DPy root directory**.

Each example directory has the following structure:

```
examples/<case>/
  input/                          input .sav file
  python_output/                  KN1DPy output files and the config used
  IDL_output/                     IDL output files
  run_<case>_test_python.py       Python run script
  run_<case>_test_idl.pro         IDL run script
  plot_<case>_test_comparison.py  side-by-side comparison plots
  check_<case>_outputs.py         numerical comparison table
```

---

### Python

The python cases can be run straightforwardly from the root directory using the following commands:

```bash
python examples/C-Mod/run_cmod_test_python.py
python examples/MAST-U/run_mastu_test_python.py
python examples/DIII-D/run_diiid_test_python.py
```

---

### IDL

> **Note:** An IDL licence is required. If you do not have one, you can still process the pre-computed IDL outputs that are already included in each `examples/<device>/IDL_output/` directory.

IDL requires a Fortran shared library (`fast_b2val.so`) located in the `IDL/` directory. The `LD_LIBRARY_PATH` environment variable must be set when launching IDL so that it can find this library. Launch IDL from the terminal:

```bash
LD_LIBRARY_PATH=$(pwd)/IDL:$LD_LIBRARY_PATH idl
```

Then at the IDL prompt, replacing `<device>` and `<proc>` with the values from the table below:

```idl
.compile IDL/kn1d.pro
.run examples/<device>/run_<device>_test_idl.pro
<proc>
```

| Case   | `<device>` | `<proc>`             |
|--------|------------|----------------------|
| C-Mod  | `C-Mod`    | `run_cmod_test_idl`  |
| MAST-U | `MAST-U`   | `run_mastu_test_idl` |
| DIII-D | `DIII-D`   | `run_diiid_test_idl` |

> **Warning:** Do not place any `.so` files in the KN1DPy root directory. IDL resolves shared library paths relative to the working directory first, so a stray `fast_b2val.so` in the root will be picked up before the one in `IDL/` and may cause the code to crash.

---

## Inputs

The main entry point is `kn1d()` in `KN1DPy/kn1d.py`. All array inputs should be 1D numpy arrays of length `nx`, defined on the radial coordinate grid `x`.

| Parameter  | Type            | Units         | Description |
|------------|-----------------|---------------|-------------|
| `x`        | ndarray (nx)    | m             | x-coordinate |
| `xlimiter` | float           | m             | Limiter position |
| `xsep`     | float           | m             | Separatrix position |
| `GaugeH2`  | float           | mTorr         | Molecular neutral pressure at the wall |
| `mu`       | float           | —             | Ion mass: 1 = hydrogen, 2 = deuterium |
| `Ti`       | ndarray (nx)    | eV            | Ion temperature profile |
| `Te`       | ndarray (nx)    | eV            | Electron temperature profile |
| `n`        | ndarray (nx)    | m⁻³           | Electron density profile |
| `vxi`      | ndarray (nx)    | m s⁻¹         | Plasma flow velocity (negative = towards wall). Generally set this to 0 |
| `LC`       | ndarray (nx)    | m             | Connection length to nearest limiter along field lines (0 = infinity) |
| `PipeDia`  | ndarray (nx)    | m             | Effective diameter of the pressure gauge pipe for side-wall collisions (0 = disabled, which is the most common setting) |

---

## Outputs

When `File` is specified, `kn1d()` writes four `.npz` files and a copy of the active `config.toml` to the output directory. The `.npz` files can be loaded with `numpy.load()`.

| File | Description |
|------|-------------|
| `KN1D_H.npz` | Atomic hydrogen results. The core output is `fH`, the 2D velocity distribution function (vr × vx) on the atomic spatial grid `xH`. All atomic quantities — density `nH`, particle flux `GammaxH`, temperature `TH`, ionization source `Sion`, emissivities, and higher-order moments — are derived from this distribution function. |
| `KN1D_H2.npz` | Molecular hydrogen results. The core output is `fH2`, the 2D velocity distribution function (vr × vx) on the molecular spatial grid `xH2`. Derived quantities include `nH2`, `GammaxH2`, `TH2`, and the atomic and ion source terms `SH` and `SP`. |
| `KN1D_input.npz` | The input profiles (`Ti`, `Te`, `n`, etc.) interpolated onto both the atomic and molecular spatial grids, together with the velocity grid arrays (`vrA`, `vxA`, `vrM`, `vxM`). Useful for plotting inputs and outputs on the same axes. |
| `KN1D_mesh.npz` | The raw velocity and spatial grid parameters used internally. |
| `config.toml` | A copy of the configuration used for this run, so the outputs are fully self-documenting. |

---

## Configuration

As well as the inputs, the settings for each run (e.g choice of atomic rate coefficients and mesh sizes) can be controlled via `config.toml` in the root directory (or a custom path passed via `config_path`). The settings that can be changed in the `config.toml` file are as follows...

### Final-output distribution integration

Both `kn1d()` and `kn1d_lite()` accept `distribution_integration="center"` or
`distribution_integration="pchip"`. The default is `"center"`. The TOML
equivalent is:

```toml
[numerical]
distribution_integration = "center"
```

PCHIP provides separate final H/H2 physical moments: density, particle flux
and mean velocity, pressure and temperature, stress, and heat flux. In the
full molecular solver, it also normalizes the H2 incoming boundary when an
explicit compatible smooth parent is available; otherwise that boundary uses
the center fallback. This boundary mode can change the coupled kinetic
solution, while the selected final PCHIP moment fields remain separate from
the center fields.

Discrete transport and coupled wall particle accounting, convergence,
collision calculations, compensation, remapping, and internal kinetic
moments remain center-based. PCHIP fields are appended to the result/dataclass
and output `.npz` files with `_pchip` suffixes.

### `kinetic_h` and `kinetic_h2`

| Key              | Description |
|------------------|-------------|
| `mesh_size`      | Number of velocity grid points. Likely needs to be increased from default for cases with > 500 eV pedestals. |
| `grid_fctr`      | Scales the physics-based maximum spatial grid spacing. Smaller values give a finer mesh. Default `0.3` (matching the IDL default). Lower values mean finer resolution. |
| `extra_energy_bins_eV` | Additional velocity grid points at the specified energies (eV). `kinetic_h` has no hardcoded energy bins, but `kinetic_h2` already has hardcoded energy bins at `0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0`, so any `kinetic_h2` inputs here will be in addition to these. Default `[]`. |
| `ion_rate`       | Ionization rate method: `"adas"` (recommended), `"jh"` (Johnson–Hinnov), `"collrad"`, `"janev"`, `"amjuel"` (Sawada–Fujimoto H.4 2.1.5), or `"degas2"`. (`kinetic_h` only) |
| `recomb_rate`    | Optional independent recombination rate method: `"adas"`, `"jh"` (Johnson–Hinnov), `"janev"`, or `"amjuel"` (Sawada–Fujimoto H.4 2.1.8). If omitted, recombination retains its legacy selection based on `ion_rate`. (`kinetic_h` only) |
| `cx_rate`        | Atomic CX data model: `"janev"` (default), `"hydhel"`, or `"degas2"`. HYDHEL uses H.1 in the full operator and H.3 in simple mode. DEGAS-2 provides a rate coefficient for simple mode; full mode retains the Janev cross-section kernel. (`kinetic_h` only) |
| `h2_rate`        | Molecular reaction rates: `"janev"` (default) or `"degas2"` effective collisional-radiative rates. (`kinetic_h2` only) |
| `elastic_rate`   | Elastic proton-neutral momentum-transfer data: `"janev"` (default) or `"degas2"`. Select independently under `kinetic_h` and `kinetic_h2`. |

The AMJUEL option uses D. Reiter's January 13, 2020 AMJUEL H.4 reaction 2.1.5 (Sawada–Fujimoto effective hydrogen ionization). Its natural-log polynomial uses electron temperature in eV, density scaled by `1e14 m^-3`, and coefficient order `[temperature_power, density_power]`; the returned rate coefficient is in `m^3/s`. The fit accepts `0.1–20,000 eV`; temperatures outside that range and nonfinite inputs, negative density, or nonpositive temperature are rejected. Densities below `1e14 m^-3` use the corona-limit boundary, including zero density, and densities above `1e22 m^-3` use the high-density LTE boundary.

With `ion_rate = "amjuel"` or `"degas2"`, the kinetic hydrogen ionization operator and both atomic-hydrogen mesh estimates use the selected model with their local density and temperature profiles. ADAS SCD is used in both estimates when `ion_rate = "adas"`. The molecular mesh follows `h2_rate`; with its default, it retains the existing Janev estimate. If `recomb_rate` is omitted, the legacy recombination selection is retained: Johnson–Hinnov ionization selects Johnson–Hinnov recombination, ADAS ionization selects ADAS recombination, and Janev, COLLRAD, AMJUEL, and DEGAS-2 ionization select Janev recombination. Setting `recomb_rate` overrides only recombination.

The AMJUEL recombination option uses D. Reiter's January 13, 2020 AMJUEL H.4 reaction 2.1.8 (effective hydrogenic recombination to H(1s), radiative plus three-body contributions; source reference [7], PDF p. 173 / printed p. 141). Its 9×9 natural-log polynomial uses electron temperature in eV, density scaled by `1e14 m^-3`, and coefficient order `[temperature_power, density_power]`; it returns `m^3/s`. The source fit range is `0.1–20,000 eV` and `1e14–1e22 m^-3`, with reported maximum and mean fit errors of 9.31% and 0.745%. Temperatures outside the inclusive fit range and nonfinite inputs, negative density, or nonpositive temperature are rejected. Densities below the fit range use the source-defined corona boundary; densities above it use the upper fit-boundary value. The function `sigmav_rec_h1s_amjuel` is also available for direct coefficient evaluation. In the kinetic solver, the selected coefficient enters the existing recombination operator as `ne * coefficient / vth`; selecting AMJUEL does not otherwise change the operator or recombination enablement.

### DEGAS-2 rate tables

DEGAS-2 rate data are licensed and are not included in KN1DPy. To enable a DEGAS-2 option, export the required `.npz` tables from an authorized DEGAS-2 installation with `KN1DPy/rates/degas2/export_degas2_rates.py` and place them in `KN1DPy/rates/degas2`, or set `KN1DPY_DEGAS2_DIR` to their directory. Tables are loaded lazily; selecting a model without its required table raises an actionable `FileNotFoundError`. No runtime dependency on OMFIT is introduced.

`ion_rate = "degas2"` selects its density-dependent effective hydrogen ionization coefficient. `h2_rate = "degas2"` selects the effective molecular channels and uses their combined dissociation terms without double-counting the separate Janev channels. `elastic_rate = "degas2"` selects the momentum-transfer cross sections for H⁺–H or H⁺–H₂. The simple atomic `cx_rate = "degas2"` uses the exported Maxwellian-averaged coefficient with the solver's per-amu arguments; because no raw cross section is exported, full atomic CX continues to use Janev's cross-section kernel. The atomic mesh proxy follows the active operator: it uses the DEGAS-2 rate for simple CX and the Janev proxy for full CX. Model selections do not change the default Janev models.

### Standalone HYDHEL H.1 charge-exchange cross section

The independent evaluator `KN1DPy.rates.hydhel.sigma_cx_h0_hydhel` implements D. Reiter's HYDHEL H.1 reaction 3.1.8 (January 13, 2020): resonant p + H(1s) charge exchange. It returns `m^2`, applies the published low-energy, main (0.1–500,000 eV), and high-energy branches, and uses the source's `Mcross = 1 amu` convention. `sigma_v_cx_h0_hydhel` returns `sigma(g) * g` in `m^3/s` and handles the zero-speed limit without evaluating `log(0)`.

Set `kinetic_h.cx_rate = "hydhel"` to use HYDHEL H.1 in the full atomic `H_P_CX` operator or H.3 in simple mode. Both paths use equivalent hydrogen arguments referenced to 1 amu while retaining the actual H/D isotope mass in the velocity distribution and physical momentum/energy moments; applying the hydrogen data to deuterium is an isotope-transfer approximation. The simple-rate path converts physical ion temperature and neutral-ion relative velocity before clipping both H.3 arguments to the adopted Janev interval, 0.1–20,100 eV. This is an implementation convention, not a published HYDHEL validity range; the standalone H.3 evaluator remains unclipped. Janev remains the default. The atomic mesh refinement estimate now uses the selected database's rate representation; its H.3 proxy retains the existing minimum-speed approximation and does not include plasma flow. HYDHEL does not alter molecular mesh rates; a separately selected `h2_rate = "degas2"` changes the molecular loss proxy as described above. See [HYDHEL H.2/H.3 and solver status](docs/hydhel_h2_h3_cx.md) and [HYDHEL H.1 details](docs/hydhel_h1_cx.md).

### `collisions`

Each flag enables or disables a specific collision channel:

| Key         | Description |
|-------------|-------------|
| `H2_H2_EL`  | H₂ → H₂ elastic self-collisions |
| `H2_P_EL`   | H₂ → H⁺ elastic collisions |
| `H2_H_EL`   | H₂ ↔ H elastic collisions |
| `H2_P_CX`   | H₂ → H₂⁺ charge exchange |
| `H_H_EL`    | H → H elastic self-collisions |
| `H_P_CX`    | H → H⁺ charge exchange |
| `H_P_EL`    | H → H⁺ elastic collisions |
| `SIMPLE_CX` | Use simplified CX collisions (neutrals born with ion distribution) |

---

## kn1d_lite

`kn1d_lite` is a simplified version of `kn1d` that is designed to be run on closed field lines (inside the separatrix).
It ignores molecules, and simply calculates the atomic neutral density for specified plasma profiles on the closed field lines. See [docs/kn1d_lite.md](docs/kn1d_lite.md) for a full description and instructions on how to run.
