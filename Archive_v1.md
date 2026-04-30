# OpenVSP Controller — Technical Wiki

> Complete reference for contributors, advanced users, and anyone who wants to understand how the system works end-to-end.

---

## Table of contents

1. [Project overview](#1-project-overview)
2. [Physical theory background](#2-physical-theory-background)
   - 2.1 [Vortex Lattice Method (VSPAERO)](#21-vortex-lattice-method-vspaero)
   - 2.2 [Aerodynamic coefficients and reference quantities](#22-aerodynamic-coefficients-and-reference-quantities)
   - 2.3 [Longitudinal static stability](#23-longitudinal-static-stability)
   - 2.4 [Stability derivatives and the `.stab` file](#24-stability-derivatives-and-the-stab-file)
   - 2.5 [Mass properties and the center of gravity](#25-mass-properties-and-the-center-of-gravity)
   - 2.6 [Optimization methods](#26-optimization-methods)
3. [Repository architecture](#3-repository-architecture)
   - 3.1 [Directory map](#31-directory-map)
   - 3.2 [Runtime layout rationale](#32-runtime-layout-rationale)
4. [The `vspopt` package — module-by-module reference](#4-the-vspopt-package--module-by-module-reference)
   - 4.1 [`__init__.py`](#41-__init__py)
   - 4.2 [`openvsp_runtime.py`](#42-openvsp_runtimepy)
   - 4.3 [`wrapper.py`](#43-wrapperpy)
   - 4.4 [`model.py`](#44-modelpy)
   - 4.5 [`vspaero.py`](#45-vspaeropy)
   - 4.6 [`postprocess.py`](#46-postprocesspy)
   - 4.7 [`optimization.py`](#47-optimizationpy)
   - 4.8 [`plotting.py`](#48-plottingpy)
   - 4.9 [`notebook_helpers.py`](#49-notebook_helperspy)
   - 4.10 [`reporting.py`](#410-reportingpy)
   - 4.11 [`utils.py`](#411-utilspy)
5. [Data flow diagram](#5-data-flow-diagram)
6. [The main notebook walkthrough](#6-the-main-notebook-walkthrough)
7. [Optimization subsystem in depth](#7-optimization-subsystem-in-depth)
   - 7.1 [Design variable kinds](#71-design-variable-kinds)
   - 7.2 [Objective function and constraints](#72-objective-function-and-constraints)
   - 7.3 [Gradient-based optimizer (SLSQP)](#73-gradient-based-optimizer-slsqp)
   - 7.4 [Bayesian optimizer (Optuna TPE)](#74-bayesian-optimizer-optuna-tpe)
   - 7.5 [Two-phase optimizer](#75-two-phase-optimizer)
8. [Key data structures](#8-key-data-structures)
   - 8.1 [`VSPAEROResults`](#81-vspaerorresults)
   - 8.2 [`DesignVariable`](#82-designvariable)
   - 8.3 [`ObjectiveSpec`](#83-objectivespec)
   - 8.4 [`OptimizationResult`](#84-optimizationresult)
   - 8.5 [`MassProperties`](#85-massproperties)
9. [OpenVSP artifact files](#9-openvsp-artifact-files)
10. [Setup and bootstrap internals](#10-setup-and-bootstrap-internals)
11. [Testing and verification](#11-testing-and-verification)
12. [Extending the project](#12-extending-the-project)
13. [Known limitations and caveats](#13-known-limitations-and-caveats)

---

## 1. Project overview

**OpenVSP Controller** (`vspopt`) is a Python toolkit that wraps the OpenVSP aerodynamic solver (VSPAERO) in a high-level, notebook-friendly API. Its primary purpose is:

- **Automated sweeps**: run VSPAERO alpha sweeps programmatically without touching the OpenVSP GUI.
- **Stability-driven analysis**: parse `.stab` files to extract longitudinal stability derivatives, static margin, and neutral point after every run.
- **Design optimization**: treat geometry parameters, center-of-gravity position, and control-surface deflections as continuous design variables and drive them toward an aerodynamic or stability objective using gradient or Bayesian methods.
- **Reproducible exports**: write every sweep and optimization result to paired `.csv` / `.txt` tables and `.png` figures in a timestamped directory under `exports/`.

The system is intentionally self-contained: the OpenVSP 3.48.2 Windows binary and its Python extension module are committed directly to the repository, so no manual install is required.

---

## 2. Physical theory background

### 2.1 Vortex Lattice Method (VSPAERO)

VSPAERO implements a **Vortex Lattice Method (VLM)**, a numerical technique from potential flow theory. The key assumptions are:

- The flow is **inviscid**, **incompressible** (extended to subsonic compressible via Prandtl–Glauert), and **irrotational** (potential flow).
- Lifting surfaces (wings, tails) are replaced by **bound vortex filaments** arranged on a lattice of panels. Each panel carries a horseshoe vortex with a bound segment on the quarter-chord line and two trailing legs extending to the Trefftz plane.
- The **Kutta condition** is satisfied at the trailing edge: the vortex strength is solved such that the flow is tangent to the mean camber surface at each control point (three-quarter chord of each panel).
- The system of linear equations `[AIC]{Γ} = {RHS}` is solved for the vortex strengths `Γ`, where `AIC` is the aerodynamic influence coefficient matrix and `RHS` encodes the freestream boundary condition.

Once vortex strengths are known, forces are computed via the **Kutta–Joukowski theorem**: `dL = ρ V × Γ dl`, integrated over all panels.

VSPAERO also supports a **panel method** for thick bodies (fuselage, pods), which accounts for volume effects and source/doublet distributions. In this project, the dual-set approach is used:
- **Thin set** (vortex lattice): wings, tails, fins, control surfaces.
- **Thick set** (panel method): fuselage and bodies of revolution.

The Prandtl–Glauert compressibility correction scales pressures by `1/β` where `β = √(1 − M²)`, allowing the solver to remain meaningful up to approximately M ≈ 0.7–0.8.

Wake iteration is used to account for the displacement of the vortex wake. More wake iterations (`WakeNumIter`) give more accurate induced drag at the cost of compute time.

### 2.2 Aerodynamic coefficients and reference quantities

All forces and moments are non-dimensionalized by:

```
CL  = L  / (q_∞ · Sref)
CD  = D  / (q_∞ · Sref)
CM  = My / (q_∞ · Sref · cref)
CS  = Fy / (q_∞ · Sref)
```

where `q_∞ = ½ρV²` is dynamic pressure, `Sref` is the reference wing area, and `cref` is the reference (mean aerodynamic) chord. `bref` is the reference span, used to non-dimensionalize rolling and yawing moments.

These reference quantities are stored in the `.vsp3` file inside the `VSPAEROSettings` container and are read via `wrapper.get_reference_quantities()`.

The **Oswald efficiency factor** `e` characterizes the deviation of the actual span-wise lift distribution from the ideal elliptical distribution:

```
CDi = CL² / (π · AR · e)
```

where `AR = bref² / Sref` is the aspect ratio. Values of `e` close to 1 indicate near-elliptical loading (efficient wing). VSPAERO computes `e` directly from the induced drag decomposition.

**L/D** (lift-to-drag ratio) is the primary efficiency metric:

```
L/D = CL / CD
```

Its maximum value `(L/D)_max` occurs at the angle of attack where `dCD/dCL = CD/CL` — i.e., where a tangent line from the origin touches the drag polar (CL vs CD parabola).

### 2.3 Longitudinal static stability

An aircraft is **statically stable in pitch** if a perturbation in angle of attack generates a restoring pitching moment that tends to return the aircraft to trim:

```
∂CM/∂CL < 0   (stable)
∂CM/∂CL > 0   (unstable)
```

The **neutral point** `X_np` is the longitudinal CG position at which `∂CM/∂CL = 0`. It is the effective aerodynamic center of the whole aircraft configuration.

The **static margin (SM)** is the distance between the neutral point and the actual CG, expressed as a fraction of the mean aerodynamic chord:

```
SM = (X_np - X_cg) / cref
```

A positive static margin means the CG is ahead of the neutral point, giving natural pitch stability. Typical transport aircraft operate at SM ≈ 0.05–0.15. Highly maneuverable aircraft or configurations with active FBW may operate at SM near zero or even slightly negative.

In VSPAERO, stability runs (`UnsteadyType = STABILITY_DEFAULT`) perturb the state at each alpha point to compute all six stability derivatives (Cma, CLa, Cmq, etc.) and write them to the `.stab` file.

### 2.4 Stability derivatives and the `.stab` file

The `.stab` file contains one block per alpha point, separated by lines of asterisks. Each block includes:

| Key | Physical meaning |
|---|---|
| `CL` | Total lift coefficient at this trim alpha |
| `CD` | Total drag coefficient |
| `CMy` | Pitching moment coefficient |
| `CL_Alpha` | Lift-curve slope `∂CL/∂α` [1/deg] |
| `CMy_Alpha` | Pitch stiffness `∂CM/∂α` [1/deg] |
| `CL_q` | Pitch-rate lift derivative `∂CL/∂(qc/2V)` |
| `CMy_q` | Pitch-rate moment derivative (pitch damping) |
| `SM` | Static margin `(X_np - X_cg)/cref` |
| `X_np` | Neutral point position [m] |

`postprocess.parse_stab_file()` reads all alpha blocks and returns them as a list of dicts, which `stability_records_to_dataframe()` converts to a tidy DataFrame.

In stability mode, the `.stab` file is treated as the **authoritative aerodynamic source**: the Results Manager often mixes perturbed-state sub-results into the output vectors, making them unusable for sweep plots. `wrapper.run_vspaero_sweep()` therefore normalizes the `alpha`, `CL`, `CD`, etc. arrays from the `.stab` totals whenever that file is available.

### 2.5 Mass properties and the center of gravity

The OpenVSP `MassProp` analysis integrates sliced cross-sections of the model geometry to estimate:

- **Total mass** — sum of assigned component masses.
- **Center of gravity** `(X_cg, Y_cg, Z_cg)` — mass-weighted centroid.
- **Inertia tensor** `(Ixx, Iyy, Izz, Ixy, Ixz, Iyz)` — moments and products of inertia about the CG.
- **Total volume** — enclosed geometric volume.

In this project, CG is primarily used as a VSPAERO input (`Xcg`, `Ycg`, `Zcg`) that shifts the pitching moment reference point, thereby changing the apparent static margin. Optimization can vary `Xcg` directly as an analysis input variable to find the CG position that maximizes stability margin while respecting performance constraints.

### 2.6 Optimization methods

#### SLSQP (Sequential Least Squares Programming)

A gradient-based constrained nonlinear optimizer from `scipy.optimize`. At each iteration it approximates the Lagrangian Hessian with a quasi-Newton update (BFGS) and solves a quadratic programming subproblem. Finite differences are used to estimate the gradient of the objective with respect to the design variables (each finite-difference step requires one additional VSPAERO evaluation). Efficient near a known good starting point; sensitive to non-smoothness and local minima in the aerodynamic response surface.

#### Optuna TPE (Tree-structured Parzen Estimator)

A Bayesian optimization method. At each trial it fits two density estimators — one over the parameter space of *good* trials (below a threshold) and one over the rest — and proposes the next point by maximizing the ratio `p(good) / p(all)`. No gradient information is used; the objective is treated as a black box. More robust to non-smooth response surfaces; scales well to 3–10 design variables; becomes expensive beyond ~100 evaluations for this solver because each evaluation requires a full VSPAERO run.

#### Two-phase strategy

The recommended approach for this problem size:
1. **Phase 1 — Bayesian exploration** with a moderate budget (4–60 trials) to locate the basin of attraction.
2. **Phase 2 — SLSQP polish** initialized from the Bayesian best point, for local convergence.

This combines the global-search robustness of Bayesian optimization with the fast local convergence of gradient methods.

---

## 3. Repository architecture

### 3.1 Directory map

```
OpenVspController/
│
├── run_project.bat              # Windows entry point — setup / launch / verify / streamlit
│
├── scripts/
│   ├── run_project.ps1          # PowerShell backend invoked by the .bat wrapper
│   ├── bootstrap_pip.py         # installs requirements.txt into libs/
│   ├── bootstrap_python_runtime.py  # copies system Python 3.13 into interpreter/
│   └── verify_setup.py          # end-to-end environment health check
│
├── vspopt/                      # ← main Python package (all analysis logic lives here)
│   ├── __init__.py              # public API surface
│   ├── openvsp_runtime.py       # sys.path wiring for the bundled OpenVSP
│   ├── wrapper.py               # low-level OpenVSP API wrapper
│   ├── model.py                 # high-level AircraftModel abstraction
│   ├── vspaero.py               # results container + polar/stab parsers
│   ├── postprocess.py           # .history / .stab file parsers, MassProperties
│   ├── optimization.py          # design variables, objectives, all three optimizers
│   ├── plotting.py              # matplotlib figures (polar, drag polar, L/D, history, …)
│   ├── notebook_helpers.py      # notebook-specific validation and Plotly visualizations
│   ├── reporting.py             # CSV/TXT table export for case collections
│   └── utils.py                 # logging, sanity checks, normalization helpers
│
├── notebooks/
│   └── main_analysis.ipynb      # primary user interface
│
├── app/
│   └── streamlit_app.py         # Streamlit GUI alternative
│
├── models/                      # place .vsp3 aircraft files here
├── exports/                     # generated output (tables, figures) — timestamped subdirs
│
├── OpenVSP-3.48.2-win64/        # bundled OpenVSP binary + Python extension
│   └── python/
│       ├── openvsp/             # openvsp Python package (_vsp.pyd, openvsp.py, …)
│       ├── degen_geom/
│       ├── vsp_airfoils/
│       └── utilities/
│
├── interpreter/                 # local Python 3.13 runtime (created by setup)
├── libs/                        # pip dependencies installed with --target (created by setup)
└── .venv/                       # virtual environment on top of interpreter/ (created by setup)
```

### 3.2 Runtime layout rationale

Most Python projects depend on a system-wide or Conda environment. This project instead commits the runtime into the repository to maximize reproducibility:

| Folder | Contents | Why versioned |
|---|---|---|
| `OpenVSP-3.48.2-win64/` | The solver binary + compiled Python extension | Locks solver version to the code |
| `interpreter/` | A copy of the system Python 3.13 runtime | Zero dependency on PATH after setup |
| `libs/` | All pip packages installed with `--target` | Portable; inspectable offline |
| `.venv/` | Convenience virtual environment | Enables Jupyter kernel registration |

The tradeoff is a heavier repository; the gain is that anyone cloning the repository (with Git LFS for the binary) can see exactly what runtime was used, and can repair it without internet access if `interpreter/` and `libs/` are already present.

---

## 4. The `vspopt` package — module-by-module reference

### 4.1 `__init__.py`

The public face of the package. It re-exports every symbol that a notebook or script should use, grouping them by origin. Importing `from vspopt import *` or `from vspopt import AircraftModel, run_bayesian_optimization` is the intended usage pattern.

Key groups exposed:
- Model: `AircraftModel`, `WingComponent`, `FuselageComponent`
- Wrapper: `VSPWrapper`, `OpenVSPError`
- Results: `VSPAEROResults`, `MassProperties`
- Optimization: `DesignVariable`, `ObjectiveSpec`, `OptimizationResult`, all three `run_*_optimization` functions
- Post-processing: `read_history_file`, `parse_stab_file`, `stability_records_to_dataframe`, `check_history_convergence`
- Plotting: all `plot_*` and `export_all`
- Runtime: `configure_embedded_openvsp`, `detect_supported_python_versions`
- Reporting: `build_case_summary_row`, `collect_case_tables`, `export_case_collection`
- Utilities: `setup_logging`, `check_vsp3_integrity`, `check_openvsp_version`, `print_banner`
- Notebook helpers: `validate_vspaero_results`, `safe_plot_*`, `create_hierarchical_treemap`, etc.

---

### 4.2 `openvsp_runtime.py`

**Purpose**: make the bundled `openvsp` Python package importable by the running interpreter.

The `OpenVSP-3.48.2-win64/python/` directory contains several sub-packages that must all be on `sys.path`, and the root of `OpenVSP-3.48.2-win64/` must be on `PATH` (and registered with `os.add_dll_directory` on Windows) so the DLL loader can find `vsp.dll` and its dependencies.

Key functions:

| Function | What it does |
|---|---|
| `get_default_openvsp_root()` | Returns `repo_root / "OpenVSP-3.48.2-win64"` |
| `resolve_openvsp_root(path)` | Tries explicit path → `OPENVSP_HOME` env var → bundled default |
| `get_openvsp_python_paths(root)` | Returns the five sub-package paths that must be on `sys.path` |
| `configure_embedded_openvsp(root)` | Idempotent; wires `PATH` + `os.add_dll_directory` + `sys.path`; returns resolved root |
| `detect_supported_python_versions(root)` | Scans `_vsp*.pyd` for `pythonXYZ.dll` references using regex to report required ABI |
| `format_supported_python_versions(versions)` | Formats version tuples as human-readable string |

Called automatically by `wrapper.py` before any `import openvsp` statement.

---

### 4.3 `wrapper.py`

**Purpose**: thin, validated interface to the OpenVSP Python API (`openvsp`). All raw `vsp.*` calls are centralized here so the rest of the codebase never touches the raw API directly.

#### Class: `VSPWrapper`

Constructed with a path to a `.vsp3` file. Must call `.load()` before running analyses.

**State**:
- `_vsp`: the imported `openvsp` module
- `_path`: resolved `Path` to the `.vsp3` file
- `_geom_id_cache`: `{name: geom_id}` — filled on `.load()`; handles duplicate names with suffixes
- `_parm_id_cache`: `{(geom_name, parm_name, group_name): parm_id}` — filled lazily on first `get_param`/`set_param` call
- `_analysis_inputs_cache`: `{analysis_name: set(input_names)}`

**Geometry sets** (`setup_dual_aero_sets`): OpenVSP uses integer set indices to tag geometry. Set 3 = thin (VLM), Set 4 = panel. Components are classified by name keyword matching and assigned to the appropriate set.

**Parameter resolution** (`_resolve_parm_id`): OpenVSP parameters are identified by `(geom_id, parm_name, group_name)`. The display group name (e.g., `XSec_1`, `XForm`) differs from the raw API group name. The resolver tries the exact API call first, then falls back to a display-group-aware scan with helpful error messages on ambiguity.

**CG management**: The VSPAERO CG is stored as `Xcg`, `Ycg`, `Zcg` inside the `VSPAEROSettings` container (not as analysis inputs). `get_vspaero_reference_cg()` reads them; `set_vspaero_reference_cg()` writes them and calls `vsp.Update()`.

**`run_vspaero_sweep()`**: The central method. Full call sequence:
1. Optionally run `MassProp` to get CG from geometry.
2. Apply CG and control-surface deflections.
3. Write the current model state to a case-specific `.vsp3` file (so each sweep case is isolated).
4. Configure `VSPAEROComputeGeometry` and `VSPAEROSweep` inputs via the Analysis Manager.
5. Execute both analyses with `os.chdir(working_dir)` / `vsp.ExecAnalysis()`.
6. Parse results from the Results Manager (`_parse_results_manager`); fall back to the `.polar` file if the manager returns empty data.
7. If `.history` and `.stab` files are requested, find them via `find_generated_artifact()` and parse.
8. If `.stab` is available, overwrite the aerodynamic arrays with the totals extracted from it.
9. Validate and return a `VSPAEROResults` object.

**Error class `OpenVSPError`**: raised for API failures, missing geometry, parameter bounds violations, missing `.stab` files when required, etc.

---

### 4.4 `model.py`

**Purpose**: high-level aircraft model abstraction built on top of `VSPWrapper`.

#### Dataclasses

- **`WingComponent`**: span, area, AR, root/tip chord, taper, sweep, dihedral, twist, MAC. `mac` and `area_half` are computed properties.
- **`FuselageComponent`**: length, max diameter, fineness ratio.
- **`PropellerComponent`**: diameter, number of blades, design RPM.

#### Class: `AircraftModel`

Wraps a `VSPWrapper` and classifies every geometry component by role (main wing, HTP, VTP, fuselage, propeller) using keyword matching on component names (e.g., "wing", "htp", "vtail", "fuse"). The classified components are exposed as typed attributes (`model.wing`, `model.htp`, etc.) so notebook code can reference geometry without knowing internal OpenVSP IDs.

Key methods:

| Method | Returns |
|---|---|
| `load()` | self (chained) — loads `.vsp3`, populates component registry |
| `geometry_table()` | `pd.DataFrame` summarizing recognized surfaces |
| `summary()` | human-readable multiline string |
| `mass_properties()` | `MassProperties` via `wrapper.run_mass_properties()` |
| `reference_quantities()` | `{Sref, bref, cref}` dict |
| `wrapper` | direct access to `VSPWrapper` for advanced use |

Parameter parsing (`_get_param_with_fallback`) tries the exact wrapper API first, then the raw parameter cache, then a suffix-based scan — ensuring robustness across different `.vsp3` naming conventions.

---

### 4.5 `vspaero.py`

**Purpose**: the `VSPAEROResults` dataclass and all functions that build one from raw solver output.

#### Dataclass: `VSPAEROResults`

Stores the complete output of one VSPAERO sweep. Fields:

- **Sweep conditions**: `mach`, `re_cref`
- **Aerodynamic arrays** (all `np.ndarray`, length = number of alpha points): `alpha`, `CL`, `CD`, `CDi`, `CDo`, `CDsff`, `CM`, `CMx`, `CMz`, `CS`, `LD`, `E`, `CFx`, `CFy`, `CFz`
- **Reference quantities**: `Sref`, `bref`, `cref`
- **Metadata**: `case_name`, `working_dir`, `model_path`, `solver_log_path`
- **Artifact paths**: `history_path`, `stab_path`
- **Parsed data**: `history_table` (DataFrame), `stability_records` (list of dicts), `stability_table` (DataFrame), `convergence` (dict)
- **Computed properties** (from arrays, read-only):
  - `CL_alpha` — lift-curve slope from linear regression
  - `alpha_zero_lift` — zero-lift angle from linear regression
  - `LD_max`, `alpha_at_LD_max`, `CL_at_LD_max`, `CD_at_LD_max`
  - `CD0_estimate` — minimum CD in the sweep
  - `oswald_mean` — mean Oswald efficiency factor
  - `static_margin`, `neutral_point_x` — first finite value from stability records
  - `converged` — from `.history` convergence dict

Key methods: `to_dataframe()`, `stability_dataframe()`, `performance_summary()`, `interpolate_at_CL()`, `validate()`.

#### Parser functions

- **`_parse_results_manager(vsp, res_id, mach, re_cref, n_pts)`**: handles both the sub-results-vector layout (`ResultsVec`) and the flat-array layout used by different OpenVSP versions.
- **`_parse_polar_file_fallback(polar_path, mach, re_cref)`**: reads the `.polar` text file when the Results Manager returns empty data.
- **`results_from_stability_records(records, mach, re_cref)`**: reconstructs aerodynamic arrays from `.stab` block totals. Used to normalize sweep results in stability mode.

---

### 4.6 `postprocess.py`

**Purpose**: all text-file parsers for OpenVSP solver artifacts, plus the `MassProperties` dataclass.

#### `MassProperties`

Stores total mass, CG vector, full inertia tensor, and volume. Built from the raw Results Manager dictionary via `MassProperties.from_results(raw_results)`, which handles the `VEC3D_DATA` return type for the CG tuple with graceful NaN fallback.

Key methods: `cg_tuple`, `cg_is_finite`, `to_series()`.

#### File parsers

**`read_history_file(path)`**: parses the tab/space-separated `.history` file. The first non-comment row is treated as the header. Returns a DataFrame where each row is one solver iteration. Columns include `WakeIter`, `CLtot`, `CDtot`, `CMytot`, etc.

**`check_history_convergence(path, min_iter, keys)`**: reads the history file and returns a convergence summary dict:
```python
{
    "converged": bool,
    "reason": str,
    "last_vals": {"CLtot": float, "CMytot": float},
    "n_iter": int,
}
```
Convergence is declared if all numeric values in the history are finite and at least `min_iter` iterations were completed.

**`parse_stab_file(path)`**: splits the `.stab` file on lines of 10+ asterisks. For each block:
1. Reads scalar keys (`Sref_`, `AoA_`, `SM`, `X_np`, etc.) from the top section.
2. Locates the `Coef / Alpha / Beta / ...` header row.
3. Reads each coefficient row and maps suffixed column names (`_Alpha`, `_Beta`, `_q`, etc.) to derivative keys like `CL_Alpha`, `CMy_q`.

Returns `list[dict[str, float]]` — one dict per alpha block.

**`stability_records_to_dataframe(records)`**: converts to a tidy DataFrame.

**`find_generated_artifact(search_dirs, model_stem, suffix)`**: searches for solver-generated files (e.g., `VESPA2.history`) by exact name first, then picks the newest match. Used because VSPAERO sometimes writes artifacts to the model directory instead of the working directory.

**`first_finite_value(records, key)`**: returns the first finite value of a given key across stability records. Used by `VSPAEROResults.static_margin` and `.neutral_point_x`.

---

### 4.7 `optimization.py`

**Purpose**: design variable specification, objective computation, and the three optimizer implementations.

See [Section 7](#7-optimization-subsystem-in-depth) for full detail.

Key exported symbols:
- `DesignVariable` — describes one variable (geometry param, analysis input, or CS deflection)
- `ObjectiveSpec` — weighted sum of metrics + inequality constraints
- `OptimizationResult` — stores best solution, full history, and timing
- `validate_design_variables(wrapper, dvars)` — pre-flight check before optimization
- `run_gradient_optimization()`
- `run_bayesian_optimization()`
- `run_two_phase_optimization()`
- `compare_results(results_list)` — tabular comparison DataFrame

---

### 4.8 `plotting.py`

**Purpose**: all matplotlib-based visualization. Every function:
- applies a consistent house style (light gray axis backgrounds, accessible color palette)
- accepts an optional `export_dir` argument and saves a `.png` if provided
- validates input data before drawing and logs warnings rather than crashing

Functions:

| Function | Description |
|---|---|
| `plot_polar(results, …)` | Three panels: CL, CD, CM vs alpha |
| `plot_drag_polar(results, …)` | CL vs CD with constant L/D contour lines and L/D_max marker |
| `plot_ld_ratio(results, …)` | L/D vs alpha with annotated maximum |
| `plot_performance_map(matrix, …)` | Heatmap of a scalar metric over an alpha × Mach grid |
| `plot_optimization_history(opt, …)` | Raw objective values + running minimum vs evaluation count |
| `plot_variable_sensitivity(opt, …)` | Pearson correlation of each design variable with objective |
| `plot_comparison_bar(opt_list, …)` | Bar chart of a chosen metric across optimizer runs |
| `plot_sweep_grid(dict, …)` | Parametric family of curves, one per swept parameter value |
| `export_all(results, opt_list, dir)` | Convenience wrapper that calls all relevant functions |

Color palette (accessible): `BLUE #1F77B4`, `ORANGE #FF7F0E`, `GREEN #2CA02C`, `RED #D62728`, `PURPLE #9467BD`.

**Bug fix note**: `plot_drag_polar` guards the L/D contour calculation with `if finite_ld_maxima:` to prevent `ValueError: max() arg is an empty sequence` when all results have NaN L/D (common in single-alpha stability runs).

---

### 4.9 `notebook_helpers.py`

**Purpose**: validation utilities and interactive Plotly visualizations aimed at Jupyter users.

`plotly` is an **optional dependency**: the module imports it with a `try/except` and sets `_PLOTLY_AVAILABLE = False` if it is absent. The two Plotly-dependent functions (`create_hierarchical_treemap`, `create_conceptual_mindmap`) raise a clear `ImportError` when plotly is not installed, allowing the rest of the module to work with matplotlib only.

Functions:

| Function | Returns |
|---|---|
| `validate_plot_data(x, y, name)` | `(bool, str)` — basic finite/length checks |
| `validate_vspaero_results(results)` | `list[str]` of diagnostic messages |
| `safe_plot_polar(results, …)` | `(fig, ax)` — shows diagnostic text instead of crashing on bad data |
| `safe_plot_drag_polar(results, …)` | same |
| `safe_plot_ld_ratio(results, …)` | same |
| `print_results_diagnostic(results)` | Prints a structured console report of sweep quality |
| `create_complete_parameters_table(wrapper)` | `pd.DataFrame` of all component/group/param/value |
| `create_hierarchical_treemap(wrapper)` | Interactive Plotly treemap: Aircraft → Component → Group → Parameter |
| `create_conceptual_mindmap(wrapper)` | Interactive Plotly sunburst grouped by engineering domain |
| `print_conceptual_summary(df, concept_map)` | Full tabular domain summary to console |
| `print_conceptual_summary_sample(df, …)` | Sampled overview (3 per domain) |

---

### 4.10 `reporting.py`

**Purpose**: structured export of case collections (baseline, sweep, optimized) to `.csv` and `.txt`.

A **case collection** is a `dict[str, VSPAEROResults]` — for example, one entry per sweep point or per optimization run.

**`build_case_summary_row(case_name, results, metadata)`**: produces a single scalar row describing one case, including L/D_max, CD0, CL_alpha, SM, neutral point, convergence status, and file paths. Accepts optional metadata dict (e.g., the swept parameter value and state snapshot) which is merged into the row.

**`collect_case_tables(cases, case_metadata)`**: aggregates all cases into three DataFrames:
- `summary_df`: one row per case (scalar metrics)
- `aero_df`: stacked `to_dataframe()` outputs (one row per alpha point per case)
- `stability_df`: stacked `stability_dataframe()` outputs (one row per alpha block per case)

**`export_case_collection(cases, export_dir, stem, case_metadata)`**: writes all three DataFrames to `{stem}_summary.csv/.txt`, `{stem}_aero.csv/.txt`, and `{stem}_stability.csv/.txt`. Returns a dict of output paths.

**`print_case_collection_summary(cases, case_metadata)`**: prints and returns the summary DataFrame.

---

### 4.11 `utils.py`

**Purpose**: shared low-level utilities used across the package.

| Function | Purpose |
|---|---|
| `setup_logging(level, log_file)` | Configure the `vspopt` logger; optionally write to a file |
| `check_vsp3_integrity(path)` | Verify the file exists, has `.vsp3` extension, is non-empty, and contains XML with VSP geometry markers |
| `file_md5(path)` | MD5 checksum for change detection |
| `check_polar_sanity(alpha, CL, CD)` | Physical plausibility checks (negative CD, CL > 4, non-monotone lift curve) |
| `check_openvsp_version(min_version)` | Tries `GetVersionString()`, then folder-name parsing; returns `(bool, message)` |
| `normalize(x, bounds)` | Scale design variables to `[0, 1]` |
| `denormalize(x_norm, bounds)` | Inverse of above |
| `results_to_markdown_table(series)` | Format a `performance_summary()` Series as a GitHub-flavored Markdown table |
| `print_banner(title, width)` | Print a styled section header to stdout |

---

## 5. Data flow diagram

```
.vsp3 file
    │
    ▼
VSPWrapper.load()
    │  fills _geom_id_cache
    │
    ├──► AircraftModel._parse_components()
    │       └── WingComponent / FuselageComponent / PropellerComponent
    │
    ├──► setup_dual_aero_sets()  ──► SetSetFlag() on thin (VLM) and thick (panel) sets
    │
    ├──► get_reference_quantities()  ──► {Sref, bref, cref}
    │
    ├──► get_vspaero_reference_cg()  ──► {Xcg, Ycg, Zcg}
    │
    ▼
VSPWrapper.run_vspaero_sweep()
    │
    ├── set CG / control deflections
    ├── write case .vsp3 to working_dir/
    ├── ExecAnalysis("VSPAEROComputeGeometry")
    ├── ExecAnalysis("VSPAEROSweep")
    │       └── writes .polar / .history / .stab / .lod / .adb / …
    │
    ├── _parse_results_manager()  ──► VSPAEROResults (arrays from API)
    │       │ if empty ──► _parse_polar_file_fallback()
    │
    ├── read_history_file()  ──► history DataFrame
    ├── check_history_convergence()  ──► convergence dict
    ├── parse_stab_file()  ──► list[dict]  ──► stability DataFrame
    └── results_from_stability_records()  ──► overwrites CL/CD/alpha arrays
                                               from .stab totals
    │
    ▼
VSPAEROResults
    │
    ├──► to_dataframe()         ──► aero sweep DataFrame
    ├──► stability_dataframe()  ──► stability derivatives DataFrame
    ├──► performance_summary()  ──► pd.Series (L/D_max, SM, CD0, …)
    │
    ├──► reporting.build_case_summary_row()
    ├──► reporting.export_case_collection()  ──► CSV + TXT files
    │
    └──► plotting.*  ──► PNG figures


Optimization loop:
    DesignVariable.apply(wrapper, x_i, sweep_kwargs)
        │
        ├── kind=geometry    ──► wrapper.set_param()  ──► vsp.SetParmVal()
        ├── kind=analysis_input ──► sweep_kwargs["xcg"] = x_i
        └── kind=control_surface_group ──► sweep_kwargs["control_surface_deflections"][group] = x_i
        │
        ▼
    wrapper.run_vspaero_sweep(**sweep_kwargs)
        └── VSPAEROResults
        │
        ▼
    ObjectiveSpec.compute(results)
        └── weighted_sum(metrics) + constraint_penalty
        │
        ▼
    scalar objective  ──► scipy.minimize / optuna.study.optimize
```

---

## 6. The main notebook walkthrough

`notebooks/main_analysis.ipynb` is organized into named sections:

### Cell 1 — Environment bootstrap
Locates the repository root by walking up from `Path.cwd()` looking for `pyproject.toml` and a `vspopt/` directory. Adds the root to `sys.path`, imports the vspopt bootstrap functions, creates timestamped output directories, and prints a health-check table (Python version, OpenVSP root, supported ABI, package availability, model integrity).

### Cell 2 — Baseline configuration (`BASELINE_ANALYSIS`)
A dictionary driving every subsequent VSPAERO run:
```python
BASELINE_ANALYSIS = {
    "alpha_start": 0.0, "alpha_end": 0.0, "alpha_npts": 1,
    "mach": 0.12, "re_cref": 8.5e5, "wake_iter": 1,
    "parse_history": True, "parse_stability": True,
    "require_stability_file": True,
    "redirect_solver_output": True,
}
```
`require_stability_file=True` makes the notebook abort immediately if VSPAERO does not produce a `.stab` file — a deliberate safety net for the stability-driven workflow.

`SWEEP_DELTAS` and `OPTIMIZATION_BOUNDS` are defined as symmetric delta ranges around the baseline state, so the absolute bounds track the model geometry automatically.

### Cell 3 — Model loading
Loads the `.vsp3`, runs `setup_dual_aero_sets()`, reads `BASELINE_GEOMETRY` and `BASELINE_CG`, enumerates control-surface groups, and defines the three `DesignVariable` objects. Validates all variables and displays the geometry table.

### Cell 4 — Helper functions
Defines `restore_baseline_state()`, `current_state_snapshot()`, `build_case_metadata()`, and `run_named_case()`. These ensure every sweep point starts from the same known configuration and stores a metadata dict alongside the results.

### Cell 5 — Baseline stability case
Calls `run_named_case("baseline_reference", …)` and exports the results. Displays the aero sweep DataFrame and stability derivative DataFrame.

### Cell 6 — Baseline plots
Three matplotlib panels: CL, CD, L/D vs alpha. Stability derivative table for columns `[AoA, CL, CD, CMy, SM, X_np]`.

### Cell 7 — One-at-a-time sweeps
For each variable (Tail X, Tail Z, CG X) and each delta value, runs one isolated case via `run_named_case()`. Accumulates `sweep_results` and `sweep_metadata`. Exports to `{RUN_ROOT}/tables/sweep_*.csv/.txt`.

### Cell 8 — Sweep visualization
Three plots: SM vs swept value, X_np vs swept value, SM vs `tail_x − xcg`. Baseline reference lines drawn with `axhline`/`axvline`.

### Cell 9 — Optimization setup
Defines the `ObjectiveSpec` (maximize static margin with a secondary L/D term, constrain L/D ≥ 0.95 × baseline). Prepares `optimization_sweep_kwargs` from `BASELINE_ANALYSIS` plus a case-specific working directory and output stem.

### Cells 10–12 — Three optimizer runs
Sequential execution of gradient, Bayesian, and two-phase optimization. Each displays a `summary_series()` DataFrame.

### Cell 13 — Comparison and final run
Calls `compare_results()`, plots objective history for all three methods, applies the best two-phase solution via `apply_best()`, runs the final VSPAERO sweep, exports comparison tables, and displays `performance_summary()` and `stability_dataframe()` side by side with the baseline.

---

## 7. Optimization subsystem in depth

### 7.1 Design variable kinds

`DesignVariable` supports three `kind` values, each mapped to a different application strategy:

**`geometry`** — modifies a geometric parameter in the loaded OpenVSP model before each VSPAERO run. Requires `geom_name`, `parm_name`, `group_name`. Applied via `wrapper.set_param()`. The change persists in memory until `restore_baseline_state()` is called.

**`analysis_input`** — sets a VSPAERO analysis input (e.g., `Xcg`, `Ycg`, `Zcg`). Instead of modifying the persistent model state, it updates the `run_vspaero_sweep` keyword arguments via the mapping:
```python
_ANALYSIS_INPUT_TO_SWEEP_KWARG = {"Xcg": "xcg", "Ycg": "ycg", "Zcg": "zcg"}
```
This is the correct way to vary CG because it updates both the VSPAERO analysis input and the persistent container (`set_vspaero_reference_cg()`), which the wrapper calls internally.

**`control_surface_group`** — sets a control-surface group deflection angle. Modifies `sweep_kwargs["control_surface_deflections"][group]`.

### 7.2 Objective function and constraints

`ObjectiveSpec.compute(results)` returns a scalar and a metrics dict:

```python
objective = Σ(weight_i × metric_i)  +  Σ(penalty_j)
```

Available built-in metrics: `LD_max`, `CD_at_LD`, `CL_at_LD`, `CDmin`, `CL_alpha`, `static_margin`, `neutral_point_x`. Optionally, metrics can be evaluated at a specified `cl_target` or `alpha_target`.

Constraints use a penalty formulation: if the inequality is violated, a penalty proportional to the violation magnitude is added to the objective (factor 1000 × violation). This keeps the interface simple but means the optimizer may converge to slightly infeasible solutions — check the `best_metrics` dict of the result.

### 7.3 Gradient-based optimizer (SLSQP)

```python
result = scipy.optimize.minimize(
    fun=evaluator,     # f(x) → float, calls run_vspaero_sweep internally
    x0=initial_x,
    method="SLSQP",
    bounds=Bounds(lb, ub),
    options={"ftol": 1e-3, "maxiter": 8, "eps": 1e-3},
)
```

Each finite-difference gradient evaluation of an `n`-variable problem costs `n` additional VSPAERO runs per optimizer iteration. With `n=3` and 8 iterations, expect ~25–35 total VSPAERO calls in a typical run.

### 7.4 Bayesian optimizer (Optuna TPE)

```python
study = optuna.create_study(direction="minimize", sampler=TPESampler(seed=42))
study.optimize(trial_objective, n_trials=N)
```

Each trial suggests values via `trial.suggest_float(label, lower, upper)` and passes them to the evaluator. With `n_startup_trials=10` random trials for initialization, the TPE model begins fitting after the 10th evaluation. The `_study` attribute is attached to the `OptimizationResult` for access to Optuna's visualization utilities.

### 7.5 Two-phase optimizer

Phase 1 (Bayesian) uses `n_bayesian_trials` evaluations to find an approximate global optimum. The best trial's parameter values are extracted and used to initialize a fresh set of `DesignVariable` objects with `initial=best_x[i]` — keeping the bounds unchanged so the SLSQP phase can still explore within them. Phase 2 (SLSQP) then polishes from this warm start.

---

## 8. Key data structures

### 8.1 `VSPAEROResults`

```python
@dataclass
class VSPAEROResults:
    mach: float
    re_cref: float
    alpha: np.ndarray        # [deg], length n_pts
    CL: np.ndarray           # lift coefficient
    CD: np.ndarray           # total drag
    CDi: np.ndarray          # induced drag
    CDo: np.ndarray          # viscous (friction + pressure) drag
    CM: np.ndarray           # pitching moment (body y-axis, nose-up +)
    LD: np.ndarray           # L/D = CL/CD
    E: np.ndarray            # Oswald efficiency
    Sref: float              # reference area [m²]
    bref: float              # reference span [m]
    cref: float              # reference chord [m]
    stability_records: list[dict[str, float]]   # parsed .stab blocks
    convergence: dict                            # from .history
    # ... plus paths, DataFrames, warnings
```

### 8.2 `DesignVariable`

```python
@dataclass
class DesignVariable:
    label: str               # human name for tables and plots
    kind: str                # "geometry" | "analysis_input" | "control_surface_group"
    lower: float
    upper: float
    initial: float
    geom_name: str | None    # for kind="geometry"
    parm_name: str | None
    group_name: str | None
    analysis_input: str | None   # for kind="analysis_input" (e.g., "Xcg")
    control_surface_group: str | int | None  # for kind="control_surface_group"
```

Factory classmethods: `DesignVariable.geometry(…)`, `.analysis_input_variable(…)`, `.control_surface_group_variable(…)`.

### 8.3 `ObjectiveSpec`

```python
@dataclass
class ObjectiveSpec:
    metrics: list[tuple[str, float]]           # [("LD_max", -1.0), ("static_margin", -1.0)]
    constraints: list[tuple[str, str, float]]  # [("LD_max", ">=", 12.5)]
    cl_target: float | None                    # evaluate metrics at this CL
    alpha_target: float | None                 # evaluate metrics at this alpha
```

### 8.4 `OptimizationResult`

```python
@dataclass
class OptimizationResult:
    method: str
    best_x: np.ndarray
    best_objective: float
    best_metrics: dict[str, float]
    history_x: list[np.ndarray]   # all evaluated points
    history_obj: list[float]       # objective at each evaluation
    n_evals: int
    elapsed_sec: float
    converged: bool
    design_variables: list[DesignVariable]
```

Helper methods: `best_params_dict()` (geometry-only subset as VSP tuple dict), `best_variable_values()` (label → value), `apply_best(wrapper, sweep_kwargs)` (re-applies best design and returns updated kwargs), `summary_series()`.

### 8.5 `MassProperties`

```python
@dataclass
class MassProperties:
    total_mass: float
    xcg: float; ycg: float; zcg: float
    ixx: float; iyy: float; izz: float
    ixy: float; ixz: float; iyz: float
    volume: float
    raw_results: dict
```

Properties: `cg_tuple`, `cg_is_finite`. Method: `to_series()`.

---

## 9. OpenVSP artifact files

VSPAERO writes several text artifacts for each run. All are keyed to the model stem name (`output_stem`):

| Extension | Content |
|---|---|
| `.polar` | Aerodynamic totals vs alpha (tab-separated). Fallback data source |
| `.history` | Solver iteration history (CLtot, CDtot, CMytot, …). Used for convergence check |
| `.stab` | Stability derivatives for each alpha point. Primary source in stability mode |
| `.lod` | Spanwise loading (sectional CL, CDi per strip) — not parsed by vspopt currently |
| `.adb` | VSPAERO aerodynamic database (binary) |
| `.vspaero` | VSPAERO input deck generated by the API |
| `.vspaero.log` | Redirected solver stdout — written when `redirect_solver_output=True` |
| `_DegenGeom.csv` | Degenerate geometry (used internally by VSPAERO panel method) |
| `_massprop.csv` | Mass properties output |
| `.vsp3` (case copy) | Case-isolated model snapshot written by `_write_case_model()` |

`find_generated_artifact(search_dirs, stem, suffix)` handles the fact that OpenVSP sometimes writes artifacts to the model directory (`self._path.parent`) instead of the requested `working_dir`.

---

## 10. Setup and bootstrap internals

`run_project.bat` is a thin Windows batch file that delegates to `scripts/run_project.ps1` (PowerShell). The PowerShell script implements three sub-commands:

**`setup`**:
1. Calls `scripts/bootstrap_python_runtime.py` — finds a system Python 3.13, copies the runtime tree into `interpreter/`.
2. Creates `.venv/` using `interpreter/python.exe -m venv .venv`.
3. Calls `scripts/bootstrap_pip.py` — runs `pip install -r requirements.txt --target libs/` inside the venv.
4. Writes `.pth` files into `interpreter/Lib/site-packages/` and `.venv/Lib/site-packages/` so both can see `libs/`.
5. Registers the Jupyter kernel: `.venv/python.exe -m ipykernel install --user --name OpenVSP_Controller`.
6. Calls `scripts/verify_setup.py`.

**`verify`**: runs `scripts/verify_setup.py` only.

**default (no sub-command)**: runs `.venv/python.exe -m jupyter lab notebooks/main_analysis.ipynb`.

`scripts/verify_setup.py` checks:
- Python version is 3.13
- `openvsp_runtime.configure_embedded_openvsp()` succeeds
- `import openvsp` works
- `utils.check_openvsp_version()` reports ≥ 3.35.0
- All required packages are importable

---

## 11. Testing and verification

There is currently no automated test suite. Verification is done via:

1. `run_project.bat verify` — runs `scripts/verify_setup.py` (environment check).
2. Notebook Cell 1 — runtime health table (Python version, OpenVSP root, package availability, `.vsp3` integrity).
3. `utils.check_polar_sanity(alpha, CL, CD)` — called implicitly via `VSPAEROResults.validate()` after every VSPAERO sweep.
4. `require_stability_file=True` in `BASELINE_ANALYSIS` — aborts if the `.stab` file is absent.

To add regression tests, the recommended approach is to commit a small validated `.vsp3` model and a reference `VSPAEROResults` JSON snapshot, then write a pytest fixture that runs a single-alpha sweep and compares key scalars (CL, SM) within a tolerance.

---

## 12. Extending the project

### Adding a new design variable kind

1. Add the new `kind` string to `DesignVariable.__post_init__` validation.
2. Add a factory classmethod.
3. Implement the `apply()` branch that translates the variable value into a wrapper call or sweep kwarg.

### Adding a new objective metric

In `ObjectiveSpec.compute()`, add a new entry to `metrics_map`:
```python
metrics_map["my_new_metric"] = some_function(results)
```
The metric name can then be used in `ObjectiveSpec(metrics=[("my_new_metric", -1.0)])`.

### Parsing a new solver artifact

Add a new parser function to `postprocess.py` following the pattern of `read_history_file` or `parse_stab_file`. Call it in `wrapper.run_vspaero_sweep()` alongside the existing parsers and store the result as a new field on `VSPAEROResults`.

### Adding a new optimizer

Implement a function `run_custom_optimization(wrapper, design_vars, objective, sweep_kwargs, **kwargs) -> OptimizationResult` using the `_Evaluator` class:
```python
evaluator = _Evaluator(wrapper, design_vars, objective, sweep_kwargs)
# your optimization loop here, calling evaluator(x) for each candidate
return OptimizationResult(method="Custom", best_x=..., ...)
```

### Supporting Linux / macOS

VSPAERO binaries for Linux and macOS would need to be committed under `OpenVSP-X.Y.Z-linux64/` or `-macOS/`. The `openvsp_runtime.py` module would need to add resolution logic for those directories, and the DLL-registration path (`os.add_dll_directory`) is Windows-specific and should be gated with `if os.name == "nt"` (already done).

---

## 13. Known limitations and caveats

| Limitation | Notes |
|---|---|
| **Windows-only binary** | The bundled `_vsp.pyd` is a Windows DLL. Linux/macOS require a separate OpenVSP build. |
| **Python 3.13 only** | The ABI is locked by the compiled extension. 3.12 or earlier will fail at import time. |
| **Inviscid solver** | VSPAERO VLM does not capture viscous drag, flow separation, or stall. CD values are induced + form-drag estimates only. |
| **Stability in few-alpha modes** | Running with `alpha_npts=3` is the default for stability sweeps to reduce cost, but L/D and Oswald efficiency are better calculated at multiple point. Always increase `alpha_npts` before performance analysis. |
| **Penalty constraints** | The constraint formulation is a penalty method, not a true feasibility guarantee. Verify `best_metrics` against the constraint bounds after optimization. |
| **Global optimality** | Both SLSQP and TPE can converge to local optima. Run multiple seeds or increase Bayesian trial count for higher-dimensional problems. |
| **MassProp accuracy** | OpenVSP MassProp requires assigned component masses and material densities inside the `.vsp3` file. If these are not set, CG output will be zero or NaN. |
| **Thread safety** | `openvsp` is a global C++ singleton. Parallel optimization evaluations in multiple threads will corrupt the model state. All evaluations run sequentially. |
| **No GUI** | The project is notebook/CLI first. The Streamlit `app/streamlit_app.py` provides a basic GUI but is not documented in detail here. |
