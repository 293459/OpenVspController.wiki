# Validation & Verification

This page covers convergence studies, benchmark comparisons, sensitivity analysis, and quality assurance practices.

---

## ✅ Verification Hierarchy

Unit Checks (model loading, geometry) ↓
VSPAERO Convergence (wake iterations, solver residuals) ↓
Physical Sanity (monotonic polar, stability signs) ↓
Analytical Comparisons (Helmbold, DATCOM, panel methods) ↓
Experimental Validation (wind tunnel, flight test)
Code

---

## 🎯 Unit Checks

### Model Integrity

```python
from vspopt import check_model_file_integrity, check_vsp3_integrity

# Check file exists and is not corrupted
is_valid, message = check_vsp3_integrity(MODEL_PATH)
print(f"{message}")

# Check after loading
try:
    model = AircraftModel(MODEL_PATH).load()
    print(f"✅ Model loaded: {len(model.components)} components")
except Exception as e:
    print(f"❌ Model loading failed: {e}")
Geometry Summary
Python
print(model.summary())
# Output: Component names, IDs, types
Component Validation
Python
# Check that required components exist
required_components = ["WingGeom", "Vtail"]
missing = [c for c in required_components if c not in model.components]

if missing:
    raise ValueError(f"Missing required components: {missing}")
else:
    print("✅ All required components present")
🌊 Convergence Studies
1. Wake Iteration Convergence
Question: How many wake iterations are sufficient?

Python
from vspopt import check_wake_convergence

wake_values = [1, 2, 3, 4, 5]
convergence_results = {}

for wake_iter in wake_values:
    results = model.wrapper.run_vspaero_sweep(
        alpha_start=-5, alpha_end=20, alpha_npts=26,
        mach=0.12, re_cref=8.5e5,
        wake_iterations=wake_iter,
        parse_stability=True,
    )
    convergence_results[wake_iter] = results

# Extract key metrics for each wake iteration
summary = []
for wake_iter, results in convergence_results.items():
    summary.append({
        "wake_iterations": wake_iter,
        "ld_max": results["LD_max"].max(),
        "ld_cruise": (results.loc[results["CL"].between(0.3, 0.6), "LD"].mean()),
        "cd_cruise": results.loc[results["CL"].between(0.3, 0.6), "CD"].mean(),
        "sm_avg": results["SM"].mean(),
    })

summary_df = pd.DataFrame(summary)
print(summary_df)

# Plot convergence
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(12, 5))

ax[0].plot(summary_df["wake_iterations"], summary_df["ld_max"], "o-", linewidth=2)
ax[0].set_xlabel("Wake Iterations")
ax[0].set_ylabel("L/D max")
ax[0].grid(True, alpha=0.3)
ax[0].set_title("L/D Convergence")

ax[1].plot(summary_df["wake_iterations"], summary_df["cd_cruise"], "o-", linewidth=2)
ax[1].set_xlabel("Wake Iterations")
ax[1].set_ylabel("CD cruise")
ax[1].grid(True, alpha=0.3)
ax[1].set_title("Drag Convergence")

plt.tight_layout()
plt.savefig(RUN_ROOT / "wake_convergence.png", dpi=300)
plt.show()

# Recommendation
plateau_at = 3  # If L/D changes < 1% between iter 3 and 4
print(f"✅ Recommended wake_iterations: {plateau_at}")
2. Alpha Schedule Resolution
Question: How many alpha points are needed for accurate integration?

Python
# Compare different alpha resolutions
alpha_npts_values = [10, 15, 20, 26, 35]

resolution_results = {}
for n_pts in alpha_npts_values:
    results = model.wrapper.run_vspaero_sweep(
        alpha_start=-5, alpha_end=20, alpha_npts=n_pts,
        **BASELINE_ANALYSIS,
    )
    resolution_results[n_pts] = results

# Measure convergence (e.g., area under polar)
import scipy.integrate as integrate

resolution_summary = []
for n_pts, results in resolution_results.items():
    auc = integrate.trapz(results["CL"], results["CD"])  # Rough proxy
    resolution_summary.append({
        "alpha_npts": n_pts,
        "ld_max": results["LD_max"].max(),
        "auc_estimate": auc,
        "runtime_estimate": n_pts * 3.5,  # ~3.5 sec per point
    })

summary_df = pd.DataFrame(resolution_summary)
print(summary_df)

# Usually 26 is a good balance
3. Solver Convergence per Alpha
Question: Are residuals converging at all alpha points?

Python
from vspopt import check_history_convergence

convergence = check_history_convergence(results, threshold=1.0)

# Show problematic points
bad_convergence = convergence[~convergence["converged"]]
if len(bad_convergence) > 0:
    print(f"⚠️ {len(bad_convergence)} points not fully converged:")
    print(bad_convergence[["alpha", "final_residual"]])
    print("\n→ Increase wake_iterations or refine alpha schedule near stall")
else:
    print("✅ All points converged")

# Visualize
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(10, 6))
colors = ["green" if c else "red" for c in convergence["converged"]]
ax.bar(convergence["alpha"], convergence["final_residual"], color=colors, alpha=0.7)
ax.axhline(y=1.0, color="k", linestyle="--", label="Convergence threshold")
ax.set_xlabel("Alpha [deg]")
ax.set_ylabel("Final Residual [%]")
ax.set_title("Solver Convergence Status")
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(RUN_ROOT / "convergence_per_alpha.png", dpi=300)
plt.show()
🧪 Sanity Checks
Physical Constraints
Python
from vspopt import check_polar_sanity

issues = check_polar_sanity(results)

if issues:
    for issue in issues:
        print(f"⚠️ {issue}")
else:
    print("✅ All sanity checks passed")
Checks performed:

C_L increases monotonically with α (until stall)
C_D > 0 everywhere
C_D increases as C_L² (parabolic)
C_M becomes more negative as C_L increases (stable trim)
No NaN or Inf values
Manual Spot Checks
Python
# Check at zero lift
cL_zero_idx = results["CL"].abs().idxmin()
cd0_check = results.loc[cL_zero_idx, "CD"]
print(f"CD at CL≈0: {cd0_check:.6f}")

if cd0_check < 0.002:
    print("⚠️ CD0 seems very low (< 0.002)")
elif cd0_check > 0.05:
    print("⚠️ CD0 seems very high (> 0.05)")
else:
    print("✅ CD0 appears reasonable")

# Check at cruise
cruise_idx = results["CL"].between(0.3, 0.6).idxmax()
cruise_ld = results.loc[cruise_idx, "LD"]
print(f"L/D at cruise: {cruise_ld:.1f}")

if cruise_ld < 5:
    print("⚠️ Cruise L/D very low")
elif cruise_ld > 40:
    print("⚠️ Cruise L/D suspiciously high")
📊 Analytical Comparisons
Helmbold Lift-Curve Slope
Python
from vspopt.analytical_checks import lift_curve_slope_helmbold

# Get wing geometry from model
wing = model.components.get("WingGeom")
wing_area = wing.area if hasattr(wing, "area") else 0.98
wing_span = wing.span if hasattr(wing, "span") else 2.8
mac = wing.mac if hasattr(wing, "mac") else 0.35

# Analytical prediction (incompressible)
cla_helmbold = lift_curve_slope_helmbold(
    wing_area=wing_area,
    span=wing_span,
    mac=mac,
    mach=0.0,  # Incompressible first
)

# Compressibility correction
cla_prandtl = cla_helmbold / np.sqrt(1 - 0.12**2)

# OpenVSP prediction
cla_vsp = results["CL_alpha"].mean()

# Compare
print(f"Helmbold (incompressible): {cla_helmbold:.3f} 1/rad")
print(f"Helmbold (Prandtl-Mach):   {cla_prandtl:.3f} 1/rad")
print(f"OpenVSP (numerical):       {cla_vsp:.3f} 1/rad")

error = abs(cla_vsp - cla_prandtl) / cla_prandtl * 100
if error < 5:
    print(f"✅ Good agreement ({error:.1f}%)")
elif error < 10:
    print(f"⚠️ Acceptable ({error:.1f}%)")
else:
    print(f"❌ Large discrepancy ({error:.1f}%)")
DATCOM Stability Derivatives
Python
from vspopt.analytical_checks import (
    downwash_gradient_datcom,
    neutral_point_location,
)

# DATCOM downwash gradient
de_datcom = downwash_gradient_datcom(
    wing_area=0.98,
    wing_span=2.8,
    tail_x=1.15,
    mac=0.35,
)

# Implies pitch stiffness
cma_estimate = -0.1 * de_datcom  # Rough empirical relation

# OpenVSP
cma_vsp = results["CM_alpha"].mean()

print(f"DATCOM implied C_M_α: {cma_estimate:.4f}")
print(f"OpenVSP C_M_α:        {cma_vsp:.4f}")
Lift/Drag Comparison to Reference
Python
# If you have wind-tunnel or published data for similar geometry
reference_ld_cruise = 18.5  # From literature/wind tunnel
reference_cd0 = 0.0052

vsp_ld_cruise = results.loc[results["CL"].between(0.3, 0.6), "LD"].mean()
vsp_cd0 = extract_cd0(results)["cd0"]

print(f"Reference L/D cruise: {reference_ld_cruise:.1f}")
print(f"OpenVSP L/D cruise:   {vsp_ld_cruise:.1f}")
print(f"Difference:           {abs(vsp_ld_cruise - reference_ld_cruise) / reference_ld_cruise * 100:.1f}%")

if abs(vsp_ld_cruise - reference_ld_cruise) / reference_ld_cruise > 0.20:
    print("⚠️ Large deviation from reference (>20%)")
🎚️ Sensitivity Analysis
One-At-A-Time (OAT) Sensitivity
Python
# How sensitive is L/D to each design variable?

sensitivity_results = {}
baseline_ld = results["LD_max"].max()

for var_name, var_delta in SWEEP_DELTAS.items():
    ld_values = []
    
    for delta in var_delta:
        # Apply delta (simplified)
        model.wrapper.set_param(...)  # Update parameter
        sweep_result = model.wrapper.run_vspaero_sweep(**BASELINE_ANALYSIS)
        ld_values.append(sweep_result["LD_max"].max())
    
    sensitivity_results[var_name] = {
        "deltas": var_delta,
        "ld_values": ld_values,
        "sensitivity": np.gradient(ld_values, var_delta.mean()),
    }

# Show ranking
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(10, 6))

for var_name, data in sensitivity_results.items():
    ax.plot(data["deltas"], data["ld_values"], "o-", label=var_name, linewidth=2)

ax.axhline(y=baseline_ld, color="k", linestyle="--", alpha=0.5, label="Baseline")
ax.set_xlabel("Design Variable Delta")
ax.set_ylabel("L/D max")
ax.legend()
ax.grid(True, alpha=0.3)
plt.title("One-At-A-Time Sensitivity Analysis")
plt.tight_layout()
plt.savefig(RUN_ROOT / "sensitivity_oat.png", dpi=300)
plt.show()
Stability Margin Envelope
Python
# How does SM vary across CG range?

cg_range = np.linspace(0.4, 0.6, 21)
sm_envelope = []

for cg_x in cg_range:
    # Re-run with different CG
    result = model.wrapper.run_vspaero_sweep(
        **BASELINE_ANALYSIS,
        xcg=cg_x,
    )
    stab_df = stability_records_to_dataframe(parse_stab_file(result))
    sm_envelope.append({
        "cg_x": cg_x,
        "sm_min": stab_df["static_margin"].min(),
        "sm_avg": stab_df["static_margin"].mean(),
        "sm_max": stab_df["static_margin"].max(),
    })

envelope_df = pd.DataFrame(sm_envelope)

# Plot envelope
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(10, 6))

ax.fill_between(envelope_df["cg_x"], envelope_df["sm_min"], envelope_df["sm_max"],
                alpha=0.3, label="SM range")
ax.plot(envelope_df["cg_x"], envelope_df["sm_avg"], "o-", linewidth=2, label="SM average")
ax.axhline(y=5.0, color="r", linestyle="--", label="Min requirement (5%)")

ax.set_xlabel("CG X Position [m]")
ax.set_ylabel("Static Margin [% MAC]")
ax.legend()
ax.grid(True, alpha=0.3)
plt.title("Static Margin Envelope")
plt.tight_layout()
plt.savefig(RUN_ROOT / "sm_envelope.png", dpi=300)
plt.show()

# Show CG envelope
cg_aft_limit = envelope_df[envelope_df["sm_avg"] >= 5.0]["cg_x"].max()
print(f"CG aft limit (SM ≥ 5%): {cg_aft_limit:.3f} m")
📈 Result Comparison Workflow
Compare Two Designs
Python
# Baseline vs. Optimized

baseline = model.wrapper.run_vspaero_sweep(**BASELINE_ANALYSIS)
optimized = model.wrapper.run_vspaero_sweep(
    **BASELINE_ANALYSIS,
    geometry_updates=opt_result.optimum_design,
)

# Side-by-side comparison
comparison = pd.DataFrame({
    "alpha": baseline["alpha"],
    "CL_base": baseline["CL"],
    "CL_opt": optimized["CL"],
    "CD_base": baseline["CD"],
    "CD_opt": optimized["CD"],
    "LD_base": baseline["LD"],
    "LD_opt": optimized["LD"],
})

comparison["dLD_percent"] = (comparison["LD_opt"] - comparison["LD_base"]) / comparison["LD_base"] * 100

print(comparison[["alpha", "LD_base", "LD_opt", "dLD_percent"]].to_string())

# Visualization
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(15, 5))

ax[0].plot(baseline["alpha"], baseline["CL"], "o-", label="Baseline")
ax[0].plot(optimized["alpha"], optimized["CL"], "s-", label="Optimized")
ax[0].set_xlabel("Alpha [deg]")
ax[0].set_ylabel("C_L")
ax[0].legend()
ax[0].grid(True, alpha=0.3)

ax[1].plot(baseline["CD"], baseline["CL"], "o-", label="Baseline")
ax[1].plot(optimized["CD"], optimized["CL"], "s-", label="Optimized")
ax[1].set_xlabel("C_D")
ax[1].set_ylabel("C_L")
ax[1].legend()
ax[1].grid(True, alpha=0.3)

ax[2].plot(baseline["alpha"], baseline["LD"], "o-", label="Baseline")
ax[2].plot(optimized["alpha"], optimized["LD"], "s-", label="Optimized")
ax[2].set_xlabel("Alpha [deg]")
ax[2].set_ylabel("L/D")
ax[2].legend()
ax[2].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(RUN_ROOT / "comparison.png", dpi=300)
plt.show()

print(f"\nImprovement:")
print(f"  L/D max: {baseline['LD_max'].max():.2f} → {optimized['LD_max'].max():.2f} (+{((optimized['LD_max'].max() / baseline['LD_max'].max() - 1) * 100):.1f}%)")
✍️ Validation Report Template
Markdown
# Validation Report: [Model Name]

## 1. Model Integrity
- ✅ File valid: [SIZE] KB
- ✅ Components: [N] geometries loaded
- ✅ Reference area: [S_ref] m²
- ✅ Reference length: [c_ref] m

## 2. Convergence Analysis
- ✅ Wake iterations: 3 (adequate, L/D change < 1% at iter 4)
- ✅ Alpha resolution: 26 points (good)
- ✅ Solver convergence: 26/26 points converged

## 3. Physical Sanity
- ✅ C_L monotonic (no spurious oscillations)
- ✅ C_D > 0 everywhere
- ✅ C_D parabolic in C_L
- ✅ C_M stable (CM_alpha < 0)

## 4. Analytical Comparisons
- Helmbold C_L_α: 5.12 1/rad (theory) vs 5.18 1/rad (vsp): +1.2% ✅
- CD0: 0.0053 (vsp) vs 0.0052 (reference): -1.9% ✅
- Neutral Point: 0.287 m (vsp) vs 0.29 m (theory): +1.0% ✅

## 5. Key Metrics
- L/D max: 22.5
- L/D cruise (CL=0.4): 18.3
- CD cruise: 0.00485
- Static Margin: 7.2% MAC
- CG envelope: 0.40–0.60 m (SM ≥ 5%)

## Conclusion
Model validated for design and optimization use. Results consistent with theory and reference data.
📖 Next Steps
See [[Analysis-Methods]] for VSPAERO configuration details
See [[Post-Processing]] for detailed result analysis
See [[Contributing]] for adding new validation checks