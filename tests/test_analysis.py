#!/usr/bin/env python3
"""Analytical exactness tests for ./analysis (Modes 0, 1, 2, 3 with drift & creep)."""
import json
import math
import os
import subprocess
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANALYSIS = os.path.join(ROOT, "analysis")


def run_analysis_json(content, trim=0.2):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        tf.write(content)
        path = tf.name
    try:
        out = subprocess.check_output(
            [ANALYSIS, path, "--trim", str(trim), "--json"],
            text=True,
        ).strip()
        return json.loads(out)
    finally:
        os.unlink(path)


def test_mode0_with_drift():
    amp = 0.05
    freq = 0.05
    Gp_true, Gpp_true = 0.34, 0.19
    c0_true, c1_true = 0.012, -0.0025
    lines = [
        f"# shear_amp: {amp}",
        f"# shear_freq: {freq}",
        "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt",
    ]
    dt = 0.05
    for i in range(1600):
        t = i * dt
        wt = 2.0 * math.pi * freq * t
        s, c = math.sin(wt), math.cos(wt)
        gamma = amp * s
        s_xy = c0_true + c1_true * t + amp * (Gp_true * s + Gpp_true * c)
        lines.append(f"{t:.6f}, {gamma:.6f}, 0, {s_xy:.9f}, 0, 0, 0, 0, 0, 0, 0, {s:.9f}, {c:.9f}")

    res = run_analysis_json("\n".join(lines) + "\n")
    assert res["mode"] == "osc", res
    assert abs(res["storage"] - Gp_true) < 1e-6, res
    assert abs(res["loss"] - Gpp_true) < 1e-6, res
    assert abs(res["drift_s"] - c1_true) < 1e-6, res
    print("  [PASS] test_mode0_with_drift")


def test_mode2_prestress_detrend():
    gamma0 = 0.4
    amp = 0.03
    freq = 0.06
    Kp_true, Kpp_true = 1.45, 0.62
    s0_true, drift_true = 0.18, -0.004
    lines = [
        "# mode: prestress_osc",
        f"# shear_strain_0: {gamma0}",
        f"# shear_amp: {amp}",
        f"# shear_freq: {freq}",
        "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt",
    ]
    dt = 0.05
    for i in range(1500):
        t = i * dt
        wt = 2.0 * math.pi * freq * t
        s, c = math.sin(wt), math.cos(wt)
        gamma = gamma0 + amp * s
        s_xy = s0_true + drift_true * (t - 30.0) + amp * (Kp_true * s + Kpp_true * c)
        lines.append(f"{t:.6f}, {gamma:.6f}, 0, {s_xy:.9f}, 0, 0, 0, 0, 0, 0, 0, {s:.9f}, {c:.9f}")

    res = run_analysis_json("\n".join(lines) + "\n")
    assert res["mode"] == "prestress_osc", res
    assert abs(res["storage"] - Kp_true) < 1e-6, res
    assert abs(res["loss"] - Kpp_true) < 1e-6, res
    assert abs(res["drift_s"] - drift_true) < 1e-6, res
    print("  [PASS] test_mode2_prestress_detrend")


def test_mode3_stress_ctrl_with_creep_and_inertia_lag():
    """Verify K* = delta_sigma* / delta_gamma* recovers exact K', K'', phi despite creep and phase offset."""
    sigma0_true = 0.12
    dsig_amp = 0.018
    freq = 0.06
    Kp_true, Kpp_true = 1.25, 0.72
    creep_true = 0.045
    drift_s_true = -1.2e-4
    # Arbitrary phase offset of actual stress relative to drive (due to plate inertia W)
    psi = 0.23
    K_mag2 = Kp_true**2 + Kpp_true**2
    # delta_sigma* = A_s + i B_s; delta_gamma* = delta_sigma* / (Kp + i Kpp)
    A_s = dsig_amp * math.cos(psi)
    B_s = dsig_amp * math.sin(psi)
    A_g = (A_s * Kp_true + B_s * Kpp_true) / K_mag2
    B_g = (B_s * Kp_true - A_s * Kpp_true) / K_mag2

    lines = [
        "# mode: stress_ctrl_osc",
        f"# target_prestress: {sigma0_true}",
        f"# shear_amp: {dsig_amp}",
        f"# shear_freq: {freq}",
        "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt",
    ]
    dt = 0.05
    for i in range(1500):
        t = i * dt
        wt = 2.0 * math.pi * freq * t
        s, c = math.sin(wt), math.cos(wt)
        s_xy = sigma0_true + drift_s_true * (t - 40.0) + A_s * s + B_s * c
        gamma = 0.5 + creep_true * t + A_g * s + B_g * c
        lines.append(f"{t:.6f}, {gamma:.9f}, 0, {s_xy:.9f}, 0, 0, 0, 0, 0, 0, 0, {s:.9f}, {c:.9f}")

    res = run_analysis_json("\n".join(lines) + "\n")
    assert res["mode"] == "stress_ctrl_osc", res
    assert abs(res["K_prime"] - Kp_true) < 1e-6, res
    assert abs(res["K_double_prime"] - Kpp_true) < 1e-6, res
    assert abs(res["creep_rate"] - creep_true) < 1e-6, res
    assert abs(res["drift_s"] - drift_s_true) < 1e-6, res
    expected_phi = math.degrees(math.atan2(Kpp_true, Kp_true))
    assert abs(res["phase_deg"] - expected_phi) < 1e-4, res
    print("  [PASS] test_mode3_stress_ctrl_with_creep_and_inertia_lag")


def test_mode1_ramp():
    lines = [
        "# mode: ramp",
        "# shear_amp: 1.0",
        "# shear_freq: 0.01",
        "t, shear_strain, s_xx, s_xy, s_xz, s_yx, s_yy, s_yz, s_zx, s_zy, s_zz, sin_wt, cos_wt",
    ]
    for i in range(400):
        g = i / 399.0
        # Smooth curve peaking at g = 0.5 with value 0.25, max slope 1.0 at g = 0
        s_xy = g * (1.0 - g)
        lines.append(f"{i*0.1:.6f}, {g:.6f}, 0, {s_xy:.9f}, 0, 0, 0, 0, 0, 0, 0, 0, 1")

    res = run_analysis_json("\n".join(lines) + "\n")
    assert res["mode"] == "ramp", res
    assert abs(res["peak_stress"] - 0.25) < 5e-3, res
    assert res["max_tangent_slope"] > 0.80, res
    print("  [PASS] test_mode1_ramp")


if __name__ == "__main__":
    print("Running analysis exactness tests...")
    test_mode0_with_drift()
    test_mode2_prestress_detrend()
    test_mode3_stress_ctrl_with_creep_and_inertia_lag()
    test_mode1_ramp()
    print("All analysis tests PASSED.")
