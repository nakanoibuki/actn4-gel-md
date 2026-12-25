#!/usr/bin/env python3
"""End-to-end simulation regression, determinism, restart, and I/O tests."""
import json
import math
import os
import struct
import subprocess
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
POLSYS = os.path.join(ROOT, "polsys")
ANALYSIS = os.path.join(ROOT, "analysis")


def run_cmd(cmd, cwd, env=None):
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    return subprocess.run(cmd, cwd=cwd, env=merged_env, capture_output=True, text=True, check=True)


def test_all_modes_and_cli_validation():
    with tempfile.TemporaryDirectory() as tmp:
        # Mode 0 (BAOAB, default H_FORM) + TRJ1 export
        res = run_cmd([
            POLSYS, "-n", "-R", "-L", "45", "-A", "20", "-N", "25", "-C", "25",
            "-k", "80", "-e", "10", "-m", "0", "-S", "0.0", "-f", "0.08", "-a", "0.05",
            "-T", "25", "-t", "0.01", "-s", "4711", "-o", "out.trj", "-O", "250"
        ], cwd=tmp)
        assert "form=H_FORM" in res.stdout, res.stdout
        ana = json.loads(run_cmd([ANALYSIS, "stress.txt", "--json"], cwd=tmp).stdout)
        assert ana["mode"] == "osc" and math.isfinite(ana["storage"]) and math.isfinite(ana["loss"])

        # Verify TRJ1 binary header & frame structure
        with open(os.path.join(tmp, "out.trj"), "rb") as f:
            magic, np0, nm0, np1, nm1, form, mask = struct.unpack("<4siiiiiI", f.read(28))
            assert magic == b"TRJ1"
            assert (np0, nm0, np1, nm1, form) == (20, 25, 25, 19, 1)
            assert mask == ((1 << 0) | (1 << 3) | (1 << 6) | (1 << 12) | (1 << 15) | (1 << 18))

        # Mode 0 (Legacy VV, WY_FORM, OUTER4) + .xyz export
        res = run_cmd([
            POLSYS, "-n", "-R", "-L", "45", "-A", "20", "-N", "25", "-C", "25",
            "-k", "80", "-e", "10", "-m", "0", "-S", "0.0", "-f", "0.08", "-a", "0.05",
            "-T", "20", "-t", "0.01", "-I", "0", "-F", "0", "-B", "1", "-s", "4711",
            "-o", "out.xyz", "-O", "500"
        ], cwd=tmp)
        assert "integrator=legacy-VV, form=WY_FORM, site_preset=1" in res.stdout
        with open(os.path.join(tmp, "out.xyz")) as f:
            first_line = int(f.readline().strip())
            assert first_line == 20 * 25 + 25 * 19

        # Mode 1 (Ramp)
        run_cmd([
            POLSYS, "-n", "-R", "-L", "45", "-A", "20", "-N", "25", "-C", "25",
            "-k", "50", "-e", "10", "-m", "1", "-S", "0.4", "-T", "15", "-t", "0.005", "-s", "4711"
        ], cwd=tmp)
        ana1 = json.loads(run_cmd([ANALYSIS, "stress.txt", "--json"], cwd=tmp).stdout)
        assert ana1["mode"] == "ramp" and math.isfinite(ana1["peak_stress"])

        # Mode 2 (Prestrain + Osc)
        run_cmd([
            POLSYS, "-n", "-R", "-L", "45", "-A", "20", "-N", "25", "-C", "25",
            "-k", "50", "-e", "10", "-m", "2", "-S", "0.2", "-f", "0.1", "-a", "0.03",
            "-T", "25", "-t", "0.005", "-s", "4711"
        ], cwd=tmp)
        ana2 = json.loads(run_cmd([ANALYSIS, "stress.txt", "--json"], cwd=tmp).stdout)
        assert ana2["mode"] == "prestress_osc" and math.isfinite(ana2["storage"])

        # Mode 3 (Stress-controlled Osc)
        run_cmd([
            POLSYS, "-n", "-R", "-L", "50", "-A", "40", "-N", "40", "-C", "80",
            "-k", "50", "-e", "12", "-m", "3", "-W", "0.2", "-S", "0.03", "-f", "0.1", "-a", "0.01",
            "-T", "30", "-t", "0.005", "-s", "4711"
        ], cwd=tmp)
        ana3 = json.loads(run_cmd([ANALYSIS, "stress.txt", "--json"], cwd=tmp).stdout)
        assert ana3["mode"] == "stress_ctrl_osc" and math.isfinite(ana3["K_prime"])

        # Invalid CLI option must fail cleanly
        bad = subprocess.run([POLSYS, "-m", "9"], cwd=tmp, capture_output=True, text=True)
        assert bad.returncode != 0
    print("  [PASS] test_all_modes_and_cli_validation")


def test_thread_count_invariance_mode0_and_mode3():
    """Bit-exact determinism across OMP_NUM_THREADS=2 vs 8 in both Mode 0 and closed-loop Mode 3."""
    for label, extra_args in [
        ("Mode0", ["-m", "0", "-S", "0.0", "-f", "0.1", "-a", "0.05", "-T", "20", "-t", "0.01"]),
        ("Mode3", ["-m", "3", "-W", "0.2", "-S", "0.03", "-f", "0.1", "-a", "0.01", "-T", "20", "-t", "0.005"]),
    ]:
        outputs = []
        for nth in ("2", "8"):
            with tempfile.TemporaryDirectory() as tmp:
                run_cmd(
                    [POLSYS, "-n", "-R", "-L", "45", "-A", "24", "-N", "25", "-C", "30",
                     "-k", "60", "-e", "12", "-s", "4711"] + extra_args,
                    cwd=tmp,
                    env={"OMP_NUM_THREADS": nth},
                )
                with open(os.path.join(tmp, "stress.txt"), "rb") as f:
                    outputs.append(f.read())
        assert outputs[0] == outputs[1], f"{label} stress.txt differed between 2 and 8 threads!"
    print("  [PASS] test_thread_count_invariance_mode0_and_mode3")


def test_restart_roundtrip():
    with tempfile.TemporaryDirectory() as tmp:
        args = [POLSYS, "-n", "-L", "40", "-A", "15", "-N", "20", "-C", "15",
                "-k", "80", "-e", "10", "-m", "0", "-S", "0.0", "-f", "0.1", "-a", "0.05",
                "-T", "20", "-t", "0.01", "-s", "4711"]
        run_cmd(args, cwd=tmp)
        rpath = os.path.join(tmp, "restart.dat")
        assert os.path.exists(rpath) and os.path.getsize(rpath) < 500_000
        # Resume from saved restart.dat at t=10
        res = run_cmd(args, cwd=tmp)
        assert "Resuming simulation from t=10.00" in res.stdout
        ana = json.loads(run_cmd([ANALYSIS, "stress.txt", "--json"], cwd=tmp).stdout)
        assert math.isfinite(ana["storage"])
    print("  [PASS] test_restart_roundtrip")


def test_dynamic_allocation_beyond_legacy_cap():
    """Verify N_mon_actin > 256 works without fixed-array overflow."""
    with tempfile.TemporaryDirectory() as tmp:
        res = run_cmd([
            POLSYS, "-n", "-R", "-L", "80", "-A", "4", "-N", "300", "-C", "5",
            "-k", "80", "-e", "10", "-m", "0", "-S", "0.0", "-f", "0.1", "-a", "0.05",
            "-T", "4", "-t", "0.01", "-s", "4711"
        ], cwd=tmp)
        assert "N_pol[0]=4 (N_mon=300)" in res.stdout
    print("  [PASS] test_dynamic_allocation_beyond_legacy_cap")


if __name__ == "__main__":
    print("Running end-to-end regression tests...")
    test_all_modes_and_cli_validation()
    test_thread_count_invariance_mode0_and_mode3()
    test_restart_roundtrip()
    test_dynamic_allocation_beyond_legacy_cap()
    print("All regression tests PASSED.")
