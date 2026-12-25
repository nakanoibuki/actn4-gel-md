#!/usr/bin/env python3
"""Render 3D animation (GIF / WebP) from polsys TRJ1 binary trajectory file.

Usage:
    ./polsys -n -R -o traj.bin -O 100 ...
    python3 scripts/render_video.py traj.bin --out simulation.gif --webp simulation.webp
"""
import argparse
import os
import struct
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from PIL import Image

BONDED_TYP1 = np.array([
    [0,1],[1,2],[2,3],[3,4],[4,5],[5,6],
    [7,8],[8,9],[9,10],[10,11],
    [12,13],[13,14],[14,15],
    [15,16],[16,17],[17,18],
    [3,7],[11,15]
], dtype=np.int32)

CUBE_VERTS = np.array([
    [0,0,0],[1,0,0],[1,1,0],[0,1,0],
    [0,0,1],[1,0,1],[1,1,1],[0,1,1]
], dtype=np.float64)
CUBE_EDGES = [
    (0,1),(1,2),(2,3),(3,0),
    (4,5),(5,6),(6,7),(7,4),
    (0,4),(1,5),(2,6),(3,7)
]


def project(pts, azim_deg, elev_deg, cam_dist=2.85, fov_scale=2.25):
    az = np.deg2rad(azim_deg)
    el = np.deg2rad(elev_deg)
    ca, sa = np.cos(az), np.sin(az)
    ce, se = np.cos(el), np.sin(el)
    x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
    x1 = ca * x + sa * z
    z1 = -sa * x + ca * z
    y2 = ce * y - se * z1
    z2 = se * y + ce * z1
    depth = cam_dist - z2
    scale = fov_scale / np.maximum(depth, 0.2)
    return np.stack([x1 * scale, y2 * scale], axis=1), z2


def load_trj1(path):
    with open(path, "rb") as f:
        hdr_bytes = f.read(28)
        magic, n_pol0, n_mon0, n_pol1, n_mon1, cl_form, cl_mask = struct.unpack("<4siiiiii", hdr_bytes)
        if magic != b"TRJ1":
            raise ValueError(f"Unsupported trajectory file header: {magic!r} (expected b'TRJ1')")
        cl_mask = cl_mask & 0xFFFFFFFF
        raw = np.fromfile(f, dtype=np.float32)

    n_all = n_pol0 * n_mon0 + n_pol1 * n_mon1
    stride = 4 + 3 * n_all
    n_frames = len(raw) // stride
    raw = raw[:n_frames * stride].reshape(n_frames, stride)
    headers = raw[:, :4]  # t, shear_strain, s_xy, boxlength
    coords = raw[:, 4:].reshape(n_frames, n_all, 3)
    meta = {
        "n_pol0": n_pol0, "n_mon0": n_mon0,
        "n_pol1": n_pol1, "n_mon1": n_mon1,
        "cl_form": cl_form, "cl_mask": cl_mask,
    }
    return meta, headers, coords


def main():
    parser = argparse.ArgumentParser(description="Render 3D MD animation from polsys TRJ1 file")
    parser.add_argument("traj", help="Path to TRJ1 binary file generated via polsys -o traj.bin")
    parser.add_argument("--out", default="simulation.gif", help="Output GIF path (default: simulation.gif)")
    parser.add_argument("--webp", default="", help="Optional output WebP path")
    parser.add_argument("--fps", type=float, default=12.5, help="Frames per second (default: 12.5)")
    parser.add_argument("--max-frames", type=int, default=200, help="Subsample if trajectory exceeds this frame count")
    args = parser.parse_args()

    meta, headers, coords_all = load_trj1(args.traj)
    n_frames_raw = len(headers)
    if n_frames_raw > args.max_frames:
        idx_sub = np.linspace(0, n_frames_raw - 1, args.max_frames, dtype=int)
        headers = headers[idx_sub]
        coords_all = coords_all[idx_sub]
    n_frames = len(headers)

    n_pol0, n_mon0 = meta["n_pol0"], meta["n_mon0"]
    n_pol1, n_mon1 = meta["n_pol1"], meta["n_mon1"]
    n_actin = n_pol0 * n_mon0
    cl_mask = meta["cl_mask"]

    t_series = headers[:, 0]
    g_series = headers[:, 1]
    s_series = headers[:, 2]
    t_max = max(float(t_series[-1]), 1.0)
    s_lim = max(float(np.percentile(np.abs(s_series), 98)) * 1.4, 0.005)
    g_min = min(float(np.min(g_series)) - 0.02, -0.02)
    g_max = max(float(np.max(g_series)) + 0.03, 0.15)

    # Actin bond index pairs
    a_i, a_j, a_pol_idx = [], [], []
    for ip in range(n_pol0):
        base = ip * n_mon0
        for im in range(n_mon0 - 1):
            a_i.append(base + im)
            a_j.append(base + im + 1)
            a_pol_idx.append(ip)
    a_i = np.array(a_i, dtype=np.int32)
    a_j = np.array(a_j, dtype=np.int32)
    pol_frac = np.array(a_pol_idx, dtype=np.float64) / max(1, n_pol0)
    actin_base_rgb = np.stack([
        0.96 - 0.10 * pol_frac,
        0.26 + 0.10 * (1.0 - pol_frac),
        0.30 + 0.45 * (pol_frac ** 1.15),
    ], axis=1)

    # Cross-linker bond index pairs & active binding sites
    c_i, c_j = [], []
    active_sites = [m for m in range(n_mon1) if (cl_mask >> m) & 1]
    for ip in range(n_pol1):
        base = n_actin + ip * n_mon1
        for m0, m1 in BONDED_TYP1:
            c_i.append(base + m0)
            c_j.append(base + m1)
    c_i = np.array(c_i, dtype=np.int32)
    c_j = np.array(c_j, dtype=np.int32)
    site_idx = np.array([n_actin + ip * n_mon1 + m for ip in range(n_pol1) for m in active_sites], dtype=np.int32)

    fig = plt.figure(figsize=(9.6, 5.4), dpi=100, facecolor="#0d1117")
    ax3d = fig.add_axes([0.01, 0.04, 0.62, 0.87], facecolor="#0d1117")
    ax_g = fig.add_axes([0.69, 0.56, 0.28, 0.33], facecolor="#161b22")
    ax_s = fig.add_axes([0.69, 0.12, 0.28, 0.33], facecolor="#161b22")

    form_str = "H-form" if meta["cl_form"] == 1 else "WY-form"
    pil_frames = []

    for fi in range(n_frames):
        t_now, gamma_now, sxy_now, boxL = headers[fi]
        pts = coords_all[fi].astype(np.float64)
        pts_c = (pts / boxL) - 0.5
        azim = -26.0 + 52.0 * (fi / max(1, n_frames - 1))
        elev = 16.0
        uv, z_cam = project(pts_c, azim, elev)

        ax3d.cla()
        ax3d.set_facecolor("#0d1117")
        ax3d.set_xlim(-1.02, 1.02)
        ax3d.set_ylim(-0.92, 0.92)
        ax3d.set_aspect("equal")
        ax3d.axis("off")

        box_v = CUBE_VERTS.copy() - 0.5
        box_v[:, 0] += gamma_now * (box_v[:, 1] + 0.5) - 0.5 * gamma_now
        box_uv, _ = project(box_v, azim, elev)
        for e0, e1 in CUBE_EDGES:
            ax3d.plot([box_uv[e0, 0], box_uv[e1, 0]], [box_uv[e0, 1], box_uv[e1, 1]],
                      color="#30363d", lw=1.0, zorder=1)
        for plane_idx, col in [([0,1,5,4,0], "#388bfd"), ([3,2,6,7,3], "#f78166")]:
            ax3d.plot(box_uv[plane_idx, 0], box_uv[plane_idx, 1], color=col, lw=1.2, alpha=0.55, zorder=2)

        if len(a_i) > 0:
            diff_a = np.abs(pts[a_j] - pts[a_i])
            valid_a = (diff_a[:, 0] < 5.0) & (diff_a[:, 1] < 5.0) & (diff_a[:, 2] < 5.0)
            ai_v, aj_v = a_i[valid_a], a_j[valid_a]
            segs_a = np.stack([uv[ai_v], uv[aj_v]], axis=1)
            z_a = 0.5 * (z_cam[ai_v] + z_cam[aj_v])
            ord_a = np.argsort(z_a)
            shade_a = np.clip((z_a[ord_a] + 0.85) / 1.70, 0.18, 1.0)
            rgb_a = actin_base_rgb[valid_a][ord_a] * (0.35 + 0.65 * shade_a[:, None])
            rgba_a = np.concatenate([rgb_a, (0.25 + 0.65 * shade_a)[:, None]], axis=1)
            ax3d.add_collection(LineCollection(segs_a[ord_a], colors=rgba_a, linewidths=1.1, zorder=3))

        if len(c_i) > 0:
            diff_c = np.abs(pts[c_j] - pts[c_i])
            valid_c = (diff_c[:, 0] < 5.0) & (diff_c[:, 1] < 5.0) & (diff_c[:, 2] < 5.0)
            ci_v, cj_v = c_i[valid_c], c_j[valid_c]
            segs_c = np.stack([uv[ci_v], uv[cj_v]], axis=1)
            z_c = 0.5 * (z_cam[ci_v] + z_cam[cj_v])
            ord_c = np.argsort(z_c)
            shade_c = np.clip((z_c[ord_c] + 0.85) / 1.70, 0.25, 1.0)
            rgba_c = np.zeros((len(ord_c), 4))
            rgba_c[:, 0] = 0.15 * shade_c
            rgba_c[:, 1] = 0.88 * shade_c
            rgba_c[:, 2] = 0.48 * shade_c
            rgba_c[:, 3] = 0.45 + 0.50 * shade_c
            ax3d.add_collection(LineCollection(segs_c[ord_c], colors=rgba_c, linewidths=1.4, zorder=4))

        if len(site_idx) > 0:
            z_s = z_cam[site_idx]
            ord_s = np.argsort(z_s)
            uv_s = uv[site_idx][ord_s]
            shade_s = np.clip((z_s[ord_s] + 0.85) / 1.70, 0.25, 1.0)
            rgba_s = np.zeros((len(uv_s), 4))
            rgba_s[:, 0] = 1.00 * shade_s
            rgba_s[:, 1] = 0.84 * shade_s
            rgba_s[:, 2] = 0.25 * shade_s
            rgba_s[:, 3] = 0.45 + 0.55 * shade_s
            ax3d.scatter(uv_s[:, 0], uv_s[:, 1], s=3.5 + 6.5 * shade_s, c=rgba_s, edgecolors="none", zorder=5)

        ax3d.text(-0.98, 0.88, f"Actin ({n_pol0}×{n_mon0}) + α-Actinin-4 ({n_pol1}×{n_mon1}, {form_str})",
                  color="#f0f6fc", fontsize=11.0, fontweight="bold", va="top")
        ax3d.text(-0.98, 0.78, f"t = {t_now:7.2f}   |   γ = {gamma_now:+.4f}   |   σ_xy = {sxy_now:+.5f}   |   L = {boxL:.0f}",
                  color="#58a6ff", fontsize=9.0, fontweight="bold", va="top")

        ax3d.plot([-0.96, -0.88], [-0.86, -0.86], color="#f25c66", lw=2.2)
        ax3d.text(-0.85, -0.86, f"Actin ({n_pol0}×{n_mon0})", color="#c9d1d9", fontsize=8.2, va="center")
        ax3d.plot([-0.34, -0.26], [-0.86, -0.86], color="#26e07a", lw=2.2)
        ax3d.text(-0.23, -0.86, f"Actn4 ({n_pol1})", color="#c9d1d9", fontsize=8.2, va="center")
        ax3d.scatter([0.32], [-0.86], s=22, color="#ffd640")
        ax3d.text(0.36, -0.86, f"Binding sites ({len(active_sites)}/mol)", color="#c9d1d9", fontsize=8.2, va="center")

        # Shear Strain plot
        ax_g.cla()
        ax_g.set_facecolor("#161b22")
        ax_g.plot(t_series, g_series, color="#30363d", lw=1.0)
        ax_g.plot(t_series[:fi+1], g_series[:fi+1], color="#58a6ff", lw=1.8)
        ax_g.scatter([t_now], [gamma_now], color="#ff7b72", s=32, zorder=5)
        ax_g.set_xlim(0, t_max)
        ax_g.set_ylim(g_min, g_max)
        ax_g.set_title("Shear Strain  γ(t)", color="#f0f6fc", fontsize=9.5, pad=5)
        ax_g.set_ylabel("γ", color="#8b949e", fontsize=8.5)
        ax_g.tick_params(colors="#8b949e", labelsize=7.5)
        for sp in ax_g.spines.values():
            sp.set_color("#30363d")
        ax_g.grid(True, color="#21262d", lw=0.5)

        # Shear Stress plot
        ax_s.cla()
        ax_s.set_facecolor("#161b22")
        ax_s.axhline(0.0, color="#30363d", lw=0.8)
        ax_s.plot(t_series[:fi+1], s_series[:fi+1], color="#3fb950", lw=1.4)
        ax_s.scatter([t_now], [sxy_now], color="#ff7b72", s=32, zorder=5)
        ax_s.set_xlim(0, t_max)
        ax_s.set_ylim(-s_lim, s_lim)
        ax_s.set_title("Shear Stress  σ_xy(t)", color="#f0f6fc", fontsize=9.5, pad=5)
        ax_s.set_xlabel("Time  t", color="#8b949e", fontsize=8.5)
        ax_s.set_ylabel("σ_xy", color="#8b949e", fontsize=8.5)
        ax_s.tick_params(colors="#8b949e", labelsize=7.5)
        for sp in ax_s.spines.values():
            sp.set_color("#30363d")
        ax_s.grid(True, color="#21262d", lw=0.5)

        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        pil_frames.append(Image.fromarray(buf[:, :, :3].copy(), mode="RGB"))

    plt.close(fig)
    dur_ms = max(20, int(round(1000.0 / args.fps)))

    if args.out:
        gif_frames = [fr.quantize(colors=192, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE) for fr in pil_frames]
        gif_frames[0].save(args.out, save_all=True, append_images=gif_frames[1:], duration=dur_ms, loop=0, optimize=True)
        print(f"Saved GIF: {args.out} ({os.path.getsize(args.out)/1024/1024:.2f} MB)")

    if args.webp:
        pil_frames[0].save(args.webp, save_all=True, append_images=pil_frames[1:], duration=dur_ms, loop=0, quality=82, method=4)
        print(f"Saved WebP: {args.webp} ({os.path.getsize(args.webp)/1024/1024:.2f} MB)")


if __name__ == "__main__":
    main()
