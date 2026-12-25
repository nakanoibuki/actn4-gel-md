#!/usr/bin/env python3
"""3D rigid potential & MD trajectory microscopic geometry audit for 19-bead ACTN4 cross-linkers.

Usage:
    python3 scripts/audit_cl_geometry.py [LABEL:traj.trj ...]
"""
import math
import os
import struct
import sys
import numpy as np


def read_trj1(path):
    with open(path, "rb") as f:
        hdr = f.read(28)
        magic, n_pol0, n_mon0, n_pol1, n_mon1, cl_form, cl_mask = struct.unpack("<4siiiiiI", hdr)
        assert magic == b"TRJ1", f"Bad magic: {magic}"
        n_tot = n_pol0 * n_mon0 + n_pol1 * n_mon1
        frame_bytes = 16 + n_tot * 12
        frames = []
        while True:
            buf = f.read(frame_bytes)
            if len(buf) < frame_bytes:
                break
            t, gamma, s_xy, L = struct.unpack("<4f", buf[:16])
            xyz = np.frombuffer(buf[16:], dtype=np.float32).reshape(n_tot, 3).astype(np.float64)
            frames.append((t, gamma, s_xy, L, xyz))
    return dict(n_pol0=n_pol0, n_mon0=n_mon0, n_pol1=n_pol1, n_mon1=n_mon1,
                cl_form=cl_form, cl_mask=cl_mask, frames=frames)


def min_img_vec(dr, L, gamma):
    dz = dr[..., 2] - L * np.round(dr[..., 2] / L)
    ny = np.round(dr[..., 1] / L)
    dy = dr[..., 1] - L * ny
    dx = dr[..., 0] - ny * gamma * L
    dx = dx - L * np.round(dx / L)
    return np.stack([dx, dy, dz], axis=-1)


def u_quad(r, eps=12.0, sig=1.0):
    rc = 1.5 * sig
    req = sig
    u = (r - req) / (rc - req)
    return np.where(r < rc, -eps * (1.0 - (6 * u**2 - 8 * u**3 + 3 * u**4)), 0.0)


def u_wca(r, eps=1.0, sig=1.0):
    rc = sig * (2.0 ** (1.0 / 6.0))
    inv_r = np.where(r > 1e-6, sig / np.maximum(r, 1e-6), 1e6)
    s6 = inv_r ** 6
    s12 = s6 * s6
    return np.where(r < rc, 4.0 * eps * (s12 - s6) + eps, 0.0)


def static_3d_geometry_audit():
    print("=" * 72)
    print("PART 1: STATIC 3D GEOMETRY AUDIT (Rigid H_FORM vs WY_FORM + Straight Actin)")
    print("=" * 72)
    s3_2 = math.sqrt(3.0) * 0.5
    h_mold = np.zeros((19, 3))
    for n in range(7):
        h_mold[n] = [n, 0.0, 0.0]
    for n in range(7, 12):
        h_mold[n] = [3.0, n - 6.0, 0.0]
    for n in range(12, 19):
        h_mold[n] = [n - 12.0, 6.0, 0.0]
    h_mold[:, 0] -= 3.0
    h_mold[:, 1] = 3.0 - h_mold[:, 1]

    wy_mold = np.zeros((19, 3))
    for n in range(4):
        wy_mold[n] = [(n - 3) * s3_2, -(n - 3) / 2.0 + 3.0, 0.0]
    for n in range(4, 7):
        wy_mold[n] = [(n - 3) * s3_2, (n - 3) / 2.0 + 3.0, 0.0]
    for n in range(7, 12):
        wy_mold[n] = [0.0, -(n - 9), 0.0]
    for n in range(12, 16):
        wy_mold[n] = [(n - 15) * s3_2, (n - 15) / 2.0 - 3.0, 0.0]
    for n in range(16, 19):
        wy_mold[n] = [(n - 15) * s3_2, -(n - 15) / 2.0 - 3.0, 0.0]

    non_sites = [i for i in range(19) if i not in {0, 3, 6, 12, 15, 18}]
    all_sites = [0, 3, 6, 12, 15, 18]
    actin_x = np.arange(-10.0, 11.0, 1.0)

    for name, mold in [("H_FORM (rigid)", h_mold), ("WY_FORM (rigid)", wy_mold)]:
        best_inplane = (1e9, None)
        best_outplane = (1e9, None)
        for y in np.linspace(1.5, 6.0, 91):
            for z in np.linspace(0.0, 2.0, 41):
                pts = np.stack([actin_x, np.full_like(actin_x, y), np.full_like(actin_x, z)], axis=1)
                dmat = np.linalg.norm(mold[:, None, :] - pts[None, :, :], axis=2)
                e_attr = u_quad(dmat[all_sites], eps=12.0).sum()
                e_rep = u_wca(dmat[non_sites], eps=1.0).sum()
                etot = e_attr + e_rep
                bound_sites = [s for s in [0, 3, 6] if dmat[s].min() < 1.5]
                n_bound = {s: int((dmat[s] < 1.5).sum()) for s in [0, 3, 6]}
                info = (etot, y, z, bound_sites, e_attr, e_rep, n_bound)
                if z == 0.0 and etot < best_inplane[0]:
                    best_inplane = (etot, info)
                if z > 0.5 and etot < best_outplane[0]:
                    best_outplane = (etot, info)

        actin_z = np.arange(-10.0, 11.0, 1.0)
        best_zaxis = (1e9, None)
        for x in np.linspace(-3.5, 3.5, 36):
            for y in np.linspace(1.5, 5.5, 41):
                pts = np.stack([np.full_like(actin_z, x), np.full_like(actin_z, y), actin_z], axis=1)
                dmat = np.linalg.norm(mold[:, None, :] - pts[None, :, :], axis=2)
                e_attr = u_quad(dmat[all_sites], eps=12.0).sum()
                e_rep = u_wca(dmat[non_sites], eps=1.0).sum()
                etot = e_attr + e_rep
                bound_sites = [s for s in [0, 3, 6] if dmat[s].min() < 1.5]
                if etot < best_zaxis[0]:
                    best_zaxis = (etot, (etot, x, y, bound_sites, e_attr, e_rep))

        print(f"\n--- {name} ---")
        for lbl, rec in [("In-plane (x-axis, z=0)", best_inplane[1]),
                         ("Out-of-plane (x-axis, z>0.5)", best_outplane[1])]:
            etot, y, z, bs, ea, er, nb = rec
            print(f"  {lbl:30s}: E_tot={etot:7.2f} (attr={ea:7.2f}, rep={er:5.2f}) at y={y:.2f}, z={z:.2f}, sites={bs}, #actin_beads/site={nb}")
        etot, x, y, bs, ea, er = best_zaxis[1]
        print(f"  {'Perpendicular (z-axis)':30s}: E_tot={etot:7.2f} (attr={ea:7.2f}, rep={er:5.2f}) at x={x:.2f}, y={y:.2f}, sites={bs}")


def analyze_trajectory(path, label):
    trj = read_trj1(path)
    n0, m0 = trj["n_pol0"], trj["n_mon0"]
    n1, m1 = trj["n_pol1"], trj["n_mon1"]
    n_actin = n0 * m0
    frames = trj["frames"]
    use_frames = frames[len(frames) // 2:]
    print(f"\n{'='*72}\nPART 2: MD TRAJECTORY MICROSCOPIC AUDIT — {label}\n"
          f"  file={os.path.basename(path)}, form={'H' if trj['cl_form'] else 'WY'}, "
          f"mask=0x{trj['cl_mask']:x}, frames={len(frames)} (analyzing last {len(use_frames)})\n{'='*72}")

    sites = [0, 3, 6, 12, 15, 18]
    angles_234, angles_237 = [], []
    site_bound_counts = {s: 0 for s in sites}
    site_n_actin_beads = {s: [] for s in sites}
    site_n_actin_fils = {s: [] for s in sites}
    end_site_patterns = {}
    end_same_fil_sites = {0: 0, 1: 0, 2: 0, 3: 0}
    end_n_fils = {0: 0, 1: 0, 2: 0, 3: 0}
    cl_n_fils = {0: 0, 1: 0, 2: 0, 3: 0}
    cl_true_bridge = 0
    cl_same_fil_both_ends = 0
    cl_total = 0
    z_outplane_site3, z_outplane_outer, angle_actin_bar_cos = [], [], []
    prev_site_fils = None
    stay_bound = 0
    total_prev_bound = 0

    for t, gamma, s_xy, L, xyz in use_frames:
        actin_xyz = xyz[:n_actin].reshape(n0, m0, 3)
        cl_xyz = xyz[n_actin:].reshape(n1, m1, 3)
        rc = 1.5
        nc = int(math.floor(L / rc))
        clen = L / nc
        cell_actin = {}
        flat_actin = xyz[:n_actin]
        c_idx = np.clip((flat_actin / clen).astype(int), 0, nc - 1)
        for p in range(n_actin):
            key = (int(c_idx[p, 0]), int(c_idx[p, 1]), int(c_idx[p, 2]))
            cell_actin.setdefault(key, []).append(p)

        x_shift = int(round(gamma * nc))
        cur_site_fils = []

        for ip in range(n1):
            c = cl_xyz[ip]
            for a, b, d, stem in [(2, 3, 4, 7), (14, 15, 16, 11)]:
                v1 = min_img_vec(c[a] - c[b], L, gamma)
                v2 = min_img_vec(c[d] - c[b], L, gamma)
                vs = min_img_vec(c[stem] - c[b], L, gamma)
                u1 = v1 / max(np.linalg.norm(v1), 1e-9)
                u2 = v2 / max(np.linalg.norm(v2), 1e-9)
                us = vs / max(np.linalg.norm(vs), 1e-9)
                angles_234.append(math.degrees(math.acos(np.clip(np.dot(u1, u2), -1.0, 1.0))))
                angles_237.append(math.degrees(math.acos(np.clip(np.dot(u1, us), -1.0, 1.0))))
                angles_237.append(math.degrees(math.acos(np.clip(np.dot(u2, us), -1.0, 1.0))))

            s_fils, s_beads = {}, {}
            for s in sites:
                pos = c[s]
                cx0, cy0, cz0 = [min(max(int(pos[k] / clen), 0), nc - 1) for k in range(3)]
                cands = []
                dy_lo = 0 if cy0 == 0 else -1
                dy_hi = 0 if cy0 == nc - 1 else 1
                for dx in (-1, 0, 1):
                    for dy in range(dy_lo, dy_hi + 1):
                        for dz in (-1, 0, 1):
                            cands.extend(cell_actin.get(((cx0 + dx) % nc, cy0 + dy, (cz0 + dz) % nc), ()))
                if cy0 == 0 or cy0 == nc - 1:
                    cy_w = nc - 1 if cy0 == 0 else 0
                    sh = x_shift if cy0 == 0 else -x_shift
                    for dx in (-2, -1, 0, 1, 2):
                        for dz in (-1, 0, 1):
                            cands.extend(cell_actin.get(((cx0 + dx + sh) % nc, cy_w, (cz0 + dz) % nc), ()))
                if cands:
                    cand_arr = np.array(cands, dtype=int)
                    dr = min_img_vec(flat_actin[cand_arr] - pos, L, gamma)
                    hit = cand_arr[np.sum(dr * dr, axis=1) < rc * rc]
                    s_beads[s] = hit
                    s_fils[s] = set((hit // m0).tolist())
                else:
                    s_beads[s] = np.array([], dtype=int)
                    s_fils[s] = set()

                if s_fils[s]:
                    site_bound_counts[s] += 1
                site_n_actin_beads[s].append(len(s_beads[s]))
                site_n_actin_fils[s].append(len(s_fils[s]))
                cur_site_fils.append(s_fils[s])

            end_fil_sets = []
            for sL, sC, sR, stem, aL, aR in [(0, 3, 6, 7, 2, 4), (12, 15, 18, 11, 14, 16)]:
                pat = tuple(lbl for lbl, idx in [("L", sL), ("C", sC), ("R", sR)] if s_fils[idx])
                end_site_patterns[pat] = end_site_patterns.get(pat, 0) + 1
                union_f = s_fils[sL] | s_fils[sC] | s_fils[sR]
                end_fil_sets.append(union_f)
                end_n_fils[min(len(union_f), 3)] += 1
                max_same = max(
                    ((fil in s_fils[sL]) + (fil in s_fils[sC]) + (fil in s_fils[sR]) for fil in union_f),
                    default=0,
                )
                end_same_fil_sites[max_same] += 1

                vy = min_img_vec(c[sC] - c[stem], L, gamma)
                vy /= max(np.linalg.norm(vy), 1e-9)
                vx = min_img_vec(c[aR] - c[aL], L, gamma)
                vx -= np.dot(vx, vy) * vy
                vx_n = np.linalg.norm(vx)
                if vx_n > 1e-6:
                    vx /= vx_n
                    vz = np.cross(vx, vy)
                    if len(s_beads[sC]) > 0:
                        dr_c = min_img_vec(flat_actin[s_beads[sC]] - c[sC], L, gamma)
                        z_outplane_site3.extend((np.abs(dr_c @ vz) / np.maximum(np.linalg.norm(dr_c, axis=1), 1e-9)).tolist())
                    for s_out in (sL, sR):
                        if len(s_beads[s_out]) > 0:
                            dr_o = min_img_vec(flat_actin[s_beads[s_out]] - c[s_out], L, gamma)
                            z_outplane_outer.extend((np.abs(dr_o @ vz) / np.maximum(np.linalg.norm(dr_o, axis=1), 1e-9)).tolist())
                    bar_v = min_img_vec(c[sR] - c[sL], L, gamma)
                    bar_n = np.linalg.norm(bar_v)
                    if bar_n > 1e-6 and len(s_beads[sC]) > 0:
                        bar_u = bar_v / bar_n
                        fil_i, mon_i = divmod(int(s_beads[sC][0]), m0)
                        tang = min_img_vec(actin_xyz[fil_i, min(m0 - 1, mon_i + 1)] - actin_xyz[fil_i, max(0, mon_i - 1)], L, gamma)
                        tn = np.linalg.norm(tang)
                        if tn > 1e-6:
                            angle_actin_bar_cos.append(abs(np.dot(bar_u, tang / tn)))

            all_cl_fils = end_fil_sets[0] | end_fil_sets[1]
            cl_n_fils[min(len(all_cl_fils), 3)] += 1
            if end_fil_sets[0] and end_fil_sets[1]:
                if len(all_cl_fils) >= 2:
                    cl_true_bridge += 1
                else:
                    cl_same_fil_both_ends += 1
            cl_total += 1

        if prev_site_fils is not None:
            for prev_f, cur_f in zip(prev_site_fils, cur_site_fils):
                if prev_f:
                    total_prev_bound += 1
                    if prev_f & cur_f:
                        stay_bound += 1
        prev_site_fils = cur_site_fils

    tot_cl_frames = n1 * len(use_frames)
    tot_ends = 2 * tot_cl_frames
    ang = np.array(angles_234)
    ang_s = np.array(angles_237)
    print(f"  Junction angle theta(2-3-4 / 14-15-16): mean={ang.mean():.1f} deg, std={ang.std():.1f}")
    print(f"  Arm-stem angle theta(2-3-7 etc.)      : mean={ang_s.mean():.1f} deg, std={ang_s.std():.1f}")
    for s in sites:
        frac = 100.0 * site_bound_counts[s] / tot_cl_frames
        avg_b = np.mean([x for x in site_n_actin_beads[s] if x > 0]) if site_bound_counts[s] > 0 else 0.0
        act_str = "ACTIVE" if ((trj["cl_mask"] >> s) & 1) else "inert "
        print(f"    site {s:2d} ({act_str}): bound={frac:5.1f}%, avg_actin_beads={avg_b:.2f}")
    print("  Max sites on ONE end bound to SAME filament: "
          + ", ".join(f"{k}: {100.0*end_same_fil_sites[k]/tot_ends:.1f}%" for k in range(4)))
    print("  Distinct filaments per END: "
          + ", ".join(f"{k}{'+' if k == 3 else ''}: {100.0*end_n_fils[k]/tot_ends:.1f}%" for k in range(4)))
    print(f"  Whole CL: true_bridge={100.0*cl_true_bridge/cl_total:.1f}%, "
          f"same_fil_both_ends={100.0*cl_same_fil_both_ends/cl_total:.1f}%, "
          f"fils(0/1/2/3+)=(" + "/".join(f"{100.0*cl_n_fils[k]/cl_total:.1f}%" for k in range(4)) + ")")
    if z_outplane_site3:
        z3 = np.array(z_outplane_site3)
        zo = np.array(z_outplane_outer)
        print(f"  Out-of-plane |cos(z_loc)|: center mean={z3.mean():.3f} (>0.5: {100*(z3>0.5).mean():.1f}%), "
              f"outer mean={zo.mean():.3f} (>0.5: {100*(zo>0.5).mean():.1f}%)")
    if total_prev_bound > 0:
        print(f"  Frame-to-frame site-filament persistence: {100.0*stay_bound/total_prev_bound:.1f}%")


if __name__ == "__main__":
    static_3d_geometry_audit()
    for arg in sys.argv[1:]:
        label, path = arg.split(":", 1)
        analyze_trajectory(path, label)
