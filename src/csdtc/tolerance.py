"""Process tolerance map (C34 x LJ5, +-15%) for the manufacturable cpw_retuned CSDTC cell.

Uses the 5-port S-parameters (cpw_retuned.s5p) directly with 5-port BBQ:
  - dC34 perturbs B_net[4,4] += w * dC34 (shunt capacitance across port 5, C3-C4)
  - dLJ5 perturbs both linear inductance L[4] = L5_0 * (1 + dL) and nonlinear EJ[4] = EJ5_0 / (1 + dL)

Usage: python -m csdtc.tolerance [--data DIR] [--out DIR] [--steps 11]
Outputs: tolerance_cpw_retuned.json and fig10_tolerance_map.png in --out (default ./outputs).
"""
import argparse
import json
import pathlib
import time

import numpy as np
from scipy.optimize import brentq

from . import TOUCHSTONE_DIR, bbq as b, epr_spectrum as nd

C34_NOM_FF = 30.663  # cpw_retuned 4.25 GHz effective C34
L_NOM = b.L.copy()
EJ_NOM = nd.EJ.copy()


def bbq_perturbed(Bp, dC_ff, dL_frac, cut=6):
    """ZZ (kHz) and dressed frequencies (GHz) with C34 shifted by dC_ff and LJ5 by the fraction dL_frac."""
    L_vec = L_NOM.copy()
    L_vec[4] = L_NOM[4] * (1.0 + dL_frac)
    EJ_vec = EJ_NOM.copy()
    EJ_vec[4] = EJ_NOM[4] / (1.0 + dL_frac)
    dC = dC_ff * 1e-15

    def Btot(w):
        B = Bp(w).copy()
        B[4, 4] += w * dC
        return B - np.diag(1.0 / (w * L_vec))

    def detsign(w):
        return np.linalg.det(Btot(w) * 1e3)

    ws = 2 * np.pi * 1e9 * np.linspace(2.0, 7.2, 1600)
    d = np.array([detsign(w) for w in ws])
    roots = [brentq(detsign, ws[i], ws[i + 1], xtol=1e-3) for i in range(len(ws) - 1) if d[i] * d[i + 1] < 0][:4]
    f, z = [], []
    for w in roots:
        ev, vec = np.linalg.eigh(Btot(w))
        v = vec[:, np.argmin(abs(ev))]
        dw = w * 1e-6
        dB = (Btot(w + dw) - Btot(w - dw)) / (2 * dw)
        ceff = 0.5 * v @ dB @ v
        vzpf = np.sqrt(b.HBAR * w / (2 * ceff))
        z.append(2 * b.E / b.HBAR * v * vzpf / w)
        f.append(w / 2 / np.pi / 1e9)
    f, z = np.array(f), np.array(z).T
    s = nd.spectrum(f, z, [cut] * len(f), EJ=EJ_vec)
    return float(s[4]), [float(x) for x in s[:4]]


def tolerance_map(Bp, steps=11, span_pct=15.0, log=None):
    """ZZ (kHz) on a steps x steps grid, rows = dLJ5, columns = dC34 (percent)."""
    dc_pct = np.linspace(-span_pct, span_pct, steps)
    dl_pct = np.linspace(-span_pct, span_pct, steps)
    zz = np.zeros((steps, steps))
    fm = np.zeros_like(zz)
    t0 = time.time()
    for i, dl in enumerate(dl_pct):
        for j, dc in enumerate(dc_pct):
            zz[i, j], dressed = bbq_perturbed(Bp, C34_NOM_FF * dc / 100.0, dl / 100.0, cut=6)
            fm[i, j] = dressed[2]
        if log:
            log(f"row {i + 1}/{steps} dLJ5={dl:+.0f}% done ({time.time() - t0:.1f}s) ZZ_row={[round(v, 1) for v in zz[i]]}")
    return dc_pct, dl_pct, zz, fm


def box_stats(dc_pct, dl_pct, zz, half):
    """Min / max / max|ZZ| / fraction with |ZZ| <= 50 kHz inside the +-half % box (linear interpolation)."""
    from scipy.interpolate import RegularGridInterpolator
    interp = RegularGridInterpolator((dl_pct, dc_pct), zz)
    n = int(half * 4 + 1)
    g = np.meshgrid(np.linspace(-half, half, n), np.linspace(-half, half, n), indexing="ij")
    zb = interp(np.stack([g[0].ravel(), g[1].ravel()], axis=-1))
    return dict(min_ZZ_kHz=round(float(zb.min()), 2), max_ZZ_kHz=round(float(zb.max()), 2),
                max_abs_ZZ_kHz=round(float(np.abs(zb).max()), 2),
                frac_under_50kHz=round(float((np.abs(zb) <= 50.0).mean()), 4))


def plot_map(dc_pct, dl_pct, zz, zz0, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "sans-serif", "axes.unicode_minus": False, "font.size": 10, "figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    DC, DL = np.meshgrid(dc_pct, dl_pct)
    abs_zz = np.abs(zz)
    cf = ax.contourf(DC, DL, abs_zz, levels=np.linspace(25, 75, 21), cmap="viridis_r", extend="both")
    fig.colorbar(cf, ax=ax, label="|ZZ|/2\u03c0 (kHz), flux 0")
    lines = ax.contour(DC, DL, abs_zz, levels=[35, 40, 45, 50, 60], colors="white", linewidths=1.2)
    ax.clabel(lines, fmt="%.0f kHz", fontsize=8.5, inline=True)
    xs = np.linspace(-15, 15, 200)
    ys = (1.0 / (1.0 + xs / 100.0) - 1.0) * 100.0  # constant C34*LJ5
    mask = (ys >= -15) & (ys <= 15)
    ax.plot(xs[mask], ys[mask], "--", color="#ffb347", lw=1.6, label="C34\u00b7LJ5 = const (iso-resonance)")
    for r, ls, lbl in ((5, "-", "\u00b15% process spread"), (10, ":", "\u00b110% process spread")):
        ax.plot([-r, r, r, -r, -r], [-r, -r, r, r, -r], color="#ff5a5f", ls=ls, lw=1.3, label=lbl)
    ax.plot([0], [0], "*", color="red", ms=12, mec="white", mew=0.8, label=f"design point ({zz0:.1f} kHz)")
    ax.set_xlabel(f"\u0394C34 / C34 (%)  [nominal {C34_NOM_FF:.1f} fF]")
    ax.set_ylabel("\u0394LJ5 / LJ5 (%)  [nominal 27.7 nH, Ic5 = 11.9 nA]")
    ax.set_title("Process-tolerance map of the manufacturable CPW cell (5-port BBQ)")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.88)
    ax.set_xlim(-15, 15)
    ax.set_ylim(-15, 15)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", type=pathlib.Path, default=TOUCHSTONE_DIR)
    ap.add_argument("--out", type=pathlib.Path, default=pathlib.Path("outputs"))
    ap.add_argument("--steps", type=int, default=11, help="grid points per axis (odd, so that 0%% is on the grid)")
    args = ap.parse_args(argv)

    Bp, _, fn = b.port_susceptance(args.data / b.DATASETS["cpw_retuned"])
    dc_pct, dl_pct, zz, fm = tolerance_map(Bp, args.steps, log=lambda s: print(s, flush=True))
    zz0_cut7, dressed0 = bbq_perturbed(Bp, 0.0, 0.0, cut=7)
    c = args.steps // 2
    summary = dict(
        source=fn, nominal_cut7_ZZ_kHz=zz0_cut7, nominal_cut6_ZZ_kHz=float(zz[c, c]),
        nominal_dressed_GHz=dressed0, C34_nom_fF=C34_NOM_FF,
        dC_pct=dc_pct.tolist(), dL_pct=dl_pct.tolist(),
        ZZ_kHz_grid=zz.tolist(), fM_GHz_grid=fm.tolist(),
        box_pm5_pct=box_stats(dc_pct, dl_pct, zz, 5), box_pm10_pct=box_stats(dc_pct, dl_pct, zz, 10),
        best_grid_ZZ_kHz=round(float(zz.max()), 2), worst_grid_ZZ_kHz=round(float(zz.min()), 2),
    )
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "tolerance_cpw_retuned.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print("SUMMARY", json.dumps({k: v for k, v in summary.items() if "grid" not in k}, indent=2), flush=True)
    plot_map(dc_pct, dl_pct, zz, zz0_cut7, args.out / "fig10_tolerance_map.png")
    print("SAVED", args.out / "fig10_tolerance_map.png", flush=True)


if __name__ == "__main__":
    main()
