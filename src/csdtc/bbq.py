"""Black-box quantization of the CSDTC cell from the junction-port S parameters.

No folding to nodes and no single-frequency capacitance: the 5-port susceptance B(w) of the
passive structure (HFSS sweep, spline-interpolated) is closed with the five linear junction
inductances, the linear modes are the zeros of det B_tot(w), and each mode is quantized with
C_eff = v^T B_tot'(w) v / 2. Junction phases phi_j = (2e/hbar) * (A v)_j * V_zpf / w then go into
the same full-cosine diagonalisation as the EPR route (csdtc.epr_spectrum.spectrum).

The same routine run on a node-level capacitance matrix (junction 5 between nodes 3 and 4)
must reproduce csdtc.circuit_check; this is the built-in validation.

Usage: python -m csdtc.bbq [--data DIR] [--out DIR]   -> prints a table, writes bbq_results.json
"""
import argparse
import json
import pathlib

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from . import TOUCHSTONE_DIR, circuit_check as cc, epr_spectrum as nd
from .touchstone import Z0, parse_touchstone

HBAR, E = 1.054571817e-34, 1.602176634e-19
LJ = {k: 6.62607015e-34 / (4 * np.pi * E * v * 1e-9) for k, v in
      {"j1": 26.7, "j2": 26.6, "j3": 55.2, "j4": 55.2, "j5": 11.9}.items()}
L = np.array([LJ[k] for k in ("j1", "j2", "j3", "j4", "j5")])

# label -> Touchstone file (HFSS driven-modal sweep with the junctions replaced by 50-ohm ports)
DATASETS = {
    "base": "base.s5p",                # static-capacitance-matched first cell, no airbridges
    "bridge2": "bridge2.s5p",          # + 2 airbridges per channel
    "retuned": "retuned.s5p",          # airbridge cell with geometry retuned
    "cpw0": "cpw0.s5p",                # narrowed CPW channel, TSVs, before retuning
    "cpw_retuned": "cpw_retuned.s5p",  # manufacturable CPW cell, retuned
}


def bbq(Bnet, A, fmin=2.0, fmax=7.2, n_modes=4, cut=7, L=L):
    """Bnet(w) -> susceptance matrix (S) of the network terminals; A: junction voltages = A @ terminal voltages."""
    def Btot(w):
        return Bnet(w) - A.T @ np.diag(1 / (w * L)) @ A

    def detsign(w):
        return np.linalg.det(Btot(w) * 1e3)

    ws = 2 * np.pi * 1e9 * np.linspace(fmin, fmax, 2000)
    d = np.array([detsign(w) for w in ws])
    roots = [brentq(detsign, ws[i], ws[i + 1], xtol=1e-3) for i in range(len(ws) - 1) if d[i] * d[i + 1] < 0]
    roots = roots[:n_modes]
    f, z = [], []
    for w in roots:
        ev, vec = np.linalg.eigh(Btot(w))
        v = vec[:, np.argmin(abs(ev))]
        dw = w * 1e-6
        dB = (Btot(w + dw) - Btot(w - dw)) / (2 * dw)
        ceff = 0.5 * v @ dB @ v
        vzpf = np.sqrt(HBAR * w / (2 * ceff))
        z.append(2 * E / HBAR * (A @ v) * vzpf / w)
        f.append(w / 2 / np.pi / 1e9)
    f, z = np.array(f), np.array(z).T
    return f, z, nd.spectrum(f, z, [cut] * len(f))


def maxwell_from_cap(c):
    """Table-SI style capacitances (fF) -> 4x4 Maxwell capacitance matrix (F)."""
    C = np.diag([c[f"C{i}{i}"] for i in range(1, 5)]).astype(float)
    for i in range(4):
        for j in range(i + 1, 4):
            v = c[f"C{i + 1}{j + 1}"]
            C[i, i] += v; C[j, j] += v; C[i, j] -= v; C[j, i] -= v
    return C * 1e-15


A_NODE = np.zeros((5, 4)); A_NODE[:4, :4] = np.eye(4); A_NODE[4, 2], A_NODE[4, 3] = 1, -1
A_PORT = np.eye(5)


def port_susceptance(path):
    """Touchstone file -> (B(w) function, B/w spline, file name). w in rad/s, B in S."""
    path = pathlib.Path(path)
    data, _ = parse_touchstone(path)
    fr = np.array([f for f, _ in data]) * 2 * np.pi
    I = np.eye(5)
    Bc = np.array([((I - S) @ np.linalg.inv(I + S) / Z0).imag / w for (f, S), w in zip(data, fr)])
    Bc = (Bc + Bc.transpose(0, 2, 1)) / 2  # B/w, symmetric, smooth in w
    sp = CubicSpline(fr, Bc, axis=0)
    return (lambda w: w * sp(w)), sp, path.name


# 4 x 4 node capacitances of the BEM model with junction leads, in the Table-SI convention (fF)
REF_CAP = dict(C11=109.789, C22=81.935, C33=90.184, C44=90.617, C12=.009, C13=12.608, C14=.065, C23=.056,
               C24=12.552, C34=30.443)


def validate():
    """Node-level BBQ must reproduce the exact circuit model (csdtc.circuit_check)."""
    Cn = maxwell_from_cap(REF_CAP)
    f, z, s = bbq(lambda w: w * Cn, A_NODE)
    return dict(bbq_ZZ=s[4], circuit_ZZ=float(cc.solve(11.9, cap=REF_CAP)[4]), f=f.round(4).tolist())


def analyse(path):
    """5-port BBQ plus the two node-folded variants for one Touchstone file."""
    Bp, sp, fn = port_susceptance(path)
    T = A_NODE
    r = {}
    f5, z5, s5 = bbq(Bp, A_PORT)
    r["5port"] = dict(ZZ=s5[4], f=f5.round(4).tolist())
    fT, zT, sT = bbq(lambda w: T.T @ Bp(w) @ T, A_NODE)
    r["node_T"] = dict(ZZ=sT[4], f=fT.round(4).tolist())

    def open5(w):
        B = Bp(w)
        return B[:4, :4] - np.outer(B[:4, 4], B[4, :4]) / B[4, 4]
    # port 5 open: junction 5 then sits between nodes 3 and 4 of the 4-port
    fO, zO, sO = bbq(open5, A_NODE)
    r["node_open5"] = dict(ZZ=sO[4], f=fO.round(4).tolist())
    r["source"] = fn
    return r


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", type=pathlib.Path, default=TOUCHSTONE_DIR, help="folder with the .s5p files")
    ap.add_argument("--out", type=pathlib.Path, default=pathlib.Path("outputs"), help="folder for bbq_results.json")
    args = ap.parse_args(argv)
    out = {"validation": validate()}
    for lab, fn in DATASETS.items():
        out[lab] = analyse(args.data / fn)
    args.out.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(args.out / "bbq_results.json", "w"), indent=1, default=float)
    v = out["validation"]
    print(f"VALID bbq {v['bbq_ZZ']:.2f} vs circuit {v['circuit_ZZ']:.2f} kHz  f={v['f']}")
    for lab in DATASETS:
        r = out[lab]
        print(f"{lab:11s} 5port ZZ={r['5port']['ZZ']:.1f} f={r['5port']['f']} | node_T {r['node_T']['ZZ']:.1f} | open5 {r['node_open5']['ZZ']:.1f}")


if __name__ == "__main__":
    main()
