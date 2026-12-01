"""Reader for the 5-port Touchstone (.s5p) files exported by HFSS (junction ports j1..j5)."""
import re

import numpy as np

Z0 = 50.0
PORTS = ["j1", "j2", "j3", "j4", "j5"]


def parse_touchstone(path):
    """Return ([(f_Hz, S[5x5]), ...], file_port_order); S is reordered to PORTS (j1..j5).

    The `! Port[n] = name` header lines are required: they define the port order.
    """
    names, rows, unit = {}, [], 1.0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#"):
            unit = {"HZ": 1.0, "KHZ": 1e3, "MHZ": 1e6, "GHZ": 1e9}[line.split()[1].upper()]
            continue
        mt = re.match(r"!\s*Port\[(\d+)\]\s*=\s*(\S+)", line)
        if mt:
            names[int(mt.group(1)) - 1] = mt.group(2).split(":")[0]
            continue
        line = line.split("!")[0].strip()
        if not line or line.startswith("#"):
            continue
        rows.extend(float(v) for v in line.split())
    n = 5
    per = 1 + 2 * n * n
    data = np.array(rows).reshape(-1, per)
    order = [names[i] for i in range(n)]
    perm = [order.index(pn) for pn in PORTS]
    out = []
    for r in data:
        v = r[1:].reshape(n * n, 2)
        S = (v[:, 0] * np.exp(1j * np.radians(v[:, 1]))).reshape(n, n)  # MA format, row-major
        out.append((r[0] * unit, S[np.ix_(perm, perm)]))  # frequency in Hz
    return out, order
