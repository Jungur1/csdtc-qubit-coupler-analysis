**English** | [한국어](./README.ko.md)

# CSDTC qubit-coupler analysis (Ansys-free)

[![CI](https://github.com/Jungur1/csdtc-qubit-coupler-analysis/actions/workflows/ci.yml/badge.svg)](https://github.com/Jungur1/csdtc-qubit-coupler-analysis/actions/workflows/ci.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](./LICENSE)

Post-processing for a 2-qubit + **capacitively shunted double-transmon coupler (CSDTC)** cell, reproducing the
residual-ZZ physics of Li et al. 2025 ([arXiv:2503.03053](https://arxiv.org/abs/2503.03053)). It starts from
5-port S-parameters exported by an HFSS driven-modal sweep (the five Josephson junctions replaced by 50 Ω lumped ports)
and needs **only `numpy`, `scipy` and `matplotlib`** — no Ansys, no pyEPR, no license.

| Module | What it does |
| --- | --- |
| `csdtc.touchstone` | Reads the HFSS `.s5p` files (port order from the `! Port[n] = jN` header lines). |
| `csdtc.circuit_check` | Exact 4-transmon circuit diagonalisation from a capacitance matrix; reproduces the paper's Table SI (ZZ −35.2 kHz vs −35.4 kHz). |
| `csdtc.epr_spectrum` | Full-cosine (non-truncated) diagonalisation of the five junctions from ZPF phases. |
| `csdtc.bbq` | 5-port black-box quantization: modes = zeros of `det B_tot(ω)`, `C_eff = vᵀB′v/2`, then ZZ. Includes a built-in check against `circuit_check`. |
| `csdtc.tolerance` | C34 × LJ5 (±15 %) process-tolerance map for the manufacturable CPW cell. |

## Quick start

```bash
python -m pip install -e ".[test]"
python -m pytest -q                      # ~10 s
python -m csdtc.bbq --out outputs        # ZZ for the five bundled cells, writes outputs/bbq_results.json
python -m csdtc.tolerance --out outputs  # tolerance map: outputs/fig10_tolerance_map.png (~30 s)
```

Use your own sweep with `--data DIR` (files named as in `csdtc.bbq.DATASETS`).

## Results (bundled data)

Flux-0 residual ZZ of the two lowest qubits (kHz), 5-port BBQ with full cosine, Fock cutoff 7:

| Cell | ZZ (kHz) | Linear modes from BBQ (GHz) |
| --- | ---: | --- |
| `base` — static-capacitance-matched first cell, no airbridges | −104.3 | 4.025, 4.546, 5.996, 6.262 |
| `bridge2` — 2 airbridges per channel | −45.2 | 4.027, 4.549, 5.942, 6.217 |
| `retuned` — airbridge cell, geometry retuned | −42.1 | 4.110, 4.649, 6.117, 6.435 |
| `cpw0` — 40 µm CPW channel + TSVs, before retuning | −67.7 | 4.111, 4.644, 5.736, 5.810 |
| `cpw_retuned` — manufacturable CPW cell, retuned | **−39.6** | 4.116, 4.654, 6.173, 6.535 |
| paper (measured) | −35.4 | dressed: 3.945, 4.443, 5.987, 6.358 |

Node-level BBQ vs the exact circuit model: −30.21 vs −30.29 kHz.
For `cpw_retuned`, |ZZ| stays ≤ 50 kHz (−49.1 … −30.8 kHz) over ±5 % C34/LJ5 process spread:

<p align="center"><img src="./docs/fig10_tolerance_map.png" alt="C34 x LJ5 tolerance map" width="60%" /></p>

Geometry, assumptions and reference HFSS-eigenmode/EPR numbers for the `cpw_retuned` cell:
[`src/csdtc/data/cpw_design.json`](./src/csdtc/data/cpw_design.json).

## Data provenance and limits

- `src/csdtc/data/touchstone/*.s5p`: HFSS 2025 R2 (Student) driven-modal sweeps, 0.5–6.5 GHz, 50 Ω ports j1…j5. The HFSS model-building scripts are intentionally not included.
- Silicon thickness (350 µm) is **not** given in the paper; it was inferred. Readout/control lines and individual TSVs are not modelled.
- Results are my reproduction, not the authors' numbers; ZZ from HFSS eigenmode+EPR varies with mesh (see `cpw_design.json`).

## Tests

`tests/` freezes the results above (`tests/expected/`) and checks: no Ansys/pyEPR import, passive and correctly ordered S-parameters,
Table-SI reproduction, BBQ ↔ circuit-model agreement, per-cell BBQ regression, tolerance-map corners, and that perturbing C34/LJ5 does not leak global state.

## Technical Reports & Follow-up (4Q Ring Cross-Verification)

- **2Q Cell Redesign Report (PDF)**: [CSDTC_HFSS_Report_2026.pdf](https://jungur1.github.io/jungur1-portfolio/assets/docs/CSDTC_HFSS_Report_2026.pdf) — full-wave ground-return diagnosis (`C12 < 0`), manufacturable CPW + airbridge + TSV cell (`cpw_retuned`), tolerance map, and field comparison (`−17.1 dB`).
- **4Q Ring EM Cross-Verification Report (PDF, 10 pp.)**: [CSDTC_4Q_CrossVerification_Report_2026.pdf](https://jungur1.github.io/jungur1-portfolio/assets/docs/CSDTC_4Q_CrossVerification_Report_2026.pdf) — extends `cpw_retuned` to flux-dependent 5-port BBQ (`1,395×` ON/OFF) and time-domain CZ (`99.66%`, `172.4 ns`), and audits a 4-qubit full-ring baseline (`HFSS_4th`) via 12-mode additive dressed RSPT2 + 6 HFSS / 1 Q3D runs (**8 planar airbridges + central TSV**: neighbor idle `|ZZ| = 18.43–35.05 kHz`, diagonal `Q2–Q4 −0.248 kHz` [208× suppression], 4-edge CZ `99.45–99.71%`).

## License

MIT — see [LICENSE](./LICENSE).
