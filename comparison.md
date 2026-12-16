# Verified 8th-Order Trotter-Suzuki Baselines and Records (`TROTTER-8`)

All entries independently verified with `python3 -I check.py` (100-digit `Decimal` free-associative BCH engine, `TOL_ORDER = 1e-24`, zero third-party packages).

| Instance | Type | Method / File | `Eff_pinned` (8 sig figs, floored) | `x_bar` | `S_2` comp? | Max order-8 res. | Runtime (ms) |
|---|---|---|---:|---:|:---:|---:|---:|
| `TROTTER-8-Q15` | Control | q=15 minimal 8th-order (Kahan-Li s15odr8 / Malezic-Ostmeyer 2026) (`baselines/control_q15_kahan_li.json`) | `1.0726425e-5` | `1.704362` | Yes | `1.67000e-34` | 64.0 |
| `TROTTER-8-Q17` | Control | q=17 highest-Eff 8th-order (Malezic-Ostmeyer 2026) (`baselines/control_q17_malezic.json`) | `1.2299720e-4` | `1.011127` | Yes | `1.45000e-34` | 23.2 |
| `TROTTER-8-Q21` | Open | q=21 Morales et al. (2025 QIC) Table 2 Y8m10b (eigenvalue) (`baselines/baseline_q21_morales_y8m10b.json`) | `2.3960004e-5` | `1.131138` | Yes | `2.43778e-33` | 23.3 |
| `TROTTER-8-Q21` | Open | q=21 Morales et al. (2025 QIC) Table 2 Y8m10 (spectral-norm) (`baselines/baseline_q21_morales_y8m10.json`) | `7.3582723e-5` | `1.251234` | Yes | `1.37911e-34` | 23.0 |
| `TROTTER-8-Q21` | Open | q=21 RECORD: Malezic & Ostmeyer (Nov 2026) Table 3 composition (`records/record_q21.json`) | `5.9650369e-4` | `0.689251` | Yes | `4.70000e-35` | 23.1 |
| `TROTTER-8-Q28` | Open | q=28 second highest-Eff generic (Malezic-Ostmeyer 2026) (`baselines/baseline_q28_second_gen.json`) | `3.2813838e-4` | `1.710523` | No (generic) | `1.04000e-34` | 27.4 |
| `TROTTER-8-Q28` | Open | q=28 RECORD: Malezic & Ostmeyer (Nov 2026) highest-Eff generic (`records/record_q28.json`) | `3.9403567e-4` | `2.244081` | No (generic) | `2.18000e-34` | 26.8 |
| `TROTTER-8-Q30` | Open | q=30 uniform composition baseline (Malezic & Ostmeyer 2026) (`baselines/baseline_q30_uniform_comp.json`) | `1.6112526e-4` | `0.725321` | Yes | `2.30000e-35` | 28.1 |
| `TROTTER-8-Q30` | Open | q=30 Malezic & Ostmeyer (Nov 2026) Table 4 recommended generic (`baselines/baseline_q30_table4_gen.json`) | `3.6854275e-4` | `1.220032` | No (generic) | `7.70000e-35` | 27.9 |
| `TROTTER-8-Q30` | Open | q=30 highest-Eff generic (Malezic-Ostmeyer 2026) (`baselines/baseline_q30_highest_gen.json`) | `6.2038120e-4` | `2.275684` | No (generic) | `2.26000e-34` | 28.3 |
| `TROTTER-8-Q30` | Open | q=30 RECORD: Malezic & Ostmeyer (Nov 2026) highest-Eff composition (`records/record_q30.json`) | `1.7123087e-3` | `3.383780` | Yes | `3.00096e-33` | 28.1 |
