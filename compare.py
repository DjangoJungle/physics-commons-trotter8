#!/usr/bin/env python3
"""Generate reproducible comparison.json and comparison.md across all
pinned 8th-order Trotter-Suzuki baselines and records using check.py.
"""

from __future__ import annotations

import json
import os
import sys
import time
from typing import Any, Dict, List

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import check  # noqa: E402

ORDERED_FILES = [
    "baselines/control_q15_kahan_li.json",
    "baselines/control_q17_malezic.json",
    "baselines/baseline_q21_morales_y8m10b.json",
    "baselines/baseline_q21_morales_y8m10.json",
    "records/record_q21.json",
    "baselines/baseline_q28_second_gen.json",
    "records/record_q28.json",
    "baselines/baseline_q30_uniform_comp.json",
    "baselines/baseline_q30_table4_gen.json",
    "baselines/baseline_q30_highest_gen.json",
    "records/record_q30.json",
]


def main() -> int:
    rows: List[Dict[str, Any]] = []
    for rel in ORDERED_FILES:
        full = os.path.join(ROOT, rel)
        with open(full, "r", encoding="utf-8") as fh:
            meta = json.load(fh)
        t0 = time.perf_counter()
        res = check.verify_file(full)
        dt_ms = round((time.perf_counter() - t0) * 1000.0, 2)
        rows.append({
            "file": rel,
            "name": meta.get("name", rel),
            "instance": res["instance"],
            "is_open": res["is_open_instance"],
            "cycles_q": res["cycles_q"],
            "eff_pinned": res["eff_pinned"],
            "eff8_full": res["eff8_full"],
            "err8_sq": res["err8_sq"],
            "x_bar": res["x_bar"],
            "is_s2_composition": res["is_s2_composition"],
            "max_order_residual": res["max_order_residual"],
            "runtime_ms": dt_ms,
            "sha256": res["sha256"],
        })

    out_json = os.path.join(ROOT, "comparison.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=2)
        fh.write("\n")

    lines = [
        "# Verified 8th-Order Trotter-Suzuki Baselines and Records (`TROTTER-8`)",
        "",
        "All entries independently verified with `python3 -I check.py` (100-digit `Decimal` free-associative BCH engine, `TOL_ORDER = 1e-24`, zero third-party packages).",
        "",
        "| Instance | Type | Method / File | `Eff_pinned` (8 sig figs, floored) | `x_bar` | `S_2` comp? | Max order-8 res. | Runtime (ms) |",
        "|---|---|---|---:|---:|:---:|---:|---:|",
    ]
    for r in rows:
        kind = "Open" if r["is_open"] else "Control"
        comp = "Yes" if r["is_s2_composition"] else "No (generic)"
        lines.append(
            f"| `{r['instance']}` | {kind} | {r['name']} (`{r['file']}`) | "
            f"`{r['eff_pinned']}` | `{float(r['x_bar']):.6f}` | {comp} | "
            f"`{r['max_order_residual']}` | {r['runtime_ms']:.1f} |"
        )
    out_md = os.path.join(ROOT, "comparison.md")
    with open(out_md, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"Wrote {out_json} and {out_md} ({len(rows)} entries).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
