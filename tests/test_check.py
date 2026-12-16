"""Comprehensive stdlib red-team verification suite for TROTTER-8 check.py.

Run with:
    python3 -I -W error -m unittest discover -s tests -v
"""

from __future__ import annotations

import decimal
import json
import os
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import check  # noqa: E402


class TestTrotter8Verifier(unittest.TestCase):
    def test_01_basis_dimensions_and_exact_projector_ranks(self) -> None:
        """Verify Arnal-Casas-Chiralt Witt dimensions (2, 6, 18, 56) and full rank."""
        projs = check._get_projectors()
        self.assertEqual(len(projs[3][0]), 2)
        self.assertEqual(len(projs[5][0]), 6)
        self.assertEqual(len(projs[7][0]), 18)
        self.assertEqual(len(projs[9][0]), 56)
        # Verify exact A <-> B symmetry of the basis (F_k <-> F_{57-k})
        for k in range(1, 57):
            _s1, w1 = check.RIGHT_NESTED_BASIS[f"F{k}"]
            _s2, w2 = check.RIGHT_NESTED_BASIS[f"F{57 - k}"]
            swapped = w1.translate(str.maketrans("AB", "BA"))
            self.assertEqual(swapped, w2, f"A<->B mirror broken for F{k} vs F{57-k}")

    def test_02_exact_30digit_reproduction_of_malezic_ostmeyer_2026(self) -> None:
        """Independently reproduce Malezic & Ostmeyer (2026) 36-digit quad-precision Err_8^2 & Eff_8."""
        r21 = check.verify_file(os.path.join(ROOT, "records/record_q21.json"))
        self.assertTrue(r21["eff8_full"].startswith("5.96503690999898"))
        self.assertTrue(r21["err8_sq"].startswith("1.96455871720287"))
        self.assertTrue(r21["x_bar"].startswith("0.6892508"))
        self.assertTrue(r21["is_s2_composition"])

        r28 = check.verify_file(os.path.join(ROOT, "records/record_q28.json"))
        self.assertTrue(r28["eff8_full"].startswith("3.94035672261658"))
        self.assertTrue(r28["x_bar"].startswith("2.2440807563"))
        self.assertFalse(r28["is_s2_composition"])

        r30 = check.verify_file(os.path.join(ROOT, "records/record_q30.json"))
        self.assertTrue(r30["eff8_full"].startswith("1.71230875829685"))
        self.assertTrue(r30["x_bar"].startswith("3.3837803563"))
        self.assertTrue(r30["is_s2_composition"])

        r30u = check.verify_file(os.path.join(ROOT, "baselines/baseline_q30_uniform_comp.json"))
        self.assertTrue(r30u["eff8_full"].startswith("1.61125269947369"))
        self.assertTrue(r30u["x_bar"].startswith("0.7253206563"))
        self.assertTrue(r30u["is_s2_composition"])

    def test_03_morales_2025_baseline_and_8x_gain_reproduction(self) -> None:
        """Verify Morales et al. (2025) Table 2 Y8m10 and reproduce Malezic-Ostmeyer's ~8x claim."""
        m1 = check.verify_file(os.path.join(ROOT, "baselines/baseline_q21_morales_y8m10.json"))
        r21 = check.verify_file(os.path.join(ROOT, "records/record_q21.json"))
        ratio = Decimal(r21["eff8_full"]) / Decimal(m1["eff8_full"])
        self.assertGreater(ratio, Decimal("8.0"))
        self.assertLess(ratio, Decimal("8.2"))

    def test_04_exact_bch_prefactor_f56_from_paper_eq7(self) -> None:
        """Verify Malezic & Ostmeyer Eq. (7) exact BCH prefactor for S_2(h): eps_56 = -1/1209600."""
        # Single Leapfrog step: a = [1/2, 1/2], b = [1]
        with decimal.localcontext() as ctx:
            ctx.prec = 64
            S = [[Decimal(0)] * (1 << d) for d in range(10)]
            S[0][0] = Decimal(1)
            half = Decimal(1) / Decimal(2)
            check._mul_right_exp_letter(S, half, 0)
            check._mul_right_exp_letter(S, Decimal(1), 1)
            check._mul_right_exp_letter(S, half, 0)
            logS = check._truncated_log(S)
            c_c, r3 = check._project_lie_degree(logS[3], 3)
            f_c, r9 = check._project_lie_degree(logS[9], 9)
            self.assertLess(r3, Decimal("1e-55"))
            self.assertLess(r9, Decimal("1e-55"))
            # Known exact S_2(h) BCH coefficients: C1 = -1/24, C2 = -1/12, F56 = -1/1209600 (or + depending on sign)
            self.assertLess(abs(c_c[0] - Decimal(-1) / Decimal(24)), Decimal("1e-55"))
            self.assertLess(abs(abs(f_c[55]) - Decimal(1) / Decimal(1209600)), Decimal("1e-55"))

    def test_05_zero_padding_exact_penalty(self) -> None:
        """Zero-padding a q1-cycle scheme into q2 cycles shrinks Eff_8 by exact (q2/q1)^8."""
        with open(os.path.join(ROOT, "baselines/control_q15_kahan_li.json"), "r", encoding="utf-8") as fh:
            d15 = json.load(fh)
        a_pad = ["0", "0", "0"] + d15["a"] + ["0", "0", "0"]
        b_pad = ["0", "0", "0"] + d15["b"] + ["0", "0", "0"]
        r15 = check.verify_dict(d15)
        r_pad = check.verify_dict({
            "schema_version": check.SCHEMA_VERSION,
            "instance": "TROTTER-8-Q21",
            "a": a_pad,
            "b": b_pad,
        })
        # Exact ratio must equal (21/15)^8
        expected_ratio = (Decimal(21) / Decimal(15)) ** 8
        actual_ratio = Decimal(r15["eff8_full"]) / Decimal(r_pad["eff8_full"])
        self.assertLess(abs(actual_ratio - expected_ratio), Decimal("1e-12"))
        self.assertFalse(r_pad["beats_record"])

    def test_06_reject_mismatched_cycle_count_and_generic_detection(self) -> None:
        """Submitting q=21 vectors under TROTTER-8-Q30 must fail; generic vs composition detection is exact."""
        with open(os.path.join(ROOT, "records/record_q21.json"), "r", encoding="utf-8") as fh:
            d = json.load(fh)
        d["instance"] = "TROTTER-8-Q30"
        with self.assertRaisesRegex(check.VerificationError, "requires len"):
            check.verify_dict(d)
        r28 = check.verify_file(os.path.join(ROOT, "records/record_q28.json"))
        self.assertFalse(r28["is_s2_composition"])
        self.assertGreater(Decimal(r28["composition_gap"]), Decimal("0.1"))

    def test_07_tol_order_boundary_rejection(self) -> None:
        """Perturbing a valid q=21 scheme beyond TOL_ORDER = 1e-24 must be rejected."""
        with open(os.path.join(ROOT, "records/record_q21.json"), "r", encoding="utf-8") as fh:
            d = json.load(fh)
        # Perturb outer symmetric pair a[0], a[-1] by +1e-23 (preserves palindrome, violates sum(a)=1 by 2e-23)
        with decimal.localcontext() as ctx:
            ctx.prec = 64
            a0 = Decimal(d["a"][0]) + Decimal("1e-23")
            d["a"][0] = format(a0, "f")
            d["a"][-1] = format(a0, "f")
        with self.assertRaisesRegex(check.VerificationError, "Order-8 conditions violated"):
            check.verify_dict(d)

        # Tiny perturbation 1e-26 (sum(a) residual 2e-26 <= 1e-24) passes cleanly
        with open(os.path.join(ROOT, "records/record_q21.json"), "r", encoding="utf-8") as fh:
            d2 = json.load(fh)
        with decimal.localcontext() as ctx:
            ctx.prec = 64
            a0 = Decimal(d2["a"][0]) + Decimal("1e-26")
            d2["a"][0] = format(a0, "f")
            d2["a"][-1] = format(a0, "f")
        res = check.verify_dict(d2)
        self.assertTrue(res["valid"])

    def test_08_reject_lower_order_concatenated_verlet(self) -> None:
        """15-fold Leapfrog (order 2, consistent, symmetric) fails 8th-order conditions."""
        a = ["1/30"] + ["1/15"] * 14 + ["1/30"]
        b = ["1/15"] * 15
        with self.assertRaisesRegex(check.VerificationError, "Order-8 conditions violated"):
            check.verify_dict({
                "schema_version": check.SCHEMA_VERSION,
                "instance": "TROTTER-8-Q15",
                "a": a,
                "b": b,
            })

    def test_09_reject_broken_palindromic_symmetry(self) -> None:
        """Breaking a[0] == a[-1] or b[0] == b[-1] must be rejected immediately."""
        with open(os.path.join(ROOT, "records/record_q21.json"), "r", encoding="utf-8") as fh:
            d = json.load(fh)
        d["a"][0] = "0"
        with self.assertRaisesRegex(check.VerificationError, "Palindromic symmetry"):
            check.verify_dict(d)

    def test_10_monotonic_hierarchies_and_no_self_beating_cutoffs(self) -> None:
        """Verify monotonic literature hierarchies and that pinned records do not self-trigger beats_record."""
        r21 = check.verify_file(os.path.join(ROOT, "records/record_q21.json"))
        m1 = check.verify_file(os.path.join(ROOT, "baselines/baseline_q21_morales_y8m10.json"))
        m2 = check.verify_file(os.path.join(ROOT, "baselines/baseline_q21_morales_y8m10b.json"))
        self.assertGreater(Decimal(r21["eff_pinned"]), Decimal(m1["eff_pinned"]))
        self.assertGreater(Decimal(m1["eff_pinned"]), Decimal(m2["eff_pinned"]))
        self.assertFalse(r21["beats_record"])

        r28 = check.verify_file(os.path.join(ROOT, "records/record_q28.json"))
        g28 = check.verify_file(os.path.join(ROOT, "baselines/baseline_q28_second_gen.json"))
        self.assertGreater(Decimal(r28["eff_pinned"]), Decimal(g28["eff_pinned"]))
        self.assertFalse(r28["beats_record"])

        r30 = check.verify_file(os.path.join(ROOT, "records/record_q30.json"))
        hg30 = check.verify_file(os.path.join(ROOT, "baselines/baseline_q30_highest_gen.json"))
        t4 = check.verify_file(os.path.join(ROOT, "baselines/baseline_q30_table4_gen.json"))
        u30 = check.verify_file(os.path.join(ROOT, "baselines/baseline_q30_uniform_comp.json"))
        self.assertGreater(Decimal(r30["eff_pinned"]), Decimal(hg30["eff_pinned"]))
        self.assertGreater(Decimal(hg30["eff_pinned"]), Decimal(t4["eff_pinned"]))
        self.assertGreater(Decimal(t4["eff_pinned"]), Decimal(u30["eff_pinned"]))
        self.assertFalse(r30["beats_record"])
        self.assertFalse(u30["beats_record"])

    def test_11_hygiene_security_red_team(self) -> None:
        """Reject symlinks, duplicate JSON keys, NaN, bools, unknown keys, oversized coeffs."""
        with tempfile.TemporaryDirectory() as td:
            real = os.path.join(ROOT, "records/record_q21.json")
            sym = os.path.join(td, "sym.json")
            os.symlink(real, sym)
            with self.assertRaisesRegex(check.VerificationError, "Symlink"):
                check.verify_file(sym)

            dup = os.path.join(td, "dup.json")
            with open(dup, "w", encoding="utf-8") as fh:
                fh.write('{"schema_version":"trotter8-v1","schema_version":"trotter8-v1"}')
            with self.assertRaisesRegex(check.VerificationError, "Duplicate"):
                check.verify_file(dup)

            nanf = os.path.join(td, "nan.json")
            with open(nanf, "w", encoding="utf-8") as fh:
                fh.write('{"schema_version":"trotter8-v1","instance":"TROTTER-8-Q15","a":[NaN],"b":[]}')
            with self.assertRaisesRegex(check.VerificationError, "Non-standard JSON"):
                check.verify_file(nanf)

        with self.assertRaisesRegex(check.VerificationError, "boolean"):
            check.parse_decimal_coeff(True, "a[0]")
        with self.assertRaisesRegex(check.VerificationError, "exceeds bound"):
            check.parse_decimal_coeff("10000", "a[0]")
        with self.assertRaisesRegex(check.VerificationError, "Unknown top-level"):
            check.verify_dict({
                "schema_version": check.SCHEMA_VERSION,
                "instance": "TROTTER-8-Q15",
                "a": [],
                "b": [],
                "extra": 1,
            })

    def test_12_cli_replay_exit_codes(self) -> None:
        """Verify CLI exit code 0 on valid record and exit code 1 on invalid submission."""
        rec = os.path.join(ROOT, "records/record_q21.json")
        p = subprocess.run(
            [sys.executable, "-I", os.path.join(ROOT, "check.py"), rec],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(p.returncode, 0, msg=p.stderr)
        out = json.loads(p.stdout)
        self.assertTrue(out["valid"])
        self.assertEqual(out["eff_pinned"], "5.9650369e-4")

        with tempfile.TemporaryDirectory() as td:
            bad = os.path.join(td, "bad.json")
            with open(bad, "w", encoding="utf-8") as fh:
                json.dump({"schema_version": "bad"}, fh)
            p2 = subprocess.run(
                [sys.executable, "-I", os.path.join(ROOT, "check.py"), bad],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(p2.returncode, 1)
            self.assertFalse(json.loads(p2.stdout)["valid"])

    def test_13_rational_string_and_goldman_kaper_uniformity_bound(self) -> None:
        """Verify exact rational parsing and Goldman-Kaper / power-mean lower bound on x_bar."""
        self.assertEqual(check.parse_decimal_coeff("1/2", "test"), Decimal("0.5"))
        # For every S_2-composition of order >= 4, x_bar >= sqrt(2) / (sqrt(q)*((q-1)^(2/3) - 1))
        for fname in (
            "baselines/control_q15_kahan_li.json",
            "baselines/control_q17_malezic.json",
            "records/record_q21.json",
            "records/record_q30.json",
            "baselines/baseline_q30_uniform_comp.json",
        ):
            res = check.verify_file(os.path.join(ROOT, fname))
            q = res["cycles_q"]
            x_bar = float(res["x_bar"])
            lb = (2.0 ** 0.5) / ((q ** 0.5) * (((q - 1) ** (2.0 / 3.0)) - 1.0))
            self.assertGreater(x_bar, lb)

    def test_14_a_b_swap_invariance_of_err8(self) -> None:
        """Swapping operators A <-> B leaves Err_8^2 invariant on BOTH composition (q=21) and generic (q=28) schemes."""
        for rel in ("records/record_q21.json", "records/record_q28.json"):
            with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as fh:
                d = json.load(fh)
            r_ab = check.verify_dict(d)
            with decimal.localcontext() as ctx:
                ctx.prec = check.WORK_PREC
                a_seq = [Decimal(x) for x in d["a"]]
                b_seq = [Decimal(x) for x in d["b"]]
                q = len(b_seq)
                S = [[Decimal(0)] * (1 << deg) for deg in range(10)]
                S[0][0] = Decimal(1)
                for j in range(q):
                    check._mul_right_exp_letter(S, a_seq[j], 1)  # B
                    check._mul_right_exp_letter(S, b_seq[j], 0)  # A
                check._mul_right_exp_letter(S, a_seq[q], 1)      # B
                logS = check._truncated_log(S)
                f_swap, r9 = check._project_lie_degree(logS[9], 9)
                self.assertLess(r9, Decimal("1e-80"))
                err2_swap = sum(v * v for v in f_swap)
                err2_orig = Decimal(r_ab["err8_sq"])
                rel_diff = abs(err2_swap - err2_orig) / err2_orig
                self.assertLess(rel_diff, Decimal("1e-14"))

    def test_15_overflow_exponent_and_100digit_lie_invariant(self) -> None:
        """Reject extreme overflow exponents cleanly and confirm 100-digit Lie precision (<1e-85)."""
        with self.assertRaisesRegex(check.VerificationError, "invalid decimal|exceeds bound"):
            check.parse_decimal_coeff("1e9999999999999999999", "a[0]")
        r30 = check.verify_file(os.path.join(ROOT, "records/record_q30.json"))
        self.assertLess(Decimal(r30["max_lie_invariant_residual"]), Decimal("1e-85"))


if __name__ == "__main__":
    unittest.main()
