#!/usr/bin/env python3
"""Zero-dependency, 100-digit Decimal free-associative BCH verifier for
8th-Order Symmetric Trotter-Suzuki Product Formulas for Quantum Simulation.

Problem family: maximize the theoretical efficiency Eff_8 = 1 / (q^8 * Err_8)
of q-cycle symmetric 8th-order Trotter-Suzuki product formulas
  S_8(h) = exp(a_0 h A) exp(b_0 h B) ... exp(b_{q-1} h B) exp(a_q h A)
subject to all 28 nonlinear order-8 BCH conditions (O_1 = O_3 = O_5 = O_7 = 0),
following Malezic & Ostmeyer (arXiv:2611.27896, Nov 2026) and the Arnal-Casas-
Chiralt (2021) right-nested commutator basis F_1..F_56.

Uses Python 3 standard library only (zero NumPy/SciPy/SymPy dependency).
"""

from __future__ import annotations

import decimal
import hashlib
import json
import os
import re
import stat
import sys
from decimal import Decimal
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence, Tuple

SCHEMA_VERSION = "trotter8-v1"
MAX_FILE_BYTES = 262_144
MAX_TOKEN_LEN = 160
MAX_COEFF_ABS = Decimal("1000")
WORK_PREC = 100
TOL_ORDER = Decimal("1e-24")
TOL_LIE_INVARIANT = Decimal("1e-45")
PINNED_SIG_FIGS = 8

_NUM_RE = re.compile(
    r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$"
)
_RAT_RE = re.compile(r"^([+-]?[0-9]+)/([0-9]+)$")

ALLOWED_TOP_KEYS = frozenset(
    {"schema_version", "instance", "a", "b", "name", "notes"}
)

# Pinned instances from Malezic & Ostmeyer (arXiv:2611.27896, Nov 2026).
# For maximization, a submission strictly beats the pinned record iff
# eff_pinned > record_cutoff (with eff_pinned conservatively floored to 8 sig figs).
INSTANCES: Dict[str, Dict[str, Any]] = {
    "TROTTER-8-Q15": {
        "q": 15,
        "is_open": False,
        "record_cutoff": Decimal("1.0726426e-5"),
        "description": "Control (minimal 8th-order q=15; Kahan-Li s15odr8 / Morales et al. 2025)",
    },
    "TROTTER-8-Q17": {
        "q": 17,
        "is_open": False,
        "record_cutoff": Decimal("1.2299721e-4"),
        "description": "Control (q=17, 1D composition submanifold; Malezic-Ostmeyer 2026)",
    },
    "TROTTER-8-Q21": {
        "q": 21,
        "is_open": True,
        "record_cutoff": Decimal("5.9650370e-4"),
        "description": "Open instance (q=21, 3D composition manifold; Malezic-Ostmeyer 2026 Table 3)",
    },
    "TROTTER-8-Q28": {
        "q": 28,
        "is_open": True,
        "record_cutoff": Decimal("3.9403568e-4"),
        "description": "Open instance (q=28, 1D generic + 6D composition; Malezic-Ostmeyer 2026)",
    },
    "TROTTER-8-Q30": {
        "q": 30,
        "is_open": True,
        "record_cutoff": Decimal("1.7123088e-3"),
        "description": "Open instance (q=30, max 8th-order cycles, 3D generic + 7D composition)",
    },
}

# Exact Arnal-Casas-Chiralt (2021) / Malezic-Ostmeyer (2026) symmetric
# right-nested commutator basis for degrees 3, 5, 7, 9 (C1..C2, D1..D6, E1..E18, F1..F56).
RIGHT_NESTED_BASIS: Dict[str, Tuple[int, str]] = {
    "C1": (+1, "AAB"), "C2": (+1, "BBA"),
    "D1": (+1, "AAAAB"), "D2": (+1, "ABAAB"), "D3": (+1, "BAAAB"),
    "D4": (+1, "ABBBA"), "D5": (+1, "BABBA"), "D6": (+1, "BBBBA"),
    "E1": (+1, "AAAAAAB"), "E2": (+1, "AABAAAB"), "E3": (+1, "ABAAAAB"),
    "E4": (+1, "BAAAAAB"), "E5": (-1, "AABABBA"), "E6": (+1, "ABABAAB"),
    "E7": (+1, "ABBAAAB"), "E8": (+1, "BABAAAB"), "E9": (+1, "BAABAAB"),
    "E10": (+1, "ABBABBA"), "E11": (+1, "ABABBBA"), "E12": (+1, "BAABBBA"),
    "E13": (+1, "BABABBA"), "E14": (-1, "BBABAAB"), "E15": (+1, "ABBBBBA"),
    "E16": (+1, "BABBBBA"), "E17": (+1, "BBABBBA"), "E18": (+1, "BBBBBBA"),
    "F1": (+1, "AAAAAAAAB"), "F2": (+1, "AAABAAAAB"), "F3": (+1, "AABAAAAAB"),
    "F4": (+1, "ABAAAAAAB"), "F5": (+1, "BAAAAAAAB"), "F6": (+1, "AAABBAAAB"),
    "F7": (+1, "AABABAAAB"), "F8": (+1, "AABAABAAB"), "F9": (+1, "ABAABAAAB"),
    "F10": (+1, "ABABAAAAB"), "F11": (+1, "ABBAAAAAB"), "F12": (+1, "BAAABAAAB"),
    "F13": (+1, "BAABAAAAB"), "F14": (+1, "BABAAAAAB"), "F15": (-1, "AABAABBBA"),
    "F16": (-1, "AABABABBA"), "F17": (+1, "AABBABAAB"), "F18": (-1, "ABAABABBA"),
    "F19": (+1, "ABABABAAB"), "F20": (+1, "ABABBAAAB"), "F21": (+1, "ABBABAAAB"),
    "F22": (+1, "ABBAABAAB"), "F23": (-1, "BAAABABBA"), "F24": (+1, "BAABABAAB"),
    "F25": (+1, "BAABBAAAB"), "F26": (+1, "BABABAAAB"), "F27": (+1, "BABAABAAB"),
    "F28": (+1, "BBABAAAAB"), "F29": (+1, "AABABBBBA"), "F30": (+1, "ABABBABBA"),
    "F31": (+1, "ABABABBBA"), "F32": (+1, "ABBAABBBA"), "F33": (+1, "ABBABABBA"),
    "F34": (-1, "ABBBABAAB"), "F35": (+1, "BAABBABBA"), "F36": (+1, "BAABABBBA"),
    "F37": (+1, "BABAABBBA"), "F38": (+1, "BABABABBA"), "F39": (-1, "BABBABAAB"),
    "F40": (+1, "BBAABABBA"), "F41": (-1, "BBABABAAB"), "F42": (-1, "BBABBAAAB"),
    "F43": (+1, "ABABBBBBA"), "F44": (+1, "ABBABBBBA"), "F45": (+1, "ABBBABBBA"),
    "F46": (+1, "BAABBBBBA"), "F47": (+1, "BABABBBBA"), "F48": (+1, "BABBABBBA"),
    "F49": (+1, "BBABBABBA"), "F50": (+1, "BBABABBBA"), "F51": (+1, "BBBAABBBA"),
    "F52": (+1, "ABBBBBBBA"), "F53": (+1, "BABBBBBBA"), "F54": (+1, "BBABBBBBA"),
    "F55": (+1, "BBBABBBBA"), "F56": (+1, "BBBBBBBBA"),
}


class VerificationError(ValueError):
    """Raised when a submission fails schema, hygiene, or order-condition checks."""


# ---------------------------------------------------------------------------
# Strict I/O and exact Decimal parsing
# ---------------------------------------------------------------------------

def _reject_constant(val: str) -> Any:
    raise VerificationError(f"Non-standard JSON constant rejected: {val!r}")


def _no_duplicate_keys(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise VerificationError(f"Duplicate JSON key rejected: {k!r}")
        out[k] = v
    return out


def load_submission_json(path: str) -> Tuple[Dict[str, Any], str]:
    """Load a regular UTF-8 JSON file with strict hygiene guards."""
    try:
        st = os.lstat(path)
    except OSError as exc:
        raise VerificationError(f"Cannot stat submission file: {exc}") from exc
    if stat.S_ISLNK(st.st_mode):
        raise VerificationError("Symlink submissions are rejected")
    if not stat.S_ISREG(st.st_mode):
        raise VerificationError("Submission path must be a regular file")
    if st.st_size > MAX_FILE_BYTES:
        raise VerificationError(
            f"Submission file too large ({st.st_size} > {MAX_FILE_BYTES} bytes)"
        )
    with open(path, "rb") as fh:
        raw = fh.read(MAX_FILE_BYTES + 1)
    if len(raw) > MAX_FILE_BYTES:
        raise VerificationError("Submission file exceeded maximum byte limit")
    sha256 = hashlib.sha256(raw).hexdigest()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise VerificationError(f"Submission is not valid UTF-8: {exc}") from exc
    try:
        data = json.loads(
            text,
            parse_constant=_reject_constant,
            parse_float=str,
            object_pairs_hook=_no_duplicate_keys,
        )
    except json.JSONDecodeError as exc:
        raise VerificationError(f"Invalid JSON: {exc}") from exc
    if not isinstance(data, dict):
        raise VerificationError("Top-level JSON value must be an object")
    return data, sha256


def parse_decimal_coeff(val: Any, label: str) -> Decimal:
    """Parse a finite real coefficient into 64-digit Decimal (int, decimal str, or 'p/q')."""
    if isinstance(val, bool):
        raise VerificationError(f"{label}: boolean is not a valid coefficient")
    if isinstance(val, int):
        d = Decimal(val)
    elif isinstance(val, str):
        if len(val) > MAX_TOKEN_LEN or val != val.strip():
            raise VerificationError(f"{label}: invalid or oversized string token {val!r}")
        m_rat = _RAT_RE.match(val)
        if m_rat:
            num, den = int(m_rat.group(1)), int(m_rat.group(2))
            if den <= 0:
                raise VerificationError(f"{label}: denominator must be positive")
            with decimal.localcontext() as ctx:
                ctx.prec = WORK_PREC
                d = Decimal(num) / Decimal(den)
        elif _NUM_RE.match(val):
            try:
                with decimal.localcontext() as ctx:
                    ctx.prec = WORK_PREC
                    d = +Decimal(val)
            except (decimal.InvalidOperation, decimal.Overflow) as exc:
                raise VerificationError(f"{label}: invalid decimal {val!r}") from exc
        else:
            raise VerificationError(f"{label}: malformed numeric string {val!r}")
    else:
        raise VerificationError(
            f"{label}: expected integer or numeric string, got {type(val).__name__}"
        )
    if not d.is_finite():
        raise VerificationError(f"{label}: non-finite coefficient rejected")
    if abs(d) > MAX_COEFF_ABS:
        raise VerificationError(
            f"{label}: |coeff| = {abs(d)} exceeds bound {MAX_COEFF_ABS}"
        )
    return d


# ---------------------------------------------------------------------------
# Precomputed exact Fraction projectors onto Arnal-Casas-Chiralt Lie basis
# ---------------------------------------------------------------------------

def _expand_right_nested(sign: int, word: str) -> Dict[int, int]:
    """Expand sign * [w_0, [w_1, ..., [w_{d-2}, w_{d-1}]...]] in Z<A, B>_d."""
    poly: Dict[int, int] = {0 if word[-1] == "A" else 1: sign}
    cur_len = 1
    for ch in reversed(word[:-1]):
        bit = 0 if ch == "A" else 1
        nxt: Dict[int, int] = {}
        for code, coeff in poly.items():
            c_left = (bit << cur_len) | code
            c_right = (code << 1) | bit
            nxt[c_left] = nxt.get(c_left, 0) + coeff
            nxt[c_right] = nxt.get(c_right, 0) - coeff
        poly = {k: v for k, v in nxt.items() if v != 0}
        cur_len += 1
    return poly


def _build_basis_projector(
    deg: int, prefix: str, count: int
) -> Tuple[List[str], List[Dict[int, int]], List[Tuple[List[int], List[int], List[List[Fraction]]]]]:
    """Compute exact Fraction left-inverses per homogeneous (n_A, n_B) block."""
    names = [f"{prefix}{k}" for k in range(1, count + 1)]
    cols = [_expand_right_nested(*RIGHT_NESTED_BASIS[nm]) for nm in names]
    blocks: Dict[int, List[int]] = {}
    for idx, nm in enumerate(names):
        nA = RIGHT_NESTED_BASIS[nm][1].count("A")
        blocks.setdefault(nA, []).append(idx)

    projectors: List[Tuple[List[int], List[int], List[List[Fraction]]]] = []
    for _nA, b_idxs in sorted(blocks.items()):
        words = sorted({w for i in b_idxs for w in cols[i]})
        k = len(b_idxs)
        M = [[Fraction(cols[b_idxs[j]].get(w, 0), 1) for j in range(k)] for w in words]
        piv_rows: List[int] = []
        aug: List[List[Fraction]] = []
        piv_cols: List[int] = []
        for r_idx, row in enumerate(M):
            v = list(row)
            for rr, pc in zip(aug, piv_cols):
                if v[pc] != 0:
                    f = v[pc]
                    for j in range(k):
                        v[j] -= f * rr[j]
            pc_new = next((j for j in range(k) if v[j] != 0), None)
            if pc_new is not None:
                inv_p = Fraction(1, 1) / v[pc_new]
                v = [x * inv_p for x in v]
                aug.append(v)
                piv_cols.append(pc_new)
                piv_rows.append(r_idx)
                if len(piv_rows) == k:
                    break
        if len(piv_rows) != k:
            raise RuntimeError(f"Basis rank failure at degree {deg}")

        # Exact Gauss-Jordan inversion of k x k submatrix M[piv_rows]
        A_sub = [
            list(M[r]) + [Fraction(1 if i == j else 0, 1) for j in range(k)]
            for i, r in enumerate(piv_rows)
        ]
        for col in range(k):
            piv = next(r for r in range(col, k) if A_sub[r][col] != 0)
            A_sub[col], A_sub[piv] = A_sub[piv], A_sub[col]
            inv_p = Fraction(1, 1) / A_sub[col][col]
            A_sub[col] = [x * inv_p for x in A_sub[col]]
            for r in range(k):
                if r != col and A_sub[r][col] != 0:
                    f = A_sub[r][col]
                    for j in range(2 * k):
                        A_sub[r][j] -= f * A_sub[col][j]
        inv_mat = [row[k:] for row in A_sub]
        piv_words = [words[r] for r in piv_rows]
        projectors.append((b_idxs, piv_words, inv_mat))
    return names, cols, projectors


_PROJECTORS_CACHE: Optional[
    Dict[int, Tuple[List[str], List[Dict[int, int]], List[Tuple[List[int], List[int], List[List[Fraction]]]]]]
] = None


def _get_projectors() -> Dict[
    int, Tuple[List[str], List[Dict[int, int]], List[Tuple[List[int], List[int], List[List[Fraction]]]]]
]:
    global _PROJECTORS_CACHE
    if _PROJECTORS_CACHE is None:
        _PROJECTORS_CACHE = {
            3: _build_basis_projector(3, "C", 2),
            5: _build_basis_projector(5, "D", 6),
            7: _build_basis_projector(7, "E", 18),
            9: _build_basis_projector(9, "F", 56),
        }
    return _PROJECTORS_CACHE


# ---------------------------------------------------------------------------
# Free-associative BCH evaluation in 64-digit Decimal
# ---------------------------------------------------------------------------

def _mul_right_exp_letter(S: List[List[Decimal]], c: Decimal, letter_bit: int) -> None:
    """In-place right-multiply truncated series S in R<A,B>_{<=9} by exp(c * L)."""
    if c == 0:
        return
    cp = [Decimal(1)]
    for m in range(1, 10):
        cp.append(cp[-1] * c / Decimal(m))
    for d in range(9, 0, -1):
        Sd = S[d]
        for m in range(1, d + 1):
            coef = cp[m]
            Sprev = S[d - m]
            suf = ((1 << m) - 1) if letter_bit else 0
            for code, val in enumerate(Sprev):
                if val:
                    Sd[(code << m) | suf] += val * coef


def _truncated_log(S: List[List[Decimal]]) -> List[List[Decimal]]:
    """Compute exact truncated logarithm log(S) = sum_{m=1}^9 (-1)^{m-1}/m (S-1)^m."""
    X = [[Decimal(0)]] + [list(S[d]) for d in range(1, 10)]
    logS = [[Decimal(0)] * (1 << d) for d in range(10)]
    P = [list(row) for row in X]
    for d in range(1, 10):
        for i in range(1 << d):
            logS[d][i] = P[d][i]
    for m in range(2, 10):
        P_new = [[Decimal(0)] * (1 << d) for d in range(10)]
        for d1 in range(m - 1, 9):
            nz1 = [(c1, v1) for c1, v1 in enumerate(P[d1]) if v1]
            if not nz1:
                continue
            for d2 in range(1, 10 - d1):
                nz2 = [(c2, v2) for c2, v2 in enumerate(X[d2]) if v2]
                if not nz2:
                    continue
                out = P_new[d1 + d2]
                for c1, v1 in nz1:
                    base = c1 << d2
                    for c2, v2 in nz2:
                        out[base | c2] += v1 * v2
        P = P_new
        factor = (Decimal(1) if (m % 2 == 1) else Decimal(-1)) / Decimal(m)
        for d in range(m, 10):
            Pd = P[d]
            Ld = logS[d]
            for i in range(1 << d):
                if Pd[i]:
                    Ld[i] += Pd[i] * factor
    return logS


def _project_lie_degree(vec_d: Sequence[Decimal], deg: int) -> Tuple[List[Decimal], Decimal]:
    """Extract basis coefficients in the Arnal-Casas-Chiralt basis and verify Lie invariance."""
    names, cols, projectors = _get_projectors()[deg]
    res = [Decimal(0)] * len(names)
    for b_idxs, piv_words, inv_mat in projectors:
        rhs = [vec_d[w] for w in piv_words]
        for row_i, bi in enumerate(b_idxs):
            acc = Decimal(0)
            for col_j, frac in enumerate(inv_mat[row_i]):
                if frac != 0:
                    acc += (Decimal(frac.numerator) / Decimal(frac.denominator)) * rhs[col_j]
            res[bi] = acc
    recon = [Decimal(0)] * (1 << deg)
    for bi, val in enumerate(res):
        if val:
            for w, c in cols[bi].items():
                recon[w] += val * Decimal(c)
    max_lie_err = max(abs(vec_d[w] - recon[w]) for w in range(1 << deg))
    return res, max_lie_err


def compute_ramp_and_uniformity(
    a_seq: Sequence[Decimal], b_seq: Sequence[Decimal]
) -> Tuple[List[Decimal], List[Decimal], Decimal, Decimal]:
    """Convert Omelyan (a, b) to ramp parameters (c, d) and distance x_bar (Eq. 12)."""
    q = len(b_seq)
    c = [Decimal(0)] * q
    d = [Decimal(0)] * q
    c[0] = a_seq[0]
    d[0] = b_seq[0] - c[0]
    for i in range(1, q):
        c[i] = a_seq[i] - d[i - 1]
        d[i] = b_seq[i] - c[i]
    center = Decimal(1) / Decimal(2 * q)
    sq_sum = sum((cj - center) ** 2 for cj in c) + sum((dj - center) ** 2 for dj in d)
    x_bar = sq_sum.sqrt()
    comp_gap = max(abs(c[j] - d[j]) for j in range(q))
    return c, d, x_bar, comp_gap


def _floor_sig_figs(val: Decimal, sig: int) -> Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = sig
        ctx.rounding = decimal.ROUND_FLOOR
        return +val


def _ceil_sig_figs(val: Decimal, sig: int) -> Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = sig
        ctx.rounding = decimal.ROUND_CEILING
        return +val


def _fmt_sci(val: Decimal, sig: int) -> str:
    return f"{val:.{sig - 1}e}"


def verify_dict(data: Dict[str, Any]) -> Dict[str, Any]:
    """Validate and score a symmetric 8th-order Trotter-Suzuki submission."""
    extra_keys = set(data.keys()) - ALLOWED_TOP_KEYS
    if extra_keys:
        raise VerificationError(f"Unknown top-level keys rejected: {sorted(extra_keys)}")
    if data.get("schema_version") != SCHEMA_VERSION:
        raise VerificationError(
            f"schema_version must be {SCHEMA_VERSION!r}, got {data.get('schema_version')!r}"
        )
    instance = data.get("instance")
    if not isinstance(instance, str) or instance not in INSTANCES:
        raise VerificationError(
            f"Unknown instance {instance!r}; expected one of {sorted(INSTANCES)}"
        )
    spec = INSTANCES[instance]
    q: int = spec["q"]

    raw_a = data.get("a")
    raw_b = data.get("b")
    if not isinstance(raw_a, list) or not isinstance(raw_b, list):
        raise VerificationError("'a' and 'b' must both be JSON arrays")
    if len(raw_a) != q + 1 or len(raw_b) != q:
        raise VerificationError(
            f"Instance {instance} (q={q}) requires len(a)={q + 1}, len(b)={q}; "
            f"got len(a)={len(raw_a)}, len(b)={len(raw_b)}"
        )

    with decimal.localcontext() as ctx:
        ctx.prec = WORK_PREC
        a_seq = [parse_decimal_coeff(v, f"a[{i}]") for i, v in enumerate(raw_a)]
        b_seq = [parse_decimal_coeff(v, f"b[{i}]") for i, v in enumerate(raw_b)]

        # 1. Exact palindromic time-reversibility
        for j in range((q + 1) // 2):
            if a_seq[j] != a_seq[q - j]:
                raise VerificationError(
                    f"Palindromic symmetry violated: a[{j}] != a[{q - j}]"
                )
        for j in range(q // 2):
            if b_seq[j] != b_seq[q - 1 - j]:
                raise VerificationError(
                    f"Palindromic symmetry violated: b[{j}] != b[{q - 1 - j}]"
                )

        # 2. Compute exact truncated exponential product S_8(h) and log(S_8(h))
        S = [[Decimal(0)] * (1 << d) for d in range(10)]
        S[0][0] = Decimal(1)
        for j in range(q):
            _mul_right_exp_letter(S, a_seq[j], 0)
            _mul_right_exp_letter(S, b_seq[j], 1)
        _mul_right_exp_letter(S, a_seq[q], 0)
        logS = _truncated_log(S)

        # Verify even-degree time-reversibility invariant (O_2 = O_4 = O_6 = O_8 == 0)
        max_even_err = Decimal(0)
        for deg in (2, 4, 6, 8):
            m_deg = max(abs(v) for v in logS[deg])
            if m_deg > max_even_err:
                max_even_err = m_deg
        if max_even_err > TOL_LIE_INVARIANT:
            raise VerificationError(
                f"Internal even-degree symmetry invariant failed: {max_even_err:.3e}"
            )

        # 3. Evaluate all 28 order-8 constraints (O_1: 2, O_3: 2, O_5: 6, O_7: 18)
        o1_a = logS[1][0] - Decimal(1)
        o1_b = logS[1][1] - Decimal(1)
        c_coeffs, lie_r3 = _project_lie_degree(logS[3], 3)
        d_coeffs, lie_r5 = _project_lie_degree(logS[5], 5)
        e_coeffs, lie_r7 = _project_lie_degree(logS[7], 7)
        f_coeffs, lie_r9 = _project_lie_degree(logS[9], 9)

        max_lie_res = max(lie_r3, lie_r5, lie_r7, lie_r9)
        if max_lie_res > TOL_LIE_INVARIANT:
            raise VerificationError(
                f"Internal Lie-algebra reconstruction invariant failed: {max_lie_res:.3e}"
            )

        order_residuals = [abs(o1_a), abs(o1_b)] + [
            abs(v) for v in (c_coeffs + d_coeffs + e_coeffs)
        ]
        assert len(order_residuals) == 28
        max_order_res = max(order_residuals)
        if max_order_res > TOL_ORDER:
            raise VerificationError(
                f"Order-8 conditions violated: max residual {max_order_res:.3e} > TOL_ORDER ({TOL_ORDER:.1e})"
            )

        # 4. Evaluate exact ramp uniformity x_bar (Eq. 12) as diagnostic
        _c_ramp, _d_ramp, x_bar, comp_gap = compute_ramp_and_uniformity(a_seq, b_seq)

        # 5. Compute exact leading 9th-order error Err_8 and efficiency Eff_8 (Eqs. 8, 19)
        err8_sq = sum(v * v for v in f_coeffs)
        if err8_sq <= 0:
            raise VerificationError(
                "Degenerate Err_8 == 0 detected (impossible for order-8 with q <= 30)"
            )
        err8 = err8_sq.sqrt()
        q_pow8 = Decimal(q) ** 8
        eff8 = Decimal(1) / (q_pow8 * err8)
        eff_pinned = _floor_sig_figs(eff8, PINNED_SIG_FIGS)

        # Also report 1-norm of (a, b) for diagnostic transparency
        l1_a = sum(abs(v) for v in a_seq)
        l1_b = sum(abs(v) for v in b_seq)
        cutoff: Decimal = spec["record_cutoff"]
        beats_record = eff_pinned > cutoff

        return {
            "valid": True,
            "schema_version": SCHEMA_VERSION,
            "instance": instance,
            "is_open_instance": spec["is_open"],
            "cycles_q": q,
            "order_conditions_checked": 28,
            "max_order_residual": _fmt_sci(max_order_res, 6),
            "max_lie_invariant_residual": _fmt_sci(max_lie_res, 6),
            "err8_sq": _fmt_sci(err8_sq, 16),
            "err8": _fmt_sci(err8, 16),
            "eff8_full": _fmt_sci(eff8, 16),
            "eff_pinned": _fmt_sci(eff_pinned, PINNED_SIG_FIGS),
            "x_bar": f"{x_bar:.12f}",
            "is_s2_composition": comp_gap < Decimal("1e-20"),
            "composition_gap": _fmt_sci(comp_gap, 6),
            "l1_norm_a": f"{l1_a:.8f}",
            "l1_norm_b": f"{l1_b:.8f}",
            "record_cutoff": _fmt_sci(cutoff, PINNED_SIG_FIGS),
            "beats_record": beats_record,
        }


def verify_file(path: str) -> Dict[str, Any]:
    data, sha256 = load_submission_json(path)
    result = verify_dict(data)
    result["sha256"] = sha256
    return result


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 1 or args[0] in ("-h", "--help"):
        print("Usage: python3 -I check.py <submission.json>", file=sys.stderr)
        return 2
    try:
        res = verify_file(args[0])
    except VerificationError as exc:
        print(json.dumps({"valid": False, "error": str(exc)}, indent=2, sort_keys=True))
        return 1
    print(json.dumps(res, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
