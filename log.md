# Primary-Source Literature Audit, Cross-Verification, and Red-Team Log (`pc-trotter8`)

Date: 2026-12-16

## 1. Duplicate Audit against `OpenRSI-Foundation/physics-commons`

Searched `problems/index.json` (2,000 entries) and GitHub issues of `OpenRSI-Foundation/physics-commons` on 2026-12-16 for `trotter`, `suzuki`, `yoshida`, `omelyan`, `product formula`, `splitting`, `bch`, `commutator basis`, `malezic`, `ostmeyer`, `kahan`, `sofroniou`.
- Matches for Trotter–Suzuki / symmetric splitting / product-formula optimization: **0**.

## 2. Primary-Source Literature Audit (Read Directly)

1. **Maležič, M., & Ostmeyer, J. (2026-11-20).** *Optimised 8th-Order Trotter–Suzuki Schemes for Quantum Simulation.* `arXiv:2611.27896` (read full v1 HTML text and companion GitHub repository `MarkoMalezic/efficient-trotterizations`, including `pybch/basis_defs.py`, `pybch/prefactors.py`, `transform_schemes.py`, and `Recommended_schemes/order_n8/cycles_q{15,17,19,21,23,25,27,28,29,30}/schemes_q*.out`).
   - Defines symmetric $q$-cycle product formulas (Eq. 2), the 56-element Arnal–Casas–Chiralt right-nested basis $F_1, \dots, F_{56}$ of $\mathcal{L}_9(A, B)$ (Eqs. 4–5), $\mathrm{Err}_8 = (\sum_{k=1}^{56} |\epsilon_k|^2)^{1/2}$ (Eq. 8), $\mathrm{Eff}_8 = 1 / (q^8 \mathrm{Err}_8)$ (Eq. 19), and ramp uniformity distance $\bar{x}$ (Eq. 12).
   - Table 1 & Table 2 establish the exact order-condition counts ($T_S = 28$ generic, $T_{SS} = 8$ composition for $n = 8$; $T_{SS} = 16 \implies q \ge 31$ for $n = 10$) and manifold dimensions across $q = 15, \dots, 30$.
   - Explicitly states the optimization remains open at higher cycles:
     - Section III.1: *"Since both manifolds grow in dimension with $q$, our search is likely incomplete at large $q$, and even more efficient schemes may exist there."*
     - Figure 2 caption: *"Note that at higher cycles, the number of minima is almost certainly just a lower bound"*
     - Section III.3: *"Our minimiser also does not reach the compositions that still exist there [in the generic region], and a search restricted to Yoshida-type schemes could reveal more efficient and uniform schemes."*
2. **Morales, M. E. S., Costa, P. C. S., Pantaleoni, G., Burgarth, D. K., Sanders, Y. R., & Berry, D. W. (2025).** *Selection and Improvement of Product Formulae for Best Performance of Quantum Simulation.* Quantum Information and Computation, 25(1), 1–35 (`arXiv:2210.15817`, read directly).
   - Table 1 & Table 2 provide 32-digit coefficients for 8th-order compositions (`s15odr8`, `m=8`, `Y8m10`, `Y8m10b`) and 10th-order compositions (`m=15,16,17,18`), noting that the nonlinear equation landscape at high order has vast numbers of distinct branches.
3. **Sofroniou, M., & Spaletta, G. (2005).** *Derivation of symmetric composition constants for symmetric integrators.* Optimization Methods and Software, 20(4–5), 597–613 (read directly).
   - Constructed 8th-order ($q = 15, 17, 19, 21$) and 10th-order ($q = 31, 33, 35$) compositions, noting the challenging non-convex optimization structure.
4. **Arnal, A., Casas, F., & Chiralt, C. (2021).** *A Note on the Baker–Campbell–Hausdorff Series in Terms of Right-Nested Commutators.* Mediterr. J. Math. 18(2), 53 (basis conventions verified directly against `pybch/basis_defs.py`).
5. **Kahan, W. H., & Li, R.-C. (1997)** (*Math. Comp.* 66, 1089–1099); **Yoshida, H. (1990)** (*Phys. Lett. A* 150, 262–268); **Goldman, D., & Kaper, T. J. (1996)** (*SIAM J. Numer. Anal.* 33, 349–367); **Ostmeyer, J. (2026)** (`arXiv:2609.19184`, read directly).

## 3. Independent 30-Digit Cross-Validation Results

Our pure-stdlib 64-digit free-associative BCH engine (`check.py`, zero external dependencies) independently verified every published quad-precision scheme from `arXiv:2611.27896` and `arXiv:2210.15817`:
- Single Leapfrog step $S_2(h)$: reproduces Maležič & Ostmeyer Eq. (7) exact prefactor $|\tilde{\epsilon}_{56}| = 1/1209600$ to `< 1e-55`.
- `q = 15` (`control_q15_kahan_li.json`): `Eff_8 = 1.072642501597207e-5` (matches repo's 36-digit value to 16+ digits; `x_bar` diff `1.52e-16`).
- `q = 21` (`baseline_q21_morales_y8m10.json` vs `records/record_q21.json`): Morales `Y8m10` gives `7.3582723e-5` vs Maležič–Ostmeyer Table 3 `5.96503690999898e-4` (31-digit agreement with C++ quad output!), independently confirming the paper's `~8x` (`8.11x`) improvement claim.
- `q = 28` (`records/record_q28.json`): `Eff_8 = 3.94035672261658e-4` (`x_bar` diff `3.24e-16`), confirmed non-composition generic (`composition_gap > 0.1`).
- `q = 30` (`records/record_q30.json`): `Eff_8 = 1.71230875829685e-3` (26-digit agreement with C++ quad output; `x_bar` diff `3.36e-17`).

## 4. Red-Team Audit Decisions

- **Why `TOL_ORDER = 1e-24` (and not `1e-12`):** At $q = 30$, $\mathrm{Err}_8 \approx 8.9 \times 10^{-10}$. A loose `1e-12` tolerance would allow ~0.1% slack-gaming of $\mathrm{Err}_8$. With 64-digit `Decimal` and `TOL_ORDER = 1e-24`, order-condition slack is bounded $10^{15}\times$ below $\mathrm{Err}_8$ while leaving 8–13 orders of magnitude of headroom for quad-precision algebraic roots (`res ~ 1e-35`–`1e-33`).
- **Why no synthetic `x_bar <= 1.0` cutoff instance was added:** Maležič & Ostmeyer (2026) plot unconstrained maximum $\mathrm{Eff}_8$ per $q$ in Figure 3 and explicitly identify the global highest-$\mathrm{Eff}_8$ scheme across their full `All_schemes` archive for each $q = 15, \dots, 30$, whereas they did not optimize $\mathrm{Eff}_8$ under a hard $\bar{x} \le 1.0$ inequality constraint. Keeping the three open instances (`TROTTER-8-Q21`, `TROTTER-8-Q28`, `TROTTER-8-Q30`) strictly aligned with Figure 3 prevents any mismatch against the published archive while still reporting `x_bar` on every verdict.
- **Full-archive verification (`All_schemes/quad/order_n8/`):** Scanned the top 5 MB of Maležič & Ostmeyer's sorted quad-precision archives (`2,813` schemes at $q=21$, `2,425` at $q=28$, `2,334` at $q=30$). Confirmed zero schemes beat `5.9650369e-4` at $q=21$, zero beat `3.9403567e-4` at $q=28$, and at $q=30$ the highest quad-polished generic scheme in `All_schemes` (`idx=25`, `1.0401208e-3`) remains strictly below our pinned $q=30$ composition record `1.7123087e-3`.
- **100-digit working precision (`WORK_PREC = 100`):** Upgraded from 64 to 100 digits (`~29 ms` at $q=30$, Lie invariant residual `4.86e-97`) so that even valid schemes with large coefficients up to `MAX_COEFF_ABS = 1000` maintain $> 60$ digits of Lie-reconstruction headroom above `TOL_LIE_INVARIANT = 1e-45`.
- **Verification suite replay:** `python3 -I -W error -m unittest discover -s tests -v` — 15/15 passed in `~1.0 s`, 0 warnings.
