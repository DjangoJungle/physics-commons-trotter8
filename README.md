# `pc-trotter8`: Maximum Theoretical Efficiency of Eighth-Order Symmetric Trotter–Suzuki Product Formulas for Quantum Simulation

Zero-dependency, 100-digit `Decimal` free-associative Baker–Campbell–Hausdorff (BCH) verification package and primary-source reference records for the open optimization problem of maximizing the theoretical efficiency

$$\mathrm{Eff}_{8}(q) := \frac{1}{q^{8}\,\mathrm{Err}_{8}}, \qquad \mathrm{Err}_{8} := \sqrt{\sum_{k=1}^{56} |\epsilon_{k}|^{2}}$$

over $q$-cycle symmetric 8th-order Trotter–Suzuki product formulas

$$S_{8}(h) = e^{a_{0} h A}\, e^{b_{0} h B}\, e^{a_{1} h A} \cdots e^{b_{q-1} h B}\, e^{a_{q} h A} \qquad (a_{j} = a_{q-j},\; b_{j} = b_{q-1-j})$$

subject to all 28 nonlinear order-8 BCH constraints ($O_{1} = O_{3} = O_{5} = O_{7} = 0$), directly anchored to **Maležič & Ostmeyer (Nov 20, 2026, `arXiv:2611.27896`)** and **Morales, Costa, Pantaleoni, Burgarth, Sanders & Berry (2025, *QIC*, `arXiv:2210.15817`)**.

## Quickstart (Python 3 Standard Library Only)

```bash
# 1. Verify any submission JSON (~25-30 ms, zero third-party dependencies, 100-digit Decimal)
python3 -I check.py records/record_q21.json
python3 -I check.py records/record_q28.json
python3 -I check.py records/record_q30.json

# 2. Run the 15-test red-team verification suite
python3 -I -W error -m unittest discover -s tests -v

# 3. Regenerate comparison.json and comparison.md
python3 -I -W error compare.py
```

## Open Instances & Controls

- **`TROTTER-8-Q21`** ($q = 21$, open): Composition region ($22$ parameters, 3D composition manifold with hundreds of disconnected branches). Current record: Maležič & Ostmeyer (Nov 2026, Table 3) `Eff_pinned = 5.9650369e-4` (`x_bar = 0.689251`), an `8.11x` improvement over Morales et al. (2025) `Y8m10` (`7.3582723e-5`).
- **`TROTTER-8-Q28`** ($q = 28$, open): Generic region ($29$ parameters, $28$ independent order-8 equations; 1D generic manifold + 6D composition submanifold). Current record: Maležič & Ostmeyer (Nov 2026) non-composition generic `Eff_pinned = 3.9403567e-4` (`x_bar = 2.244081`) — currently the only cycle count $q$ where a generic non-composition leads over all known compositions.
- **`TROTTER-8-Q30`** ($q = 30$, open): Maximal 8th-order cycle count before 10th-order starts at $q = 31$ ($31$ parameters, $28$ independent order-8 equations; 3D generic manifold + 7D composition submanifold). Current record: Maležič & Ostmeyer (Nov 2026) composition `Eff_pinned = 1.7123087e-3` (`x_bar = 3.383780`), vs. highest-efficiency generic `6.2038120e-4` and Table 4 generic `3.6854275e-4`.
- **Controls**: `TROTTER-8-Q15` (0D isolated minimal 8th-order; Kahan–Li `s15odr8` / Morales et al. `1.0726425e-5`) and `TROTTER-8-Q17` (1D composition manifold; Maležič–Ostmeyer `1.2299720e-4`).

## Verifier Architecture (`check.py`)

- **Independent 100-digit verifier (`check.py`):** Evaluates $S_8(h)$ and $\log S_8(h)$ directly from first principles in the truncated free associative algebra $\mathbb{R}\langle A, B \rangle_{\le 9}$ ($2^{10}-1 = 1023$ words) in **100-digit `Decimal` arithmetic**:
- Projects degrees 3, 5, 7, 9 onto the exact Arnal–Casas–Chiralt (2021) / Maležič–Ostmeyer (2026) right-nested commutator basis (`C1..C2`, `D1..D6`, `E1..E18`, `F1..F56`) using exact `Fraction`-inverted block matrices (`<= 14 x 14`).
- Independently verifies both the even-degree time-reversibility invariant ($O_2 = O_4 = O_6 = O_8 = 0$ to `< 1e-45`) and the Dynkin–Specht–Wever Lie-polynomial reconstruction invariant (`< 1e-45`).
- Enforces **`TOL_ORDER = 1e-24`** on all 28 order-8 conditions (15 orders of magnitude tighter than $\mathrm{Err}_8 \sim 10^{-9}$, preventing tolerance-gaming, while giving 8–13 orders of margin for quad-precision algebraic solutions).
- Reproduces Maležič & Ostmeyer's C++ quad-precision `Err_8^2` and `Eff_8` values to **26–31 significant digits** in `~20 ms` per submission.

## License

Code is licensed under Apache-2.0 (`LICENSE`); documentation and data under CC BY 4.0.
