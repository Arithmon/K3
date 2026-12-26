# Exact grid brackets for the first polydisk obstruction in sixty charts

*Companion mathematical note for Section 03 of One Surface, Sixty Windows 1.0.0rc3 · updated 26 December 2026*

At the exact rational squared point $w_j = 1 / P'(\mu_j)$ ($\mu = (1, 2, 3, 5, 7, 11)$) on the smooth K3 complete intersection $X = \{\sum \mu_j^k Z_j^2 = 0,\ k=0,1,2\} \subset \mathbb{P}^5$, fix any of the 60 coordinate charts $(S, g)$ and put $x = 1 + d_1$, $y = 1 + d_2$ on the closed relative polydisk $\overline{\Delta}_r = \{|d_1| \le r,\, |d_2| \le r\}$. Each of the three solved normalized radicands ($i \in S$) takes the exact form
$$R_i(x, y) = 1 + b(x^2 - 1) + c(y^2 - 1) = (1 - b - c) + b x^2 + c y^2,$$
with nonzero real rationals $b, c$ and nonzero normalized gauge coefficient $1 - b - c = b_{i,g}$ (verified across all 180 rows). Consequently $(0, 0)$ is never a zero and $\nabla R_i = (2bx, 2cy) \neq (0, 0)$ at every zero: every zero is locally transverse of order 1 and obstructs any holomorphic square root on a neighborhood.

## Relation to Classical 2-D Stability Theory

Setting $d_1 = r z_1$, $d_2 = r z_2$, testing whether the bivariate polynomial $R_i(1 + r z_1, 1 + r z_2)$ is zero-free on the closed unit bidisk $\overline{\mathbb{D}}^2 = \{|z_1| \le 1,\, |z_2| \le 1\}$ is a special case of the classical **2-D digital filter stability problem**:
- **Boundary reduction (Huang 1972; Davis 1976; Goodman 1976)**: Huang's theorem reduces bidisk zero avoidance of a bivariate polynomial to boundary and 1-D tests, with rigorous proofs via the maximum principle for algebraic functions given by Davis (1976) and Goodman (1976).
- **Reduction to real univariate polynomials via resultants / Sturm / real arithmetic (Bose 1977; Bistritz 2004)**: Bose (1977) reduced 2-D stability testing to univariate real polynomial positivity tests via resultants and Sturm chains; Bistritz (2004) and Xu–Yamada–Lin further developed real-arithmetic 2-D stability tests.

Accordingly, this note does **not** claim a novel general decision procedure. Its contribution is the explicit, machine-checked **application to the 60 coordinate charts of this K3 surface**: closing the 6 charts beyond $r = 1/2$ where non-real complex zeros appear (including chart `(1,2,4), g=3` beyond $r = 1$), certifying all 60 charts strictly by two exact rational checkers (Sturm chains and Bernstein subdivision), supplementing those 6 charts with an optional **non-certified** 60-digit floating-point numerical corroboration (`tools/verify_complex_witnesses_mpmath.py`), and packaging reproducible audit receipts.

## Reduction to the Two Faces (Self-Contained Proof for $R_i$)

Suppose $R_i(x_0, y_0) = 0$ in $\overline{\Delta}_r$. Moving $x(s)$ along a straight segment from $x_0$ to a point outside $\overline{D}(1, r)$, the polynomial $w(s) = (b + c - 1 - b x(s)^2)/c$ is non-constant quadratic and vanishes at most twice; choosing a continuous square root $y(s)$ between its zeros and joining continuously through $0$ yields a path on $\{R_i = 0\}$ exiting $\overline{\Delta}_r$. By the Intermediate Value Theorem on $\max(|x(s)-1|, |y(s)-1|)$, the first exit hits at least one of the two faces $\{|x-1|=r,\, |y-1|\le r\}$ or $\{|y-1|=r,\, |x-1|\le r\}$.

Both faces ($b \leftrightarrow c$) are tested: a single face is neither symmetric nor monotone in $r$, whereas the union of both faces is equivalent to zero existence in $\overline{\Delta}_r$ and is therefore monotone in $r$.

## Exact Rational Criterion on One Face

On $|x-1|=r$ set $x = 1 + r e^{i\theta}$, $t = \cos\theta \in [-1, 1]$, $A = (b+c-1)/c$, $B = -b/c$, $w = A + B x^2$, $U = \operatorname{Re} w$, $H = |w|^2$. The smaller squared distance from the two square roots of $w$ to $1$ is
$$d_{\min}^2(w) = 1 + \sqrt{H} - \sqrt{2(\sqrt{H} + U)}.$$
The face avoids zeros strictly iff $d_{\min}^2(w) > r^2$ for all $t \in [-1, 1]$, equivalently $\sqrt{H} + 1 - r^2 > \sqrt{2(\sqrt{H} + U)}$, which reduces without loss of equivalence to:
1. For $0 < r < 1$: $\sqrt{H} + 1 - r^2 > 0$ is automatic.
2. For $r = 1$: $\sqrt{H} > 0$, and $H = 0$ ($w = 0$) is already rejected by $N = 0$ below.
3. For $r > 1$: $L(t) := H(t) - (r^2 - 1)^2 > 0$ (strictly necessary: without $L > 0$, $w = 0$ at $r > 1$ has $N > 0$ and $P > 0$).
4. In all regimes: $N(t) := H(t) + (1 - r^2)^2 - 2 U(t) > 0$ and $P(t) := N(t)^2 - 4 r^4 H(t) > 0$.

All polynomials $L, N, P$ have rational coefficients and degree at most $4$ in $t$. Zero avoidance on $[-1, 1]$ is certified independently by rational Sturm chains (`edge_hits_sturm`) and 5-point interpolation + exact Bernstein subdivision (`edge_clear_bernstein`), verifying both endpoints `last_safe_m` and `first_zero_disk_m = last_safe_m + 1` on every chart.

## Summary of Results (Grid Step `1/65536`)

- **60 consecutive grid brackets `(last_safe_m, first_zero_disk_m)`** — grid brackets only, not closed-form expressions for continuous critical radii.
- **54/54 exact agreement** with the real-part criterion on `exact_grid` charts; **6/6** remaining `lower_bound` charts closed by exact rational Sturm + Bernstein certification (and illustrated by optional **non-certified** 60-digit floating-point numerical corroboration in `tools/verify_complex_witnesses_mpmath.py` — 400-point scan + ternary search, approximate complex zeros with $|R_i| < 10^{-50}$; the `mpmath` script is a numerical sanity check, not a certified proof):
  - `(0,2,3), g=1`: `[38491, 38492]` (`root 3`)
  - `(0,2,4), g=1`: `[34191, 34192]` (`root 4`, non-real complex zero)
  - `(1,2,3), g=4`: `[51354, 51355]` (`root 1`, non-real complex zero)
  - `(1,2,3), g=5`: `[37859, 37860]` (`root 2`, non-real complex zero)
  - `(1,2,4), g=0`: `[38455, 38456]` (`root 4`, non-real complex zero)
  - `(1,2,4), g=3`: **`[68216, 68217]`** (`root 1`, non-real complex zero beyond $r = 1$; capped grid view `m <= 65536` reports **`no zero through r=1`**, never claiming `65537` fails)
- **59/60 strict improvements** over the triangle criterion (only `(3,4,5), g=0` stays at `261` with first failing disk `262`, `b_5 = (-80, 45)`).
- These local single-point relative-coordinate results do not estimate geodesic distances or modify the published Atlas coverage proof.

## References

- T. S. Huang, *"Stability of Two-Dimensional Recursive Filters,"* IEEE Trans. Audio Electroacoust., vol. AU-20, no. 2, pp. 158–163, June 1972 (DOI: `10.1109/TAU.1972.1162364`).
- D. L. Davis, *"A Correct Proof of Huang's Theorem on Stability,"* IEEE Trans. Acoust., Speech, Signal Process., vol. ASSP-24, no. 5, pp. 425–426, Oct. 1976.
- D. Goodman, *"An Alternate Proof of Huang's Stability Theorem,"* IEEE Trans. Acoust., Speech, Signal Process., vol. ASSP-24, no. 5, pp. 426–427, Oct. 1976.
- N. K. Bose, *"Implementation of a New Stability Test for Two-Dimensional Filters,"* IEEE Trans. Acoust., Speech, Signal Process., vol. ASSP-25, no. 2, pp. 117–120, Apr. 1977.
- Y. Bistritz, *"Testing Stability of 2-D Discrete Systems by a Set of Real 1-D Stability Tests,"* IEEE Trans. Circuits Syst. I: Reg. Papers, vol. 51, no. 7, pp. 1312–1320, July 2004.
