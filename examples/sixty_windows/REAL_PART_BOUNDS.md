# Real-part bounds for square-root branches on a K3 surface

*Mathematical note for Section 03 of One Surface, Sixty Windows · 25 December 2026*

Fix the rational squared point $w_j = 1 / P'(\mu_j)$, where $P(t) = \prod_{m=0}^{5}(t - \mu_m)$ and $\mu = (1, 2, 3, 5, 7, 11)$. For each solved triple $S \subset \{0,\dots,5\}$ and gauge $g \notin S$, let $J = \{0,\dots,5\} \setminus (S \cup \{g\})$ denote the two free indices. Fix the square-root branches at the center once and vary only the free coordinates by complex relative factors $(1 + d_j)$ with $|d_j| \le r$. All radii here are relative coordinate radii at this single point.

For each $i \in S$, Lagrange interpolation of the three moment equations gives the normalized radicand
$$R_i(d) = 1 + \sum_{j \in J} b_{ij}(2 d_j + d_j^2), \qquad b_{ij} = -\frac{w_j}{w_i} \prod_{k \in S,\, k \neq i} \frac{\mu_j - \mu_k}{\mu_i - \mu_k} = \frac{(\mu_i - \mu_g)(\mu_i - \mu_{j'})}{(\mu_j - \mu_g)(\mu_j - \mu_{j'})},$$
where $j'$ is the other index in $J$. Because the $\mu_m$ are pairwise distinct, every $b_{ij}$ is real and nonzero. Put $C_i = \sum_{j \in J} |b_{ij}| > 0$ and $T_i = \sum_{j \in J} b_{ij}$ (so $|T_i| \le C_i$). The historical triangle criterion requires $1 - C_i r(2 + r) > 0$ for each $i \in S$.

## Exact Zero Avoidance on Closed Polydisks up to $r = 1/2$

For $d = x + iy$ in the closed disk $|d| \le r$,
$$\operatorname{Re}(2d + d^2) = 2x + x^2 - y^2 = 2x + 2x^2 - (x^2 + y^2) \ge 2x + 2x^2 - r^2.$$
When $r \le 1/2$, $2x + 2x^2$ is nondecreasing on $[-r, r]$, so the minimum is $-2r + r^2$ at $d = -r$. Similarly $\operatorname{Re}(2d + d^2) \le 2x + x^2$, attaining its maximum $2r + r^2$ at $d = +r$ for all $r \le 1$. Choosing the two independent variables $d_j = -\operatorname{sign}(b_{ij}) r$ yields
$$\min_{|d_j| \le r} \operatorname{Re} R_i(d) = 1 - 2 C_i r + T_i r^2 \qquad (0 \le r \le 1/2).$$

- **Sufficiency**: If $1 - 2 C_i r + T_i r^2 > 0$ for every $i \in S$, then $\operatorname{Re} R_i(d) > 0$ on the closed polydisk $|d_j| \le r$, so all selected branches extend holomorphically to a neighborhood of the **closed** polydisk $|d_j| \le r$.
- **Sharpness (simple zero)**: If $1 - 2 C_i r + T_i r^2 \le 0$ for some $i \in S$ with $r \le 1/2$, then along the complex 1-dimensional slice $\zeta \mapsto (-\operatorname{sign}(b_{ij})\zeta)$, $R_i(t) = 1 - 2 C_i t + T_i t^2$ satisfies $R_i(0) = 1 > 0$, $R_i(r) \le 0$, and $R_i'(t) = -2(C_i - T_i t) \le -2C_i(1-t) \le -C_i < 0$ for $t \in [0, 1/2]$. Hence $R_i$ has a unique **simple zero** $t_* \in (0, r]$ on the segment, obstructing any holomorphic square root through a neighborhood of the closed polydisk $|d_j| \le r$.
- **Closed vs. open polydisk precision**: On 52 of the 54 `exact_grid` charts, the witness satisfies $R_i(m_{\text{first}}/65536) < 0$ strictly (zero inside the open polydisk). On 2 charts (`S=(1,2,3), g=0` with `root=3` and `S=(1,2,4), g=5` with `root=4`, both with $C_i = 6/5, T_i = 4/5$) the zero lies **on the boundary** $|d_j| = 1/2 = 32768/65536$, so `certified_m = 32767` and `first_disk_with_zero_m = 32768` are exact for closed polydisks.
- **Continuous critical radius**: Whenever a root exists in $(0, 1/2]$, it equals $r_{\text{crit}} = 1 / (C_i + \sqrt{C_i^2 - T_i})$ (valid uniformly for $T_i < 0$, $T_i = 0$, and $T_i > 0$). Rational grid checks avoid floating-point rounding of this root.
- **Breakdown beyond $r = 1/2$**: For $r > 1/2$, $\min_{|d| \le r} \operatorname{Re}(2d+d^2) = -r^2 - 1/2$ is attained off the real axis at $d = -1/2 \pm i\sqrt{r^2 - 1/4}$, where $\operatorname{Im} R_i$ need not vanish. The 6 charts remaining positive at $r = 1/2$ therefore keep status `lower_bound` with empty `first_disk_with_zero_m` and `root`.

## Worked Examples (Independently Verified)

1. **Tightest chart $S = (3, 4, 5),\, g = 0,\, i = 5$ (sharp triangle bound, 0-step gain)**:
   - Exact coefficients: $b_{5,1} = -80$, $b_{5,2} = +45$ (gauge term $b_{5,0} = +36$, sum $= 1$).
   - $C_5 = 125$, $T_5 = -35$, so $\min \operatorname{Re} R_5 = 1 - 250 r - 35 r^2$.
   - Critical continuous radius: $r_{\text{crit}} = 2 / (250 + \sqrt{62640}) \approx 0.0039977625$ ($65536\, r_{\text{crit}} \approx 261.9974 < 262$).
   - Scaled values $65536^2(1 - 250 r - 35 r^2)$: $+16{,}359{,}061$ at $m = 261$ (pass), $-43{,}244$ at $m = 262$ (fail: zero already inside the disk). Both the triangle bound and the exact grid threshold stop at **`261`**, with `first_disk_with_zero_m = 262`.
2. **Immediate 1-step separation $S = (3, 4, 5),\, g = 2,\, i = 5$**:
   - Exact coefficients: $b_{5,0} = +36$, $b_{5,1} = -80$, $C_5 = 116$, $T_5 = -44$, $\min \operatorname{Re} R_5 = 1 - 232 r - 44 r^2$.
   - Critical continuous radius: $r_{\text{crit}} = 2 / (232 + \sqrt{54000}) \approx 0.0043068270$ ($65536\, r_{\text{crit}} \approx 282.2522$).
   - Scaled values: $+19{,}070{,}100$ at $m = 281$, $+3{,}840{,}976$ at $m = 282$ (pass), $-11{,}388{,}236$ at $m = 283$ (fail). Triangle test stops at **`281`**, exact grid certifies **`282`**, and first closed disk containing a zero is **`283`**.

## Summary Counts and Reproducibility

- **60 charts**: `54` `exact_grid`, `6` `lower_bound`, `58` strict improvements over the triangle criterion (only `(3,4,5), g=0` at `261` and `(1,2,4), g=3` at `35553` have `gain_steps = 0`).
- **Scope**: Versioned separately as `real_part_bounds` without modifying `chart_reference` (`d0fd3a69934066b181ec85c1e9b4c5f275c457bdeb0935aaddddc439df349d98`). Does not change the published Atlas coverage proof or estimate geodesic distances.
