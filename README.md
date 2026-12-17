# Metric TSP Subtour-LP Integrality Gap (`C_75a`) v2 Record

## Certified Upper Bound

$$C_{75a} \le \frac{3}{2} - 5.068961 \cdot 10^{-18}$$

(exact certified rational saving $> \frac{5068961}{10^{24}}$, computed as $5.06896148\ldots \cdot 10^{-18}$ in 100% exact `fractions.Fraction` arithmetic).

### Comparison Against Prior Bounds

| Reference | Saving $\varepsilon$ in $3/2 - \varepsilon$ | Absolute Gain | Relative Gain |
| --- | --- | --- | --- |
| `[Gu2026]` | $4.900374 \cdot 10^{-18}$ | $+1.68587 \cdot 10^{-19}$ | $+3.440\%$ |
| `[Tir2026-75a]` (live table) | $4.907837 \cdot 10^{-18}$ | $+1.61124 \cdot 10^{-19}$ | $+3.283\%$ |
| PR #1079 (`d3lefts`) | $4.9959441 \cdot 10^{-18}$ | $+7.3017 \cdot 10^{-20}$ | $+1.462\%$ |
| **This record (`C_75a_v2`)** | **$5.068961 \cdot 10^{-18}$** | - | - |

## Proof Improvements Over `[Gu2026]` and `[Tir2026-75a]`

All external probabilistic and structural lemmas are invoked verbatim from `[Son2026]` (arXiv:2609.34600v1, Definition 4.2, Lemmas 4.22-4.48, Lemma 4.52) with the exact hierarchy error cap $d_0 = 2 \cdot 10^{-8}$ unchanged ($7H = 1.3951 \cdot 10^{-8} < d_0$). Four exact refinements yield the improvement:

1. **Threshold-adaptive multi-row selection and pairwise convex mixing.** At each threshold $t \in (0, H]$, the near-min-cut hierarchy $\mathcal{H}$, the partition of $\mathcal{A} \setminus \{R\}$ into degree-node children versus polygon children/intervals, and the set $B$ of bottom edges depend only on $\mathcal{H}$ and not on the chosen row of `[Son2026]` Definition 4.2. On each of 100 contiguous subintervals $[t_{i-1}, t_i]$ of $[0, H]$ ($H = 1993 \cdot 10^{-12}$), we form a convex combination $w = \lambda_i w_{j_1} + (1 - \lambda_i) w_{j_2}$ of two verbatim rows $j_1, j_2 \in \{1, 5, 12, 17, 18, 21, 22, 26, 27, 31, 32\}$ of `[Son2026]` Definition 4.2. By linearity of expectation and edgewise convexity:
   - $w \le x$ and $g = \lambda_i g_{j_1} + (1 - \lambda_i) g_{j_2} \ge 0$,
   - Eq. (4) holds with $C_{6,\mathrm{mix}} = \lambda_i C_{6,j_1} + (1 - \lambda_i) C_{6,j_2}$,
   - Eq. (3) holds with $k_i = \min(\lambda_i g_{\mathrm{deg},j_1} + (1-\lambda_i) g_{\mathrm{deg},j_2},\; \lambda_i g_{\mathrm{poly},j_1} + (1-\lambda_i) g_{\mathrm{poly},j_2}) / (2 + t_i)$.
2. **Exact capacity-reservation constraint in Section 4.** For a child $v$ meeting a bad horizontal bundle with $0.1 < U_v < u^*$, $f_v = f$ and $Z_v = 1$, so the endpoint demand is $f U_v + z_0 < f u^* + z_0 \le V_* f$ (rather than the looser $u^* + z_0 \le V_* f$), allowing $u^* \approx 0.523$ instead of $0.48$.
3. **Exact $n \ge 4$ horizontal bundle lower bound in Cases 1 and 2 of Section 5.** By `[Son2026]` Lemma 4.39, a degree node with a bad horizontal bundle always has $n \ge 4$ children, so every good horizontal bundle at $v$ satisfies $g(e) \ge a_4 x_e$ with $a_4 = p(1 - \gamma(1 + \alpha)) \ge a$ (`[Gu2026]` Section 5). Upward good top edges (whose LCA may be a 3-child degree node) and Case 3 retain the conservative bound $a$.
4. **Exact piecewise-rational integration in Section 7.** On each subinterval $[t_{i-1}, t_i]$ with $A_i = k_i / (1 + k_i)$, $B_i = 5(2 + t_i)/(1 - t_i)$, and $A_i - B_i t_i > 0$,
   $$\int_{t_{i-1}}^{t_i} \frac{F(t)}{(2 + t)^2}\,dt \ge L \cdot \frac{A_i(t_i - t_{i-1}) - \frac{B_i}{2}(t_i^2 - t_{i-1}^2)}{(2 + t_i)^2}.$$

## Verification and Replay

Files:
- `verify_c75a_v2.py`: pure-stdlib, zero-float `fractions.Fraction` verifier.
- `schedule_witness.json`: exact rational witness (11 verbatim rows from `[Son2026]` Definition 4.2 and 100 subinterval mixing tuples).

Replay command:
```bash
python3 -W error verify_c75a_v2.py
```

Expected result:
- Exit code `0`, `0` warnings, `0` floating-point literals/calls/imports.
- Runtime: `~0.11s`.
- Certified saving: `0.000000000000000005068961` ($> 5068961 / 10^{24}$).
- Negative controls: `7/7` strictly refused (`NC1` overtight target, `NC2` hierarchy cap violated, `NC3` integrand negative, `NC4` reservation demand exceeded, `NC5` $n \ge 5$ / $n = 4$ supply exceeded, `NC6` invalid mixing weight, `NC7` partition gap).
