# PC-3736: Rigorous Audit, Exact Cumulant Theorems, and Primary-Source Convention Reconciliation for $|Q|=2$ Anomalous Couplings

## 1. Honest Scope and Relationship to PC-3736

**Problem PC-3736 (`PC-003736`).** Consider three-color QCD ($N_c = 3$) with two mass-degenerate light quarks ($N_f = 2$) and chiral meson matrix $\Phi$ transforming as a quark bilinear. At a specified matching scale and field normalization, let $\chi_1$ and $\chi_2$ be the coefficients of the charge-one and charge-two anomalous operators $\det \Phi + \text{h.c.}$ and $(\det \Phi)^2 + \text{h.c.}$ in the $\theta = 0$ chiral effective action. The problem asks:

1. **Main open question (`still_open`):** What is the nonperturbatively matched vacuum value of $\chi_2$, and how does it change with temperature $T$ and a common quark chemical potential $\mu$ in the low-temperature regime?
2. **Coarse-grained topology test:** In the vacuum, determine the distribution $P_{\mathcal{V}_\chi}(Q)$ of coarse-grained topological charge for a specified finite matching volume $\mathcal{V}_\chi$, and test whether fluctuations attributed to net charge $|Q| \ge 2$ dominate the quadratic axial-anomaly contribution relative to $|Q| = 1$ after expanding about the chiral condensate in the same operator basis.

**Honest status (`Partial result`).** Neither the archived computation (`archive/solve.cpp`, `archive/results_0..3.json.gz`) nor the repaired code (`solve_fixed.cpp.gz`) solves full nonperturbative $N_c = 3, N_f = 2$ QCD at low $T$ and nonzero $\mu$. We perform **no** lattice QCD gauge-field generation, **no** dynamical fermion determinant evaluation, **no** finite-$\mu$ sign-problem resolution, and **no** nonperturbative matching of $P_{\mathcal{V}_\chi}(Q)$ in the QCD vacuum.

What this submission **does** establish rigorously:

- **Complete audit** of `archive/solve.cpp` (all 31 lines) and all 32,768 rows of `archive/results_0..3.json.gz` (Section 2).
- **Theorem 1** (exact cumulant–cluster inversion, higher-$|Q|$ contamination identity, and rigorous three-cumulant bracket/positivity certificate for $n_2$; Section 4.1).
- **Theorem 2** (exact sign reversal for fractional-charge and large-$N_c$ / LO-$\chi$PT vacua, extension of earlier lattice exclusions of the single-charge dilute instanton gas—e.g. arXiv:0705.2352—to arbitrary non-negative integer-charge gases, and sharp two-population mixing bound against continuum quenched $SU(N_c)$ lattice QCD; Section 4.2).
- **Theorem 3** (exact unbiasedness of raw vs. central Fisher $k$-statistics $k_2, k_4, k_6$, exact $\mathbb{E}[Q] \ne 0$ bias formula, exact closed-form asymptotic variance polynomial $\mathcal{A}(\lambda, b)$, exact volume-variance SNR barrier and unique cubic optimal matching volume $\lambda_*(b)$, fixed-4-volume Poisson counting limit, and leading Studentized skewness bias $-\gamma_1/(2\sqrt{B})$; Section 4.3).
- **Theorem 4** (exact canonical $N_f = 2$ chiral effective action condensate expansion, showing that the massless model has $\chi_{\text{top}}^{\text{tree}} = 0$ by $\Phi \to e^{-i\theta/2}\Phi$, linking `solve.cpp`'s parameter $b$ solely to the frozen-condensate curvature $K_{\text{anom}} := V_{\text{anom}}''(0) = \frac{1}{4}m_{\eta,0}^2 f_\pi^2$ and $m_{\eta,0}^2$ share—not a two-flavor QCD topological charge-two fraction—exact $|Q| = 2$ dominance thresholds for $m_{\eta,0}^2$ and $|V_{\text{anom}}(0)|$, and verification of a sign/coefficient discrepancy in arXiv:1910.14052 App. B Eq. `(eq:symmasses2)`; Section 4.4).
- **Theorem 5** (exact low-$T$, low-$\mu$ quadratic expansion of the dilute instanton gas baseline of arXiv:1910.14052 App. D, exact ratio $c_T / c_\mu = 41\pi^2 / 36$, full numerical reproduction of $\kappa_1, \kappa_2, M, \chi_1, \chi_2, T_I, \mu_I$, and perturbative-scheme/strong-coupling breakdown diagnostics; Section 4.5).
- **Primary-source literature reconciliation** across eight opened arXiv e-prints (including arXiv:0705.2352), exact Touchard-polynomial verification of arXiv:2003.13876, and documentation of minor source typos (Section 5).
- **Repaired C++17 solver** (`solve_fixed.cpp.gz`) with parity checks, extended dominance scan $b \in [0, 1]$, optimal-$\lambda$ scan, and seven adversarial/diagnostic controls executed on CPU compute nodes (Section 6).

---

## 2. Line-by-Line Audit of `archive/solve.cpp` and `archive/results_0..3.json.gz`

### 2.1 Code audit (`archive/solve.cpp`, 31 lines)

| Line(s) | Code / Behavior | Finding | Severity |
|---|---|---|---|
| 1 | `#include<bits/stdc++.h>` | Non-portable GCC internal header. | Low |
| 4, 14 | `pi`, `G = norm(gen)` | Defined and never used. | Low |
| 8–9 | `atoi(argv[...])`, no `argc`/bounds check | No validation of `argc`, `id`, `t`, or `ofstream` success (line 29). | Medium |
| 12 | `((uint64_t)id<<32)+((uint64_t)t<<24)+i` | Valid for `t < 256, i < 2^24`, but linear seed packing omits mixing across adjacent `(t, i)` seeds. | Low |
| 18 | `nt = 6 + 2*t` | **Dead variable for `id == 3736`.** `nt` only enters the `id == 13894` branch (`1 + (U()*30 - 10)/sq(nt)`), yet line 29 labels column 2 as `"Nt"` (`6, 8, 10, 12`), creating a spurious lattice-spacing/temperature axis. | **High** |
| 18 | `b = 0.3 * U()`, `V = 20 * (1 << t)`, `a = 0.0003 * pow(300, U())` | **Fundamental model mismatch & domain cap.** Purely synthetic CP-symmetric two-component Skellam counts; zero gauge fields, $\Phi$, $T$, $\mu$, or nonperturbative matching. Furthermore `b` is strictly capped below `0.3`, excluding both $|Q|=2$ dominance thresholds (`b = 0.5` and `b = 0.8`; Theorem 4). | **Critical** |
| 19 | `poisson_distribution<int> one(...), two(b ? l*b/8 : 1.)` | Guard `if(b)` prevents sampling `two` when `b == 0` (which has probability $2^{-53}$ for `U()` on $[0,1)$), so harmless there. However, `int` overflows for $\lambda \gtrsim 2 \times 10^9$. | Low |
| 20 | `B = 64, N = 4096` | Small block count `B = 64` exposes Studentized residuals $z_{c2}$ to substantial finite-block skewness bias (Theorem 3(e)). | Medium |
| 23 | `k4 = (h - 3*(m*m - h)/(N-1))/N/V` | (i) Hardcodes $\mathbb{E}[Q] = 0$ (raw moments $m = \sum q^2, h = \sum q^4$): unbiased under $\mathbb{E}[Q] = 0$, but biased by $(4\kappa_3\mu_1 - 2\mu_1^4)/V$ if $\mu_1 = \mathbb{E}[Q] \ne 0$ (Theorem 3(a)). (ii) Computes $h - 3(m^2 - h)/(N-1)$ in `double`, losing $\sim \log_{10}(3 N \lambda / (1+3b))$ decimal digits to cancellation (catastrophic for large $\lambda$ or $N$). (iii) Computes no $\kappa_6$, so $|Q| \ge 3$ contamination is invisible (Theorem 1). | **High** |
| 25 | `sqrt(max(0., y/B - sq(x/B))/(B-1))` | Textbook numerically unstable one-pass variance formula; `max(0., ...)` silently masks negative roundoff when block SD is small relative to the mean. | **High** |
| 22–26 | No autocorrelation, no $P(Q)$ histogram | Assumes i.i.d. draws; omits $\tau_{\text{int}}$ / effective sample size diagnostics (critical for lattice topological freezing, as noted in arXiv:2401.06130 fn. 3). | Medium |

### 2.2 Full statistical audit of `archive/results_0..3.json.gz` (32,768 rows)

All four shards (`task = 0, 1, 2, 3`; 8,192 rows each; 32,768 rows total) contain zero non-finite values and zero non-positive error bars. Exact summary values are stored in `data/archive_audit.json`.

| Shard | $V$ | $N_t$ (dead) | $\lambda = V\chi$ range | `neg_c2` count (%) | `SNR > 2` (%) | `SNR > 3` (%) | $\overline{z_{c2}} \pm \text{SE}$ ($t$-stat) | $\min z_{c2}$ |
|---:|---:|---:|---|---:|---:|---:|---|---:|
| 0 | 20 | 6 | $[0.0060, 1.799]$ | 68 (0.83%) | 96.0% | 93.5% | $-0.06408 \pm 0.01145$ ($-5.60\sigma$) | $-5.264$ |
| 1 | 40 | 8 | $[0.0120, 3.595]$ | 72 (0.88%) | 95.8% | 93.5% | $-0.03667 \pm 0.01127$ ($-3.25\sigma$) | $-4.576$ |
| 2 | 80 | 10 | $[0.0240, 7.195]$ | 100 (1.22%) | 93.7% | 90.7% | $-0.06621 \pm 0.01142$ ($-5.80\sigma$) | $-4.907$ |
| 3 | 160 | 12 | $[0.0480, 14.390]$ | 143 (1.75%) | 91.1% | 87.0% | $-0.04731 \pm 0.01132$ ($-4.18\sigma$) | $-5.626$ |

Combined across all 32,768 rows:

- **Point bias of $\hat n_2 - n_2^{\text{true}}$:** mean $-1.10 \times 10^{-6} \pm 8.70 \times 10^{-7}$ (consistent with zero on every individual shard: $z = -0.60, +0.02, -0.94, -0.87$), confirming exact unbiasedness of $\hat k_4^{\text{raw}}$ when $\mathbb{E}[Q] = 0$.
- **Studentized $z_{k2}$:** mean $-0.00282 \pm 0.00564$, variance $1.0430$ (vs. Student-$t_{63}$ variance $63/61 = 1.0328$), skewness $-0.0369$, excess kurtosis $0.1040$, $|z_{k2}| > 3$: 128, $|z_{k2}| > 5$: 0.
- **Studentized $z_{c2}$:** mean **$-0.05357 \pm 0.00568$ ($-9.43\sigma$)**, variance **$1.0580$** (above $t_{63}$'s $1.0328$), skewness **$-0.2259$**, excess kurtosis $0.2412$, $|z_{c2}| > 3$: 177, $|z_{c2}| > 5$: 2 (rows at $z_{c2} = -5.264$ in shard 0 and $-5.626$ in shard 3).
- **Two structural signatures predicted by Theorem 3:**
  1. As $V$ doubles $20 \to 40 \to 80 \to 160$, `neg_c2` rises strictly monotonically ($68 \to 72 \to 100 \to 143$) and `SNR > 3` falls strictly monotonically ($93.5\% \to 93.5\% \to 90.7\% \to 87.0\%$), directly reflecting the large-$\lambda$ volume-variance barrier of Theorem 3(c).
  2. $\overline{z_{c2}}$ shows a pronounced U-shape in $\lambda = V\chi$: most negative for $\lambda < 0.1$ ($-0.073, -0.066, -0.098, -0.098$ across shards 0–3, rare-event right-skewness) and $\lambda \ge 5$ ($-0.087, -0.072$ in shards 2–3, quartic-Gaussian right-skewness), and closest to zero in $\lambda \in [1, 5)$.

---

## 3. Exact Convention Dictionary Across Sources

Inconsistencies in factor-of-2, sign, and $\Phi$-normalization conventions abound in the literature. Table 1 aligns every opened source to a single canonical basis.

| Source | Potential $\Delta F(\theta)$ / $\mathcal{L}_{\text{qu}}$ | $\chi_1, \chi_2$ vs. $\xi_1, \xi_2$ | Topological charge cumulants | $b_2$ definition |
|---|---|---|---|---|
| `archive/solve.cpp` | $Q = (N_1^+ - N_1^-) + 2(N_2^+ - N_2^-)$, $N_1^\pm \sim \text{Pois}(\frac{\lambda(1-b)}{2})$, $N_2^\pm \sim \text{Pois}(\frac{\lambda b}{8})$ | Total densities $n_1 = \frac{\lambda(1-b)}{V}$, $n_2 = \frac{\lambda b}{4V}$ | $\kappa_2/V = n_1 + 4n_2 = \chi_{\text{cont}}$, $\kappa_4/V = n_1 + 16n_2 = \chi_{\text{cont}}(1+3b)$ | $b_2 = -\frac{\kappa_4}{12\kappa_2} = -\frac{1+3b}{12}$ |
| arXiv:1910.14052 (PRD 101, 114019) | $\mathcal{L}_{\mathcal{G}_A} = -\chi_1(\det\Phi + \det\Phi^\dagger) - \chi_2[(\det\Phi)^2 + (\det\Phi^\dagger)^2]$ | $\chi_1, \chi_2$ with canonical $\Phi = \frac{(\sigma+i\eta)\mathbf{1} + (\vec a_0 + i\vec\pi)\cdot\vec\tau}{2}$ (see Theorem 4) | Frozen $\Phi = \frac{f_\pi}{2}\mathbf{1}_2$: $V_{\text{anom}}(\theta) = -\frac{1}{2}\chi_1 f_\pi^2 \cos\theta - \frac{1}{8}\chi_2 f_\pi^4 \cos(2\theta)$; $n_1^{\text{frozen}} = \frac{1}{2}\chi_1 f_\pi^2$, $n_2^{\text{frozen}} = \frac{1}{8}\chi_2 f_\pi^4$ (not minimized $\theta$ dependence; $\chi_{\text{top}}^{\text{tree}} = 0$ at $m_q = 0$) | $b_{2,\text{frozen}} = -\frac{1}{12}\frac{\chi_1 + 4\chi_2 f_\pi^2}{\chi_1 + \chi_2 f_\pi^2}$ (not QCD $b_2$) |
| arXiv:2003.13876 (PRR 2, 033359) | $\Delta F(\theta) = \frac{2}{\mathcal{V}}\sum_{Q\ge 1} \Delta Z_Q [1 - \cos(Q\theta)]$ | $n_Q = 2\,\Delta Z_Q / \mathcal{V}$ | $\chi_{2n}^{\text{Ren}} = \partial_\theta^{2n}\Delta F(0) = (-1)^{n+1}\kappa_{2n}(Q)/\mathcal{V}$ (so $\chi_4^{\text{Ren}} < 0$) | $b_2 = \frac{\chi_4^{\text{Ren}}}{12\chi_2^{\text{Ren}}} = -\frac{\kappa_4}{12\kappa_2}$ |
| arXiv:2401.06130 (PRL 132, 251903) | $\mathcal{L}_{\text{qu}} = -\frac{\xi_1}{2}(\det\Phi + \det\Phi^\dagger) - \frac{\xi_2}{2}[(\det\Phi)^2 + (\det\Phi^\dagger)^2]$ | $\xi_i = 2\chi_i$ (at same $\Phi$ normalization; note $\text{tr}\,\mathbf{1} = 1$) | $\xi_1^{\text{eff}}(T) = \sum_{i\ge 1}\sum_{j,k\ge 0} i\,\phi_0^{(i-1)N_f + 2jk}\xi_i^{(j,k)}$ | — |
| arXiv:2410.08185 & 2601.03710 ($N_f = 2+1$ eLSM) | $\mathcal{L}_{\text{qu}} = -\xi_1(\det\Phi+\text{h.c.}) - \xi_1^1\text{tr}(\Phi^\dagger\Phi)(\det\Phi+\text{h.c.}) - \xi_2[(\det\Phi)^2+\text{h.c.}]$ | Factor 1 (not $1/2$); $N_f = 2+1$ with $\phi_N, \phi_S$ | $\xi_{\text{eff}} = \xi_1 + \xi_1^1(\phi_N^2+\phi_S^2)/2 + \xi_2\phi_N^2\phi_S/\sqrt{2}$ | — |
| arXiv:0705.2352 (PRD 76, 094510 (2007)) | $e^{-F(\theta)} = \langle e^{i\theta Q}\rangle$, $F^{\text{Inst}}(\theta) = -VA(\cos\theta - 1)$ | Pure Yang-Mills $SU(3)$ (Neuberger index) | $C_1 = \langle Q^2\rangle/V$, $C_2 = \langle Q^4\rangle^{\text{con}}/V$; $C_2/C_1 = 0.30(11)$ vs. $1$ (instanton) | $b_2 = -\frac{C_2}{12 C_1} = -0.0250(92)$ |
| arXiv:2012.14000 (JHEP 03 (2021) 111) | $F(\theta) - F(0) = \frac{1}{2}\chi\theta^2(1 + b_2\theta^2 + \dots)$ | Pure Yang-Mills $SU(N_c)$, $N_c = 3,4,6$ | $\chi = \langle Q^2\rangle/\mathcal{V}$ | $b_2 = -\frac{\langle Q^4\rangle - 3\langle Q^2\rangle^2}{12\langle Q^2\rangle}$ |
| arXiv:2610.00472 | Fractional determinants $(\det\Phi)^{j/N_c}$ below $T_\chi$, integral powers above | Syncretic $N_c = 3$ effective model | Fractional dilute gas: $b_2 = -\frac{1}{12 N_c^2}$ | Same $b_2$ as 2012.14000 |

Notice the crucial convention distinction: in Rennecke (2003.13876), $\chi_2$ denotes the **topological susceptibility** $\partial_\theta^2\Delta F(0) = \kappa_2(Q)/\mathcal{V}$, whereas in PC-3736 and Pisarski–Rennecke (1910.14052), $\chi_2$ denotes the **dimensionless coupling** of $(\det\Phi)^2 + \text{h.c.}$ in the $N_f = 2$ chiral Lagrangian. They are never interchangeable.

---

## 4. Rigorous Theorems and Proofs

### 4.1 Theorem 1 (Exact Cumulant–Cluster Inversion, $|Q| \ge 3$ Contamination, and Three-Cumulant Bracket)

**Assumptions.** Let $Q \in \mathbb{Z}$ be the net topological charge in a finite Euclidean volume $\mathcal{V} > 0$, distributed as a CP-symmetric compound Skellam (generalized dilute integer multi-instanton gas) law:
$$Q = \sum_{q=1}^{\infty} q\,(N_q^+ - N_q^-), \qquad N_q^\pm \stackrel{\text{ind.}}{\sim} \mathrm{Poisson}\!\left(\frac{n_q \mathcal{V}}{2}\right), \qquad n_q \ge 0,$$
with finite sixth moment $\sum_{q\ge 1} q^6 n_q < \infty$. Denote $\kappa_{2m} := \kappa_{2m}(Q)$ and $y := (\kappa_4 - \kappa_2)/(12\mathcal{V})$.

**Statement.**
1. The cumulant generating function is $K(t) = \log \mathbb{E}[e^{tQ}] = \mathcal{V}\sum_{q\ge 1} n_q(\cosh(qt) - 1)$, the $\theta$-dependent free energy density is $\Delta F(\theta) = -K(i\theta)/\mathcal{V} = \sum_{q\ge 1} n_q(1 - \cos(q\theta))$, all odd cumulants vanish, and
   $$\frac{\kappa_{2m}}{\mathcal{V}} = \sum_{q=1}^{\infty} q^{2m} n_q \qquad (m = 1, 2, 3, \dots).$$
2. *(Exact two-charge inversion.)* If $n_q = 0$ for all $q \ge 3$, then $(n_1, n_2)$ are uniquely determined by $(\kappa_2, \kappa_4)$:
   $$n_2 = \frac{\kappa_4 - \kappa_2}{12\mathcal{V}}, \qquad n_1 = \frac{4\kappa_2 - \kappa_4}{3\mathcal{V}}, \qquad b_2 = -\frac{\kappa_4}{12\kappa_2} = -\frac{1 + 3b}{12},$$
   where $b := 4 n_2 / (n_1 + 4 n_2) \in [0, 1]$.
3. *(Exact contamination identity and necessary condition.)* For general $n_q \ge 0$,
   $$y = \frac{\kappa_4 - \kappa_2}{12\mathcal{V}} = n_2 + \sum_{q=3}^{\infty} \frac{q^2(q^2 - 1)}{12}\, n_q = n_2 + 6 n_3 + 20 n_4 + 50 n_5 + \cdots \ge n_2 \ge 0,$$
   and $b_2 \le -1/12$ (with equality iff $n_q = 0$ for all $q \ge 2$). Whenever any $n_{q\ge 3} > 0$, $y$ **strictly overestimates** $n_2$.
4. *(Exact three-cumulant bracket and positivity certificate.)* Define
   $$n_2^{\text{low}} := \frac{10\kappa_4 - \kappa_6 - 9\kappa_2}{60\mathcal{V}}, \qquad \widehat{n}_3^{\text{eff}} := \frac{\kappa_6 - 5\kappa_4 + 4\kappa_2}{360\mathcal{V}}.$$
   Then
   $$n_2^{\text{low}} = n_2 - \sum_{q=4}^{\infty} \frac{q^2(q^2 - 1)(q^2 - 9)}{60}\, n_q = n_2 - 28 n_4 - 160 n_5 - \cdots \le n_2 \le y,$$
   and
   $$\widehat{n}_3^{\text{eff}} = n_3 + \sum_{q=4}^{\infty} \frac{q^2(q^2 - 1)(q^2 - 4)}{360}\, n_q = n_3 + 14 n_4 + 84 n_5 + \cdots \ge n_3 \ge 0.$$
   In particular, $\kappa_6 - 5\kappa_4 + 4\kappa_2 \ge 0$ and $\kappa_4 - \kappa_2 \ge 0$ are **necessary** conditions for every CP-symmetric compound integer Skellam distribution, and whenever $n_q = 0$ for $q \ge 4$, $n_2^{\text{low}} = n_2$ and $\widehat{n}_3^{\text{eff}} = n_3$ exactly.

**Proof.** By independence of $N_q^\pm$, $\mathbb{E}[e^{t q N_q^+}] = \exp[\frac{n_q\mathcal{V}}{2}(e^{qt}-1)]$ and $\mathbb{E}[e^{-tq N_q^-}] = \exp[\frac{n_q\mathcal{V}}{2}(e^{-qt}-1)]$; summing their logs gives $K(t) = \mathcal{V}\sum_{q\ge 1} n_q(\cosh(qt) - 1)$. Differentiating $2m$ times at $t = 0$ (justified by dominated convergence since $\sum q^6 n_q < \infty$ for $m \le 3$, and similarly for higher moments when they exist) yields $\kappa_{2m}/\mathcal{V} = \sum_{q\ge 1} q^{2m} n_q$, while odd derivatives vanish because $\cosh(qt)$ is even. Setting $t = i\theta$ gives $\Delta F(\theta) = -\frac{1}{\mathcal{V}}\log\mathbb{E}[e^{i\theta Q}] = \sum_{q\ge 1} n_q(1 - \cos(q\theta))$.

For (3), form the polynomial $p_1(q) := q^2(q^2 - 1)/12$: $p_1(1) = 0$, $p_1(2) = 1$, $p_1(3) = 6$, $p_1(4) = 20$, $p_1(5) = 50$, and $p_1(q) > 0$ for all integers $q \ge 3$. Linearity of $\sum_q$ gives $y = n_2 + \sum_{q\ge 3} p_1(q) n_q \ge n_2 \ge 0$; since $\kappa_4 - \kappa_2 = 12\mathcal{V} y \ge 0$, $b_2 = -\kappa_4/(12\kappa_2) \le -1/12$. If $n_q = 0$ for $q \ge 3$, then $y = n_2$ and $n_1 = \kappa_2/\mathcal{V} - 4n_2 = (4\kappa_2 - \kappa_4)/(3\mathcal{V})$, proving (2).

For (4), form $p_2(q) := -q^2(q^2 - 1)(q^2 - 9)/60 = (10q^4 - q^6 - 9q^2)/60$: direct substitution gives $p_2(1) = 0$, $p_2(2) = -4(3)(-5)/60 = 1$, $p_2(3) = 0$, and for $q \ge 4$, $q^2 - 1 > 0$ and $q^2 - 9 > 0$ so $p_2(q) = -q^2(q^2-1)(q^2-9)/60 < 0$ ($p_2(4) = -28$, $p_2(5) = -160$). Hence $n_2^{\text{low}} = n_2 - \sum_{q\ge 4} |p_2(q)| n_q \le n_2 \le y$. Similarly, $p_3(q) := q^2(q^2 - 1)(q^2 - 4)/360 = (q^6 - 5q^4 + 4q^2)/360$ vanishes at $q = 1, 2$, equals $9\cdot 8\cdot 5/360 = 1$ at $q = 3$, and is strictly positive for all $q \ge 4$ ($p_3(4) = 14$, $p_3(5) = 84$). $\square$

---

### 4.2 Theorem 2 (Fractional-Charge / Large-$N_c$ / LO-$\chi$PT Sign Reversal, No-Go, and Mixture Bound)

**Assumptions.** Consider any CP-symmetric vacuum free energy density $\Delta F(\theta) = F(\theta) - F(0)$ that is $C^4$ near $\theta = 0$ with $\chi_{\text{top}} := \Delta F''(0) > 0$, $\kappa_4/\mathcal{V} = -\Delta F^{(4)}(0)$, $b_2 := \Delta F^{(4)}(0)/(12\Delta F''(0)) = -\kappa_4/(12\kappa_2)$, and $y := (\kappa_4 - \kappa_2)/(12\mathcal{V}) = (-b_2 - \frac{1}{12})\chi_{\text{top}}$.

**Statement.**
1. *(Dilute fractional-charge gas.)* If $\Delta F(\theta) = n_f[1 - \cos(\theta/N_c)]$ with $n_f > 0$ and integer $N_c \ge 2$ (elementary charge $q_0 = 1/N_c$), then $\chi_{\text{top}} = n_f/N_c^2$, $b_2 = -1/(12 N_c^2) > -1/12$, and
   $$y = -\frac{N_c^2 - 1}{12 N_c^2}\,\chi_{\text{top}} < 0.$$
2. *(Witten–Veneziano large-$N_c$ quadratic branch.)* If $\Delta F(\theta) = \frac{1}{2}\chi_{\text{top}}\min_{k\in\mathbb{Z}}(\theta + 2\pi k)^2$, then $b_2 = 0$ and $y = -\chi_{\text{top}}/12 < 0$.
3. *(Leading-order $N_f = 2$ degenerate $\chi$PT.)* For $m_u = m_d > 0$ with $\Delta F(\theta) = m_\pi^2 f_\pi^2[1 - \cos(\theta/2)]$ (since $\phi_u = \phi_d = \theta/2$ minimizes $-B\Sigma m(\cos\phi_u + \cos\phi_d)$ subject to $\phi_u + \phi_d = \theta$), $\chi_{\text{top}} = m_\pi^2 f_\pi^2/4$, $b_2 = -1/48 \approx -0.020833$, and $y = -\chi_{\text{top}}/16 < 0$. (For general $m_u, m_d > 0$, $b_2 = -\frac{1}{12}\frac{m_u^3 + m_d^3}{(m_u+m_d)^3} \in [-1/12, -1/48]$.)
4. *(No-go corollary extending earlier lattice exclusions.)* Any vacuum with $b_2 > -1/12$ (equivalently $y < 0$, or $\langle Q^4\rangle^{\text{con}}/\langle Q^2\rangle < 1$) **strictly refutes** every CP-symmetric dilute integer-charge multi-instanton gas ($\Delta Z_Q \ge 0$ for all $Q \in \mathbb{Z}_{\ge 1}$). In particular, the `solve.cpp` estimator $y = (\hat\kappa_4 - \hat\kappa_2)/(12\mathcal{V})$ cannot be interpreted as a non-negative $|Q|=2$ cluster density outside the dilute integer-charge hypothesis. *Attribution and novelty:* The lattice exclusion of the single-charge ($Q = 1$) dilute-instanton $\theta$-dependence $F^{\text{Inst}}(\theta) = -VA(\cos\theta - 1)$ is an **earlier established result** — for example, Giusti, Petrarca, and Taglienti (Phys. Rev. D **76**, 094510 (2007), arXiv:0705.2352) measured $\langle Q^4\rangle^{\text{con}}/\langle Q^2\rangle = 0.30(11)$ in $SU(3)$ Yang–Mills theory (equivalently $b_2 = -0.0250(92)$, $6.4\sigma$ above $-1/12$), incompatible with the dilute-instanton prediction $1$, which is algebraically the same test as $b_2 > -1/12$ (see also the higher-precision continuum $SU(N_c)$ results of arXiv:2012.14000 in Section 5.3). What Parts (4)–(5) add is (i) the extension of this exclusion from the $Q = 1$ instanton form to an arbitrary dilute gas of **multiple integer charges** $Q \in \mathbb{Z}_{\ge 1}$ with non-negative weights $\Delta Z_Q \ge 0$ (adding $|Q| \ge 2$ terms pushes $b_2$ strictly more negative, never above $-1/12$), and (ii) the sharp hybrid **mixture bound** of Part (5) quantifying the maximum allowed $|Q| = 2$ susceptibility fraction when fractional ($q_0 = 1/N_c$) and integer constituents coexist.
5. *(Sign-cancellation degeneracy and mixture bound.)* In a hybrid dilute gas combining fractional charge $q_0 = 1/N_c$ (susceptibility weight $w_f := n_f/(N_c^2 \chi_{\text{top}}) \ge 0$) with integer charges $q = 1, 2$ ($w_1 := n_1/\chi_{\text{top}} \ge 0$, $w_2 := 4n_2/\chi_{\text{top}} \ge 0$, $w_f + w_1 + w_2 = 1$),
   $$b_2 = -\frac{1}{12}\!\left(\frac{w_f}{N_c^2} + w_1 + 4 w_2\right).$$
   Thus $b_2 > -1/12$ does **not** force $n_2 = 0$; instead, minimizing the RHS over $w_f + w_1 = 1 - w_2$ (attained at $w_1 = 0, w_f = 1 - w_2$) yields the sharp upper bound
   $$w_2 \le \frac{-12 b_2 - N_c^{-2}}{4 - N_c^{-2}} \qquad (\text{whenever } -1/12 \le b_2 \le -1/(12 N_c^2)).$$

**Proof.** Parts (1)–(3) follow directly by differentiating $\Delta F(\theta)$ at $\theta = 0$ and substituting $\kappa_4/\kappa_2 = -12 b_2$ into $y = (\kappa_4/\kappa_2 - 1)\chi_{\text{top}}/12$. Part (4) is the contrapositive of Theorem 1(3) ($y \ge 0 \iff b_2 \le -1/12$). For (5), substitute $w_f = 1 - w_1 - w_2$ to obtain $-12 b_2 = N_c^{-2} + (1 - N_c^{-2})w_1 + (4 - N_c^{-2})w_2 \ge N_c^{-2} + (4 - N_c^{-2})w_2$ since $w_1 \ge 0$ and $1 - N_c^{-2} > 0$. Rearranging gives the bound, which is attained at $w_1 = 0$. $\square$

*(Application to lattice QCD.)* Earlier lattice results in $SU(3)$ Yang–Mills theory already excluded the $Q = 1$ dilute-instanton $\theta$-dependence: Giusti, Petrarca, and Taglienti (arXiv:0705.2352, Phys. Rev. D **76**, 094510 (2007)) found $\langle Q^4\rangle^{\text{con}}/\langle Q^2\rangle = 0.30(11)$ (finest lattice $\mathrm{A}_3$: $0.30(5)$ stat., combined with the $\mathrm{A}_1$–$\mathrm{B}_1$ finite-volume difference of $0.10$ in quadrature), equivalently $b_2 = -0.0250(92)$ ($6.4\sigma$ above $-1/12$). With the higher-precision continuum $SU(3)$ result $b_2(N_c=3) = -0.0216(15)$ from Bonanno, Bonati, and D'Elia (arXiv:2012.14000, Table 1; $41\sigma$ above $-1/12 \approx -0.08333$), Theorem 2(4) extends this exclusion to every dilute multi-charge integer gas ($Q \in \mathbb{Z}_{\ge 1}$, $\Delta Z_Q \ge 0$), yet the hybrid mixture bound of Theorem 2(5) still permits up to $w_2 \le (12 \times 0.0216 - 1/9)/(4 - 1/9) = 0.0381$ (central; $0.0473$ at $+2\sigma$, $b_2 = -0.0246$). Note that $b_2$ alone cannot distinguish $w_2 = 0$ from $w_2 \approx 0.038$ if both fractional and integer constituents coexist.

---

### 4.3 Theorem 3 (Unbiased $k$-Statistics, Exact $\mathbb{E}[Q]\ne 0$ Bias, Volume-Variance SNR Barrier, Optimal $\lambda_*$, and Studentization Skewness)

**Assumptions.** Let $Q_1, \dots, Q_N$ be i.i.d. draws from a distribution with finite 8th moment, mean $\mu_1 = \mathbb{E}[Q]$, and cumulants $\kappa_r$. Write $S_p := \sum_{k=1}^N Q_k^p$, $\bar Q := S_1/N$, and central sample moments $m_r := N^{-1}\sum_{k=1}^N (Q_k - \bar Q)^r$.

**Statement.**
1. *(Raw vs. central fourth $k$-statistic.)* Define
   $$\hat k_4^{\text{raw}} := \frac{1}{N}\!\left(S_4 - \frac{3(S_2^2 - S_4)}{N - 1}\right) = \frac{(N+2)S_4 - 3S_2^2}{N(N-1)},$$
   which is the algebraic estimator implemented in `archive/solve.cpp` (divided by $V$). For **any** distribution with finite 4th moment ($N \ge 2$),
   $$\mathbb{E}[\hat k_4^{\text{raw}}] = \kappa_4 + 4\kappa_3\mu_1 - 2\mu_1^4.$$
   In particular, $\hat k_4^{\text{raw}}$ is exact-unbiased whenever $\mu_1 = 0$, but incurs a bias of $-2\mu_1^4$ whenever $\kappa_3 = 0$ and $\mu_1 \ne 0$ (e.g., topological freezing drift or $\theta \ne 0$). By contrast, Fisher's central $k$-statistics ($N \ge 4$ for $k_4$, $N \ge 6$ for $k_6$),
   $$k_2 = \frac{N}{N-1}m_2, \qquad k_4 = \frac{N^2[(N+1)m_4 - 3(N-1)m_2^2]}{(N-1)(N-2)(N-3)},$$
   $$k_6 = \frac{N^2}{(N-1)(N-2)(N-3)(N-4)(N-5)}\Big[(N^3 + 16N^2 + 11N - 4)m_6 - 15(N-1)^2(N+4)m_4 m_2 - 10(N-1)(N^2 - N + 4)m_3^2 + 30 N(N-1)(N-2)m_2^3\Big],$$
   satisfy $\mathbb{E}[k_r] = \kappa_r$ identically for **all** $\mu_1 \in \mathbb{R}$.
2. *(Exact asymptotic variance polynomial for compound Skellam.)* Under the two-component Skellam model of Theorem 1(2) with $\lambda = \chi V$ and $b \in [0, 1]$, the estimator $\hat y := (k_4 - k_2)/(12 V)$ over $N_{\text{tot}} = BN$ i.i.d. configurations satisfies, as $N \to \infty$,
   $$\mathrm{Var}(\hat y) = \frac{\mathcal{A}(\lambda, b)}{144\, N_{\text{tot}}\, V^2}\bigl(1 + O(N^{-1})\bigr) = \frac{\chi^2}{N_{\text{tot}}}\!\left[\frac{b}{4\lambda} + c_0(b) + c_1(b)\lambda + \frac{1}{6}\lambda^2\right]\!\bigl(1 + O(N^{-1})\bigr),$$
   where
   $$\mathcal{A}(\lambda, b) = 36 b\,\lambda + (36 + 396 b + 306 b^2)\,\lambda^2 + (72 + 216 b)\,\lambda^3 + 24\,\lambda^4,$$
   $c_0(b) = \frac{1}{4} + \frac{11}{4}b + \frac{17}{8}b^2$, and $c_1(b) = \frac{1}{2} + \frac{3}{2}b$.
3. *(Volume-variance SNR barrier and unique optimal matching volume $\lambda_*(b)$.)* Since $n_2 = b\chi/4$, at fixed total sample count $N_{\text{tot}}$ and $b > 0$,
   $$\mathrm{SNR}^2(\hat y) = \frac{n_2^2}{\mathrm{Var}(\hat y)} = \frac{N_{\text{tot}}\, b^2}{16\, g_b(\lambda)}\bigl(1 + O(N^{-1})\bigr), \qquad g_b(\lambda) := \frac{b}{4\lambda} + c_0(b) + c_1(b)\lambda + \frac{1}{6}\lambda^2.$$
   - For $\lambda \ll 1$ (shot-noise limit): $\mathrm{SNR}(\hat y) \sim \frac{1}{2}\sqrt{N_{\text{tot}} b \lambda} \propto V^{1/2}$.
   - For $\lambda \gg 1$ (Gaussian volume-variance barrier): $\mathrm{SNR}(\hat y) \sim \frac{\sqrt{6}\, b}{4\lambda}\sqrt{N_{\text{tot}}} \propto V^{-1}$, so signal-to-noise **collapses inversely with volume** at fixed configuration count!
   - Since $g_b''(\lambda) = \frac{b}{2\lambda^3} + \frac{1}{3} > 0$ on $(0, \infty)$ and $g_b \to +\infty$ at both $0^+$ and $+\infty$, there is a **unique** optimal dimensionless volume $\lambda_*(b) = \chi V_*(b)$ maximizing $\mathrm{SNR}(\hat y)$, given by the unique positive real root of
     $$\frac{1}{3}\lambda^3 + \left(\frac{1}{2} + \frac{3}{2}b\right)\lambda^2 - \frac{b}{4} = 0.$$
     As $b \to 0^+$, $\lambda_*(b) \sim \sqrt{b/2}$; at $b = 1$, $\lambda_*(1) = 0.3438$ (Table 2).
4. *(Fixed total 4-volume limit.)* If instead the total Euclidean 4-volume $\Omega = N_{\text{tot}} V = N_{\text{tot}} \lambda/\chi$ is held fixed (subvolume partitioning), then
   $$\mathrm{SNR}^2_{\text{fixed}\,\Omega}(\hat y) = \frac{\Omega\chi b^2}{16}\left[\frac{b}{4} + c_0(b)\lambda + c_1(b)\lambda^2 + \frac{1}{6}\lambda^3\right]^{-1}\bigl(1 + O(N^{-1})\bigr),$$
   which is strictly decreasing in $\lambda$ and approaches the exact Poisson counting limit $\lim_{\lambda \to 0^+} \mathrm{SNR}^2 = \Omega n_2 = \mathbb{E}[N_{|Q|=2}^{\text{total}}]$. (In interacting QCD, $\mathcal{V}_\chi$ cannot shrink below the instanton/correlation volume without cutting topological objects across subvolume boundaries.)
5. *(Leading Studentized skewness bias.)* For $B$ i.i.d. blocks $\hat y_1, \dots, \hat y_B$ with mean $n_2$, variance $\sigma^2 > 0$, and finite third moment with skewness $\gamma_1 = \mathbb{E}[(\hat y_1 - n_2)^3]/\sigma^3$, the Studentized statistic $T_B = (\bar y - n_2)/\hat{\mathrm{SE}}(\bar y)$ admits the standard Edgeworth expectation expansion
   $$\mathbb{E}[T_B] = -\frac{\gamma_1}{2\sqrt{B}} + O(B^{-1}).$$
   Since $\hat y_j$ is right-skewed ($\gamma_1 > 0$) both at small $\lambda$ (rare $|Q| \ge 2$ events) and at large $\lambda$ (fourth-power Gaussian tail), $\mathbb{E}[T_B] < 0$ systematically — quantitatively explaining the archive's $-0.05357 \pm 0.00568$ ($-9.43\sigma$) negative mean of `z_c2` at $B = 64$.

**Proof.**
(1) Since $S_2^2 - S_4 = \sum_{k \ne l} Q_k^2 Q_l^2$, independence gives $\mathbb{E}[\hat k_4^{\text{raw}}] = \mathbb{E}[Q^4] - 3(\mathbb{E}[Q^2])^2$. Writing $Q = \mu_1 + \tilde Q$ with $\mathbb{E}[\tilde Q] = 0$, $\mathbb{E}[Q^2] = \kappa_2 + \mu_1^2$ and $\mathbb{E}[Q^4] = \kappa_4 + 4\kappa_3\mu_1 + 3\kappa_2^2 + 6\kappa_2\mu_1^2 + \mu_1^4$. Subtracting $3(\kappa_2 + \mu_1^2)^2 = 3\kappa_2^2 + 6\kappa_2\mu_1^2 + 3\mu_1^4$ yields $\kappa_4 + 4\kappa_3\mu_1 - 2\mu_1^4$. Exact unbiasedness of central $k_2, k_4, k_6$ is verified directly by expressing central sample moments via $Y_i = Q_i - \bar Q$ and summing over set partitions of joint cumulants (verified symbolically in exact rational arithmetic; `data/theorem_exact_checks.json`).

(2) Since $k_4 - k_2 = m_4 - 3m_2^2 - m_2 + O_p(N^{-1})$ (for $\mu_1 = 0$, $\bar Q = O_p(N^{-1/2})$ shifts $m_2, m_4$ by $O_p(N^{-1})$), its leading linearized influence function is $\varphi(Q) = (Q^4 - \mu_4) - (6\mu_2 + 1)(Q^2 - \mu_2)$, where $\mu_{2r} = \mathbb{E}[Q^{2r}]$. Therefore
$$\mathcal{A}(\lambda, b) = \mathrm{Var}(\varphi(Q)) = (\mu_8 - \mu_4^2) - 2(6\mu_2 + 1)(\mu_6 - \mu_4\mu_2) + (6\mu_2 + 1)^2(\mu_4 - \mu_2^2).$$
Substituting the exact two-component Skellam cumulants $\kappa_{2m} = \lambda[1 + (4^{m-1} - 1)b]$ for $m = 1, 2, 3, 4$ (namely $\lambda, \lambda(1+3b), \lambda(1+15b), \lambda(1+63b)$) into the Bell-polynomial recurrence $\mu_n = \sum_{j=1}^n \binom{n-1}{j-1}\kappa_j\mu_{n-j}$ and expanding yields $\mathcal{A}(\lambda, b) = 36b\lambda + (36+396b+306b^2)\lambda^2 + (72+216b)\lambda^3 + 24\lambda^4$ identically (verified in exact `Fraction` arithmetic over $\mathbb{Q}$ in `data/theorem_exact_checks.json`). As quick physical sanity checks: at $b = 0$ and $\lambda \to 0$, $Q^4 - Q^2 = 12$ on $\{Q = \pm 2\}$ (prob $\lambda^2/4$), giving $144(\lambda^2/4) = 36\lambda^2$; at $b > 0$ and $\lambda \to 0$, $Q = \pm 2$ has prob $\lambda b/4$, giving $144(\lambda b/4) = 36b\lambda$; at $\lambda \to \infty$, $\mathrm{Var}(k_4) \sim 4!\,\lambda^4/N = 24\lambda^4/N$.

(3)–(4) Differentiating $g_b(\lambda)$ gives $g_b'(\lambda) = -\frac{b}{4\lambda^2} + c_1(b) + \frac{1}{3}\lambda$; setting $g_b'(\lambda) = 0$ and multiplying by $\lambda^2$ gives the cubic. Convexity $g_b''(\lambda) > 0$ guarantees uniqueness. Part (4) follows immediately upon substituting $N_{\text{tot}} = \Omega\chi/\lambda$.

(5) Write $Z_B = \sqrt{B}(\bar y - n_2)/\sigma$ and $W_B = \sqrt{B}(s^2/\sigma^2 - 1)$. Then $T_B = Z_B(1 + B^{-1/2}W_B)^{-1/2} = Z_B - \frac{1}{2\sqrt{B}} Z_B W_B + O_p(B^{-1})$. By symmetry of cross-terms, $\mathbb{E}[Z_B] = 0$ and $\mathbb{E}[Z_B W_B] = \frac{1}{B}\sum_{j=1}^B \mathbb{E}[(\hat y_j - n_2)^3/\sigma^3] + O(B^{-1}) = \gamma_1 + O(B^{-1})$, yielding $\mathbb{E}[T_B] = -\gamma_1/(2\sqrt{B}) + O(B^{-1})$. $\square$

| $b$ | $\lambda_*(b)$ | Peak $\mathrm{SNR}/\sqrt{N_{\text{tot}}}$ | $N_{\text{tot}}$ for $\mathrm{SNR}=3$ |
|---:|---:|---:|---:|
| 0.01 | 0.0682 | 0.00422 | 504,385 |
| 0.10 | 0.1873 | 0.0278 | 11,625 |
| 0.25 | 0.2551 | 0.0502 | 3,570 |
| 0.30 | 0.2686 | 0.0557 | 2,900 |
| 0.50 | 0.3041 | 0.0726 | 1,707 |
| 0.60 | 0.3157 | 0.0791 | 1,439 |
| 0.75 | 0.3288 | 0.0871 | 1,185 |
| 1.00 | 0.3438 | 0.0976 | 945 |

---

### 4.4 Theorem 4 (Canonical $N_f = 2$ Chiral Effective Action Matching and $|Q|=2$ Dominance Boundary)

**Assumptions.** Consider the tree-level $N_f = 2$ linear sigma model of arXiv:1910.14052 Eq. `(eq:DL)` and App. B in the **canonically normalized** meson matrix parameterization
$$\Phi = \frac{1}{2}\Big[(\sigma + i\eta)\mathbf{1}_2 + (\vec a_0 + i\vec\pi)\cdot\vec\tau\Big], \qquad \mathcal{L}_{\text{kin}} = \mathrm{Tr}(\partial_\mu \Phi^\dagger \partial_\mu \Phi) = \frac{1}{2}\bigl[(\partial\sigma)^2 + (\partial\eta)^2 + (\partial\vec a_0)^2 + (\partial\vec\pi)^2\bigr],$$
with Euclidean potential (including $\theta$-phase via $\det\Phi \to e^{i\theta}\det\Phi$):
$$V(\Phi; \theta) = m^2\mathrm{Tr}(\Phi^\dagger\Phi) + \lambda_1\mathrm{Tr}((\Phi^\dagger\Phi)^2) + \lambda_2(\mathrm{Tr}(\Phi^\dagger\Phi))^2 - \chi_1(e^{i\theta}\det\Phi + \text{h.c.}) - \chi_2[e^{2i\theta}(\det\Phi)^2 + \text{h.c.}] + \bar\lambda_3\mathrm{Tr}(\Phi^\dagger\Phi)(e^{i\theta}\det\Phi + \text{h.c.}).$$
Assume chiral symmetry breaking with vacuum expectation value $\langle\Phi\rangle = \frac{\bar\sigma_0}{2}\mathbf{1}_2$, $\bar\sigma_0 = f_\pi > 0$, stability denominator $D := \lambda_1 + 2\lambda_2 + 2\bar\lambda_3 - \chi_2 > 0$, and $m^2 < \chi_1$.

**Statement.**
1. *(Exact saddle and mass spectrum.)* The $\theta = 0$ minimum lies at $\bar\sigma^2 = -2(m^2 - \chi_1)/D$, and the exact tree-level meson masses are
   $$m_\pi^2 = 0, \qquad m_\sigma^2 = -2(m^2 - \chi_1), \qquad m_\eta^2 = 2\chi_1 + (2\chi_2 - \bar\lambda_3)\bar\sigma^2, \qquad m_{a_0}^2 = 2\chi_1 + (\lambda_1 + \chi_2 - \bar\lambda_3)\bar\sigma^2.$$
   (This reproduces `eq:sigmavev2`, `eq:bromasses2`, and `eq:chi1fix` of arXiv:1910.14052 verbatim, and identifies flipped signs in the intermediate unreduced expressions `eq:symmasses2` of `myriad.tex` lines 1615–1618: the true derivatives at arbitrary $\bar\sigma$ are $m_\sigma^2 = (m^2 - \chi_1) + \frac{3}{2}D\bar\sigma^2$, $m_\pi^2 = (m^2 - \chi_1) + \frac{1}{2}D\bar\sigma^2$, $m_\eta^2 = (m^2 + \chi_1) + \frac{1}{2}(\lambda_1 + 2\lambda_2 + 3\chi_2)\bar\sigma^2$, and $m_{a_0}^2 = (m^2 + \chi_1) + \frac{1}{2}(3\lambda_1 + 2\lambda_2 + \chi_2)\bar\sigma^2$.)
2. *(Frozen-condensate curvature and parameter mapping — not QCD topological susceptibility.)* Because the stated potential $V(\Phi;\theta)$ has **no quark-mass term**, the $U(1)_A$ rotation $\Phi \to e^{-i\theta/2}\Phi$ leaves $\Phi^\dagger\Phi$ invariant and maps $\det\Phi \to e^{-i\theta}\det\Phi$, removing $\theta$ from every term: $V(e^{-i\theta/2}\Phi;\theta) = V(\Phi;0)$. Hence the minimized potential $F_{\text{tree}}(\theta) = \min_\Phi V(\Phi;\theta)$ does not depend on $\theta$, and the tree-level topological susceptibility of this massless model is **identically zero** ($\chi_{\text{top}}^{\text{tree}} = 0$). (If a small degenerate quark-mass term $-h\,\mathrm{Tr}(\Phi + \Phi^\dagger)$ with $h = \frac{1}{2}m_\pi^2 f_\pi$ is added, minimizing over the meson phase gives $\chi_{\text{top}}^{\text{tree}} = \frac{f_\pi^2}{4}\frac{m_\pi^2 m_{\eta,0}^2}{m_\pi^2 + m_{\eta,0}^2}$, which is close to $m_\pi^2 f_\pi^2/4$ for $m_\pi \ll m_{\eta,0}$, as Theorem 2(3) states.) Setting $\bar\lambda_3 = 0$ and instead **freezing** the condensate at $\Phi = \frac{f_\pi}{2}\mathbf{1}_2$ defines the frozen-condensate anomalous potential
   $$V_{\text{anom}}(\theta) = -\frac{1}{2}\chi_1 f_\pi^2\cos\theta - \frac{1}{8}\chi_2 f_\pi^4\cos(2\theta) = -n_1^{\text{frozen}}\cos\theta - n_2^{\text{frozen}}\cos(2\theta),$$
   identifying $n_1^{\text{frozen}} = \frac{1}{2}\chi_1 f_\pi^2$ and $n_2^{\text{frozen}} = \frac{1}{8}\chi_2 f_\pi^4$. Its second derivative at $\theta = 0$ is the **frozen-condensate curvature** (not the tree-level topological susceptibility):
   $$K_{\text{anom}} := V_{\text{anom}}''(0) = \frac{f_\pi^2}{2}(\chi_1 + \chi_2 f_\pi^2) = \frac{1}{4} m_{\eta,0}^2 f_\pi^2.$$
   For $\chi_1, \chi_2 \ge 0$, the algebraic ratio $b := 4 n_2^{\text{frozen}} / (n_1^{\text{frozen}} + 4 n_2^{\text{frozen}})$ equals
   $$b = \frac{\chi_2 f_\pi^2}{\chi_1 + \chi_2 f_\pi^2} = \frac{2\chi_2 f_\pi^2}{m_{\eta,0}^2}.$$
   Because $K_{\text{anom}} \ne \chi_{\text{top}}^{\text{tree}}$, **$b$ is not the charge-two fraction of a topological charge distribution measured in two-flavor QCD**; it is solely the $|Q|=2$ share of the frozen-condensate curvature $K_{\text{anom}}$ and of the anomalous mass splitting $m_{\eta,0}^2$.
3. *(Exact dominance thresholds for $m_{\eta,0}^2$ and frozen-field anomalous energy.)* Under $\bar\lambda_3 = 0$ and $\chi_1, \chi_2 \ge 0$, with $f_\pi = 93\,\text{MeV}$ and $m_{\eta,0} = 820\,\text{MeV}$ (arXiv:1910.14052 Eq. `(eq:vacvals2)`):
   - $|Q| = 2$ dominates the quadratic axial-anomaly mass splitting $m_{\eta,0}^2 = 2\chi_1 + 2\chi_2 f_\pi^2$ (and equivalently the frozen-condensate curvature $K_{\text{anom}} = \frac{1}{4}m_{\eta,0}^2 f_\pi^2 = \frac{1}{2}\chi_1 f_\pi^2 + \frac{1}{2}\chi_2 f_\pi^4$, **not** $\chi_{\text{top}}^{\text{tree}}$) if and only if $\chi_2 f_\pi^2 > \chi_1$, i.e. **$b > 1/2$** ($\chi_2 > m_{\eta,0}^2/(4f_\pi^2) = 19.436$).
   - $|Q| = 2$ dominates the frozen-field anomalous energy $|V_{\text{anom}}(0)| = n_1^{\text{frozen}} + n_2^{\text{frozen}}$ if and only if $\chi_2 f_\pi^2 > 4\chi_1$, i.e. **$b > 4/5 = 0.8$** ($\chi_2 > 2m_{\eta,0}^2/(5f_\pi^2) = 31.097$).
   - Pure $|Q| = 2$ ($\chi_1 = 0$) corresponds to $b = 1$, $\chi_2 = m_{\eta,0}^2/(2f_\pi^2) = 38.872$.
   - The `archive/solve.cpp` sampling window $b \in [0, 0.3)$ maps exclusively to $\chi_2 \in [0, 11.661)$, strictly **below** both dominance thresholds!
   - *(Remark on $\xi_1^{\text{eff}}$ vs. $m_{\eta,0}^2$.)* Expanding $-\frac{1}{2}\xi_1(\det\Phi + \text{h.c.}) - \frac{1}{2}\xi_2[(\det\Phi)^2 + \text{h.c.}]$ to linear order in $\delta(\det\Phi)$ gives $\xi_1^{\text{eff}} = \xi_1 + 2(\bar\sigma/2)^2\xi_2 = \xi_1 + \frac{1}{2}\bar\sigma^2\xi_2$ (matching arXiv:2401.06130 Eq. `(eq:eff_xi_one)` for $\phi_0 = \bar\sigma/2$). Note that the $m_{\eta,0}^2$ relation uses $\chi_1 + \chi_2 \bar\sigma^2 = \frac{1}{2}(\xi_1 + \bar\sigma^2\xi_2)$ — an extra factor of 2 on $\xi_2$ relative to $\xi_1^{\text{eff}}$ because $\mathrm{Re}[(\det\Phi)^2]$ shifts $\eta^2$ by $-6(\bar\sigma/2)^2\eta^2$ and $\vec\pi^2$ by $+2(\bar\sigma/2)^2\vec\pi^2$ (difference $8(\bar\sigma/2)^2 = 2\bar\sigma^2$, versus $2$ for $\det\Phi$).

**Proof.** On the diagonal slice $\Phi = \frac{1}{2}\mathrm{diag}(s+a+i(e+p),\, s-a+i(e-p))$ with $s = \sigma$, $e = \eta$, $a = a_0^3$, $p = \pi^3$: $\mathrm{Tr}(\Phi^\dagger\Phi) = \frac{1}{2}(s^2+e^2+a^2+p^2)$, $\mathrm{Tr}((\Phi^\dagger\Phi)^2) = \frac{1}{8}[(s+a)^2+(e+p)^2]^2 + \frac{1}{8}[(s-a)^2+(e-p)^2]^2$, and $\det\Phi = \frac{1}{4}[(s^2-e^2-a^2+p^2) + 2i(se-ap)]$. Differentiating $V(s,0,0,0) = \frac{1}{2}(m^2 - \chi_1)s^2 + \frac{1}{8}D s^4$ gives $s(m^2 - \chi_1 + \frac{1}{2}D s^2) = 0$, so $\bar\sigma^2 = -2(m^2 - \chi_1)/D$. Taking second derivatives $\partial^2 V/\partial\phi^2$ at $(\bar\sigma, 0, 0, 0)$ yields the exact unreduced masses in (1) (note the $\bar\lambda_3\bar\sigma^2$ cross term cancels identically in $m_\eta^2$: $\frac{1}{2}(s^2+e^2)\cdot\frac{1}{2}(s^2-e^2) = \frac{1}{4}(s^4 - e^4)$!), and substituting $m^2 - \chi_1 = -\frac{1}{2}D\bar\sigma^2$ gives $m_\pi^2 = 0$, $m_\sigma^2 = D\bar\sigma^2 = -2(m^2-\chi_1)$, $m_\eta^2 = 2\chi_1 + (2\chi_2-\bar\lambda_3)\bar\sigma^2$, and $m_{a_0}^2 = 2\chi_1 + (\lambda_1 + \chi_2 - \bar\lambda_3)\bar\sigma^2$. For (2), since $\Phi$ is $2\times 2$, replacing $\Phi \to e^{-i\theta/2}\Phi$ leaves $\Phi^\dagger\Phi$ invariant and maps $e^{i\theta}\det\Phi \to e^{i\theta}(e^{-i\theta/2})^2\det\Phi = \det\Phi$, so $V(e^{-i\theta/2}\Phi;\theta) = V(\Phi;0)$ identically and $\min_\Phi V(\Phi;\theta)$ is $\theta$-independent ($\chi_{\text{top}}^{\text{tree}} = 0$). Adding $-h\,\mathrm{Tr}(\Phi + \Phi^\dagger)$ with $h = \frac{1}{2}m_\pi^2 f_\pi$ and setting $\Phi = \frac{f_\pi}{2}e^{i\phi}\mathbf{1}_2$ gives quadratic potential $\frac{1}{2}m_\pi^2 f_\pi^2\phi^2 + \frac{1}{2}K_{\text{anom}}(\theta + 2\phi)^2$, whose minimum over $\phi$ lies at $\phi = -\frac{2K_{\text{anom}}}{m_\pi^2 f_\pi^2 + 4K_{\text{anom}}}\theta$ with value $\frac{1}{2}\frac{m_\pi^2 f_\pi^2 K_{\text{anom}}}{m_\pi^2 f_\pi^2 + 4K_{\text{anom}}}\theta^2 = \frac{1}{2}\bigl(\frac{f_\pi^2}{4}\frac{m_\pi^2 m_{\eta,0}^2}{m_\pi^2 + m_{\eta,0}^2}\bigr)\theta^2$. (For unequal $m_u, m_d$, setting $\Phi = \frac{f_\pi}{2}\mathrm{diag}(e^{i\phi_u}, e^{i\phi_d})$ recovers Theorem 2(3) as $m_\pi \ll m_{\eta,0}$.) Evaluating $V$ at frozen $\Phi = \frac{f_\pi}{2}\mathbf{1}_2$ (where $\det\Phi = f_\pi^2/4$ and $(\det\Phi)^2 = f_\pi^4/16$) gives $V_{\text{anom}}(\theta)$, $K_{\text{anom}}$, $b$, and the thresholds in (3). (Verified numerically by finite differences and exact $U(1)_A$ invariance checks in `data/diga_2020_check.json` and `verify.py`.) $\square$

*(Important caveat.)* Because the massless model has $\chi_{\text{top}}^{\text{tree}} = 0$ and the small-$m_q$ model has $\chi_{\text{top}}^{\text{tree}} \approx m_\pi^2 f_\pi^2/4$ (not $K_{\text{anom}} = m_{\eta,0}^2 f_\pi^2/4$), the frozen-condensate ratio $b$ applies strictly to the relative $|Q|=2$ share of the anomalous Lagrangian couplings in $m_{\eta,0}^2$, $K_{\text{anom}}$, and $|V_{\text{anom}}(0)|$ at fixed $\bar\sigma_0 = f_\pi$—it is **not** the charge-two fraction of a topological charge distribution measured in two-flavor QCD (which requires the full $\theta$-dependent minimization and nonperturbative dynamics, only approaching $K_{\text{anom}}$ in the heavy-quark quenched limit $m_\pi \gg m_{\eta,0}$).

---

### 4.5 Theorem 5 (Exact Low-$T$, Low-$\mu$ Expansion of the Dilute Instanton Gas Baseline)

**Assumptions.** Take the $N_c = 3, N_f = 2$ dilute instanton gas ansatz of arXiv:1910.14052 Eqs. `(instanton_density)`, `(density_Tmu1)`, `(density_Tmu2)`, `(debye_mass)`, `(ax)`, `(eq:kappa2)`, and `(eq:chis)` with fixed scale $\Lambda = \Lambda_{\overline{\text{MS}}}$ and $x := \rho\Lambda \in (0, x_{\max}]$ ($x_{\max} < 1$ so the two-loop running coupling stays positive):
$$n_1(\rho, T, \mu) = n_1(\rho)\exp\!\left[-\frac{2\pi^2}{g^2}\rho^2 m_D^2(T,\mu) - 14 A(\pi\rho T)\right],$$
where $m_D^2/g^2 = \frac{4}{3}T^2 + \frac{1}{\pi^2}\mu^2$ and $A(u) = -\frac{1}{12}\ln(1 + u^2/3) + 0.0129(1 + 0.159 u^{-3/2})^{-8}$, with $\kappa_1 \propto \int n_1(\rho)\rho^6\,d\rho$ and $\kappa_2 \propto \bigl(\int n_1(\rho_1)\rho_1^{14}\,d\rho_1\bigr)\bigl(\int n_1(\rho_2)\rho_2^2\,d\rho_2\bigr)$ at fixed bosonization scale $M$.

**Statement.**
1. As $(T/\Lambda, \mu/\Lambda) \to (0, 0)$, both $\chi_1$ and $\chi_2$ admit the exact quadratic expansions
   $$\frac{\chi_a(T,\mu)}{\chi_a(0,0)} = 1 - c_T^{(a)}\!\left(\frac{T}{\Lambda}\right)^2 - c_\mu^{(a)}\!\left(\frac{\mu}{\Lambda}\right)^2 + O\!\left((T/\Lambda)^4, (T\mu/\Lambda^2)^2, (\mu/\Lambda)^4\right), \quad a \in \{1, 2\},$$
   with exact moment formulas
   $$c_\mu^{(1)} = 2\langle x^2\rangle_6, \qquad c_\mu^{(2)} = 2\bigl(\langle x^2\rangle_{14} + \langle x^2\rangle_2\bigr), \qquad c_T^{(a)} = \frac{41\pi^2}{36}\,c_\mu^{(a)},$$
   where $\langle f(x)\rangle_p := \frac{\int_0^{x_{\max}} f(x) x^p \hat n_1(x)\,dx}{\int_0^{x_{\max}} x^p \hat n_1(x)\,dx}$ and $\hat n_1(x) = n_1(x/\Lambda)/\Lambda^5$.
2. The exact low-$T$/low-$\mu$ curvature ratio is **independent of $\Lambda$, $M$, and the shape of $\hat n_1(x)$**:
   $$\frac{c_T^{(a)}}{c_\mu^{(a)}} = \frac{41\pi^2}{36} \approx 11.240383$$
   (compared to $\frac{4\pi^2}{3} \approx 13.159473$ from Debye screening alone, the $-14.6\%$ reduction coming from the $+7\pi^2\rho^2 T^2/18$ low-$u$ term of $-14 A(u)$).
3. Moreover, $c_{T,\mu}^{(2)}/c_{T,\mu}^{(1)} = (\langle x^2\rangle_{14} + \langle x^2\rangle_2)/\langle x^2\rangle_6 > 1$, so $\chi_2(T,\mu)/\chi_2(0,0)$ drops more than **twice as fast** as $\chi_1(T,\mu)/\chi_1(0,0)$ at low $T$ and $\mu$ (`2.0710x` numerically in the two-loop ansatz of arXiv:1910.14052; `data/diga_2020_check.json`).

**Proof.** As $u \to 0^+$, $\ln(1 + u^2/3) = u^2/3 + O(u^4)$ while $(1 + 0.159 u^{-3/2})^{-8} = O(u^{12})$, so $-14 A(\pi\rho T) = +\frac{14}{36}\pi^2\rho^2 T^2 + O(T^4) = +\frac{7\pi^2}{18}\rho^2 T^2 + O(T^4)$. Combining with $-\frac{2\pi^2}{g^2}\rho^2 m_D^2 = -\rho^2(\frac{8\pi^2}{3}T^2 + 2\mu^2)$ gives exponent $-x^2[\frac{41\pi^2}{18}(T/\Lambda)^2 + 2(\mu/\Lambda)^2] + O(T^4, \mu^4)$. Differentiating under the compact integral on $[0, x_{\max}]$ yields (1)–(2) directly. For (3), the product structure of $\kappa_2$ sums the two constituent moments $\langle x^2\rangle_{14} + \langle x^2\rangle_2$; numerically $\langle x^2\rangle_2 = 0.2588$, $\langle x^2\rangle_6 = 0.3273$, $\langle x^2\rangle_{14} = 0.4190$, so $(0.4190 + 0.2588)/0.3273 = 2.0710$. $\square$

*(Physical caveat.)* At the peak $x_* = \rho_*\Lambda = 0.49945$ of the two-loop density, $g^2(x_*) = 9.4834$ ($\alpha_s(x_*) = 0.7547$), well into the nonperturbative regime; switching from two-loop to one-loop running shifts $\kappa_2$ by $6.30\times$ (at fixed $M$) and $\chi_2$ by $2.186\times$ (when re-solving $M$ to match $m_{\eta,0} = 820\,\text{MeV}$). Thus Theorem 5 describes the exact asymptotics of the **semiclassical ansatz**, not a controlled prediction of QCD below $T_\chi$.

---

## 5. Primary-Source Literature Comparisons and Audited Discrepancies

All primary sources below were fetched and inspected directly from their arXiv TeX/HTML sources.

### 5.1 Reproduction of arXiv:1910.14052 (Pisarski & Rennecke, PRD 101, 114019 (2020))

| Quantity ($N_c = 3, N_f = 2$, $\Lambda_{\overline{\text{MS}}} = 0.300\,\text{GeV}$) | Paper value | Our quadrature | Rel. diff. |
|---|---:|---:|---:|
| $\kappa_1$ [$\text{GeV}^{-2}$] | $3886$ | $3886.20$ | $5 \times 10^{-5}$ |
| $\kappa_2$ [$\text{GeV}^{-8}$] | $1.819 \times 10^8$ | $1.8192 \times 10^8$ | $1 \times 10^{-4}$ |
| $M$ [$\text{GeV}$] (matching $m_{\eta,0} = 820\,\text{MeV}$) | $0.0953$ | $0.09527$ | $3 \times 10^{-4}$ |
| $\chi_1$ [$\text{GeV}^2$] | $0.320$ | $0.32018$ | $6 \times 10^{-4}$ |
| $\chi_2$ [dimensionless] | $1.852$ | $1.85232$ | $2 \times 10^{-4}$ |
| $T_I^{2\text{fl}} / \Lambda_{\overline{\text{MS}}}$ ($n_1 = 0.1 n_1(0)$) | $0.71$ | $0.71245$ | $3 \times 10^{-3}$ |
| $\mu_I^{2\text{fl}} / \Lambda_{\overline{\text{MS}}}$ ($n_1 = 0.1 n_1(0)$) | $2.44$ | $2.44214$ | $9 \times 10^{-4}$ |
| $T_I^{3\text{fl}} / \Lambda_{\overline{\text{MS}}}$ | $0.74$ | $0.73960$ | $5 \times 10^{-4}$ |
| $\mu_I^{3\text{fl}} / \Lambda_{\overline{\text{MS}}}$ | $2.22$ | $2.22423$ | $2 \times 10^{-3}$ |

At this DIGA vacuum point, the $|Q|=2$ share of $m_{\eta,0}^2$ and of the frozen-condensate curvature $K_{\text{anom}} = V_{\text{anom}}''(0) = \frac{1}{4}m_{\eta,0}^2 f_\pi^2$ is only **$4.77\%$** ($b_{\text{frozen}} = 0.04765$), and the share of the frozen-field anomalous energy $|V_{\text{anom}}(0)|$ is **$1.24\%$** — far below dominance. Because the massless model has $\chi_{\text{top}}^{\text{tree}} = 0$ (Theorem 4(2)), $b_{\text{frozen}} = 0.04765$ is **not** a charge-two fraction of a topological charge distribution measured in two-flavor QCD.

### 5.2 Exact Touchard-polynomial SCI checks for arXiv:2003.13876 (Rennecke, PRR 2, 033359 (2020))

From `hitopthet.tex` Eq. `(eq:FullFree)` and App. B, $b_2^{\text{SCI}}(z) = -\frac{1}{12}\widetilde T_4(z)/\widetilde T_2(z)$ where $\widetilde T_2(z) = 1 + 3z + z^2$, $\widetilde T_4(z) = 1 + 15z + 25z^2 + 10z^3 + z^4$, and $\widetilde T_6(z) = 1 + 63z + 301z^2 + 350z^3 + 140z^4 + 21z^5 + z^6$ (`data/sci_touchard_check.json`).

| $\widehat Z_1$ | $b_2^{\text{SCI}}$ | Naive $y / n_2$ | Bracket $n_2^{\text{low}} / n_2$ | Bracket valid? |
|---:|---:|---:|---:|---|
| 0.00 | $-0.08333$ ($-1/12$) | $1.0000$ | $1.0000$ | yes |
| 0.05 | $-0.13115$ | $1.1586$ | $0.9875$ | yes |
| 0.10 | $-0.17553$ | $1.3413$ | $0.9469$ | yes |
| 0.50 | $-0.48333$ | $3.7434$ | $-1.8414$ | yes |
| 1.00 | $-0.86667$ | $10.6466$ | $-18.2125$ | yes |

Theorem 1's bracket holds identically for every $\widehat Z_1 \ge 0$; at small $\widehat Z_1 = 0.05$ it pins $n_2$ tightly to $[0.9875, 1.1586]\,n_2$, whereas at $\widehat Z_1 = 1$ naive $y$ overestimates $n_2$ by **$10.65\times$** due to $|Q| \ge 3$ overtones.

### 5.3 Continuum quenched $SU(N_c)$ lattice QCD (arXiv:0705.2352, PRD 76, 094510 (2007); arXiv:2012.14000, JHEP 03 (2021) 111)

Earlier Neuberger-index lattice simulations in $SU(3)$ Yang–Mills theory by Giusti, Petrarca, and Taglienti (Phys. Rev. D **76**, 094510 (2007), arXiv:0705.2352) already excluded the single-charge dilute instanton gas form $F^{\text{Inst}}(\theta) = -VA(\cos\theta - 1)$, measuring $\langle Q^4\rangle^{\text{con}}/\langle Q^2\rangle = 0.30(11)$ (finest lattice $\mathrm{A}_3$: $0.30(5)$ stat., combined in quadrature with the $\mathrm{A}_1$–$\mathrm{B}_1$ finite-volume difference $0.10$) vs. the instanton value $1$ — algebraically identical to $b_2 = -0.0250(92)$ vs. $-1/12 \approx -0.08333$ ($6.4\sigma$ exclusion). The subsequent higher-precision continuum $SU(N_c)$ determinations of Bonanno, Bonati, and D'Elia (arXiv:2012.14000, Table 1) are consistent with that result and strengthen the exclusion across $N_c = 3, 4, 6$:

| $N_c$ | $\chi/\sigma^2$ | $b_2$ (lattice) | Dilute int. ($b_2 \le -1/12$) | Dilute $1/N_c$ frac. ($-1/(12 N_c^2)$) |
|---:|---:|---:|---:|---:|
| 3 | $0.0289(13)$ | $-0.0216(15)$ | $-0.08333$ (refuted) | $-0.00926$ |
| 4 | $0.02499(54)$ | $-0.01240(96)$ | $-0.08333$ (refuted) | $-0.00521$ |
| 6 | $0.02214(69)$ | $-0.0042(10)$ | $-0.08333$ (refuted) | $-0.00231$ |

Large-$N_c$ fit: $\bar b_2 = -0.193(10)$ (vs. $-1/12 \approx -0.08333$ for dilute $1/N_c$ fractional instantons, a factor of $2.32\times$ indicating a **dense/interacting** fractional-instanton liquid, consistent with arXiv:2610.00472). At $N_c = 3$, LO degenerate $N_f = 2$ $\chi$PT gives $b_2 = -1/48 \approx -0.02083$ (nearly identical numerically to quenched $-0.0216(15)$!). Note also the $N_f = 2+1$ eLSM studies (arXiv:2410.08185, 2601.03710), which show that vacuum masses and decay widths only constrain the effective combination $\xi_{\text{eff}} = \xi_1 + \xi_1^1(\phi_N^2+\phi_S^2)/2 + \xi_2\phi_N^2\phi_S/\sqrt{2}$ (e.g. $\xi_2$-only fits give $\chi^2_{\text{red}} = 2.23$ vs. $2.09$ for $\xi_1$-only), confirming that vacuum hadron phenomenology alone cannot fix $\chi_2$.

### 5.4 Minor Primary-Source Discrepancies Documented

1. **arXiv:1910.14052 App. B (`myriad.tex` lines 1615–1618):** `eq:symmasses2` has flipped signs on $\chi_1$ and the $\bar\sigma^2$ terms (see Theorem 4(1)), though the subsequent solved equations `eq:sigmavev2` and `eq:bromasses2` are **exact**. Also, the overlap integral $\mathcal{I}_{N_f}$ integrates $|R_{12}|$ over all of $\mathbb{R}^4$ including $|R_{12}| \lesssim \rho_i$ where the SCI expansion fails.
2. **arXiv:2003.13876 Sec. II.A (`hitopthet.tex` line 542):** $c_{N_f}$ is printed as $\pi^2(N_f+1)!(2N_f-1)!/(3N_f-3)!$, whereas direct evaluation of $\int d^4 R\, R^{2N_f}/(R^2+1)^{3N_f} = \pi^2 B(N_f+2, 2N_f-2)$ gives $\pi^2(N_f+1)!(2N_f-3)!/(3N_f-1)!$, matching arXiv:1910.14052 Eq. `(eq:OINf)` to machine precision (`data/diga_2020_check.json`). At $N_f = 2, 3, 4$, line 542 exceeds the exact integral by exact factors of **$120, 1120, 4620$**. (This does not alter `b_2^{\text{SCI}}`, because $\bar c_{N_f}\bar\rho^4$ is subsequently replaced by $\Lambda^{-4}$.)
3. **arXiv:2610.00472 Sec. IV (`frac.tex` line 1051):** The prose cites "Bonanno, D'Elia, and Verzichelli" for `Bonanno:2020hht`, whereas the actual authors of arXiv:2012.14000 (JHEP 03 (2021) 111) are **C. Bonanno, C. Bonati, and M. D'Elia**.

---

## 6. Repaired Solver (`solve_fixed.cpp.gz`), CPU Verification, and Controls

`solve_fixed.cpp` compiles cleanly under `g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -fopenmp` and fixes every numerical and software defect cataloged in Section 2.1: standard C++17 headers only, removal of dead `Nt`/`G`/`pi`, strict CLI/IO validation, `SplitMix64` seed mixing, `long long` Poisson variates, exact `__int128` zero-mean raw $k_4$ (parity/cancellation), exact unbiased Fisher central $k_2, k_4, k_6$ in 80-bit `long double` (unbiased for any $\mathbb{E}[Q]$), and Neumaier-compensated two-pass block mean/SE/skewness (zero `max(0., ...)` masking).

### 6.1 Exact parity audit across all 32,768 rows (`data/parity_0.json`–`parity_3.json`)

Using the identical `mt19937_64` seed and draw sequence as `archive/solve.cpp`, `solve_fixed` ran all four 8,192-row shards in ~1.6–2.1 s each on a 128-core CPU node and reproduced the archived integer counts and Studentized means verbatim, while simultaneously computing exact `__int128` raw $k_4$, exact unbiased Fisher central $k_2, k_4, k_6$, and Neumaier two-pass SE:

| Shard | $V$ | `neg_c2` orig / cent | `se_clamp_hits` | $\max$ rel. `double` vs `__int128` $k_4$ | $\overline{z_{c2}}$ orig / cent | $\hat n_3 \pm \text{SE}$ |
|---:|---:|---|---:|---:|---|---|
| 0 | 20 | 68 / 68 | 0 | $8.69 \times 10^{-16}$ | $-0.06408$ / $-0.06408$ | $(-0.89 \pm 5.58) \times 10^{-7}$ |
| 1 | 40 | 72 / 71 | 0 | $3.47 \times 10^{-15}$ | $-0.03667$ / $-0.03650$ | $(+0.66 \pm 1.15) \times 10^{-6}$ |
| 2 | 80 | 100 / 98 | 0 | $1.42 \times 10^{-14}$ | $-0.06621$ / $-0.06595$ | $(-6.50 \pm 2.71) \times 10^{-6}$ |
| 3 | 160 | 143 / 142 | 0 | $5.68 \times 10^{-14}$ | $-0.04731$ / $-0.04724$ | $(-3.50 \pm 7.61) \times 10^{-6}$ |

Across the archive's moderate $\lambda \le 14.39$, `se_clamp_hits = 0` and `double` cancellation reaches only $5.7 \times 10^{-14}$ (growing by $4\times$ every time $V$ doubles, matching $\propto 3 N \lambda$). Point differences $\hat n_2^{\text{cent}} - n_2^{\text{true}}$, $\hat b_2 - b_2^{\text{true}}$, and $\hat n_3$ are all consistent with zero within statistics.

### 6.2 Extended dominance scan $b \in [0, 1]$ and volume-variance scan (`data/scan.json`)

Each point uses $B = 2048$ blocks $\times$ $N = 4096$ samples ($N_{\text{tot}} = 8.39 \times 10^6$ draws; $\chi = 1$). Across all 18 points of `b_scan` ($b \in \{0, 0.1, 0.25, 0.3, 0.5, 0.6, 0.75, 0.85, 1.0\}$ at $\lambda = 0.5, 2.0$), `solve_fixed` recovers $n_2^{\text{true}} = b\chi/4$, $n_2^{\text{low}} = n_2^{\text{true}}$, $n_3 = 0$, and $b_2^{\text{true}} = -(1+3b)/12$ cleanly across **both** dominance thresholds ($b = 0.5$ and $b = 0.8$).

Across `lambda_scan` ($\lambda \in [0.05, 50]$ at $b = 0.25$ and $b = 0.60$), empirical SNR peaks right at Theorem 3's predicted cubic optimum ($\lambda_*(0.25) = 0.2551$, $\lambda_*(0.60) = 0.3157$) and collapses inversely with $\lambda$ at large volume:

| $\lambda$ | $b=0.25$: $\mathrm{SNR}_{\text{emp}} / \mathrm{SNR}_{\text{thy}}$ | `var_r` | $b=0.60$: $\mathrm{SNR}_{\text{emp}} / \mathrm{SNR}_{\text{thy}}$ | `var_r` |
|---:|---|---:|---|---:|
| 0.05 | 104.71 / 117.72 | 1.2639 | 173.59 / 181.41 | 1.0921 |
| 0.10 | 126.85 / 135.51 | 1.1412 | 199.45 / 209.35 | 1.1017 |
| 0.20 | 149.74 / 144.72 | 0.9342 | 221.22 / 225.81 | 1.0419 |
| 0.30 | 145.42 / 145.11 | 0.9958 | 223.98 / 228.97 | 1.0451 |
| 0.50 | 140.43 / 139.89 | 0.9924 | 236.05 / 225.65 | 0.9139 |
| 1.00 | 123.89 / 122.76 | 0.9817 | 208.80 / 207.55 | 0.9880 |
| 5.00 | 59.14 / 58.35 | 0.9734 | 115.06 / 116.69 | 1.0286 |
| 25.00 | 16.07 / 16.06 | 0.9978 | 35.50 / 36.48 | 1.0561 |
| 50.00 | 8.58 / 8.43 | 0.9654 | 20.01 / 19.64 | 0.9638 |

*Heavy-tail variance caveat at small $\lambda$:* Independent exact-PMF evaluation at $(\lambda, b) = (0.05, 0.25)$ confirms $\mathcal{A}_{\text{PMF}} = 0.851212500000000 = \mathcal{A}_{\text{poly}}$ to relative error $5.2 \times 10^{-16}$. The elevated empirical variance ratio `1.2639` at $\lambda = 0.05$ reflects ultra-heavy-tailed block fluctuations: the single-draw excess kurtosis of $\varphi(Q)$ is $29{,}004$ ($7.08$ after averaging $N = 4096$ draws), where rare $|Q| \ge 4$ events (expected $24.6$ across $2048 \times 4096$ draws; a single $|Q| = 6$ event shifts one block by $+0.513$, over $21\sigma$, inflating sample variance by $+0.217$).

### 6.3 Seven adversarial and diagnostic controls (`data/controls.json`)

1. **$|Q|=3$ contamination ($n_1 = 0.8, n_2 = 0, n_3 = 0.05$):** Naive $(\hat k_4 - \hat k_2)/12 = 0.3014 \pm 0.0038$ ($79\sigma$ false positive; Theorem 1 predicts $6 n_3 = 0.3000$), whereas Theorem 1's bracket gives $n_2^{\text{low}} = 0.0079 \pm 0.0215$ (consistent with $0$) and $\hat n_3 = 0.0489 \pm 0.0040$ (consistent with $0.05$).
2. **Fractional-charge $Q \in \mathbb{Z}/3$ falsification ($n_f = 9, \chi_{\text{top}} = 1$):** $\hat y = -0.07361 \pm 0.00050$ (exact $-2/27 = -0.07407$, $147\sigma$ negative) and $\hat b_2 = -0.00964 \pm 0.00049$ (exact $-1/108 = -0.00926$), directly falsifying the integer compound-Skellam model.
3. **Nonzero-mean / frozen-drift bias ($Q_{\text{shift}} = +2, \lambda = 1, b = 0.2, \kappa_4 = 1.6$):** Raw $\hat k_4^{\text{raw}} = -30.356 \pm 0.064$ (exact Theorem 3(1) prediction $1.6 - 2 \times 2^4 = -30.400$; $\hat y^{\text{raw}} = -2.946 \pm 0.006$, a $-59\times$ sign-flipped bias!), whereas central Fisher $\hat k_4 = +1.6085 \pm 0.0179$ and $\hat y^{\text{cent}} = +0.0508 \pm 0.0014$ (true $+0.0500$) remain strictly unbiased.
4. **Autocorrelated topological freezing ($p_{\text{stay}} = 0.90, \tau_{\text{int}} = 19, N_{\text{sub}} = 64, B_{\text{sub}} = 64$, 512 chains):** Short blocks produce **both** severe negative finite-block bias ($\overline{\hat y} = -0.1029$ vs. true $+0.0625$ — a sign flip mimicking $b_2 > -1/12$!) and inter-block SE underestimation ($1.22\times$), collapsing naive 95% CI coverage from $95\%$ to **$3.5\%$** (`0.0352`).
5. **High-$\lambda$ `double` catastrophic cancellation ($N = 65{,}536$):** Relative error of `archive/solve.cpp`'s `double` raw $k_4$ vs. exact `__int128` grows steadily from $8.22 \times 10^{-16}$ ($\lambda = 14.4$, $0.87$ digits lost) to $2.72 \times 10^{-15}$ ($\lambda = 10^3$, $1.39$ digits), $1.68 \times 10^{-14}$ ($\lambda = 10^5$, $2.18$ digits), and $1.67 \times 10^{-11}$ ($\lambda = 2 \times 10^6$, **$5.18$ digits lost**: `double` $-2062364073.16$ vs. exact $-2062364073.19$).
6. **One-pass `se()` catastrophic cancellation ($10^8 + \mathcal{N}(0,1), B = 64$):** `raw_var_one_pass = -12.0`, silently clamped to `se_orig_one_pass = 0.0` ($100\%$ relative error), whereas Neumaier two-pass gives `se_two_pass = 0.114389`.
7. **Studentized skewness $B^{-1/2}$ scaling ($\lambda = 0.05, b = 0.05, N = 4096, \gamma_1 = 1.5210$, pool of $262{,}144$ blocks):** Empirical $\overline{T_B}$ tracks Edgeworth $-\gamma_1/(2\sqrt{B})$ across $B = 16, 64, 256$:
   - $B = 16$: $-0.1665 \pm 0.0089$ (Edgeworth $-0.1901$)
   - $B = 64$: $-0.0852 \pm 0.0161$ (Edgeworth $-0.0951$)
   - $B = 256$: $-0.0374 \pm 0.0311$ (Edgeworth $-0.0475$)

---

## 7. Complete Disclosure of Approximations, Scaling, Noise, Cutoffs, Drift, and Open Gaps

1. **No QCD gauge ensembles or dynamical fermions:** The entire computational archive and repaired solver simulate synthetic compound-Poisson topological charge distributions. Zero continuum limit ($a \to 0$), zero chiral limit ($m_q \to 0$), zero fermion determinant, and zero sign-problem treatment are performed.
2. **No physical $\chi_2(T, \mu)$ matching:** Tree-level linear sigma model matching (Theorem 4) omits loop/FRG renormalization of $\chi_i^{(j,k)}$, higher-order terms $\xi_i^{(j,k)}$, and fractional determinants $(\det\Phi)^{j/3}$ argued to operate below $T_\chi$ in arXiv:2610.00472.
3. **Strong-coupling breakdown in the DIGA baseline:** At the two-loop peak $\rho_*\Lambda = 0.49945$, $\alpha_s = 0.7547$ ($g^2 = 9.4834$); the one-loop vs. two-loop change shifts $\chi_2$ by $2.186\times$ (and $\kappa_2$ by $6.30\times$ at fixed $M$), and the ansatz omits nonperturbative instanton-anti-instanton interactions, confinement cutoffs, and the incomplete one-loop determinant at $\mu \ne 0$.
4. **Statistical & finite-sample limitations in the benchmark:** Finite block size $B = 64$ creates skewness bias $-\gamma_1/(2\sqrt{B}) \approx -0.054$; raw-moment $\hat k_4^{\text{raw}}$ fails under any $\mathbb{E}[Q] \ne 0$ drift; naive block SE collapses under topological freezing ($\tau_{\text{int}} \gg 1$); and the archive omits $\kappa_6$, leaving $|Q| \ge 3$ contamination undetected.
5. **What remains open in PC-3736:** A genuine full solution requires (i) nonperturbative lattice QCD or validated functional-RG extraction of the coarse-grained charge distribution $P_{\mathcal{V}_\chi}(Q)$ (with controlled $a \to 0$, $V \to \infty$, and autocorrelation times) at fixed physical matching volume $\mathcal{V}_\chi$ for $N_c = 3, N_f = 2$, (ii) matching to the exact chiral effective action operator basis including fractional determinants below $T_\chi$ and disentangling $\xi_1, \xi_1^{(1,1)}, \xi_2$ without tree-level degeneracies, and (iii) controlled low-$T$, nonzero-$\mu$ determination (e.g., via imaginary-$\mu$ analytic continuation, Taylor expansion, or sign-problem-free methods).
