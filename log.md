# Work Log: PC-3736

All timestamps are UTC (`2026-12-25`).

## 1. Problem Setup & Literature Retrieval (`23:08–23:12Z`)
- Read `PC-003736` verbatim from `commons_founding.json` and the local job specification (`solve.cpp`, `problem.json`, `README.md`, `stage.txt`).
- Checked GitHub issues on `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-3736` and `3736`: no prior solution or challenge issues exist for `PC-003736` (issue `#3736` pertains to `PC-8195`).
- Fetched and unpacked primary arXiv e-prints directly (HTTP 200): `1910.14052`, `2003.13876`, `2401.06130`, `2601.03710`, `2610.00472`, plus referenced primary sources `2012.14000` (Bonanno, Bonati, D'Elia 2021) and `2410.08185` (Giacosa et al. 2025).
- Audited all 5 referenced sources directly from TeX/HTML; caught exact citation/title differences and three minor source discrepancies:
  - `1910.14052` App. B `eq:symmasses2` has flipped signs on $\chi_1$ and $\bar\sigma^2$ coefficients (though solved `eq:sigmavev2` and `eq:bromasses2` are exact under canonical $\Phi = [(\sigma+i\eta)\mathbf{1} + (\vec a_0+i\vec\pi)\cdot\vec\tau]/2$).
  - `2003.13876` Eq. (542) prints $c_{N_f} = \pi^2(N_f+1)!(2N_f-1)!/(3N_f-3)!$ instead of $\pi^2(N_f+1)!(2N_f-3)!/(3N_f-1)!$ (`120x`, `1120x`, `4620x` too large at $N_f = 2, 3, 4$).
  - `2610.00472` Sec. IV prose names "Bonanno, D'Elia, and Verzichelli" for `Bonanno:2020hht`, whereas arXiv:2012.14000's authors are C. Bonanno, C. Bonati, and M. D'Elia.

## 2. Archive Audit (`23:10–23:12Z`)
- Audited `archive/solve.cpp` (31 lines) and all 32,768 rows of `archive/results_0..3.json.gz` (4 shards $\times$ 8,192 rows).
- Confirmed zero non-finite entries and zero non-positive error bars.
- Identified critical model mismatch (synthetic compound Poisson, $b < 0.3$, no QCD fields/$T$/$\mu$), dead `Nt` column (`6, 8, 10, 12`), raw-moment $\mathbb{E}[Q]=0$ assumption and `double` cancellation in `k4`, unstable one-pass `se()` with silent `max(0., ...)` clamping, rising `neg_c2` ($68 \to 72 \to 100 \to 143$) and falling `SNR > 3` ($93.5\% \to 87.0\%$) with $V$, and a $-9.43\sigma$ negative mean in Studentized $z_{c2}$ ($-0.05357 \pm 0.00568$, skewness $-0.2259$).
- Archived `solve.cpp` verbatim and deterministic `gzip -n -9` copies of `results_0..3.json`.

## 3. Analytic Theorems & Mistakes Caught (`23:12–23:15Z`)
- Derived and verified Theorems 1–5 over exact rational arithmetic (`fractions.Fraction`) and numerical quadrature.
- **Self-caught bug #1 (overlap integral check):** An initial quick beta-integral substitution wrote $(1-t)^{2N_f-4}$ instead of $(1-t)^{2N_f-3}$, producing a bogus $5\times$ mismatch against `1910.14052` Eq. (212). Corrected immediately; quadrature now matches `1910.14052` Eq. (212) to $1.3 \times 10^{-8}$ ($N_f=2$) and $\sim 10^{-16}$ ($N_f=3,4$), confirming the exact `120x/1120x/4620x` typo in `2003.13876` Eq. (542).
- **Self-caught bug #2 (optimal $\lambda_*$ objective):** Briefly wrote $\lambda / \mathcal{A}$ instead of $\lambda^2 / \mathcal{A}$ when maximizing $\mathrm{SNR}^2$ at fixed $N_{\text{tot}}$; corrected immediately and proved uniqueness via convexity of $g_b(\lambda)$ and the exact cubic $\frac{1}{3}\lambda^3 + (\frac{1}{2}+\frac{3}{2}b)\lambda^2 - \frac{b}{4} = 0$.
- **Self-caught bug #3 (`solve_fixed.cpp` parity draft):** Caught a stray `(void)U();` line and missing `__extension__` on `__int128_t` before compiling; fixed both before compilation (`-std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror`, zero warnings).
- **Self-caught bug #4 (control comment & `var_r` spike):** Initial `scan` ($B = 256$) showed `var_r = 1.62` at $(\lambda, b) = (0.05, 0.25)$ and `autocorr_freezing` showed `se_underestimation_factor = 1.22` (with huge negative block bias $-0.103$ vs $+0.0625$ and $3.5\%$ 95% CI coverage). Re-ran `scan` at $B = 2048$, updated the `autocorr_freezing` comment accurately, and verified $\mathcal{A}_{\text{PMF}} = \mathcal{A}_{\text{poly}} = 0.8512125$ to $5.2 \times 10^{-16}$ (showing that single-draw excess kurtosis of $29{,}004$ causes the residual variance scatter at $\lambda = 0.05$).
- Reproduced `1910.14052` DIGA values to 4 significant figures ($\kappa_1 = 3886.20$, $\kappa_2 = 1.8192 \times 10^8$, $M = 0.09527$, $\chi_1 = 0.32018$, $\chi_2 = 1.85232$, $T_I^{2\text{fl}} = 0.7125\Lambda$, $\mu_I^{2\text{fl}} = 2.442\Lambda$, $T_I^{3\text{fl}} = 0.7396\Lambda$, $\mu_I^{3\text{fl}} = 2.224\Lambda$).

## 4. Repaired Solver Execution on CPU Compute Nodes (`23:15–23:19Z`)
- An initial queued batch run waited in `Priority` on the shared partition; cancelled and executed directly on a 128-core interactive CPU allocation.
- First run completed all 4 parity shards (1.58–2.12 s each), initial `scan` (0.12 s), `controls` (0.86 s), and `selftest`.
- Re-ran high-statistics `scan` ($B = 2048$, $8.39 \times 10^6$ draws per point) and updated `controls`.
- Compressed `solve_fixed.cpp` deterministically with `gzip -n -9`.

## 5. Verification, Manifests, Leak Audit & Publication (`23:20Z+`)
- Built `summary.json`, `manifest.json`, `manifest.sha256`, `verify.py` (with 14 active tamper tests), `verify.sh`, and `check_output.txt`.
- Verified double byte-identical execution of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`, zero leak hits across plain and `.gz` files, `PYC_COUNT=0`, balanced `$` delimiters in all Markdown files, noreply git commit identity, public GitHub push, HTTP 200 on pinned SHA URL, and GitHub Solution Issue submission matching `submit-solution.yml`.

## 6. Revision 1 (`2026-12-26`, responding to `#8104` `pc-intake:revision-1`)
- **Theorem 4(2)–(3) and Section 5.1:** Corrected the mislabeling of $V_{\text{anom}}''(0) = \frac{f_\pi^2}{2}(\chi_1 + \chi_2 f_\pi^2) = \frac{1}{4}m_{\eta,0}^2 f_\pi^2$ as the tree-level topological susceptibility $\chi_{\text{top}}^{\text{tree}}$. Because the potential has no quark-mass term, $\Phi \to e^{-i\theta/2}\Phi$ removes $\theta$ from every term, so $\min_\Phi V(\Phi;\theta)$ is $\theta$-independent and $\chi_{\text{top}}^{\text{tree}} = 0$ (with a small degenerate quark mass $m_u = m_d > 0$, $\chi_{\text{top}}^{\text{tree}} = \frac{f_\pi^2}{4}\frac{m_\pi^2 m_{\eta,0}^2}{m_\pi^2 + m_{\eta,0}^2} \approx \frac{1}{4}m_\pi^2 f_\pi^2$, matching Theorem 2(3)). Renamed $V_{\text{anom}}''(0)$ to the **frozen-condensate curvature** $K_{\text{anom}}$, stated explicitly that $b = \chi_2 f_\pi^2/(\chi_1 + \chi_2 f_\pi^2)$ is **not** the charge-two fraction of a topological charge distribution measured in two-flavor QCD, and kept $b > 1/2$ as a statement about the $m_{\eta,0}^2$ (and $K_{\text{anom}}$) share and $b > 4/5$ as a statement about the frozen-field anomalous energy $|V_{\text{anom}}(0)|$. Renamed corresponding JSON keys in `data/diga_2020_check.json` and `summary.json`.
- **Theorem 2(4) and Section 5.3:** Opened `arXiv:0705.2352` directly (L. Giusti, S. Petrarca, and B. Taglienti, Phys. Rev. D **76**, 094510 (2007), TeX source `Q4.tex` and abstract), cited its result $\langle Q^4\rangle^{\text{con}}/\langle Q^2\rangle = 0.30(11)$ (equivalently $b_2 = -0.0250(92)$ vs. $-1/12$, algebraically the same test as $b_2 > -1/12$), credited the lattice exclusion of the single-charge dilute instanton gas as an earlier result, and stated clearly what Theorem 2(4)–(5) adds: the extension to arbitrary dilute gases of multiple integer charges with non-negative weights ($\Delta Z_Q \ge 0$, $Q \in \mathbb{Z}_{\ge 1}$) and the hybrid fractional+integer mixture bound.
- **Minor housekeeping fixes noticed during audit:** Updated the `b = 0.60` row of the optimal-$\lambda$ table in `proof.md` from `0.0793 | 1,432` to `0.0791 | 1,439` to match `data/theorem_exact_checks.json`, and updated the tamper-test count in `README.md` (`12` $\to$ `16`).
- **Verification regression tests:** Added exact $U(1)_A$ invariance, frozen-condensate curvature finite-difference, small-$m_q$ minimization, `arXiv:0705.2352`, and multi-charge integer-gas checks plus two new active tamper tests (`T15_theorem2_giusti_2007_b2`, `T16_theorem4_massless_chi_top_nonzero`) to `verify.py` (16/16 rejected). Regenerated `manifest.json`, `manifest.sha256`, and `check_output.txt`, and re-verified on Slurm CPU.
