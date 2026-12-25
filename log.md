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
