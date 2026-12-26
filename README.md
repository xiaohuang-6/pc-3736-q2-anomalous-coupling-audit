# PC-3736: Audit, Exact Cumulant Theorems, and Repaired Benchmark for `|Q|=2` Anomalous Couplings

> **Honest scope (`Partial result`).** This repository does **not** solve the open nonperturbative
> QCD problem posed in **PC-3736** (`PC-003736`): matching the charge-two anomalous coupling
> $\chi_2(T,\mu)$ in full $N_c = 3$, $N_f = 2$ QCD at low temperature and nonzero quark chemical
> potential, nor determining the nonperturbative coarse-grained topological charge distribution
> $P_{\mathcal{V}_\chi}(Q)$ in the QCD vacuum. Instead, it provides:
>
> 1. A **complete line-by-line audit** of the precomputed synthetic compound-Poisson benchmark
>    (`archive/solve.cpp` and all 32,768 rows across `archive/results_0.json.gz`–`results_3.json.gz`).
> 2. **Five rigorous theorems/propositions** with explicit assumptions covering cumulant–cluster
>    inversion and $|Q| \ge 3$ contamination, fractional-charge sign reversal, extension of earlier
>    lattice exclusions of the dilute instanton gas (e.g. arXiv:0705.2352) to arbitrary non-negative
>    integer-charge gases with a hybrid mixture bound, exact variance and optimal coarse-graining
>    volume $\lambda_*(b)$ for $(\hat\kappa_4 - \hat\kappa_2)/(12V)$, exact $N_f = 2$ chiral effective
>    action condensate matching (distinguishing the frozen-condensate curvature
>    $K_{\text{anom}} = V_{\text{anom}}''(0) = \frac{1}{4}m_{\eta,0}^2 f_\pi^2$ from
>    $\chi_{\text{top}}^{\text{tree}} = 0$ in the massless model) and dominance thresholds for
>    $m_{\eta,0}^2$ and $|V_{\text{anom}}(0)|$, and the exact low-$T$, low-$\mu$ quadratic expansion
>    of the dilute instanton gas baseline of arXiv:1910.14052.
> 3. **Primary-source literature audits** (direct TeX-source verification of arXiv:0705.2352,
>    1910.14052, 2003.13876, 2401.06130, 2410.08185, 2601.03710, 2610.00472, and 2012.14000),
>    including exact reproduction of published numerical benchmarks and documentation of minor source
>    typos.
> 4. A **repaired, warning-free C++17 solver** (`solve_fixed.cpp.gz`) verified across full parity,
>    extended dominance regime $b \in [0, 1]$, optimal-volume SNR scaling, and seven adversarial
>    controls (higher-$|Q|$ contamination, fractional-charge falsification, nonzero-mean drift,
>    autocorrelated freezing, high-$\lambda$ double cancellation, one-pass SE cancellation, and
>    Studentized skewness $B^{-1/2}$ scaling).

## Quick Verification

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

`verify.py` uses only the Python standard library and runs:
- archive SHA-256 integrity checks and full 32,768-row statistical audit on `archive/results_0..3.json.gz`;
- exact rational/numerical checks of Theorems 1–5 and every literature benchmark in `data/*.json`;
- optional deterministic `g++` compile + `--mode selftest` verification of `solve_fixed.cpp.gz`
  in a temporary directory (zero warnings under `-std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror`);
- consistency checks linking `summary.json`, `manifest.json`, and `manifest.sha256`;
- **16 tamper tests** mutating in-memory copies of archive data, theorem constants, literature values,
  parity/control outputs, and SHA-256 manifests to confirm every check actively rejects corruption.

## Repository Layout

- `proof.md` — full mathematical proofs, archive audit, convention dictionary, literature comparisons,
  disclosed limitations, and open gaps.
- `archive/solve.cpp` — verbatim original benchmark source.
- `archive/results_0.json.gz` … `archive/results_3.json.gz` — deterministic gzip archives of the four
  original 8,192-row shards (32,768 rows total).
- `solve_fixed.cpp.gz` — deterministic gzip archive of the repaired C++17 OpenMP solver.
- `data/archive_audit.json` — full statistical audit of the four original shards.
- `data/diga_2020_check.json` — numerical reproduction of arXiv:1910.14052 App. B & D, overlap
  integral audit, and low-$T$, low-$\mu$ expansion.
- `data/sci_touchard_check.json` — exact Touchard-polynomial SCI checks for arXiv:2003.13876.
- `data/literature_b2.json` — earlier $SU(3)$ lattice exclusion from arXiv:0705.2352, continuum
  quenched $SU(N_c)$ $b_2$ benchmarks from arXiv:2012.14000, LO $N_f = 2$ $\chi$PT, and two-population
  mixture bounds.
- `data/theorem_exact_checks.json` — exact `Fraction` polynomial checks, cubic $\lambda_*(b)$ roots,
  and exact self-test values.
- `data/parity_0.json` … `data/parity_3.json`, `data/scan.json`, `data/controls.json` — outputs of
  the compiled `solve_fixed` executable.
- `summary.json` — consolidated machine-readable summary.
- `manifest.json`, `manifest.sha256` — SHA-256 digests of all bundled files.
- `verify.py`, `verify.sh`, `check_output.txt` — deterministic standalone checker and reference output.
- `log.md` — chronological research, audit, failure/fix, and verification log.
- `LICENSE` — CC BY 4.0 (text/data) and Apache-2.0 (code).

## Primary Sources Opened Directly

- L. Giusti, S. Petrarca, and B. Taglienti, *Theta dependence of the vacuum energy in the SU(3) gauge theory from the lattice* (Phys. Rev. D **76**, 094510 (2007)), [arXiv:0705.2352](https://arxiv.org/abs/0705.2352).
- R. D. Pisarski and F. Rennecke, *The Myriad Uses of Instantons* (published as *Multi-instanton contributions to anomalous quark interactions*, Phys. Rev. D **101**, 114019 (2020)), [arXiv:1910.14052](https://arxiv.org/abs/1910.14052).
- F. Rennecke, *Higher topological charge in the QCD vacuum and axion cosmology* (Phys. Rev. Res. **2**, 033359 (2020)), [arXiv:2003.13876](https://arxiv.org/abs/2003.13876).
- C. Bonanno, C. Bonati, and M. D'Elia, *Large-$N$ $SU(N)$ Yang-Mills theories with milder topological freezing* (JHEP **03** (2021) 111), [arXiv:2012.14000](https://arxiv.org/abs/2012.14000).
- R. D. Pisarski and F. Rennecke, *The chiral phase transition and the axial anomaly* (published as *Conjectures about the Chiral Phase Transition in QCD from Anomalous Multi-Instanton Interactions*, Phys. Rev. Lett. **132**, 251903 (2024)), [arXiv:2401.06130](https://arxiv.org/abs/2401.06130).
- F. Giacosa, G. Kovács, P. Kovács, R. D. Pisarski, and F. Rennecke, *Anomalous $U(1)_A$ couplings and the Columbia plot* (Phys. Rev. D **111**, 016014 (2025)), [arXiv:2410.08185](https://arxiv.org/abs/2410.08185).
- F. Giacosa, G. Kovács, P. Kovács, R. D. Pisarski, and F. Rennecke, *Chiral anomaly: from vacuum to Columbia plot* (2026), [arXiv:2601.03710](https://arxiv.org/abs/2601.03710).
- R. D. Pisarski, *Fractional anomalous determinants and the chiral phase transition* (2026), [arXiv:2610.00472](https://arxiv.org/abs/2610.00472).
