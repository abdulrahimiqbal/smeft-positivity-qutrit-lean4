# Track P3 Unfolded Multi-Channel Scattering, SMEFT & Quantum-Information Dossier

**Local Official HEPData Archives:** `23` tarballs (`2.90 MB` total — 100% local, zero Colab, zero raw ROOT).  
**Loader API:** `from cern_tb.p3_smatrix_data import load_all_p3_benchmarks, FUNDAMENTAL_SM_CONSTANTS, load_yaml_table, two_qubit_qi_invariants, build_ttbar_3x3_matrix`

## Regime 1 — Electroweak Diboson / Spin-1 Qutrit Scattering & Dim-8 aQGC Positivity

### 1A. ATLAS 2026 Combined Quartic Gauge EFT (`ins3131531`, `arXiv:2603.18630`, 17 Dim-8 Operators in TeV⁻⁴)
| Operator | Obs 95% CL (No Unit.) | Obs 68% CL (No Unit.) | Obs 95% CL (1.5 TeV Unit.) |
| :--- | :---: | :---: | :---: |
| `M0` | `[-1.15, +1.14]` | `[-0.747, +0.731]` | `[-4.73, +4.62]` |
| `M1` | `[-3.24, +3.24]` | `[-2.16, +2.13]` | `[-11.4, +11.3]` |
| `M2` | `[-1.37, +1.38]` | `[-0.804, +0.789]` | `[-7.43, +7.45]` |
| `M3` | `[-2.68, +2.69]` | `[-1.35, +1.39]` | `[-15.3, +16.1]` |
| `M4` | `[-2.05, +2.07]` | `[-1.19, +1.19]` | `[-8.75, +8.77]` |
| `M5` | `[-2.15, +2.13]` | `[-1.11, +1.11]` | `[-9.71, +9.33]` |
| `M7` | `[-5.22, +5.17]` | `[-3.51, +3.52]` | `[-19.2, +17.9]` |
| `S02` | `[-3.46, +3.46]` | `[-2.52, +2.5]` | `[-7.66, +7.58]` |
| `S1` | `[-7.37, +7.1]` | `[-5.17, +5.1]` | `[-20.2, +19.8]` |
| `T0` | `[-0.0937, +0.0829]` | `[-0.0498, +0.0408]` | `[-0.872, +0.677]` |
| `T1` | `[-0.103, +0.0999]` | `[-0.0601, +0.0484]` | `[-0.684, +0.705]` |
| `T2` | `[-0.239, +0.213]` | `[-0.134, +0.102]` | `[-1.82, +1.52]` |
| `T5` | `[-0.0849, +0.0966]` | `[-0.0401, +0.0504]` | `[-0.957, +0.904]` |
| `T6` | `[-0.245, +0.248]` | `[-0.124, +0.127]` | `[-1.76, +1.83]` |
| `T7` | `[-0.313, +0.338]` | `[-0.155, +0.18]` | `[-3.11, +3.91]` |
| `T8` | `[-0.0585, +0.0585]` | `[-0.0295, +0.0296]` | `[-0.782, +0.782]` |
| `T9` | `[-0.123, +0.124]` | `[-0.0621, +0.0629]` | `[-1.55, +1.55]` |

### 1B. Diboson Joint & Single Polarization Fractions (ATLAS + CMS 13 TeV)
- **ATLAS 2023 $W^\pm Z$ Joint Polarization (`ins2183192`, `arXiv:2211.09435`):** $f_{00} = 0.067 \pm 0.010$, $f_{0T} = 0.110 \pm 0.029$, $f_{T0} = 0.179 \pm 0.023$, $f_{TT} = 0.644 \pm 0.032$ (note: $f_{00} / (f_{00}+f_{0T})(f_{00}+f_{T0}) = 1.539$ — non-factorizing spin-1 correlation!).
- **ATLAS 2023 $ZZ \to 4\ell$ Longitudinal Pair (`ins2709671`, `arXiv:2310.04350`):** $\sigma_{Z_L Z_L} = 2.45 \pm 0.60\text{ fb}$ (`4.3σ` observed).
- **CMS 2022 $W^\pm Z$ Single-Boson Helicity (`ins1949191`, `arXiv:2110.11231`):**
  - `$f_{0}^{W}$, inclusive`: `+0.322 ± 0.079` (theory preds: {'POWHEG': 0.247, 'MATRIX, NNLO QCD x NLO EWK': 0.248})
  - `$f_{LR}^{W}$, inclusive`: `+0.183 ± 0.032` (theory preds: {'POWHEG': 0.209, 'MATRIX, NNLO QCD x NLO EWK': 0.21})
  - `$f_{0}^{W}$, plus`: `+0.358 ± 0.098` (theory preds: {'POWHEG': 0.2294, 'MATRIX, NNLO QCD x NLO EWK': 0.237})
  - `$f_{LR}^{W}$, plus`: `+0.288 ± 0.042` (theory preds: {'POWHEG': 0.305, 'MATRIX, NNLO QCD x NLO EWK': 0.293})
  - `$f_{0}^{W}$, minus`: `+0.361 ± 0.123` (theory preds: {'POWHEG': 0.2782, 'MATRIX, NNLO QCD x NLO EWK': 0.268})
  - `$f_{LR}^{W}$, minus`: `+0.010 ± 0.052` (theory preds: {'POWHEG': 0.056, 'MATRIX, NNLO QCD x NLO EWK': 0.076})
  - `$f_{0}^{Z}$, inclusive`: `+0.245 ± 0.024` (theory preds: {'POWHEG': 0.2583, 'MATRIX, NNLO QCD x NLO EWK': 0.253})
  - `$f_{LR}^{Z}$, inclusive`: `-0.038 ± 0.078` (theory preds: {'POWHEG': -0.116, 'MATRIX, NNLO QCD x NLO EWK': -0.12})
- **CMS 2022 $W^\pm Z$ Dim-6 aTGC (`ins1949191`):** `$c_{w}/\Lambda^2$` obs 95% `[-2.5, +0.3]` (best `-1.3`); `$c_{www}/\Lambda^2$` obs 95% `[-1, +1.2]` (best `+0.1`); `$c_{b}/\Lambda^2$` obs 95% `[-43, +113]` (best `+44`); `$\tilde{c}_{www}/\Lambda^2$` obs 95% `[-0.62, +0.53]` (best `-0.03`); `$\tilde{c}_{w}/\Lambda^2$` obs 95% `[-32, +32]` (best `+0`)
- **CMS 2026 VBS Combination 4-POI (`ins3186797`, `arXiv:2608.01289`):** `SSWW` = `1.050 ± 0.145`; `OSWW` = `1.110 ± 0.200`; `WZ` = `1.210 ± 0.265`; `ZZ` = `1.150 ± 0.405`

## Regime 2 — Top-Quark $3\times 3$ Spin-Density Matrix & Quantum Information (ATLAS + CMS 13 TeV)

### 2A. CMS TOP-23-007 (`ins2829523`, `arXiv:2409.11067`, 138 fb⁻¹) Full $3\times 3$ Quantum $C_{ij}^{\text{spin}} = \langle\sigma_i\otimes\sigma_j\rangle = -C_{ij}^{\text{CMS}}$ & QI Invariants
| $m_{t\bar{t}}$ Bin | $C_{rr}$ | $C_{nn}$ | $C_{kk}$ | $C_{rk}+C_{kr}$ | $D=\text{Tr}(C)/3$ | Concurrence $\mathcal{C}$ | Bell $M(\rho)$ | Magic $\widetilde{M}_2$ [bits] | Min Eig $\rho$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `inclusive measurement` | `-0.028` | `-0.330` | `-0.305` | `+0.208` | `-0.221` | `0.000` | `0.225` | `0.264` | `+0.080` |
| `$300 < m(t\bar{t}) < 400 $ GeV` | `-0.269` | `-0.540` | `-0.427` | `-0.038` | `-0.412` | `0.123` | `0.487` | `0.476` | `+0.071` |
| `$400 < m(t\bar{t}) < 600 $ GeV` | `+0.018` | `-0.288` | `-0.344` | `+0.305` | `-0.204` | `0.000` | `0.243` | `0.290` | `+0.059` |
| `$600 < m(t\bar{t}) < 800 $ GeV` | `+0.064` | `-0.237` | `-0.093` | `+0.258` | `-0.089` | `0.000` | `0.097` | `0.145` | `+0.113` |
| `$m(t\bar{t}) > 800 $ GeV` | `+0.202` | `-0.175` | `-0.040` | `+0.118` | `-0.005` | `0.000` | `0.082` | `0.115` | `+0.136` |
| `$300 < m(t\bar{t}) < 400 $ GeV, $|cos(\theta)| < 0.4$` | `+0.096` | `-0.155` | `-0.671` | `-0.146` | `-0.243` | `0.000` | `0.602` | `0.497` | `-0.032` |
| `$400 < m(t\bar{t}) < 600 $ GeV, $|cos(\theta)| < 0.4$` | `+0.311` | `-0.339` | `-0.232` | `+0.229` | `-0.087` | `0.000` | `0.241` | `0.340` | `+0.017` |
| `$600 < m(t\bar{t}) < 800 $ GeV, $|cos(\theta)| < 0.4$` | `+0.568` | `-0.326` | `+0.136` | `+0.274` | `+0.126` | `0.031` | `0.490` | `0.431` | `+0.035` |
| `$m(t\bar{t}) > 800 $ GeV, $|cos(\theta)| < 0.4$` | `+0.678` | `-0.661` | `+0.686` | `+0.000` | `+0.235` | `0.522` | `0.988` | `0.561` | `+0.057` |

- **CMS TOP-23-001 Dilepton Threshold (`ins2795514`):** $D = -0.480 \pm 0.027$ (`Expected = -0.467`).
- **ATLAS Nature 2024 Dilepton Threshold (`arXiv:2311.07288`, $340<m_{t\bar{t}}<380$ GeV):** $D = -0.537 \pm 0.019$ (validation $380<m_{t\bar{t}}<500$ GeV: $D = -0.202$).
- **CMS TOP-18-006 Dilepton Inclusive (`ins1742786`, `arXiv:1907.03729`):** 22 unfolded spin-density coefficients (including full $C_{ij}$ and $B_i^\pm$).

## Regime 3 — $Z\to\ell\ell$ Angular Coefficients (Lam-Tung), Higgs & Global Dim-6 SMEFT

### 3A. ATLAS 8 TeV (`ins1466778`) & CMS 2026 13 TeV (`ins3150032`, 140.1 fb⁻¹) $Z\to\ell\ell$ Angular Coefficients
- **ATLAS 8 TeV $y_Z$-integrated (23 $p_T^Z$ bins up to 600 GeV):**
  - $p_T^Z \in [0.0, 2.5]$ GeV: $A_0 = -0.0083 \pm 0.0104$, $A_2 = +0.0752 \pm 0.0141$, $A_0 - A_2 = -0.0841 \pm 0.0172$
  - $p_T^Z \in [14.9, 18.5]$ GeV: $A_0 = +0.0845 \pm 0.0104$, $A_2 = +0.0563 \pm 0.0097$, $A_0 - A_2 = +0.0277 \pm 0.0128$
  - $p_T^Z \in [32.6, 36.4]$ GeV: $A_0 = +0.2739 \pm 0.0164$, $A_2 = +0.1807 \pm 0.0190$, $A_0 - A_2 = +0.0929 \pm 0.0239$
  - $p_T^Z \in [56.4, 63.9]$ GeV: $A_0 = +0.5399 \pm 0.0142$, $A_2 = +0.4099 \pm 0.0258$, $A_0 - A_2 = +0.1299 \pm 0.0277$
  - $p_T^Z \in [132.0, 173.0]$ GeV: $A_0 = +0.8829 \pm 0.0185$, $A_2 = +0.7772 \pm 0.0560$, $A_0 - A_2 = +0.1060 \pm 0.0469$
  - $p_T^Z \in [253.0, 600.0]$ GeV: $A_0 = +0.9714 \pm 0.0408$, $A_2 = +0.7805 \pm 0.0999$, $A_0 - A_2 = +0.1912 \pm 0.0915$
- **CMS 2026 13 TeV $Z\to\mu^+\mu^-$ (`ins3150032`, `arXiv:2604.25678`):** `18` unfolded coefficient curves (`A0..A7` & `A0-A2` across $|y|<1.0$ and $1.0<|y|<2.4$ up to $p_T^Z=400$ GeV, PLUS 16 full $8\times 8$ covariance matrices!).

### 3B. CMS 2024 Global Combined Dim-6 SMEFT (`ins2835035`, Higgs + EW + Top + Jets + LEP EWPO)
Total Warsaw-basis Wilson coefficients constrained simultaneously: **64** (Linear & Linear+Quadratic 95% CL in TeV⁻²):
| Operator | Best Fit (Lin) | Obs 95% CL (Lin) | Best Fit (Lin+Quad) | Obs 95% CL (Lin+Quad) |
| :--- | :---: | :---: | :---: | :---: |
| `cjj31` | `-0.0000` | `[-0.0030, +0.0020]` | `-0.0000` | `[-0.0030, +0.0030]` |
| `chb` | `-0.0040` | `[-0.0090, +0.0010]` | `-0.0030` | `[-0.0080, +0.0010]` |
| `chg` | `+0.0020` | `[-0.0040, +0.0080]` | `+0.0020` | `[-0.0040, +0.0080]` |
| `cjj11` | `-0.0020` | `[-0.0080, +0.0050]` | `-0.0020` | `[-0.0070, +0.0080]` |
| `cuu1` | `-0.0020` | `[-0.0100, +0.0050]` | `-0.0020` | `[-0.0080, +0.0070]` |
| `chwb` | `+0.0040` | `[-0.0040, +0.0120]` | `+0.0040` | `[-0.0040, +0.0110]` |
| `chl1` | `+0.0030` | `[-0.0060, +0.0120]` | `+0.0030` | `[-0.0060, +0.0120]` |
| `cjj18` | `-0.0010` | `[-0.0100, +0.0080]` | `-0.0010` | `[-0.0100, +0.0090]` |
| `che` | `-0.0100` | `[-0.0230, +0.0030]` | `-0.0100` | `[-0.0230, +0.0030]` |
| `chl3` | `-0.0010` | `[-0.0150, +0.0130]` | `-0.0010` | `[-0.0150, +0.0130]` |
| `chw` | `-0.0110` | `[-0.0260, +0.0030]` | `-0.0110` | `[-0.0240, +0.0030]` |
| `chj3` | `-0.0040` | `[-0.0190, +0.0120]` | `-0.0040` | `[-0.0190, +0.0120]` |
| `cuu8` | `-0.0070` | `[-0.0290, +0.0160]` | `-0.0070` | `[-0.0240, +0.0200]` |
| `cll1` | `+0.0050` | `[-0.0270, +0.0360]` | `+0.0050` | `[-0.0270, +0.0360]` |
| `cud1` | `+0.0010` | `[-0.0310, +0.0320]` | `-0.0500` | `[-0.0700, +0.0210]` |
| `cju8` | `-0.0180` | `[-0.0540, +0.0180]` | `-0.0170` | `[-0.0450, +0.0200]` |
| `chdd` | `-0.0480` | `[-0.0850, -0.0110]` | `-0.0490` | `[-0.0860, -0.0120]` |
| `chq3` | `+0.0020` | `[-0.0380, +0.0420]` | `+0.0020` | `[-0.0380, +0.0420]` |
| `chq1` | `+0.0020` | `[-0.0380, +0.0420]` | `+0.0020` | `[-0.0380, +0.0420]` |
| `cud8` | `-0.0030` | `[-0.0520, +0.0460]` | `-0.0040` | `[-0.0450, +0.1600]` |
| `cbhre` | `+0.0380` | `[-0.0090, +0.0900]` | `+0.0350` | `[-0.0090, +0.0770]` |
| `cjj38` | `-0.0470` | `[-0.1100, +0.0120]` | `-0.0120` | `[-0.0220, +0.0250]` |

### 3C. CMS 2026 Combined Higgs Coupling Modifiers (`ins3123082`, `arXiv:2602.18611`)
- `\kappa_W` = `1.050 ± 0.055`
- `\kappa_Z` = `1.071 ± 0.058`
- `\kappa_t` = `0.914 ± 0.062`
- `\kappa_b` = `0.980 ± 0.115`
- `\kappa_\tau` = `0.898 ± 0.072`
- `\kappa_\mu` = `1.087 ± 0.204`

## Regime 4 — Exact Electroweak, Flavor, LEP & $W$-Helicity Crossing Bridge

- **EW Masses & Mixings (PDG 2024):** $M_W = 80.3692$ GeV, $M_Z = 91.188$ GeV, $M_H = 125.2$ GeV, $M_t = 172.57$ GeV, $v = 246.21965$ GeV, $\sin^2\theta_W(\overline{\text{MS}}, M_Z) = 0.23122$, $\sin^2\theta_{\text{eff}}^{\text{lept}} = 0.23154$, $\sin^2\theta_W^{\text{on-shell}} = 1 - M_W^2/M_Z^2 = 0.22321$.
- **Tree-Level SM Couplings:** $g_2 = 0.6517$, $g_1 = 0.3574$, $y_t = 0.9912$, $\lambda_H = 0.12928$, $\alpha_s(M_Z) = 0.1180$, $\alpha_{\text{em}}(M_Z)^{-1} = 127.951$.
- **PDG 2024 Oblique Parameters ($U=0$):** $S = +0.026 \pm 0.075$, $T = +0.047 \pm 0.066$ ($\rho_{ST} = +0.90$).
- **ATLAS+CMS $W$-Helicity in Top Decay (`arXiv:2005.03799`):** $F_0 = 0.693 \pm 0.014$ (SM NNLO `0.687`), $F_L = 0.315 \pm 0.011$ (`0.311`), $F_R = -0.008 \pm 0.007$ (`0.0017`).
- **LEP2 $e^+e^- \to W^+W^-$ aTGC (`arXiv:1302.3415`):** $g_1^Z = 0.984^{+0.018}_{-0.020}$, $\kappa_\gamma = 0.982 \pm 0.042$, $\lambda_\gamma = -0.022 \pm 0.019$.
- **CKM (PDG 2024):** $\lambda = 0.22500$, $A = 0.826$, $\bar{\rho} = 0.159$, $\bar{\eta} = 0.348$, $J = 3.08e-05$.
- **LEP+SLD EWPO (`ins2835035` / `hep-ex/0509008`):** `GammaZ` = `2.4952 ± 0.0023` (SM `2.4957`); `sigmaHad` = `41540.0 ± 37.0` (SM `41489.0`); `Rl` = `20.767 ± 0.025` (SM `20.758`); `AFBl` = `0.0171 ± 0.001` (SM `0.01718`); `Rc` = `0.1721 ± 0.003` (SM `0.17223`); `Rb` = `0.21629 ± 0.00066` (SM `0.21586`); `AFBc` = `0.0707 ± 0.0035` (SM `0.07583`); `AFBb` = `0.0992 ± 0.0016` (SM `0.10615`)

## Crucial Anti-Trap Warnings from Prior Rounds (DO NOT REPEAT!)
1. **2-Qubit Stabilizer-Polytope Trap (ALREADY PROVED in Round 6):** For Bell-diagonal 2-qubit states, the mixed-state stabilizer Rényi-2 proxy $\widetilde{M}_2^{\text{Bell-diag}} \le \log_2(3/2) \approx 0.585$ bits is attained INSIDE the convex stabilizer polytope (zero true magic!). Never mistake $\widetilde{M}_2 > 0$ on a mixed state for genuine non-stabilizerness!
2. **Trivial Algebraic / Cauchy-Schwarz / Trace Identities:** Any inequality that holds purely from $\rho \succeq 0$, $\text{Tr}(\rho)=1$, or $\sum f_i = 1$ without dynamical S-matrix/unitarity/EFT/SM-amplitude physics is a pure math tautology and caps BIS <= 3.0!
3. **Already-Published Benchmarks:** Do NOT re-derive standard Remmen-Rodd (2019/2020) dim-8 positivity bounds ($f_{T0}>0$, $f_{S0}+f_{S1}>0$, etc.), Beane-Kaplan entanglement minimization for $NN$, Cervera-Lierta et al. (2017) maximum entanglement for $\theta_W$, Liu-Low (2023) $W/Z$ scattering entanglement suppression, Afik-de Nova (2021) $t\bar{t}$ entanglement $D < -1/3$, Aguilar-Saavedra / Barr / Severi / Aoude / White 2022-2025 CGLMP/magic formulas, or Lam-Tung LO $A_0=A_2$. Any new theorem MUST prove a **genuinely unpublished, sharper, or cross-channel** relation verified via live `search_web`!
