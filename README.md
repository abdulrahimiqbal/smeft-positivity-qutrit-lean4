# Electroweak SMEFT Positivity Ellipsoids, Spin-1 Qutrit Coherence Bounds, and Lean 4 Formal Verification

[![Lean 4.37.1](https://img.shields.io/badge/Lean-4.37.1%20(26%2F26%20thms%2C%200%20sorry)-blue)](formal/CernTheorems/P3SmatrixPositivityAndCoherence.lean)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-green)](LICENSE)

This repository archives two standalone theoretical collider-physics papers, their self-contained **Lean 4.37.1** formal proofs (`26/26` theorems, zero `sorry`s, zero custom axioms, zero Mathlib dependencies), exact 4D Minkowski QFT + SymPy verification scripts against official unfolded ATLAS/CMS/LEP2 HEPData tables, and a strictly blinded dual-detector raw CERN Open Data confirmation (`DISCOVERY 20%` + zero-shot `TRANSFER 40%`; `BLIND 40%` strictly sealed).

---

## Papers

1. **Paper 1 — Electroweak CP-Mixed Positivity Ellipsoids, the Basis-Independent $W$-Quadrupole Law, and a Monotone Three-Tier $I=2,\,J=0$ UV-Scale Ceiling**
   - Manuscript: [`papers/paper1_smeft_causality/paper1_smeft_causality.pdf`](papers/paper1_smeft_causality/paper1_smeft_causality.pdf) ([LaTeX source](papers/paper1_smeft_causality/paper1_smeft_causality.tex))
   - Key results:
     - Full $SU(2)_L$ CP-violating forward causality ellipsoid coupling $(\mathcal{O}_W, \mathcal{O}_{\widetilde{W}})^2$ with $(\mathcal{O}_{T0}, \mathcal{O}_{T1}, \mathcal{O}_{T2}, \mathcal{O}_{T1\tilde{}})$, factor-of-2 sharpening over circular helicity, basis-independent $W$-quadrupole law, and 19-parameter $S$--$M$--$T$--$\mathcal{O}_W$ Schur cancellations.
     - Explicit 4D Minkowski QFT verification under both $\epsilon^{0123}=\pm 1$ establishing the convention-invariant cancellation-point ratio $z_2/z_1 = +1/2$ between forward $W^1 W^2$ ($z_1=+18 c_W c_{\widetilde{W}}$) and same-sign $W^+W^+$ $I=2, J=0$ $\operatorname{Im}(I_o)$ ($z_2=+9 c_W c_{\widetilde{W}}$), proving the strictly monotone Three-Tier UV ceiling ladder:
       $$36(c_W^2 + c_{\widetilde{W}}^2) \;\le\; 36(c_W^2 + c_{\widetilde{W}}^2 + |c_W c_{\widetilde{W}}|) \;\le\; 36(|c_W| + |c_{\widetilde{W}}|)^2.$$
     - Exact polygon-cone clipping on ATLAS 2026 2D $(f_{T1}, f_{T2})$ contours (`ins3131531`): excludes **82.27%** (no unitarization) and **58.09%** (`1.5 TeV` unitarized) of the LEP2 $95\%$ CL $\lambda_\gamma$ interval—ruling out LEP2's central value $\lambda_\gamma = -0.022$ under both schemes—plus **59.99%** of CMS 2024 linear $c_W$ and **99.19% / 82.22%** of ATLAS 2D $(f_{T1}, f_{T2})$ at joint CMS dim-6 edges.
     - Lean 4.37.1 proofs: `thm1`–`thm16` + `thm26(1,2)`.

2. **Paper 2 — Opposite-Helicity Toponium-Immune Top Coherence, the Exact $(3-2\sqrt{2})$ Spin-1 Qutrit Corridor, and the Finite-Energy $q\bar{q}\to ZZ$ Longitudinal Ceiling**
   - Manuscript: [`papers/paper2_helicity_coherence/paper2_helicity_coherence.pdf`](papers/paper2_helicity_coherence/paper2_helicity_coherence.pdf) ([LaTeX source](papers/paper2_helicity_coherence/paper2_helicity_coherence.tex))
   - Key results:
     - **Law I ($t\bar{t}$):** $R_{t\bar{t}} = (C_{rr}-C_{nn})/(1+C_{kk}) = \sin^2\theta^*/(1+\cos^2\theta^*)$ cancels top velocity $\beta$, PDFs, and arbitrary $J=0$ toponium/Higgs singlet admixtures identically. Full $192\times 192$ CMS TOP-23-007 covariance gives $m_{t\bar{t}}$-flatness $\chi^2/9 = 3.02$ ($p=0.964$) and toponium-free $|g_A/g_V| \le 0.232$ (NLO) / $0.363$ (LO). On blinded raw ATLAS+CMS 13 TeV Open Data (`TRANSFER 40%`), ATLAS (`0.422 ± 0.057`) and CMS (`0.406 ± 0.163`) agree to **0.09$\sigma$** while $-D$ drops $125\times$.
     - **Law II ($Z\to\ell^+\ell^-$):** Exact single-perfect-square $\mathcal{O}(\alpha_s)$ ceiling $A_0 \le p_T^2 / (p_T^2 + (3 - 2\sqrt{2}) M_Z^2)$, proved with zero approximation in $\mathbb{Z}[\sqrt{2}]$ in Lean 4 (`thm20`), obeyed by `39/39` unfolded ATLAS 8 TeV + CMS 2026 13 TeV bins and `5/5` calibrated raw `TRANSFER` bins on both ATLAS and CMS.
     - **Law III ($q\bar{q}\to ZZ$):** Exact finite-energy $M(0,0)=-2M(\pm,\pm)$ locking and degree-5 SOS certificate proving $f_{00}^{ZZ} \le 1/4$ pointwise and $\le 2/15$ integrated (`thm21`–`thm22`). On raw blinded ATLAS `4lep` Open Data, continuum $ZZ$ obeys `2/15` (`0.091 ± 0.120` raw, `0.052 ± 0.126` acceptance-corrected) while the built-in spin-0 $H(125)\to ZZ^*$ control breaks cleanly above `2/15` at `+1.52 ± 0.41` (`+3.4\sigma`).
     - Lean 4.37.1 proofs: `thm17`–`thm22` + `thm26(3)`.

---

## Reproducing All Checks

### 1. Machine-Verify All 26 Lean 4.37.1 Theorems (Zero Mathlib, ~5 seconds)
```bash
cd formal
lake build
```
To verify zero `sorry`s and zero custom axioms:
```bash
lake env lean --stdin <<'EOF'
import CernTheorems.P3SmatrixPositivityAndCoherence
#print axioms CernTheorems.P3SmatrixPositivityAndCoherence.thm12_tier2_fT1t_spectral_radius_floor
#print axioms CernTheorems.P3SmatrixPositivityAndCoherence.thm20_z_qutrit_3_minus_2sqrt2_exact_certificate
#print axioms CernTheorems.P3SmatrixPositivityAndCoherence.thm26_p3_concrete_nontautology_witnesses
EOF
```

### 2. Re-Run 4D Minkowski QFT & Multi-Sector Unfolded HEPData Verification
```bash
python3 -m venv .venv && .venv/bin/pip install numpy scipy sympy pyyaml
PYTHONPATH=. .venv/bin/python verification/verify_P3_flagship_A.py
PYTHONPATH=. .venv/bin/python verification/verify_P3_candidate_B.py
```

### 3. Re-Run Blinded Raw ATLAS + CMS Open Data Confirmation (XRootD, `BLIND 40%` Sealed)
Requires `uproot`, `awkward`, `fsspec-xrootd`, and `xrootd` (streams 61 official CERN Open Data files in RAM without saving ROOT files locally):
```bash
python3 verification/run_p3_blinded_open_data.py
```

---

## Methodology & Transparency Note
Symbolic exploration, adversarial cross-checking, and Lean 4 formalization were assisted by multi-agent AI tooling; an initial draft sign error in the Tier-2 $f_{T1\tilde{}}$ bound was caught and corrected through independent 4D Minkowski Feynman-rule evaluation and explicit counterexample construction prior to Lean 4 re-certification. All results, scripts, and formal proofs are open for inspection, replication, and critique.
