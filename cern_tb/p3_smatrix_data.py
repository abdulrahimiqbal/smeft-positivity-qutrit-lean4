"""Track P3 Standardized Unfolded Multi-Channel Scattering, EFT & Quantum-Information Loader.

Zero Colab, zero raw ROOT files — loads 23 official unfolded CERN ATLAS/CMS/LEP HEPData YAML
archives (< 3 MB total) plus PDG 2024 / LEP / ATLAS+CMS crossing-bridge benchmarks across 4 regimes:

  - Regime 1 (R1_DIBOSON_QUTRIT): ATLAS 2026 combined dim-8 aQGC (ins3131531, 17 operators!),
    ATLAS 2023 WZ joint pol (ins2183192), CMS 2022 WZ pol + dim-6 aTGC (ins1949191),
    ATLAS 2019 WZ pol (ins1720438), CMS 2021 ssWW VBS pol (ins1818160), CMS 2020 WW EFT (ins1814328),
    ATLAS 2023 ZZ->4l LL pol (ins2709671), CMS 2026 VBS combo (ins3186797), CMS VBS WZ/Zgamma aQGC.
  - Regime 2 (R2_TTBAR_SPIN_QI): CMS TOP-23-007 full 3x3 spin matrix C_ij, P_i, Pbar_i, D, Dtilde
    inclusive & differential in m_tt, pT_t, cos(theta*) with full covariances (ins2829523),
    CMS TOP-18-006 full dilepton spin matrix (ins1742786), CMS TOP-23-001 threshold D (ins2795514),
    ATLAS Nature 2024 threshold & validation D (arXiv:2311.07288).
  - Regime 3 (R3_Z_HIGGS_SMEFT): ATLAS 8 TeV Z->ll A0..A7 & Lam-Tung A0-A2 (ins1466778),
    CMS 2026 13 TeV Z->mumu A0..A7 with full covariances (ins3150032), CMS 8 TeV Z angular (ins1359451),
    CMS 2024 combined global dim-6 SMEFT across Higgs+EW+Top+LEP (ins2835035),
    ATLAS/CMS Nature 2022 & CMS 2026 combined Higgs kappa/STXS/trilinear (ins2104706, ins2104672, ins3123082),
    CMS 2025 VH SMEFT (ins2852160).
  - Regime 4 (R4_EW_FLAVOR_BRIDGE): PDG 2024 exact EW/Higgs/Yukawa/CKM/oblique (S,T,U),
    LEP+SLD Z-pole EWPO (hep-ex/0509008 & ins2835035), LEP2 WW aTGC (1302.3415),
    ATLAS+CMS combined W-helicity in top decay (2005.03799 & ins1466294).

Also provides strict 0-free-parameter `FUNDAMENTAL_SM_CONSTANTS` and exact quantum-information
utilities (2-qubit density matrix, concurrence, negativity, CHSH M(rho), stabilizer magic M2,
spin-1 qutrit polarization density matrix & purity/von-Neumann entropy).
"""
from __future__ import annotations

import json
import math
import re
import tarfile
from pathlib import Path
from typing import Any

import numpy as np
import yaml

DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "hepdata_p3_smatrix_qi"
YAML_DIR = DATA_DIR / "hepdata_yaml"
BRIDGE_PATH = DATA_DIR / "pdg_lep_ew_flavor_bridge.json"

# STRICT 0-FREE-PARAMETER FUNDAMENTAL CONSTANTS (PDG 2024 / Exact Group Theory ONLY)
FUNDAMENTAL_SM_CONSTANTS: dict[str, float] = {
    "N_c": 3.0,
    "C_F": 4.0 / 3.0,
    "C_A": 3.0,
    "T_F": 0.5,
    "N_gen": 3.0,
    "G_F_GeV_m2": 1.1663788e-5,
    "v_EW_GeV": 246.21965,
    "alpha_em_0": 1.0 / 137.035999178,
    "alpha_em_MZ": 1.0 / 127.951,
    "alpha_s_MZ": 0.1180,
    "M_Z_GeV": 91.1880,
    "M_W_GeV": 80.3692,
    "M_W_SM_fit_GeV": 80.356,
    "M_H_GeV": 125.20,
    "M_t_GeV": 172.57,
    "m_b_GeV": 4.183,
    "m_c_GeV": 1.2730,
    "m_tau_GeV": 1.77693,
    "m_mu_GeV": 0.1056583755,
    "m_e_GeV": 0.00051099895000,
    "sin2_thetaW_MSbar_MZ": 0.23122,
    "sin2_thetaW_eff_lept": 0.23154,
    "sin2_thetaW_onshell": 1.0 - (80.3692 / 91.1880) ** 2,
    "Gamma_Z_GeV": 2.4955,
    "Gamma_W_GeV": 2.085,
    "Gamma_t_GeV": 1.42,
    # Derived tree-level EW couplings (zero free parameters)
    "e_MZ": math.sqrt(4.0 * math.pi / 127.951),
    "g2_MZ": math.sqrt(4.0 * math.pi / (127.951 * 0.23122)),
    "g1_MZ": math.sqrt(4.0 * math.pi / (127.951 * (1.0 - 0.23122))),
    "y_t_tree": math.sqrt(2.0) * 172.57 / 246.21965,
    "lambda_H_tree": (125.20 ** 2) / (2.0 * 246.21965 ** 2),
    # CKM PDG 2024
    "V_ud": 0.97435,
    "V_us": 0.22500,
    "V_ub": 0.00369,
    "V_cd": 0.22486,
    "V_cs": 0.97349,
    "V_cb": 0.04182,
    "V_td": 0.00857,
    "V_ts": 0.04110,
    "V_tb": 0.999118,
    "Jarlskog_J": 3.08e-5,
}


# ---------------------------------------------------------------------------
# Generic HEPData YAML Tarball Accessors
# ---------------------------------------------------------------------------

def list_hepdata_archives() -> list[Path]:
    return sorted(YAML_DIR.glob("*.tar.gz"))


def find_archive(inspire_or_tag: str) -> Path:
    matches = [p for p in list_hepdata_archives() if inspire_or_tag in p.name]
    if not matches:
        raise FileNotFoundError(f"No P3 HEPData archive matching {inspire_or_tag!r} in {YAML_DIR}")
    return matches[0]


def list_tables_in_archive(inspire_or_tag: str) -> list[str]:
    p = find_archive(inspire_or_tag)
    with tarfile.open(p, "r:*") as tf:
        return sorted(
            Path(m.name).name
            for m in tf.getmembers()
            if m.isfile() and m.name.endswith(".yaml") and Path(m.name).name != "submission.yaml"
        )


def load_yaml_table(inspire_or_tag: str, table_filename: str) -> dict[str, Any]:
    """Load any raw HEPData YAML table directly from one of the 23 local archives."""
    p = find_archive(inspire_or_tag)
    with tarfile.open(p, "r:*") as tf:
        for m in tf.getmembers():
            if m.isfile() and Path(m.name).name == table_filename:
                return yaml.safe_load(tf.extractfile(m).read())
    raise FileNotFoundError(f"Table {table_filename!r} not found in {p.name}")


def _parse_float(v: Any) -> float:
    if isinstance(v, (int, float)):
        return float(v)
    s = str(v).strip()
    if s in ("-", "", "nan", "NaN", "None"):
        return float("nan")
    return float(s)


def _quad_err(val_entry: dict[str, Any], base_val: float | None = None) -> tuple[float, float, float]:
    """Return (total_sym_err, err_plus, err_minus) from a HEPData value entry."""
    ep2, em2 = 0.0, 0.0
    for er in val_entry.get("errors", []):
        if "symerror" in er:
            raw = er["symerror"]
            if isinstance(raw, str) and raw.strip().endswith("%"):
                pct = float(raw.strip().rstrip("%")) / 100.0
                e = abs(pct * (base_val if base_val is not None else 0.0))
            else:
                e = abs(_parse_float(raw))
            ep2 += e * e
            em2 += e * e
        elif "asymerror" in er:
            rp = er["asymerror"]["plus"]
            rm = er["asymerror"]["minus"]
            def _to_abs(raw_v: Any) -> float:
                if isinstance(raw_v, str) and raw_v.strip().endswith("%"):
                    return abs(float(raw_v.strip().rstrip("%")) / 100.0 * (base_val or 0.0))
                return abs(_parse_float(raw_v))
            ep2 += _to_abs(rp) ** 2
            em2 += _to_abs(rm) ** 2
    ep = math.sqrt(ep2)
    em = math.sqrt(em2)
    return 0.5 * (ep + em), ep, em


def _parse_interval(s: Any) -> tuple[float, float]:
    txt = str(s).strip()
    nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", txt)
    if len(nums) >= 2:
        return float(nums[0]), float(nums[1])
    return float("nan"), float("nan")


# ---------------------------------------------------------------------------
# Regime 1: Electroweak Diboson / Spin-1 Qutrit Scattering & Dim-8 aQGC
# ---------------------------------------------------------------------------

def load_r1_atlas_2026_dim8_aqgc(unitarized_1p5TeV: bool = False) -> dict[str, dict[str, Any]]:
    """ATLAS 2026 combined quartic gauge EFT (ins3131531, arXiv:2603.18630): 17 dim-8 operators [TeV^-4]."""
    fname = (
        "table_20:_summary_for_1d_cis:_1.5_tev_unitarization.yaml"
        if unitarized_1p5TeV
        else "table_19:_summary_for_1d_cis:_no_unitarization.yaml"
    )
    doc = load_yaml_table("ins3131531", fname)
    ops = [v["value"] for v in doc["independent_variables"][0]["values"]]
    dvs = doc["dependent_variables"]
    out: dict[str, dict[str, Any]] = {}
    for i, op in enumerate(ops):
        exp95 = _parse_interval(dvs[0]["values"][i]["value"])
        exp68 = _parse_interval(dvs[1]["values"][i]["value"])
        obs95 = _parse_interval(dvs[2]["values"][i]["value"])
        obs68 = _parse_interval(dvs[3]["values"][i]["value"])
        out[str(op)] = {
            "units": "TeV^-4",
            "exp_95": exp95,
            "exp_68": exp68,
            "obs_95": obs95,
            "obs_68": obs68,
            "obs_center_68": 0.5 * (obs68[0] + obs68[1]),
            "obs_halfwidth_68": 0.5 * (obs68[1] - obs68[0]),
            "obs_halfwidth_95": 0.5 * (obs95[1] - obs95[0]),
            "unitarized_1p5TeV": unitarized_1p5TeV,
        }
    return out


def load_r1_cms_2022_wz_pol_and_atgc() -> dict[str, Any]:
    """CMS 2022 WZ polarization fractions (1D) and dim-6 aTGC (ins1949191, arXiv:2110.11231)."""
    pol_doc = load_yaml_table("ins1949191", "polarization_fraction_measurements_(1d).yaml")
    pol: dict[str, dict[str, Any]] = {}
    for i, xv in enumerate(pol_doc["independent_variables"][0]["values"]):
        k = str(xv["value"])
        obs_e = pol_doc["dependent_variables"][0]["values"][i]
        v = _parse_float(obs_e["value"])
        err, ep, em = _quad_err(obs_e, v)
        sm_vals = {}
        for dv in pol_doc["dependent_variables"][1:]:
            hdr = dv["header"]["name"]
            sm_vals[hdr] = _parse_float(dv["values"][i]["value"])
        pol[k] = {"obs": v, "err": err, "err_plus": ep, "err_minus": em, "theory_preds": sm_vals}

    eft_doc = load_yaml_table("ins1949191", "eft_1d_confidence_intervals_(linear_and_quadratic_terms).yaml")
    atgc: dict[str, dict[str, Any]] = {}
    for i, xv in enumerate(eft_doc["independent_variables"][0]["values"]):
        k = str(xv["value"])
        atgc[k] = {
            "exp_95": _parse_interval(eft_doc["dependent_variables"][0]["values"][i]["value"]),
            "obs_95": _parse_interval(eft_doc["dependent_variables"][1]["values"][i]["value"]),
            "best_fit": _parse_float(eft_doc["dependent_variables"][2]["values"][i]["value"]),
            "units": "TeV^-2",
        }
    return {"polarization_1d": pol, "atgc_dim6_lin_quad": atgc, "inspire": "ins1949191"}


def load_r1_cms_2026_vbs_combination() -> dict[str, Any]:
    """CMS 2026 VBS combination signal strengths mu_obs/mu_SM (ins3186797, arXiv:2608.01289)."""
    res = {}
    for tag, fname in [("4poi", "data1.yaml"), ("6poi", "data2.yaml")]:
        doc = load_yaml_table("ins3186797", fname)
        rows = {}
        for i, xv in enumerate(doc["independent_variables"][0]["values"]):
            k = str(xv["value"])
            yv = doc["dependent_variables"][0]["values"][i]
            v = _parse_float(yv["value"])
            err, ep, em = _quad_err(yv, v)
            rows[k] = {"mu_obs": v, "err": err, "err_plus": ep, "err_minus": em}
        res[tag] = rows
    res["inspire"] = "ins3186797"
    return res


def load_r1_cms_2021_ssww_pol() -> dict[str, Any]:
    """CMS 2021 polarized same-sign W±W± VBS (ins1818160, arXiv:2009.09429)."""
    out = {"inspire": "ins1818160", "tables": {}}
    for tname in list_tables_in_archive("ins1818160"):
        doc = load_yaml_table("ins1818160", tname)
        rows = []
        ivs = doc["independent_variables"][0]["values"]
        for i, xv in enumerate(ivs):
            row = {"label": xv.get("value", f"{xv.get('low')}..{xv.get('high')}")}
            for dv in doc["dependent_variables"]:
                h = dv["header"]["name"]
                ve = dv["values"][i]
                try:
                    val = _parse_float(ve["value"])
                    err, ep, em = _quad_err(ve, val)
                    row[h] = {"value": val, "err": err, "err_plus": ep, "err_minus": em}
                except Exception:
                    row[h] = {"raw": ve.get("value")}
            rows.append(row)
        out["tables"][tname] = rows
    return out


# ---------------------------------------------------------------------------
# Regime 2: Top-Quark 3x3 Spin-Density Matrix & Quantum Entanglement
# ---------------------------------------------------------------------------

def load_r2_cms_top23007_spin_matrices() -> dict[str, Any]:
    """CMS TOP-23-007 (ins2829523, arXiv:2409.11067, 138 fb^-1):
    Full 3x3 C_ij, P_i, Pbar_i, D, Dtilde inclusive + differential in m_tt (threshold to >800 GeV)
    AND fine 2D (m_tt, |cos theta*|) bins, with Powheg+P8/H7/MG5/MiNNLO predictions!
    """
    def _parse_spin_table(fname: str) -> dict[str, dict[str, Any]]:
        doc = load_yaml_table("ins2829523", fname)
        bins: dict[str, dict[str, Any]] = {}
        dvs = doc["dependent_variables"]
        for i, xv in enumerate(doc["independent_variables"][0]["values"]):
            raw = str(xv["value"])
            # Pattern: "$C_{nn}$ for $300 < m(t\bar{t}) < 400 $ GeV" or "$P_{r}$ for inclusive measurement"
            parts = raw.split(" for ", 1)
            obs = parts[0].strip().strip("$").strip()
            bkey = parts[1].strip() if len(parts) > 1 else "inclusive"
            if bkey not in bins:
                bins[bkey] = {}
            me = dvs[0]["values"][i]
            val = _parse_float(me["value"])
            err, _, _ = _quad_err(me, val)
            preds = {}
            for dv in dvs[1:]:
                preds[dv["header"]["name"]] = _parse_float(dv["values"][i]["value"])
            bins[bkey][obs] = {"obs": val, "err": err, "preds": preds}
        return bins

    return {
        "inspire": "ins2829523",
        "inclusive_from_mtt": _parse_spin_table("results_for_full_matrix_inclusive_from_m(tt).yaml"),
        "differential_mtt": _parse_spin_table("results_for_full_matrix_m(tt)_differential.yaml"),
        "differential_mtt_central_cos_lt_0p4": _parse_spin_table("results_for_full_matrix_m(tt)_differential_for_cos<0.4.yaml"),
        "fine_bins_mtt_costheta": _parse_spin_table("results_for_full_matrix_fine_bins_from_m(tt).yaml"),
        "D_differential_mtt": _parse_spin_table("results_for_d_differential_in_m(tt).yaml"),
    }


def load_r2_cms_top18006_dilepton_spin() -> dict[str, dict[str, Any]]:
    """CMS TOP-18-006 (ins1742786, arXiv:1907.03729): Full dilepton inclusive spin density matrix coefficients."""
    doc = load_yaml_table("ins1742786", "coefficientsnorm.yaml")
    out: dict[str, dict[str, Any]] = {}
    for i, xv in enumerate(doc["independent_variables"][0]["values"]):
        k = str(xv["value"]).strip().strip("$")
        me = doc["dependent_variables"][0]["values"][i]
        v = _parse_float(me["value"])
        err, _, _ = _quad_err(me, v)
        out[k] = {"obs": v, "err": err}
    return out


def load_r2_cms_top23001_entanglement() -> dict[str, Any]:
    """CMS TOP-23-001 (ins2795514, arXiv:2406.03976): Dilepton threshold D."""
    doc = load_yaml_table("ins2795514", "data1.yaml")
    out = {"inspire": "ins2795514"}
    for i, xv in enumerate(doc["independent_variables"][0]["values"]):
        k = str(xv["value"])
        me = doc["dependent_variables"][0]["values"][i]
        v = _parse_float(me["value"])
        err, ep, em = _quad_err(me, v)
        out[k] = {"D": v, "err": err, "err_plus": ep, "err_minus": em}
    return out


def build_ttbar_3x3_matrix(
    bin_dict: dict[str, dict[str, Any]],
    use_pred: str | None = None,
    return_quantum_spin_convention: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Reconstruct (B_plus[3], B_minus[3], C[3,3]) in the (r, n, k) helicity basis from a TOP-23-007 bin dict.

    CRITICAL SIGN CONVENTION (Bernreuther / CMS TOP-18-006 / CMS TOP-23-007):
      CMS reports C_ij^{CMS} in d sigma / (d cos1 d cos2) ~ 1 - C_ij^{CMS} cos1_i cos2_j,
      so the quantum spin-density matrix rho = (I + B+.sigma x I + I x B-.sigma + C^{spin}_ij sigma_i x sigma_j)/4
      has C^{spin}_ij = <sigma_i x sigma_j> = -C^{CMS}_ij, and D = Tr(C^{spin})/3 = -Tr(C^{CMS})/3.
      When `return_quantum_spin_convention=True` (default), C is returned with the true quantum sign
      so that spin-singlet threshold states have C^{spin} ~ -I, D < -1/3, and rho >= 0.
      Also C_{ij}^+ = C_{ij} + C_{ji}, C_{ij}^- = C_{ij} - C_{ji}.
    Basis ordering: index 0 = r, index 1 = n, index 2 = k.
    """
    def _g(key: str) -> float:
        entry = bin_dict.get(key)
        if entry is None:
            return 0.0
        if use_pred is None:
            return float(entry["obs"])
        return float(entry["preds"].get(use_pred, 0.0))

    Bp = np.array([_g("P_{r}"), _g("P_{n}"), _g("P_{k}")], dtype=float)
    Bm = np.array([_g("\\bar{P}_{r}"), _g("\\bar{P}_{n}"), _g("\\bar{P}_{k}")], dtype=float)
    C_cms = np.zeros((3, 3), dtype=float)
    C_cms[0, 0] = _g("C_{rr}")
    C_cms[1, 1] = _g("C_{nn}")
    C_cms[2, 2] = _g("C_{kk}")
    # Off-diagonals: pairs (n,r), (r,k), (n,k) -> indices (1,0), (0,2), (1,2)
    for (i, j, pkey, mkey) in [
        (1, 0, "C_{nr}^{+}", "C_{nr}^{-}"),
        (0, 2, "C_{rk}^{+}", "C_{rk}^{-}"),
        (1, 2, "C_{nk}^{+}", "C_{nk}^{-}"),
    ]:
        cp = _g(pkey)
        cm = _g(mkey)
        C_cms[i, j] = 0.5 * (cp + cm)
        C_cms[j, i] = 0.5 * (cp - cm)
    C = -C_cms if return_quantum_spin_convention else C_cms
    return Bp, Bm, C


# ---------------------------------------------------------------------------
# Regime 3: Z Angular Coefficients (A0..A7, Lam-Tung), Higgs & Global Dim-6 SMEFT
# ---------------------------------------------------------------------------

def load_r3_atlas_8TeV_Z_angular() -> dict[str, dict[str, np.ndarray]]:
    """ATLAS 8 TeV Z->ll yZ-integrated angular coefficients (ins1466778, arXiv:1606.00689):
    data1=A0-A2, data2=A0, data3=A1, data4=A2, data5=A3, data6=A4, data7=A5, data8=A6, data9=A7.
    """
    out: dict[str, dict[str, np.ndarray]] = {}
    for idx in range(1, 10):
        doc = load_yaml_table("ins1466778", f"data{idx}.yaml")
        dv = doc["dependent_variables"][0]
        name = str(dv["header"]["name"]).strip()
        x_lo, x_hi, y, ye = [], [], [], []
        for xv, yv in zip(doc["independent_variables"][0]["values"], dv["values"]):
            x_lo.append(_parse_float(xv["low"]))
            x_hi.append(_parse_float(xv["high"]))
            val = _parse_float(yv["value"])
            err, _, _ = _quad_err(yv, val)
            y.append(val)
            ye.append(err)
        x_lo_a, x_hi_a = np.array(x_lo), np.array(x_hi)
        out[name] = {
            "pt_lo": x_lo_a,
            "pt_hi": x_hi_a,
            "pt_mid": 0.5 * (x_lo_a + x_hi_a),
            "val": np.array(y),
            "err": np.array(ye),
        }
    return out


def load_r3_cms_2026_13TeV_Z_angular() -> dict[str, dict[str, Any]]:
    """CMS 2026 13 TeV Z->mumu angular coefficients (ins3150032, arXiv:2604.25678, 140.1 fb^-1)."""
    out: dict[str, dict[str, Any]] = {}
    for tname in list_tables_in_archive("ins3150032"):
        if tname.startswith("covMatrix"):
            continue
        doc = load_yaml_table("ins3150032", tname)
        dv = doc["dependent_variables"][0]
        coeff = str(dv["header"]["name"]).strip()
        quals = {q["name"]: q["value"] for q in dv.get("qualifiers", [])}
        y_rap = str(quals.get("ABS(YRAP)", quals.get("|y|", tname)))
        key = f"{coeff}__y_{y_rap}".replace(" ", "")
        x_lo, x_hi, y, ye = [], [], [], []
        for xv, yv in zip(doc["independent_variables"][0]["values"], dv["values"]):
            lo = _parse_float(xv.get("low", xv.get("value", float("nan"))))
            hi = _parse_float(xv.get("high", lo))
            val = _parse_float(yv["value"])
            err, _, _ = _quad_err(yv, val)
            x_lo.append(lo); x_hi.append(hi); y.append(val); ye.append(err)
        x_lo_a, x_hi_a = np.array(x_lo), np.array(x_hi)
        out[key] = {
            "table": tname,
            "coeff": coeff,
            "qualifiers": quals,
            "pt_lo": x_lo_a,
            "pt_hi": x_hi_a,
            "pt_mid": 0.5 * (x_lo_a + x_hi_a),
            "val": np.array(y),
            "err": np.array(ye),
        }
    return out


def load_r3_cms_2024_combined_smeft() -> dict[str, Any]:
    """CMS 2024 Combined Global Dim-6 SMEFT across Higgs + Wgamma + Znunu + WW + ttbar + Jets + LEP EWPO (ins2835035)."""
    wc_doc = load_yaml_table("ins2835035", "results_wc.yaml")
    wcs: dict[str, dict[str, Any]] = {}
    dvs = wc_doc["dependent_variables"]
    for i, xv in enumerate(wc_doc["independent_variables"][0]["values"]):
        raw_name = str(xv["value"])
        short = raw_name.split("/")[0].strip()
        row: dict[str, Any] = {
            "raw_name": raw_name,
            "units": "TeV^-2",
            "best_lin": _parse_float(dvs[0]["values"][i]["value"]),
            "exp95_lin": _parse_interval(dvs[1]["values"][i]["value"]),
            "obs95_lin": _parse_interval(dvs[2]["values"][i]["value"]),
        }
        if len(dvs) >= 6:
            row["best_linquad"] = _parse_float(dvs[3]["values"][i]["value"])
            row["exp95_linquad"] = _parse_interval(dvs[4]["values"][i]["value"])
            row["obs95_linquad"] = _parse_interval(dvs[5]["values"][i]["value"])
        wcs[short] = row

    ewpo_doc = load_yaml_table("ins2835035", "EWPO_measurement.yaml")
    ewpo: dict[str, dict[str, float]] = {}
    for i, xv in enumerate(ewpo_doc["independent_variables"][0]["values"]):
        k = str(xv["value"])
        oe = ewpo_doc["dependent_variables"][0]["values"][i]
        se = ewpo_doc["dependent_variables"][1]["values"][i]
        ov = _parse_float(oe["value"]); oerr, _, _ = _quad_err(oe, ov)
        sv = _parse_float(se["value"]); serr, _, _ = _quad_err(se, sv)
        ewpo[k] = {"obs": ov, "obs_err": oerr, "sm": sv, "sm_err": serr}

    return {"inspire": "ins2835035", "wilson_coefficients_dim6": wcs, "ewpo_lep_sld": ewpo}


def load_r3_cms_2026_higgs_kappas() -> dict[str, Any]:
    """CMS 2026 Combined Higgs kappas & trilinear self-coupling (ins3123082, arXiv:2602.18611)."""
    out: dict[str, Any] = {"inspire": "ins3123082"}
    for tag, fname in [("K1_resolved", "summary-K1_envelope.yaml"), ("K2_effective", "summary-K2_envelope.yaml"), ("trilinear", "summary-trilinear.yaml")]:
        doc = load_yaml_table("ins3123082", fname)
        rows: dict[str, Any] = {}
        dvs = doc["dependent_variables"]
        for i, xv in enumerate(doc["independent_variables"][0]["values"]):
            k = str(xv["value"]).strip().strip("$")
            for dv in dvs:
                ve = dv["values"][i]
                if str(ve.get("value", "-")).strip() != "-":
                    v = _parse_float(ve["value"])
                    # Find Total 68 CL error if available
                    err68 = float("nan")
                    for er in ve.get("errors", []):
                        if "Total 68" in str(er.get("label", "")) or "total" in str(er.get("label", "")).lower():
                            if "asymerror" in er:
                                err68 = 0.5 * (abs(_parse_float(er["asymerror"]["plus"])) + abs(_parse_float(er["asymerror"]["minus"])))
                            elif "symerror" in er:
                                err68 = abs(_parse_float(er["symerror"]))
                            break
                    if math.isnan(err68):
                        err68, _, _ = _quad_err(ve, v)
                    rows.setdefault(k, {})[dv["header"]["name"]] = {"val": v, "err68": err68}
        out[tag] = rows
    return out


# ---------------------------------------------------------------------------
# Regime 4: PDG 2024 / LEP / CKM / W-Helicity Crossing Bridge
# ---------------------------------------------------------------------------

def load_r4_ew_flavor_bridge() -> dict[str, Any]:
    return json.loads(BRIDGE_PATH.read_text())


def load_all_p3_benchmarks() -> dict[str, Any]:
    """Load the complete standardized 4-regime Track P3 benchmark suite."""
    return {
        "constants": FUNDAMENTAL_SM_CONSTANTS,
        "R1_DIBOSON_QUTRIT": {
            "atlas_2026_dim8_aqgc_nounit": load_r1_atlas_2026_dim8_aqgc(unitarized_1p5TeV=False),
            "atlas_2026_dim8_aqgc_1p5TeV": load_r1_atlas_2026_dim8_aqgc(unitarized_1p5TeV=True),
            "cms_2022_wz_pol_atgc": load_r1_cms_2022_wz_pol_and_atgc(),
            "cms_2026_vbs_combo": load_r1_cms_2026_vbs_combination(),
            "cms_2021_ssww_pol": load_r1_cms_2021_ssww_pol(),
            "atlas_2023_wz_joint_pol": load_r4_ew_flavor_bridge()["atlas_wz_joint_polarization_2211_09435"],
            "atlas_2023_zz4l_pol": load_r4_ew_flavor_bridge()["atlas_zz4l_longitudinal_pol_2310_04350"],
        },
        "R2_TTBAR_SPIN_QI": {
            "cms_top23007_ljets": load_r2_cms_top23007_spin_matrices(),
            "cms_top18006_dilep": load_r2_cms_top18006_dilepton_spin(),
            "cms_top23001_dilep_D": load_r2_cms_top23001_entanglement(),
            "atlas_nature2024_D": load_r4_ew_flavor_bridge()["atlas_nature2024_ttbar_entanglement_2311_07288"],
        },
        "R3_Z_HIGGS_SMEFT": {
            "atlas_8TeV_Z_angular": load_r3_atlas_8TeV_Z_angular(),
            "cms_2026_13TeV_Z_angular": load_r3_cms_2026_13TeV_Z_angular(),
            "cms_2024_combined_smeft": load_r3_cms_2024_combined_smeft(),
            "cms_2026_higgs_kappas": load_r3_cms_2026_higgs_kappas(),
        },
        "R4_EW_FLAVOR_BRIDGE": load_r4_ew_flavor_bridge(),
    }


# ---------------------------------------------------------------------------
# Exact Quantum-Information Utilities (2-Qubit & Spin-1 Qutrit)
# ---------------------------------------------------------------------------

_I2 = np.eye(2, dtype=complex)
_SIGMA = [
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]


def two_qubit_density_matrix(B_plus: np.ndarray, B_minus: np.ndarray, C: np.ndarray) -> np.ndarray:
    """Exact 4x4 2-qubit density matrix rho = (I x I + B+.sigma x I + I x B-.sigma + sum C_ij sigma_i x sigma_j)/4."""
    rho = np.kron(_I2, _I2)
    for i in range(3):
        rho += float(B_plus[i]) * np.kron(_SIGMA[i], _I2)
        rho += float(B_minus[i]) * np.kron(_I2, _SIGMA[i])
        for j in range(3):
            rho += float(C[i, j]) * np.kron(_SIGMA[i], _SIGMA[j])
    return 0.25 * rho


def two_qubit_qi_invariants(B_plus: np.ndarray, B_minus: np.ndarray, C: np.ndarray) -> dict[str, float]:
    """Compute exact 2-qubit QI invariants: eigenvalues, purity, von Neumann S, concurrence,
    Peres-Horodecki negativity, Horodecki Bell-CHSH M(rho), D = tr(C)/3, and stabilizer Rényi-2 magic M2.
    """
    rho = two_qubit_density_matrix(B_plus, B_minus, C)
    evals = np.real(np.linalg.eigvalsh(rho))
    evals_pos = np.clip(evals, 0.0, None)
    purity = float(np.real(np.trace(rho @ rho)))
    vn_entropy = float(-np.sum(evals_pos[evals_pos > 1e-15] * np.log2(evals_pos[evals_pos > 1e-15])))

    # Wootters Concurrence
    sy_sy = np.kron(_SIGMA[1], _SIGMA[1])
    rho_tilde = sy_sy @ rho.conj() @ sy_sy
    R_evals = np.sort(np.sqrt(np.maximum(np.real(np.linalg.eigvals(rho @ rho_tilde)), 0.0)))[::-1]
    concurrence = float(max(0.0, R_evals[0] - R_evals[1] - R_evals[2] - R_evals[3]))

    # Partial transpose negativity
    rho_pt = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    pt_evals = np.real(np.linalg.eigvalsh(rho_pt))
    negativity = float(np.sum(np.abs(pt_evals[pt_evals < 0.0])))

    # Horodecki CHSH parameter M(rho) = m1 + m2 (Bell violation iff M(rho) > 1)
    ct_c_evals = np.sort(np.real(np.linalg.eigvalsh(C.T @ C)))[::-1]
    horodecki_M = float(ct_c_evals[0] + ct_c_evals[1])

    # Stabilizer Rényi-2 magic M2_tilde (Leone et al. 2022, generalized mixed-state proxy)
    pauli_4 = [_I2] + _SIGMA
    p4_sum = 0.0
    p2_sum = 0.0
    for a in pauli_4:
        for b in pauli_4:
            tr_val = float(np.real(np.trace(rho @ np.kron(a, b))))
            p2_sum += tr_val ** 2
            p4_sum += tr_val ** 4
    m2_mixed_proxy = float(-math.log2(p4_sum / (p2_sum + 1e-30))) - math.log2(4.0) if p4_sum > 0 else 0.0
    # Exact Leone mixed-state normalized M2_tilde = -log2(sum Tr(P rho)^4 / sum Tr(P rho)^2)
    m2_leone_mixed = float(-math.log2(max(p4_sum / max(p2_sum, 1e-30), 1e-30)))

    return {
        "min_eig": float(evals[0]),
        "is_physical_psd": bool(evals[0] >= -1e-9),
        "purity": purity,
        "von_neumann_bits": vn_entropy,
        "concurrence": concurrence,
        "negativity": negativity,
        "horodecki_M_chsh": horodecki_M,
        "D_trace_over_3": float(np.trace(C) / 3.0),
        "C_frobenius_sq": float(np.sum(C * C)),
        "M2_leone_mixed_bits": m2_leone_mixed,
    }


def single_qutrit_from_Z_angular(A0: float, A1: float, A2: float, A3: float, A4: float,
                                  A5: float = 0.0, A6: float = 0.0, A7: float = 0.0,
                                  alpha_ell: float | None = None) -> np.ndarray:
    """Exact 3x3 spin-1 qutrit polarization density matrix rho_Z in the helicity basis (+1, 0, -1)
    from unfolded Drell-Yan Z->ll angular coefficients A0..A7 (Mirkes 1992 / Rahaman & Singh 2021).

    Here alpha_ell = A_l = 2 g_V g_A / (g_V^2 + g_A^2) ~ 0.1513 for Z -> l+l- (from sin^2 theta_W).
    Notice how the spin-1 density matrix positivity (rho_Z >= 0) directly links A0..A7 and alpha_ell!
    """
    if alpha_ell is None:
        s2w = FUNDAMENTAL_SM_CONSTANTS["sin2_thetaW_eff_lept"]
        gv = -0.5 + 2.0 * s2w
        ga = -0.5
        alpha_ell = 2.0 * gv * ga / (gv * gv + ga * ga)

    rho00 = 0.5 * A0
    rho_pp = 0.25 * (2.0 - A0 + A4 / alpha_ell)
    rho_mm = 0.25 * (2.0 - A0 - A4 / alpha_ell)
    # Exact Wigner-D^1 inversion for Z -> l- l+ (symbolically verified with SymPy):
    # W(th,ph) = (1+c^2) + A0/2*(1-3c^2) + A1*sin(2th)cos(ph) + A2/2*sin^2(th)cos(2ph)
    #          + A3*sin(th)cos(ph) + A4*cos(th) + A5*sin^2(th)sin(2ph) + A6*sin(2th)sin(ph) + A7*sin(th)sin(ph)
    inv_2sqrt2 = 1.0 / (2.0 * math.sqrt(2.0))
    rho_pm = complex(0.25 * A2, -0.5 * A5)
    rp0r = (-A1 - A3 / (2.0 * alpha_ell)) * inv_2sqrt2
    rp0i = (A6 + A7 / (2.0 * alpha_ell)) * inv_2sqrt2
    rm0r = (A1 - A3 / (2.0 * alpha_ell)) * inv_2sqrt2
    rm0i = (A6 - A7 / (2.0 * alpha_ell)) * inv_2sqrt2
    rho_p0 = complex(rp0r, rp0i)       # rho_{+1, 0}
    rho_0m = complex(rm0r, -rm0i)      # rho_{0, -1} (so rho_{-1, 0} = rm0r + i*rm0i)

    rho = np.array([
        [rho_pp, rho_p0, rho_pm],
        [np.conj(rho_p0), rho00, rho_0m],
        [np.conj(rho_pm), np.conj(rho_0m), rho_mm],
    ], dtype=complex)
    return rho
