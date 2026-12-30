"""Track P3 Blinded Dual-Detector (ATLAS 13 TeV + CMS 13 TeV) Raw CERN Open Data Confirmation.

Pre-registered zero-free-parameter tests of:
  - P3-THM-01 (Flagship):
      * SU(3)_c O_Gtilde CP-odd antisymmetric spin-correlation exact-zero bound (C_nr^-, C_nk^-)
        in raw dileptonic ttbar -> e mu + >=2j (unfolding-free under detector symmetry!)
      * High-m_4l in [400, 1500] GeV diboson ZZ -> 4l EFT control (no anomalous c_W / f_T1 tail!)
  - P3-THM-02 (Companion):
      * Law I: Toponium-immune R_ttbar = (C_rr - C_nn) / (1 + C_kk) flatness across m_ttbar bins
        vs threshold singlet D shift, calibrated with matched Geant4 Reco + CMS Gen-Truth MC!
      * Law II: Exact Z-qutrit (3 - 2*sqrt(2)) coherence ceiling A_0 <= pT^2/(pT^2 + (3-2*sqrt(2))M_Z^2)
        & high-pT O(alpha_s^2) decoherence A_2 < pT^2/(pT^2 + M_Z^2) in raw Z -> ll + jets,
        calibrated with matched Geant4 Reco + CMS DY Gen-Truth acceptance transfer!
      * Law III: Spin-1 two-qutrit longitudinal ceiling f_00 <= 2/15 = 0.1333 in continuum on-shell
        ZZ -> 4l (m_4l > 180 GeV), calibrated with official CMS Polarized Z0Z0/Z0ZT/ZTZT templates
        AND positive spin-0 H(125) control peak (118 < m_4l < 130 GeV, f_00 >> 2/15)!
  - P3-THM-03 (Exploratory Stage-I Preview):
      * Exclusive Z+1j (N_jet == 1) vs non-coplanar Z+>=2j Lam-Tung Schur-Horn splitting at matched pT^Z > 80 GeV!

STRICT BLINDING GUARD (Byte-for-Byte Match with cern_tb.guards.assign_split):
  - blake2b("cern-tb-v1:{run}:{lumi}:{event}") -> DISCOVERY (20%) / TRANSFER (40%) / BLIND (40%).
  - Evaluates ONLY DISCOVERY (20%), zero-shot TRANSFER (40%), and matched Geant4 Reco/Truth MC.
  - BLIND (40%) events are strictly skipped BEFORE observable accumulation (hard assertion + counter).
"""

from __future__ import annotations

import base64
import gc
import hashlib
import json
import math
import subprocess
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from typing import Any

# Auto-install uproot & awkward on fresh ephemeral Colab CPU VM if missing
def _ensure_deps() -> None:
    try:
        import awkward  # noqa: F401
        import fsspec_xrootd  # noqa: F401
        import uproot  # noqa: F401
    except ImportError:
        print("[setup] Installing uproot, awkward, fsspec-xrootd, xrootd on Colab VM...", file=sys.stderr, flush=True)
        subprocess.run(
            [sys.executable, "-m", "pip", "install", "-q", "uproot", "awkward", "fsspec-xrootd", "xrootd", "fsspec", "aiohttp", "requests"],
            check=True,
        )
    try:
        import XRootD  # noqa: F401
        print("[setup] Native CERN XRootD client READY!", file=sys.stderr, flush=True)
    except Exception as exc:
        print(f"[setup] XRootD import warning ({exc}); will fallback to HTTPS if needed.", file=sys.stderr, flush=True)


_ensure_deps()

import awkward as ak
import numpy as np
import uproot

# Embedded compressed payload (CMS Legacy2016 Golden JSON + curated official CERN EOS URLs)
PAYLOAD_B64 = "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"

MT_GEV = 172.5
MW_GEV = 80.385
MZ_GEV = 91.1876
C_LAW2_EXACT = 3.0 - 2.0 * math.sqrt(2.0)  # 0.1715728752538099


def load_payload() -> dict[str, Any]:
    raw = zlib.decompress(base64.b64decode(PAYLOAD_B64.encode("ascii")))
    return json.loads(raw.decode("utf-8"))


# ---------------------------------------------------------------------------
# Strict deterministic int64 blinding guard (exact match to cern_tb.guards)
# ---------------------------------------------------------------------------
def assign_split_code(runs: np.ndarray, lumis: np.ndarray, evts: np.ndarray, salt: str = "cern-tb-v1") -> np.ndarray:
    """Return int8 codes: 0=DISCOVERY (<0.20), 1=TRANSFER ([0.20,0.60)), 2=BLIND (>=0.60)."""
    out = np.empty(len(runs), dtype=np.int8)
    thr_disc = int(0.20 * (1 << 64))
    thr_tr = int(0.60 * (1 << 64))
    for i, (r, l, e) in enumerate(zip(runs, lumis, evts)):
        payload = f"{salt}:{int(r)}:{int(l)}:{int(e)}".encode("ascii")
        val = int.from_bytes(hashlib.blake2b(payload, digest_size=8).digest(), "big")
        if val < thr_disc:
            out[i] = 0
        elif val < thr_tr:
            out[i] = 1
        else:
            out[i] = 2
    return out


def golden_mask(runs: np.ndarray, lumis: np.ndarray, cert: dict[int, list[tuple[int, int]]]) -> np.ndarray:
    if not cert:
        return np.ones(len(runs), dtype=bool)
    mask = np.zeros(len(runs), dtype=bool)
    for i, (r, l) in enumerate(zip(runs, lumis)):
        rngs = cert.get(int(r))
        if rngs is not None:
            li = int(l)
            for lo, hi in rngs:
                if lo <= li <= hi:
                    mask[i] = True
                    break
    return mask


def open_eos_root(url: str):
    """Open CERN EOS ROOT file over native XRootD FIRST (zero HTTPS 429 rate-limits!), fallback to HTTPS."""
    https_u = (
        url.replace("root://eospublic.cern.ch:1094//eos/", "https://opendata.cern.ch/eos/")
        .replace("root://eospublic.cern.ch//eos/", "https://opendata.cern.ch/eos/")
    )
    last_exc = None
    for try_u in (url, url, https_u):
        try:
            return uproot.open(try_u, timeout=120)
        except Exception as exc:
            last_exc = exc
            time.sleep(2.5)
    raise last_exc


# ---------------------------------------------------------------------------
# Vectorized 4-vector & Lorentz utilities
# ---------------------------------------------------------------------------
def _wrap_dphi(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
    return (p1 - p2 + np.pi) % (2.0 * np.pi) - np.pi


def _p4(pt: np.ndarray, eta: np.ndarray, phi: np.ndarray, mass: np.ndarray):
    px = pt * np.cos(phi)
    py = pt * np.sin(phi)
    pz = pt * np.sinh(eta)
    e = np.sqrt(np.maximum(0.0, px * px + py * py + pz * pz + mass * mass))
    return e, px, py, pz


def _pad2d(ak_arr, k: int, fill: float = np.nan) -> np.ndarray:
    if len(ak_arr) == 0:
        return np.full((0, k), fill, dtype=np.float64)
    p = ak.pad_none(ak_arr, k, axis=1, clip=True)
    return ak.to_numpy(ak.fill_none(p, fill)).astype(np.float64)


def _boost_vec(e, px, py, pz, bx, by, bz):
    """Exact Lorentz boost into frame moving with velocity (bx, by, bz)."""
    b2 = bx * bx + by * by + bz * bz
    b2_safe = np.minimum(b2, 1.0 - 1e-12)
    gamma = 1.0 / np.sqrt(1.0 - b2_safe)
    bp = bx * px + by * py + bz * pz
    g2 = np.where(b2_safe > 1e-14, (gamma - 1.0) / np.maximum(b2_safe, 1e-14), 0.5)
    e_p = gamma * (e - bp)
    px_p = px + (g2 * bp - gamma * e) * bx
    py_p = py + (g2 * bp - gamma * e) * by
    pz_p = pz + (g2 * bp - gamma * e) * bz
    return e_p, px_p, py_p, pz_p


def _wmean_se(v: np.ndarray, w: np.ndarray) -> tuple[float | None, float | None, int]:
    ok = np.isfinite(v) & np.isfinite(w) & (w != 0.0)
    v = v[ok]
    w = w[ok]
    n = len(v)
    if n < 15:
        return None, None, n
    sw = float(np.sum(w))
    if abs(sw) < 1e-12:
        return None, None, n
    mu = float(np.sum(w * v) / sw)
    var = float(np.sum((w ** 2) * ((v - mu) ** 2)) / (sw * sw))
    return mu, math.sqrt(max(var, 0.0)), n


# ===========================================================================
# MODULE 1: RAW ttbar -> e mu + >=2j (Law I R_ttbar + SU(3)_c O_Gtilde CP)
# ===========================================================================
def _solve_single_nu_for_eta(el, pxl, pyl, pzl, eb, pxb, pyb, pzb, eta_nu: float):
    ch = float(np.cosh(eta_nu))
    sh = float(np.sinh(eta_nu))
    K1 = 0.5 * (MW_GEV * MW_GEV)
    el_b = el + eb
    px_lb = pxl + pxb
    py_lb = pyl + pyb
    pz_lb = pzl + pzb
    m_lb2 = np.maximum(0.0, el_b * el_b - (px_lb * px_lb + py_lb * py_lb + pz_lb * pz_lb))
    K2 = 0.5 * (MT_GEV * MT_GEV - m_lb2)

    A1 = el * ch - pzl * sh
    A2 = el_b * ch - pz_lb * sh
    Cx = A1 * px_lb - A2 * pxl
    Cy = A1 * py_lb - A2 * pyl
    C0 = A2 * K1 - A1 * K2

    norm2 = Cx * Cx + Cy * Cy
    ok_base = (A1 > 1e-4) & (norm2 > 1e-6) & (K2 > 0.0)
    inv_n = np.where(ok_base, 1.0 / np.sqrt(np.maximum(norm2, 1e-12)), 0.0)
    ux, uy = Cx * inv_n, Cy * inv_n
    vx, vy = -uy, ux
    s0 = C0 * inv_n
    inv_A1 = np.where(ok_base, 1.0 / np.maximum(A1, 1e-9), 0.0)
    alpha = (s0 * (pxl * ux + pyl * uy) + K1) * inv_A1
    beta = (pxl * vx + pyl * vy) * inv_A1
    qa = 1.0 - beta * beta
    qb = -2.0 * alpha * beta
    qc = s0 * s0 - alpha * alpha
    disc = qb * qb - 4.0 * qa * qc
    ok = ok_base & (disc >= 0.0) & (np.abs(qa) > 1e-8)
    sqd = np.sqrt(np.maximum(disc, 0.0))
    inv_2qa = np.where(ok, 0.5 / np.where(np.abs(qa) > 1e-8, qa, 1.0), 0.0)
    t1 = (-qb + sqd) * inv_2qa
    t2 = (-qb - sqd) * inv_2qa

    def _pack(t):
        px = s0 * ux + t * vx
        py = s0 * uy + t * vy
        pt = alpha + beta * t
        valid = ok & (pt > 0.5) & (pt < 1500.0)
        return valid, px, py, pt * sh, pt * ch

    return _pack(t1), _pack(t2)


def compute_helicity_triad_observables(
    et, pxt, pyt, pzt, etb, pxtb, pytb, pztb,
    elp, pxlp, pylp, pzlp, elm, pxlm, pylm, pzlm,
) -> dict[str, np.ndarray]:
    """Given (t, tbar, l+, l-) 4-momenta, compute exact Bernreuther helicity-triad xi_ij & m_tt."""
    ett = et + etb
    pxtt = pxt + pxtb
    pytt = pyt + pytb
    pztt = pzt + pztb
    m_tt = np.sqrt(np.maximum(0.0, ett * ett - (pxtt * pxtt + pytt * pytt + pztt * pztt)))

    btt_x = pxtt / np.maximum(ett, 1e-9)
    btt_y = pytt / np.maximum(ett, 1e-9)
    btt_z = pztt / np.maximum(ett, 1e-9)
    et_cm, pxt_cm, pyt_cm, pzt_cm = _boost_vec(et, pxt, pyt, pzt, btt_x, btt_y, btt_z)
    etb_cm, pxtb_cm, pytb_cm, pztb_cm = _boost_vec(etb, pxtb, pytb, pztb, btt_x, btt_y, btt_z)
    elp_cm, pxlp_cm, pylp_cm, pzlp_cm = _boost_vec(elp, pxlp, pylp, pzlp, btt_x, btt_y, btt_z)
    elm_cm, pxlm_cm, pylm_cm, pzlm_cm = _boost_vec(elm, pxlm, pylm, pzlm, btt_x, btt_y, btt_z)

    pt_cm_mag = np.maximum(np.sqrt(pxt_cm**2 + pyt_cm**2 + pzt_cm**2), 1e-9)
    kx, ky, kz = pxt_cm / pt_cm_mag, pyt_cm / pt_cm_mag, pzt_cm / pt_cm_mag
    yk = kz
    sgn_yk = np.where(yk >= 0.0, 1.0, -1.0)
    r_den = np.maximum(np.sqrt(np.maximum(1.0 - yk * yk, 0.0)), 1e-9)
    rx = sgn_yk * (-yk * kx) / r_den
    ry = sgn_yk * (-yk * ky) / r_den
    rz = sgn_yk * (1.0 - yk * kz) / r_den
    nx = ky * rz - kz * ry
    ny = kz * rx - kx * rz
    nz = kx * ry - ky * rx

    _, pxp_r, pyp_r, pzp_r = _boost_vec(
        elp_cm, pxlp_cm, pylp_cm, pzlp_cm,
        pxt_cm / np.maximum(et_cm, 1e-9), pyt_cm / np.maximum(et_cm, 1e-9), pzt_cm / np.maximum(et_cm, 1e-9),
    )
    _, pxm_r, pym_r, pzm_r = _boost_vec(
        elm_cm, pxlm_cm, pylm_cm, pzlm_cm,
        pxtb_cm / np.maximum(etb_cm, 1e-9), pytb_cm / np.maximum(etb_cm, 1e-9), pztb_cm / np.maximum(etb_cm, 1e-9),
    )
    mp = np.maximum(np.sqrt(pxp_r**2 + pyp_r**2 + pzp_r**2), 1e-9)
    mm = np.maximum(np.sqrt(pxm_r**2 + pym_r**2 + pzm_r**2), 1e-9)
    lpx, lpy, lpz = pxp_r / mp, pyp_r / mp, pzp_r / mp
    lmx, lmy, lmz = pxm_r / mm, pym_r / mm, pzm_r / mm

    lp_k = lpx * kx + lpy * ky + lpz * kz
    lp_r = lpx * rx + lpy * ry + lpz * rz
    lp_n = lpx * nx + lpy * ny + lpz * nz
    lm_k = lmx * kx + lmy * ky + lmz * kz
    lm_r = lmx * rx + lmy * ry + lmz * rz
    lm_n = lmx * nx + lmy * ny + lmz * nz

    return {
        "m_tt": m_tt,
        "xi_kk": lp_k * lm_k,
        "xi_rr": lp_r * lm_r,
        "xi_nn": lp_n * lm_n,
        "xi_nr_minus": 0.5 * (lp_n * lm_r - lp_r * lm_n),
        "xi_nk_minus": 0.5 * (lp_n * lm_k - lp_k * lm_n),
        "cos_phi": lp_k * lm_k + lp_r * lm_r + lp_n * lm_n,
    }


def solve_nw_chunked(
    el_p, pxl_p, pyl_p, pzl_p, el_m, pxl_m, pyl_m, pzl_m,
    eb1, pxb1, pyb1, pzb1, eb2, pxb2, pyb2, pzb2, met_x, met_y,
    chunk_sz: int = 3000,
) -> dict[str, np.ndarray]:
    n = len(el_p)
    if n == 0:
        return {}
    eta_grid = np.linspace(-2.7, 2.7, 13)
    inv_2sig2 = 1.0 / (2.0 * 25.0 * 25.0)
    et_all = np.zeros(n); pxt_all = np.zeros(n); pyt_all = np.zeros(n); pzt_all = np.zeros(n)
    etb_all = np.zeros(n); pxtb_all = np.zeros(n); pytb_all = np.zeros(n); pztb_all = np.zeros(n)
    ok_all = np.zeros(n, dtype=bool)

    for s0 in range(0, n, chunk_sz):
        s1 = min(n, s0 + chunk_sz)
        sl = slice(s0, s1)
        m = s1 - s0
        pairings = [
            (eb1[sl], pxb1[sl], pyb1[sl], pzb1[sl], eb2[sl], pxb2[sl], pyb2[sl], pzb2[sl]),
            (eb2[sl], pxb2[sl], pyb2[sl], pzb2[sl], eb1[sl], pxb1[sl], pyb1[sl], pzb1[sl]),
        ]
        pres = []
        for (ebp, pxbp, pybp, pzbp, ebm, pxbm, pybm, pzbm) in pairings:
            p_sw = np.zeros(m)
            p_et = np.zeros(m); p_pxt = np.zeros(m); p_pyt = np.zeros(m); p_pzt = np.zeros(m)
            p_etb = np.zeros(m); p_pxtb = np.zeros(m); p_pytb = np.zeros(m); p_pztb = np.zeros(m)
            nu_s, nub_s = [], []
            for eta in eta_grid:
                nu_s.extend(_solve_single_nu_for_eta(el_p[sl], pxl_p[sl], pyl_p[sl], pzl_p[sl], ebp, pxbp, pybp, pzbp, eta))
                nub_s.extend(_solve_single_nu_for_eta(el_m[sl], pxl_m[sl], pyl_m[sl], pzl_m[sl], ebm, pxbm, pybm, pzbm, eta))
            nv = np.stack([x[0] for x in nu_s]); npx = np.stack([x[1] for x in nu_s])
            npy = np.stack([x[2] for x in nu_s]); npz = np.stack([x[3] for x in nu_s]); ne = np.stack([x[4] for x in nu_s])
            bv = np.stack([x[0] for x in nub_s]); bpx = np.stack([x[1] for x in nub_s])
            bpy = np.stack([x[2] for x in nub_s]); bpz = np.stack([x[3] for x in nub_s]); be = np.stack([x[4] for x in nub_s])
            for i in range(26):
                okp = nv[i][None, :] & bv
                dx = (npx[i][None, :] + bpx) - met_x[sl][None, :]
                dy = (npy[i][None, :] + bpy) - met_y[sl][None, :]
                w = np.where(okp, np.exp(-np.minimum((dx * dx + dy * dy) * inv_2sig2, 40.0)), 0.0)
                wrs = np.sum(w, axis=0)
                if not np.any(wrs > 1e-12):
                    continue
                p_sw += wrs
                p_et += wrs * (el_p[sl] + ebp + ne[i])
                p_pxt += wrs * (pxl_p[sl] + pxbp + npx[i])
                p_pyt += wrs * (pyl_p[sl] + pybp + npy[i])
                p_pzt += wrs * (pzl_p[sl] + pzbp + npz[i])
                p_etb += np.sum(w * (el_m[sl][None, :] + ebm[None, :] + be), axis=0)
                p_pxtb += np.sum(w * (pxl_m[sl][None, :] + pxbm[None, :] + bpx), axis=0)
                p_pytb += np.sum(w * (pyl_m[sl][None, :] + pybm[None, :] + bpy), axis=0)
                p_pztb += np.sum(w * (pzl_m[sl][None, :] + pzbm[None, :] + bpz), axis=0)
            pres.append((p_sw, p_et, p_pxt, p_pyt, p_pzt, p_etb, p_pxtb, p_pytb, p_pztb))

        use0 = pres[0][0] >= pres[1][0]
        sw = np.where(use0, pres[0][0], pres[1][0])
        ok = sw > 1e-6
        inv_sw = np.where(ok, 1.0 / np.maximum(sw, 1e-12), 0.0)
        ok_all[sl] = ok
        et_all[sl] = np.where(use0, pres[0][1], pres[1][1]) * inv_sw
        pxt_all[sl] = np.where(use0, pres[0][2], pres[1][2]) * inv_sw
        pyt_all[sl] = np.where(use0, pres[0][3], pres[1][3]) * inv_sw
        pzt_all[sl] = np.where(use0, pres[0][4], pres[1][4]) * inv_sw
        etb_all[sl] = np.where(use0, pres[0][5], pres[1][5]) * inv_sw
        pxtb_all[sl] = np.where(use0, pres[0][6], pres[1][6]) * inv_sw
        pytb_all[sl] = np.where(use0, pres[0][7], pres[1][7]) * inv_sw
        pztb_all[sl] = np.where(use0, pres[0][8], pres[1][8]) * inv_sw

    obs = compute_helicity_triad_observables(
        et_all, pxt_all, pyt_all, pzt_all, etb_all, pxtb_all, pytb_all, pztb_all,
        el_p, pxl_p, pyl_p, pzl_p, el_m, pxl_m, pyl_m, pzl_m,
    )
    obs["ok"] = ok_all
    return obs


def summarize_ttbar_arrays(
    m_tt: np.ndarray, xi_kk: np.ndarray, xi_rr: np.ndarray, xi_nn: np.ndarray,
    xi_nr_m: np.ndarray, xi_nk_m: np.ndarray, cos_phi: np.ndarray, w: np.ndarray,
) -> dict[str, Any]:
    """Compute spin tensor diagonals, D, toponium-immune R_ttbar, and CP-odd (C_nr^-, C_nk^-) with delta-method SEs."""
    bins = [
        ("inclusive", 0.0, 1e9),
        ("mtt_300_420_thresh", 300.0, 420.0),
        ("mtt_420_550_mid", 420.0, 550.0),
        ("mtt_550_800_high", 550.0, 800.0),
        ("mtt_gt800_boost", 800.0, 5000.0),
    ]
    out: dict[str, Any] = {}
    for bname, lo, hi in bins:
        sel = np.isfinite(m_tt) & (m_tt >= lo) & (m_tt < hi) & np.isfinite(w) & (w != 0.0)
        n = int(np.sum(sel))
        if n < 30:
            out[bname] = {"N": n}
            continue
        ws = w[sel]
        sw = float(np.sum(ws))
        if abs(sw) < 1e-12:
            out[bname] = {"N": n}
            continue
        wn = ws / sw
        # Convention: C_ij^spin = -9 * E[xi_ij]  (matches CMS TOP-23-007 Bernreuther quantum spin convention!)
        # Note: singlet has C_kk = C_rr = C_nn = -1, D = (C_kk + C_rr + C_nn)/3 = -3 * E[cos_phi] = -1!
        ckk = -9.0 * float(np.sum(wn * xi_kk[sel]))
        crr = -9.0 * float(np.sum(wn * xi_rr[sel]))
        cnn = -9.0 * float(np.sum(wn * xi_nn[sel]))
        d_val = -3.0 * float(np.sum(wn * cos_phi[sel]))
        cnr_m = -9.0 * float(np.sum(wn * xi_nr_m[sel]))
        cnk_m = -9.0 * float(np.sum(wn * xi_nk_m[sel]))

        # Exact influence-function SE for R_ttbar = (C_rr - C_nn) / (1 + C_kk)
        v_kk = -9.0 * xi_kk[sel] - ckk
        v_rr = -9.0 * xi_rr[sel] - crr
        v_nn = -9.0 * xi_nn[sel] - cnn
        v_d = -3.0 * cos_phi[sel] - d_val
        v_nr = -9.0 * xi_nr_m[sel] - cnr_m
        v_nk = -9.0 * xi_nk_m[sel] - cnk_m

        se_kk = math.sqrt(max(float(np.sum((wn ** 2) * (v_kk ** 2))), 0.0))
        se_rr = math.sqrt(max(float(np.sum((wn ** 2) * (v_rr ** 2))), 0.0))
        se_nn = math.sqrt(max(float(np.sum((wn ** 2) * (v_nn ** 2))), 0.0))
        se_d = math.sqrt(max(float(np.sum((wn ** 2) * (v_d ** 2))), 0.0))
        se_nr = math.sqrt(max(float(np.sum((wn ** 2) * (v_nr ** 2))), 0.0))
        se_nk = math.sqrt(max(float(np.sum((wn ** 2) * (v_nk ** 2))), 0.0))

        denom = 1.0 + ckk
        if abs(denom) > 0.05:
            r_val = (crr - cnn) / denom
            inf_r = ((v_rr - v_nn) - r_val * v_kk) / denom
            se_r = math.sqrt(max(float(np.sum((wn ** 2) * (inf_r ** 2))), 0.0))
        else:
            r_val, se_r = None, None

        out[bname] = {
            "N": n,
            "C_kk": round(ckk, 5), "se_kk": round(se_kk, 5),
            "C_rr": round(crr, 5), "se_rr": round(se_rr, 5),
            "C_nn": round(cnn, 5), "se_nn": round(se_nn, 5),
            "D": round(d_val, 5), "se_D": round(se_d, 5),
            "R_ttbar": round(r_val, 5) if r_val is not None else None,
            "se_R": round(se_r, 5) if se_r is not None else None,
            "C_nr_minus": round(cnr_m, 5), "se_nr_minus": round(se_nr, 5),
            "z_nr_minus": round(cnr_m / max(se_nr, 1e-9), 2),
            "C_nk_minus": round(cnk_m, 5), "se_nk_minus": round(se_nk, 5),
            "z_nk_minus": round(cnk_m / max(se_nk, 1e-9), 2),
        }
    return out


def run_module1_ttbar(payload: dict[str, Any]) -> dict[str, Any]:
    t0 = time.time()
    print("[M1] Starting blinded ATLAS+CMS ttbar -> e mu + >=2j...", file=sys.stderr, flush=True)
    cert = {int(k): [(int(a), int(b)) for a, b in v] for k, v in payload["cms_golden_2016"].items()}
    blind_skipped = {"atlas": 0, "cms": 0}

    def _run_atlas_tt(urls: list[str], is_mc: bool, max_per_file: int) -> dict[str, Any]:
        cols = {k: [] for k in ("split", "w", "m_tt", "xi_kk", "xi_rr", "xi_nn", "xi_nr_minus", "xi_nk_minus", "cos_phi")}
        b_list = [
            "runNumber", "eventNumber", "met", "met_phi",
            "lep_pt", "lep_eta", "lep_phi", "lep_charge", "lep_type", "lep_isTightID", "lep_isTightIso",
            "jet_pt", "jet_eta", "jet_phi", "jet_e", "jet_btag_quantile",
        ]
        if is_mc:
            b_list += ["mcWeight", "ScaleFactor_ELE", "ScaleFactor_MUON", "ScaleFactor_LepTRIGGER", "ScaleFactor_FTAG", "ScaleFactor_PILEUP"]

        def _proc_one(u: str):
            loc = {k: [] for k in cols}
            loc_blind = 0
            try:
                with open_eos_root(u) as f:
                    tr = f["analysis"]
                    keep_b = [b for b in b_list if b in set(tr.keys())]
                    for arr in tr.iterate(keep_b, step_size=200_000, entry_stop=min(tr.num_entries, max_per_file), library="ak"):
                        nc = len(arr)
                        if is_mc:
                            w_mc = ak.to_numpy(arr["mcWeight"]).astype(np.float64)
                            for sf in ("ScaleFactor_ELE", "ScaleFactor_MUON", "ScaleFactor_LepTRIGGER", "ScaleFactor_FTAG", "ScaleFactor_PILEUP"):
                                if sf in arr.fields:
                                    w_mc = w_mc * ak.to_numpy(arr[sf]).astype(np.float64)
                        else:
                            w_mc = np.ones(nc, dtype=np.float64)

                        lok = (arr["lep_pt"] >= 20.0) & (np.abs(arr["lep_eta"]) < 2.47) & (arr["lep_isTightID"] == 1) & (arr["lep_isTightIso"] == 1)
                        lpt, leta, lphi, lq, lfl = arr["lep_pt"][lok], arr["lep_eta"][lok], arr["lep_phi"][lok], arr["lep_charge"][lok], arr["lep_type"][lok]
                        lo = ak.argsort(lpt, axis=1, ascending=False)
                        lpt, leta, lphi, lq, lfl = lpt[lo], leta[lo], lphi[lo], lq[lo], lfl[lo]
                        ev_m = ak.to_numpy(ak.num(lpt, axis=1)) == 2
                        if not np.any(ev_m):
                            continue
                        arr, w_mc = arr[ev_m], w_mc[ev_m]
                        Lpt, Leta, Lphi, Lq, Lfl = _pad2d(lpt[ev_m], 2), _pad2d(leta[ev_m], 2), _pad2d(lphi[ev_m], 2), _pad2d(lq[ev_m], 2), _pad2d(lfl[ev_m], 2)
                        emu = ((Lq[:, 0] * Lq[:, 1]) < 0) & (Lfl[:, 0] != Lfl[:, 1]) & (Lpt[:, 0] >= 27.0)
                        if not np.any(emu):
                            continue
                        arr, w_mc = arr[emu], w_mc[emu]
                        Lpt, Leta, Lphi, Lq = Lpt[emu], Leta[emu], Lphi[emu], Lq[emu]

                        # STRICT BLINDING GUARD BEFORE OBSERVABLE COMPUTATION!
                        if not is_mc:
                            runs = ak.to_numpy(arr["runNumber"]).astype(np.int64)
                            evts = ak.to_numpy(arr["eventNumber"]).astype(np.int64)
                            sc = assign_split_code(runs, np.zeros(len(runs), dtype=np.int64), evts)
                            loc_blind += int(np.sum(sc == 2))
                            unb = sc != 2
                            if not np.any(unb):
                                continue
                            arr, w_mc, sc = arr[unb], w_mc[unb], sc[unb]
                            Lpt, Leta, Lphi, Lq = Lpt[unb], Leta[unb], Lphi[unb], Lq[unb]
                            assert np.all(sc != 2), "BLIND fold leakage prevented!"
                        else:
                            sc = np.full(len(arr), -1, dtype=np.int8)

                        l0_pos = Lq[:, 0] > 0
                        lp_pt = np.where(l0_pos, Lpt[:, 0], Lpt[:, 1]); lm_pt = np.where(l0_pos, Lpt[:, 1], Lpt[:, 0])
                        lp_eta = np.where(l0_pos, Leta[:, 0], Leta[:, 1]); lm_eta = np.where(l0_pos, Leta[:, 1], Leta[:, 0])
                        lp_phi = np.where(l0_pos, Lphi[:, 0], Lphi[:, 1]); lm_phi = np.where(l0_pos, Lphi[:, 1], Lphi[:, 0])

                        jpt, jeta, jphi, je = arr["jet_pt"], arr["jet_eta"], arr["jet_phi"], arr["jet_e"]
                        dr1 = np.hypot(jeta - lp_eta, (jphi - lp_phi + np.pi) % (2 * np.pi) - np.pi)
                        dr2 = np.hypot(jeta - lm_eta, (jphi - lm_phi + np.pi) % (2 * np.pi) - np.pi)
                        jok = (jpt > 25.0) & (np.abs(jeta) < 2.5) & (dr1 > 0.4) & (dr2 > 0.4)
                        jp, jea, jph, jen, jb = jpt[jok], jeta[jok], jphi[jok], je[jok], (arr["jet_btag_quantile"][jok] >= 4)
                        nj = ak.to_numpy(ak.num(jp, axis=1)); nb = ak.to_numpy(ak.sum(jb, axis=1))
                        met = ak.to_numpy(arr["met"]).astype(np.float64); met_phi = ak.to_numpy(arr["met_phi"]).astype(np.float64)

                        z0 = np.zeros(len(lp_pt))
                        elp, pxlp, pylp, pzlp = _p4(lp_pt, lp_eta, lp_phi, z0)
                        elm, pxlm, pylm, pzlm = _p4(lm_pt, lm_eta, lm_phi, z0)
                        m_ll = np.sqrt(np.maximum(0.0, (elp + elm)**2 - ((pxlp + pxlm)**2 + (pylp + pylm)**2 + (pzlp + pzlm)**2)))
                        keep = (m_ll >= 20.0) & (met >= 30.0) & (nj >= 2) & (nb >= 1)
                        if not np.any(keep):
                            continue
                        ik = np.flatnonzero(keep)
                        b_key = ak.where(jb[ik], -jp[ik], 1e5 - jp[ik])
                        bo = ak.argsort(b_key, axis=1)
                        Bpt = _pad2d(jp[ik][bo], 2); Beta = _pad2d(jea[ik][bo], 2); Bphi = _pad2d(jph[ik][bo], 2); Ben = _pad2d(jen[ik][bo], 2, 0.0)
                        Bm = np.sqrt(np.maximum(0.0, Ben**2 - (Bpt**2 + (Bpt * np.sinh(Beta))**2)))
                        eb1, pxb1, pyb1, pzb1 = _p4(Bpt[:, 0], Beta[:, 0], Bphi[:, 0], np.nan_to_num(Bm[:, 0]))
                        eb2, pxb2, pyb2, pzb2 = _p4(Bpt[:, 1], Beta[:, 1], Bphi[:, 1], np.nan_to_num(Bm[:, 1]))

                        nw = solve_nw_chunked(
                            elp[ik], pxlp[ik], pylp[ik], pzlp[ik], elm[ik], pxlm[ik], pylm[ik], pzlm[ik],
                            eb1, pxb1, pyb1, pzb1, eb2, pxb2, pyb2, pzb2,
                            met[ik] * np.cos(met_phi[ik]), met[ik] * np.sin(met_phi[ik]),
                        )
                        ok = nw["ok"]
                        if not np.any(ok):
                            continue
                        loc["split"].append(sc[ik][ok])
                        loc["w"].append(w_mc[ik][ok])
                        for k in ("m_tt", "xi_kk", "xi_rr", "xi_nn", "xi_nr_minus", "xi_nk_minus", "cos_phi"):
                            loc[k].append(nw[k][ok])
            except Exception as exc:
                print(f"  [warn M1 ATL] {u[-45:]}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
            print(f"  [M1 ATL] done {u.split('/')[-1]} (n={sum(len(x) for x in loc['w'])})", file=sys.stderr, flush=True)
            return loc, loc_blind

        with ThreadPoolExecutor(max_workers=2) as ex:
            for loc, lb in ex.map(_proc_one, urls):
                if not is_mc:
                    blind_skipped["atlas"] += lb
                for k in cols:
                    cols[k].extend(loc[k])
        if not cols["w"]:
            return {}
        M = {k: np.concatenate(cols[k]) for k in cols}
        if is_mc:
            return {"MC_RECO": summarize_ttbar_arrays(M["m_tt"], M["xi_kk"], M["xi_rr"], M["xi_nn"], M["xi_nr_minus"], M["xi_nk_minus"], M["cos_phi"], M["w"])}
        res = {}
        for nm, code in (("DISCOVERY", 0), ("TRANSFER", 1)):
            s = M["split"] == code
            res[nm] = summarize_ttbar_arrays(M["m_tt"][s], M["xi_kk"][s], M["xi_rr"][s], M["xi_nn"][s], M["xi_nr_minus"][s], M["xi_nk_minus"][s], M["cos_phi"][s], M["w"][s])
        return res

    def _run_cms_tt(urls: list[str], is_mc: bool, max_per_file: int) -> dict[str, Any]:
        cols = {k: [] for k in ("split", "w", "m_tt", "xi_kk", "xi_rr", "xi_nn", "xi_nr_minus", "xi_nk_minus", "cos_phi")}
        tcols = {k: [] for k in ("w", "m_tt", "xi_kk", "xi_rr", "xi_nn", "xi_nr_minus", "xi_nk_minus", "cos_phi")}
        b_list = [
            "run", "luminosityBlock", "event", "MET_pt", "MET_phi",
            "Muon_pt", "Muon_eta", "Muon_phi", "Muon_charge", "Muon_tightId", "Muon_pfRelIso04_all",
            "Electron_pt", "Electron_eta", "Electron_phi", "Electron_charge", "Electron_cutBased", "Electron_pfRelIso03_all",
            "Jet_pt", "Jet_eta", "Jet_phi", "Jet_mass", "Jet_btagDeepB", "Jet_jetId",
        ]
        if is_mc:
            b_list += ["genWeight", "GenPart_pdgId", "GenPart_status", "GenPart_statusFlags", "GenPart_pt", "GenPart_eta", "GenPart_phi", "GenPart_mass"]

        def _proc_one(u: str):
            loc = {k: [] for k in cols}
            tloc = {k: [] for k in tcols}
            loc_blind = 0
            try:
                with open_eos_root(u) as f:
                    tr = f["Events"]
                    keep_b = [b for b in b_list if b in set(tr.keys())]
                    for arr in tr.iterate(keep_b, step_size=120_000, entry_stop=min(tr.num_entries, max_per_file), library="ak"):
                        nc = len(arr)
                        w_mc = ak.to_numpy(arr["genWeight"]).astype(np.float64) if (is_mc and "genWeight" in arr.fields) else np.ones(nc, dtype=np.float64)

                        # Gen-Level Truth extraction on CMS ttbar MC (exact Reco-vs-Truth calibration!)
                        if is_mc and "GenPart_pdgId" in arr.fields:
                            gpid = arr["GenPart_pdgId"]
                            gflg = arr["GenPart_statusFlags"]
                            gst = arr["GenPart_status"]
                            is_t = (gpid == 6) & ((gflg & 8192) != 0)
                            is_tb = (gpid == -6) & ((gflg & 8192) != 0)
                            # Prompt hard-process leptons (e/mu)
                            is_lp = ((gpid == -11) | (gpid == -13)) & (gst == 1) & ((gflg & 1) != 0) & ((gflg & 256) != 0)
                            is_lm = ((gpid == 11) | (gpid == 13)) & (gst == 1) & ((gflg & 1) != 0) & ((gflg & 256) != 0)
                            gt_ok = (ak.to_numpy(ak.num(gpid[is_t], axis=1)) == 1) & (ak.to_numpy(ak.num(gpid[is_tb], axis=1)) == 1) & (ak.to_numpy(ak.num(gpid[is_lp], axis=1)) == 1) & (ak.to_numpy(ak.num(gpid[is_lm], axis=1)) == 1)
                            if np.any(gt_ok):
                                ga = arr[gt_ok]
                                gw = w_mc[gt_ok]
                                gpid_s, gflg_s, gst_s = ga["GenPart_pdgId"], ga["GenPart_statusFlags"], ga["GenPart_status"]
                                m_t = (gpid_s == 6) & ((gflg_s & 8192) != 0)
                                m_tb = (gpid_s == -6) & ((gflg_s & 8192) != 0)
                                m_lp = ((gpid_s == -11) | (gpid_s == -13)) & (gst_s == 1) & ((gflg_s & 1) != 0) & ((gflg_s & 256) != 0)
                                m_lm = ((gpid_s == 11) | (gpid_s == 13)) & (gst_s == 1) & ((gflg_s & 1) != 0) & ((gflg_s & 256) != 0)
                                def _g4(msk, default_m=0.0):
                                    pt = ak.to_numpy(ga["GenPart_pt"][msk][:, 0]).astype(np.float64)
                                    eta = ak.to_numpy(ga["GenPart_eta"][msk][:, 0]).astype(np.float64)
                                    phi = ak.to_numpy(ga["GenPart_phi"][msk][:, 0]).astype(np.float64)
                                    ms = ak.to_numpy(ga["GenPart_mass"][msk][:, 0]).astype(np.float64)
                                    ms = np.where(ms > 0.0, ms, default_m)
                                    return _p4(pt, eta, phi, ms)
                                et, pxt, pyt, pzt = _g4(m_t, MT_GEV)
                                etb, pxtb, pytb, pztb = _g4(m_tb, MT_GEV)
                                elp, pxlp, pylp, pzlp = _g4(m_lp, 0.0)
                                elm, pxlm, pylm, pzlm = _g4(m_lm, 0.0)
                                tobs = compute_helicity_triad_observables(et, pxt, pyt, pzt, etb, pxtb, pytb, pztb, elp, pxlp, pylp, pzlp, elm, pxlm, pylm, pzlm)
                                tloc["w"].append(gw)
                                for k in ("m_tt", "xi_kk", "xi_rr", "xi_nn", "xi_nr_minus", "xi_nk_minus", "cos_phi"):
                                    tloc[k].append(tobs[k])

                        # Reco e-mu + >=2j selection
                        mok = (arr["Muon_pt"] >= 20.0) & (np.abs(arr["Muon_eta"]) < 2.4) & arr["Muon_tightId"] & (arr["Muon_pfRelIso04_all"] < 0.15)
                        eok = (arr["Electron_pt"] >= 20.0) & (np.abs(arr["Electron_eta"]) < 2.47) & (arr["Electron_cutBased"] >= 3) & (arr["Electron_pfRelIso03_all"] < 0.15)
                        tt_m = (ak.to_numpy(ak.num(arr["Muon_pt"][mok], axis=1)) == 1) & (ak.to_numpy(ak.num(arr["Electron_pt"][eok], axis=1)) == 1)
                        if not np.any(tt_m):
                            continue
                        sub, ws = arr[tt_m], w_mc[tt_m]
                        runs = ak.to_numpy(sub["run"]).astype(np.int64)
                        lumis = ak.to_numpy(sub["luminosityBlock"]).astype(np.int64)
                        evts = ak.to_numpy(sub["event"]).astype(np.int64)
                        if not is_mc:
                            cm = golden_mask(runs, lumis, cert)
                            if not np.any(cm):
                                continue
                            sub, ws, runs, lumis, evts = sub[cm], ws[cm], runs[cm], lumis[cm], evts[cm]
                            sc = assign_split_code(runs, lumis, evts)
                            loc_blind += int(np.sum(sc == 2))
                            unb = sc != 2
                            if not np.any(unb):
                                continue
                            sub, ws, sc = sub[unb], ws[unb], sc[unb]
                            assert np.all(sc != 2), "BLIND fold leakage prevented!"
                        else:
                            sc = np.full(len(sub), -1, dtype=np.int8)

                        mm = (sub["Muon_pt"] >= 20.0) & (np.abs(sub["Muon_eta"]) < 2.4) & sub["Muon_tightId"] & (sub["Muon_pfRelIso04_all"] < 0.15)
                        em = (sub["Electron_pt"] >= 20.0) & (np.abs(sub["Electron_eta"]) < 2.47) & (sub["Electron_cutBased"] >= 3) & (sub["Electron_pfRelIso03_all"] < 0.15)
                        mpt = ak.to_numpy(sub["Muon_pt"][mm][:, 0]); meta = ak.to_numpy(sub["Muon_eta"][mm][:, 0]); mphi = ak.to_numpy(sub["Muon_phi"][mm][:, 0]); mq = ak.to_numpy(sub["Muon_charge"][mm][:, 0])
                        ept = ak.to_numpy(sub["Electron_pt"][em][:, 0]); eeta = ak.to_numpy(sub["Electron_eta"][em][:, 0]); ephi = ak.to_numpy(sub["Electron_phi"][em][:, 0]); eq = ak.to_numpy(sub["Electron_charge"][em][:, 0])
                        os_m = ((mq * eq) < 0) & (np.maximum(mpt, ept) >= 27.0)
                        if not np.any(os_m):
                            continue
                        sub, ws, sc = sub[os_m], ws[os_m], sc[os_m]
                        mpt, meta, mphi, mq = mpt[os_m], meta[os_m], mphi[os_m], mq[os_m]
                        ept, eeta, ephi = ept[os_m], eeta[os_m], ephi[os_m]
                        m_pos = mq > 0
                        lp_pt = np.where(m_pos, mpt, ept); lm_pt = np.where(m_pos, ept, mpt)
                        lp_eta = np.where(m_pos, meta, eeta); lm_eta = np.where(m_pos, eeta, meta)
                        lp_phi = np.where(m_pos, mphi, ephi); lm_phi = np.where(m_pos, ephi, mphi)

                        jid = sub["Jet_jetId"] >= 2
                        jpt, jeta, jphi, jm, jb = sub["Jet_pt"][jid], sub["Jet_eta"][jid], sub["Jet_phi"][jid], sub["Jet_mass"][jid], (sub["Jet_btagDeepB"][jid] > 0.5847)
                        dr1 = np.hypot(jeta - lp_eta, (jphi - lp_phi + np.pi) % (2 * np.pi) - np.pi)
                        dr2 = np.hypot(jeta - lm_eta, (jphi - lm_phi + np.pi) % (2 * np.pi) - np.pi)
                        jok = (jpt > 25.0) & (np.abs(jeta) < 2.5) & (dr1 > 0.4) & (dr2 > 0.4)
                        jp, jea, jph, jma, jbt = jpt[jok], jeta[jok], jphi[jok], jm[jok], jb[jok]
                        nj = ak.to_numpy(ak.num(jp, axis=1)); nb = ak.to_numpy(ak.sum(jbt, axis=1))
                        met = ak.to_numpy(sub["MET_pt"]).astype(np.float64); met_phi = ak.to_numpy(sub["MET_phi"]).astype(np.float64)

                        z0 = np.zeros(len(lp_pt))
                        elp, pxlp, pylp, pzlp = _p4(lp_pt, lp_eta, lp_phi, z0)
                        elm, pxlm, pylm, pzlm = _p4(lm_pt, lm_eta, lm_phi, z0)
                        m_ll = np.sqrt(np.maximum(0.0, (elp + elm)**2 - ((pxlp + pxlm)**2 + (pylp + pylm)**2 + (pzlp + pzlm)**2)))
                        keep = (m_ll >= 20.0) & (met >= 30.0) & (nj >= 2) & (nb >= 1)
                        if not np.any(keep):
                            continue
                        ik = np.flatnonzero(keep)
                        b_key = ak.where(jbt[ik], -jp[ik], 1e5 - jp[ik])
                        bo = ak.argsort(b_key, axis=1)
                        Bpt = _pad2d(jp[ik][bo], 2); Beta = _pad2d(jea[ik][bo], 2); Bphi = _pad2d(jph[ik][bo], 2); Bm = _pad2d(jma[ik][bo], 2, 0.0)
                        eb1, pxb1, pyb1, pzb1 = _p4(Bpt[:, 0], Beta[:, 0], Bphi[:, 0], np.nan_to_num(Bm[:, 0]))
                        eb2, pxb2, pyb2, pzb2 = _p4(Bpt[:, 1], Beta[:, 1], Bphi[:, 1], np.nan_to_num(Bm[:, 1]))
                        nw = solve_nw_chunked(
                            elp[ik], pxlp[ik], pylp[ik], pzlp[ik], elm[ik], pxlm[ik], pylm[ik], pzlm[ik],
                            eb1, pxb1, pyb1, pzb1, eb2, pxb2, pyb2, pzb2,
                            met[ik] * np.cos(met_phi[ik]), met[ik] * np.sin(met_phi[ik]),
                        )
                        ok = nw["ok"]
                        if not np.any(ok):
                            continue
                        loc["split"].append(sc[ik][ok])
                        loc["w"].append(ws[ik][ok])
                        for k in ("m_tt", "xi_kk", "xi_rr", "xi_nn", "xi_nr_minus", "xi_nk_minus", "cos_phi"):
                            loc[k].append(nw[k][ok])
            except Exception as exc:
                print(f"  [warn M1 CMS] {u[-45:]}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
            print(f"  [M1 CMS] done {u.split('/')[-1]} (reco={sum(len(x) for x in loc['w'])}, truth={sum(len(x) for x in tloc['w'])})", file=sys.stderr, flush=True)
            return loc, tloc, loc_blind

        with ThreadPoolExecutor(max_workers=2) as ex:
            for loc, tloc, lb in ex.map(_proc_one, urls):
                if not is_mc:
                    blind_skipped["cms"] += lb
                for k in cols:
                    cols[k].extend(loc[k])
                for k in tcols:
                    tcols[k].extend(tloc[k])
        res: dict[str, Any] = {}
        if cols["w"]:
            M = {k: np.concatenate(cols[k]) for k in cols}
            if is_mc:
                res["MC_RECO"] = summarize_ttbar_arrays(M["m_tt"], M["xi_kk"], M["xi_rr"], M["xi_nn"], M["xi_nr_minus"], M["xi_nk_minus"], M["cos_phi"], M["w"])
            else:
                for nm, code in (("DISCOVERY", 0), ("TRANSFER", 1)):
                    s = M["split"] == code
                    res[nm] = summarize_ttbar_arrays(M["m_tt"][s], M["xi_kk"][s], M["xi_rr"][s], M["xi_nn"][s], M["xi_nr_minus"][s], M["xi_nk_minus"][s], M["cos_phi"][s], M["w"][s])
        if is_mc and tcols["w"]:
            T = {k: np.concatenate(tcols[k]) for k in tcols}
            res["MC_GEN_TRUTH"] = summarize_ttbar_arrays(T["m_tt"], T["xi_kk"], T["xi_rr"], T["xi_nn"], T["xi_nr_minus"], T["xi_nk_minus"], T["cos_phi"], T["w"])
        return res

    atl_data = _run_atlas_tt(payload["atlas_2j2lmet30_data"], False, 300_000)
    atl_mc_py8 = _run_atlas_tt(payload["atlas_tt_mc_py8"], True, 250_000)
    cms_data = _run_cms_tt(payload["cms_muoneg_data"], False, 350_000)
    cms_mc_py8 = _run_cms_tt(payload["cms_tt_mc_py8"], True, 180_000)
    gc.collect()
    print(f"[M1] Complete in {time.time()-t0:.1f}s (blind skipped: {blind_skipped})", file=sys.stderr, flush=True)
    return {
        "elapsed_s": round(time.time() - t0, 1),
        "blind_events_skipped": blind_skipped,
        "ATLAS_DATA": atl_data,
        "ATLAS_MC_PHPY8": atl_mc_py8,
        "CMS_DATA": cms_data,
        "CMS_MC_PHPY8": cms_mc_py8,
    }


# ===========================================================================
# MODULE 2: RAW Z -> ll + jets (Law II (3-2sqrt(2)) + P3-THM-03 Z+1j vs Z+>=2j)
# ===========================================================================
def compute_cs_angles_vec(
    em, pxm, pym, pzm, ep, pxp, pyp, pzp,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact vectorized Collins-Soper angles (ok, m_ll, pt_z, cos_th, phi_cs)."""
    E = em + ep
    Px = pxm + pxp
    Py = pym + pyp
    Pz = pzm + pzp
    m2 = E * E - (Px * Px + Py * Py + Pz * Pz)
    pt_z = np.hypot(Px, Py)
    ok = (m2 > 16.0) & (E > np.abs(Pz) + 1e-6)
    m_ll = np.sqrt(np.maximum(m2, 0.0))
    sgn_y = np.where(Pz >= 0.0, 1.0, -1.0)

    bx = np.where(ok, Px / np.maximum(E, 1e-9), 0.0)
    by = np.where(ok, Py / np.maximum(E, 1e-9), 0.0)
    bz = np.where(ok, Pz / np.maximum(E, 1e-9), 0.0)
    _, lm_x, lm_y, lm_z = _boost_vec(em, pxm, pym, pzm, bx, by, bz)
    o1 = np.ones_like(E)
    z0 = np.zeros_like(E)
    _, k1_x, k1_y, k1_z = _boost_vec(o1, z0, z0, sgn_y, bx, by, bz)
    _, k2_x, k2_y, k2_z = _boost_vec(o1, z0, z0, -sgn_y, bx, by, bz)

    n1 = np.maximum(np.sqrt(k1_x**2 + k1_y**2 + k1_z**2), 1e-12)
    n2 = np.maximum(np.sqrt(k2_x**2 + k2_y**2 + k2_z**2), 1e-12)
    u1x, u1y, u1z = k1_x / n1, k1_y / n1, k1_z / n1
    u2x, u2y, u2z = k2_x / n2, k2_y / n2, k2_z / n2

    zx, zy, zz = u1x - u2x, u1y - u2y, u1z - u2z
    xx, xy, xz = -(u1x + u2x), -(u1y + u2y), -(u1z + u2z)
    nz = np.sqrt(zx**2 + zy**2 + zz**2)
    nx = np.sqrt(xx**2 + xy**2 + xz**2)
    ok = ok & (nz > 1e-6) & (nx > 1e-6)
    zx, zy, zz = zx / np.maximum(nz, 1e-12), zy / np.maximum(nz, 1e-12), zz / np.maximum(nz, 1e-12)
    xx, xy, xz = xx / np.maximum(nx, 1e-12), xy / np.maximum(nx, 1e-12), xz / np.maximum(nx, 1e-12)
    yx = zy * xz - zz * xy
    yy = zz * xx - zx * xz
    yz = zx * xy - zy * xx

    lm_n = np.maximum(np.sqrt(lm_x**2 + lm_y**2 + lm_z**2), 1e-12)
    ux, uy, uz = lm_x / lm_n, lm_y / lm_n, lm_z / lm_n
    cos_th = np.clip(ux * zx + uy * zy + uz * zz, -1.0, 1.0)
    phi_cs = np.arctan2(ux * yx + uy * yy + uz * yz, ux * xx + uy * xy + uz * xz)
    return ok, m_ll, pt_z, cos_th, phi_cs


def summarize_z_arrays(pt_z: np.ndarray, cos_th: np.ndarray, phi_cs: np.ndarray, n_jet: np.ndarray, w: np.ndarray) -> dict[str, Any]:
    """Compute exact Collins-Soper A_0, A_2, Lam-Tung (A_0-A_2) vs Law II ceiling across pT^Z bins and N_jet."""
    # Exact orthogonal estimators (verified): A0 = 4 - 10*cos^2(th), A2 = 10*sin^2(th)*cos(2*phi)
    a0_ev = 4.0 - 10.0 * (cos_th ** 2)
    a2_ev = 10.0 * (1.0 - cos_th ** 2) * np.cos(2.0 * phi_cs)
    lt_ev = a0_ev - a2_ev

    pt_bins = [
        ("pt_20_40", 20.0, 40.0),
        ("pt_40_80", 40.0, 80.0),
        ("pt_80_140", 80.0, 140.0),
        ("pt_140_220", 140.0, 220.0),
        ("pt_gt220", 220.0, 2000.0),
    ]
    out: dict[str, Any] = {"pt_bins": {}, "jet_split_pt_gt80": {}}
    for bname, lo, hi in pt_bins:
        sel = (pt_z >= lo) & (pt_z < hi)
        a0, sa0, n = _wmean_se(a0_ev[sel], w[sel])
        a2, sa2, _ = _wmean_se(a2_ev[sel], w[sel])
        lt, slt, _ = _wmean_se(lt_ev[sel], w[sel])
        ptm, _, _ = _wmean_se(pt_z[sel], w[sel])
        if a0 is None or ptm is None:
            out["pt_bins"][bname] = {"N": n}
            continue
        ceil_a0 = (ptm * ptm) / (ptm * ptm + C_LAW2_EXACT * MZ_GEV * MZ_GEV)
        lo_qg = (ptm * ptm) / (ptm * ptm + MZ_GEV * MZ_GEV)
        out["pt_bins"][bname] = {
            "N": n, "mean_pt_z": round(ptm, 2),
            "A0": round(a0, 5), "se_A0": round(sa0, 5),
            "A2": round(a2, 5), "se_A2": round(sa2, 5),
            "LT_diff": round(lt, 5), "se_LT": round(slt, 5),
            "law2_A0_ceiling_at_mean_pT": round(ceil_a0, 5),
            "lo_A0_equal_A2_ref": round(lo_qg, 5),
        }

    # P3-THM-03 Stage-I test: exclusive Z+1j vs non-coplanar Z+>=2j at matched pT^Z > 80 GeV!
    for jname, jcond in (("Z_eq1j_ptgt80", (pt_z >= 80.0) & (n_jet == 1)), ("Z_ge2j_ptgt80", (pt_z >= 80.0) & (n_jet >= 2))):
        a0, sa0, n = _wmean_se(a0_ev[jcond], w[jcond])
        a2, sa2, _ = _wmean_se(a2_ev[jcond], w[jcond])
        lt, slt, _ = _wmean_se(lt_ev[jcond], w[jcond])
        ptm, _, _ = _wmean_se(pt_z[jcond], w[jcond])
        out["jet_split_pt_gt80"][jname] = {
            "N": n,
            "mean_pt_z": round(ptm, 2) if ptm is not None else None,
            "A0": round(a0, 5) if a0 is not None else None, "se_A0": round(sa0, 5) if sa0 is not None else None,
            "A2": round(a2, 5) if a2 is not None else None, "se_A2": round(sa2, 5) if sa2 is not None else None,
            "LT_diff": round(lt, 5) if lt is not None else None, "se_LT": round(slt, 5) if slt is not None else None,
        }
    return out


def run_module2_zjets(payload: dict[str, Any]) -> dict[str, Any]:
    t0 = time.time()
    print("[M2] Starting blinded ATLAS+CMS Z -> ll + jets Collins-Soper tomography...", file=sys.stderr, flush=True)
    cert = {int(k): [(int(a), int(b)) for a, b in v] for k, v in payload["cms_golden_2016"].items()}
    blind_skipped = {"atlas": 0, "cms": 0}

    def _run_atlas_z(urls: list[str], is_mc: bool, max_per_file: int) -> dict[str, Any]:
        cols = {k: [] for k in ("split", "w", "pt_z", "cos_th", "phi_cs", "n_jet")}
        b_list = [
            "runNumber", "eventNumber", "met",
            "lep_pt", "lep_eta", "lep_phi", "lep_charge", "lep_type", "lep_isTightID", "lep_isTightIso",
            "jet_pt", "jet_eta", "jet_phi", "jet_btag_quantile",
        ]
        if is_mc:
            b_list += ["mcWeight", "ScaleFactor_ELE", "ScaleFactor_MUON", "ScaleFactor_PILEUP"]

        def _proc(u: str):
            loc = {k: [] for k in cols}
            lb = 0
            try:
                with open_eos_root(u) as f:
                    tr = f["analysis"]
                    keep_b = [b for b in b_list if b in set(tr.keys())]
                    for arr in tr.iterate(keep_b, step_size=200_000, entry_stop=min(tr.num_entries, max_per_file), library="ak"):
                        nc = len(arr)
                        if is_mc and "mcWeight" in arr.fields:
                            w_mc = ak.to_numpy(arr["mcWeight"]).astype(np.float64)
                            for sf in ("ScaleFactor_ELE", "ScaleFactor_MUON", "ScaleFactor_PILEUP"):
                                if sf in arr.fields:
                                    w_mc = w_mc * ak.to_numpy(arr[sf]).astype(np.float64)
                        else:
                            w_mc = np.ones(nc, dtype=np.float64)

                        lok = (arr["lep_pt"] >= 20.0) & (np.abs(arr["lep_eta"]) < 2.4) & (arr["lep_isTightID"] == 1) & (arr["lep_isTightIso"] == 1)
                        lpt, leta, lphi, lq, lfl = arr["lep_pt"][lok], arr["lep_eta"][lok], arr["lep_phi"][lok], arr["lep_charge"][lok], arr["lep_type"][lok]
                        lo = ak.argsort(lpt, axis=1, ascending=False)
                        lpt, leta, lphi, lq, lfl = lpt[lo], leta[lo], lphi[lo], lq[lo], lfl[lo]
                        ev_m = ak.to_numpy(ak.num(lpt, axis=1)) >= 2
                        if not np.any(ev_m):
                            continue
                        arr, w_mc = arr[ev_m], w_mc[ev_m]
                        Lpt, Leta, Lphi, Lq, Lfl = _pad2d(lpt[ev_m], 2), _pad2d(leta[ev_m], 2), _pad2d(lphi[ev_m], 2), _pad2d(lq[ev_m], 2), _pad2d(lfl[ev_m], 2)
                        sfos = (Lpt[:, 0] >= 27.0) & ((Lq[:, 0] * Lq[:, 1]) < 0) & (Lfl[:, 0] == Lfl[:, 1])
                        if not np.any(sfos):
                            continue
                        arr, w_mc = arr[sfos], w_mc[sfos]
                        Lpt, Leta, Lphi, Lq = Lpt[sfos], Leta[sfos], Lphi[sfos], Lq[sfos]

                        if not is_mc:
                            runs = ak.to_numpy(arr["runNumber"]).astype(np.int64)
                            evts = ak.to_numpy(arr["eventNumber"]).astype(np.int64)
                            sc = assign_split_code(runs, np.zeros(len(runs), dtype=np.int64), evts)
                            lb += int(np.sum(sc == 2))
                            unb = sc != 2
                            if not np.any(unb):
                                continue
                            arr, w_mc, sc = arr[unb], w_mc[unb], sc[unb]
                            Lpt, Leta, Lphi, Lq = Lpt[unb], Leta[unb], Lphi[unb], Lq[unb]
                            assert np.all(sc != 2)
                        else:
                            sc = np.full(len(arr), -1, dtype=np.int8)

                        l0_neg = Lq[:, 0] < 0
                        lm_pt = np.where(l0_neg, Lpt[:, 0], Lpt[:, 1]); lp_pt = np.where(l0_neg, Lpt[:, 1], Lpt[:, 0])
                        lm_eta = np.where(l0_neg, Leta[:, 0], Leta[:, 1]); lp_eta = np.where(l0_neg, Leta[:, 1], Leta[:, 0])
                        lm_phi = np.where(l0_neg, Lphi[:, 0], Lphi[:, 1]); lp_phi = np.where(l0_neg, Lphi[:, 1], Lphi[:, 0])
                        z0 = np.zeros(len(lm_pt))
                        em, pxm, pym, pzm = _p4(lm_pt, lm_eta, lm_phi, z0)
                        ep, pxp, pyp, pzp = _p4(lp_pt, lp_eta, lp_phi, z0)
                        ok_cs, m_ll, pt_z, cos_th, phi_cs = compute_cs_angles_vec(em, pxm, pym, pzm, ep, pxp, pyp, pzp)

                        jpt, jeta, jphi = arr["jet_pt"], arr["jet_eta"], arr["jet_phi"]
                        dr1 = np.hypot(jeta - lm_eta, (jphi - lm_phi + np.pi) % (2 * np.pi) - np.pi)
                        dr2 = np.hypot(jeta - lp_eta, (jphi - lp_phi + np.pi) % (2 * np.pi) - np.pi)
                        jok = (jpt >= 30.0) & (np.abs(jeta) < 4.4) & (dr1 > 0.4) & (dr2 > 0.4)
                        nj = ak.to_numpy(ak.num(jpt[jok], axis=1)).astype(np.int32)
                        nb = ak.to_numpy(ak.sum(arr["jet_btag_quantile"][jok] >= 4, axis=1)).astype(np.int32)
                        met = ak.to_numpy(arr["met"]).astype(np.float64)

                        keep = ok_cs & (m_ll >= 81.0) & (m_ll <= 101.0) & (pt_z >= 20.0) & (met < 60.0) & (nb == 0)
                        if not np.any(keep):
                            continue
                        loc["split"].append(sc[keep])
                        loc["w"].append(w_mc[keep])
                        loc["pt_z"].append(pt_z[keep])
                        loc["cos_th"].append(cos_th[keep])
                        loc["phi_cs"].append(phi_cs[keep])
                        loc["n_jet"].append(nj[keep])
            except Exception as exc:
                print(f"  [warn M2 ATL] {u[-45:]}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
            print(f"  [M2 ATL] done {u.split('/')[-1]} (n={sum(len(x) for x in loc['w'])})", file=sys.stderr, flush=True)
            return loc, lb

        with ThreadPoolExecutor(max_workers=2) as ex:
            for loc, lb in ex.map(_proc, urls):
                if not is_mc:
                    blind_skipped["atlas"] += lb
                for k in cols:
                    cols[k].extend(loc[k])
        if not cols["w"]:
            return {}
        M = {k: np.concatenate(cols[k]) for k in cols}
        if is_mc:
            return {"MC_RECO": summarize_z_arrays(M["pt_z"], M["cos_th"], M["phi_cs"], M["n_jet"], M["w"])}
        return {
            nm: summarize_z_arrays(M["pt_z"][M["split"] == code], M["cos_th"][M["split"] == code], M["phi_cs"][M["split"] == code], M["n_jet"][M["split"] == code], M["w"][M["split"] == code])
            for nm, code in (("DISCOVERY", 0), ("TRANSFER", 1))
        }

    def _run_cms_z(urls: list[str], is_mc: bool, max_per_file: int) -> dict[str, Any]:
        cols = {k: [] for k in ("split", "w", "pt_z", "cos_th", "phi_cs", "n_jet")}
        tcols = {k: [] for k in ("w", "pt_z", "cos_th", "phi_cs", "n_jet")}
        b_list = [
            "run", "luminosityBlock", "event", "MET_pt",
            "Muon_pt", "Muon_eta", "Muon_phi", "Muon_charge", "Muon_tightId", "Muon_pfRelIso04_all",
            "Jet_pt", "Jet_eta", "Jet_phi", "Jet_jetId", "Jet_btagDeepB",
        ]
        if is_mc:
            b_list += ["genWeight", "GenPart_pdgId", "GenPart_status", "GenPart_statusFlags", "GenPart_pt", "GenPart_eta", "GenPart_phi", "GenJet_pt", "GenJet_eta", "GenJet_phi"]

        def _proc(u: str):
            loc = {k: [] for k in cols}
            tloc = {k: [] for k in tcols}
            lb = 0
            try:
                with open_eos_root(u) as f:
                    tr = f["Events"]
                    keep_b = [b for b in b_list if b in set(tr.keys())]
                    for arr in tr.iterate(keep_b, step_size=120_000, entry_stop=min(tr.num_entries, max_per_file), library="ak"):
                        nc = len(arr)
                        w_mc = ak.to_numpy(arr["genWeight"]).astype(np.float64) if (is_mc and "genWeight" in arr.fields) else np.ones(nc, dtype=np.float64)

                        # Gen-Level Truth Z -> mu+mu- / e+e- Collins-Soper calibration (full acceptance!)
                        if is_mc and "GenPart_pdgId" in arr.fields:
                            gp = arr["GenPart_pdgId"]; gf = arr["GenPart_statusFlags"]; gs = arr["GenPart_status"]
                            is_mm = (gp == 13) & (gs == 1) & ((gf & 1) != 0) & ((gf & 256) != 0)
                            is_mp = (gp == -13) & (gs == 1) & ((gf & 1) != 0) & ((gf & 256) != 0)
                            ok_g = (ak.to_numpy(ak.num(gp[is_mm], axis=1)) == 1) & (ak.to_numpy(ak.num(gp[is_mp], axis=1)) == 1)
                            if np.any(ok_g):
                                ga = arr[ok_g]; gw = w_mc[ok_g]
                                gp2, gf2, gs2 = ga["GenPart_pdgId"], ga["GenPart_statusFlags"], ga["GenPart_status"]
                                mm2 = (gp2 == 13) & (gs2 == 1) & ((gf2 & 1) != 0) & ((gf2 & 256) != 0)
                                mp2 = (gp2 == -13) & (gs2 == 1) & ((gf2 & 1) != 0) & ((gf2 & 256) != 0)
                                lm_pt = ak.to_numpy(ga["GenPart_pt"][mm2][:, 0]).astype(np.float64)
                                lm_eta = ak.to_numpy(ga["GenPart_eta"][mm2][:, 0]).astype(np.float64)
                                lm_phi = ak.to_numpy(ga["GenPart_phi"][mm2][:, 0]).astype(np.float64)
                                lp_pt = ak.to_numpy(ga["GenPart_pt"][mp2][:, 0]).astype(np.float64)
                                lp_eta = ak.to_numpy(ga["GenPart_eta"][mp2][:, 0]).astype(np.float64)
                                lp_phi = ak.to_numpy(ga["GenPart_phi"][mp2][:, 0]).astype(np.float64)
                                z0 = np.zeros(len(lm_pt))
                                em, pxm, pym, pzm = _p4(lm_pt, lm_eta, lm_phi, z0)
                                ep, pxp, pyp, pzp = _p4(lp_pt, lp_eta, lp_phi, z0)
                                ok_cs, m_ll, pt_z, cos_th, phi_cs = compute_cs_angles_vec(em, pxm, pym, pzm, ep, pxp, pyp, pzp)
                                if "GenJet_pt" in ga.fields:
                                    gj_pt, gj_eta, gj_phi = ga["GenJet_pt"], ga["GenJet_eta"], ga["GenJet_phi"]
                                    d1 = np.hypot(gj_eta - lm_eta, (gj_phi - lm_phi + np.pi) % (2 * np.pi) - np.pi)
                                    d2 = np.hypot(gj_eta - lp_eta, (gj_phi - lp_phi + np.pi) % (2 * np.pi) - np.pi)
                                    gnj = ak.to_numpy(ak.num(gj_pt[(gj_pt >= 30.0) & (np.abs(gj_eta) < 4.4) & (d1 > 0.4) & (d2 > 0.4)], axis=1)).astype(np.int32)
                                else:
                                    gnj = np.zeros(len(lm_pt), dtype=np.int32)
                                gk = ok_cs & (m_ll >= 81.0) & (m_ll <= 101.0) & (pt_z >= 20.0)
                                if np.any(gk):
                                    tloc["w"].append(gw[gk])
                                    tloc["pt_z"].append(pt_z[gk])
                                    tloc["cos_th"].append(cos_th[gk])
                                    tloc["phi_cs"].append(phi_cs[gk])
                                    tloc["n_jet"].append(gnj[gk])

                        # Reco Z -> mu+mu- selection
                        mok = (arr["Muon_pt"] >= 20.0) & (np.abs(arr["Muon_eta"]) < 2.4) & arr["Muon_tightId"] & (arr["Muon_pfRelIso04_all"] < 0.15)
                        mpt, meta, mphi, mq = arr["Muon_pt"][mok], arr["Muon_eta"][mok], arr["Muon_phi"][mok], arr["Muon_charge"][mok]
                        mo = ak.argsort(mpt, axis=1, ascending=False)
                        mpt, meta, mphi, mq = mpt[mo], meta[mo], mphi[mo], mq[mo]
                        ev_m = ak.to_numpy(ak.num(mpt, axis=1)) >= 2
                        if not np.any(ev_m):
                            continue
                        sub, ws = arr[ev_m], w_mc[ev_m]
                        Mpt, Meta, Mphi, Mq = _pad2d(mpt[ev_m], 2), _pad2d(meta[ev_m], 2), _pad2d(mphi[ev_m], 2), _pad2d(mq[ev_m], 2)
                        os_m = (Mpt[:, 0] >= 27.0) & ((Mq[:, 0] * Mq[:, 1]) < 0)
                        if not np.any(os_m):
                            continue
                        sub, ws = sub[os_m], ws[os_m]
                        Mpt, Meta, Mphi, Mq = Mpt[os_m], Meta[os_m], Mphi[os_m], Mq[os_m]

                        runs = ak.to_numpy(sub["run"]).astype(np.int64)
                        lumis = ak.to_numpy(sub["luminosityBlock"]).astype(np.int64)
                        evts = ak.to_numpy(sub["event"]).astype(np.int64)
                        if not is_mc:
                            cm = golden_mask(runs, lumis, cert)
                            if not np.any(cm):
                                continue
                            sub, ws, runs, lumis, evts = sub[cm], ws[cm], runs[cm], lumis[cm], evts[cm]
                            Mpt, Meta, Mphi, Mq = Mpt[cm], Meta[cm], Mphi[cm], Mq[cm]
                            sc = assign_split_code(runs, lumis, evts)
                            lb += int(np.sum(sc == 2))
                            unb = sc != 2
                            if not np.any(unb):
                                continue
                            sub, ws, sc = sub[unb], ws[unb], sc[unb]
                            Mpt, Meta, Mphi, Mq = Mpt[unb], Meta[unb], Mphi[unb], Mq[unb]
                            assert np.all(sc != 2)
                        else:
                            sc = np.full(len(sub), -1, dtype=np.int8)

                        m0_neg = Mq[:, 0] < 0
                        lm_pt = np.where(m0_neg, Mpt[:, 0], Mpt[:, 1]); lp_pt = np.where(m0_neg, Mpt[:, 1], Mpt[:, 0])
                        lm_eta = np.where(m0_neg, Meta[:, 0], Meta[:, 1]); lp_eta = np.where(m0_neg, Meta[:, 1], Meta[:, 0])
                        lm_phi = np.where(m0_neg, Mphi[:, 0], Mphi[:, 1]); lp_phi = np.where(m0_neg, Mphi[:, 1], Mphi[:, 0])
                        z0 = np.zeros(len(lm_pt))
                        em, pxm, pym, pzm = _p4(lm_pt, lm_eta, lm_phi, z0)
                        ep, pxp, pyp, pzp = _p4(lp_pt, lp_eta, lp_phi, z0)
                        ok_cs, m_ll, pt_z, cos_th, phi_cs = compute_cs_angles_vec(em, pxm, pym, pzm, ep, pxp, pyp, pzp)

                        jid = sub["Jet_jetId"] >= 2
                        jpt, jeta, jphi, jb = sub["Jet_pt"][jid], sub["Jet_eta"][jid], sub["Jet_phi"][jid], (sub["Jet_btagDeepB"][jid] > 0.5847)
                        dr1 = np.hypot(jeta - lm_eta, (jphi - lm_phi + np.pi) % (2 * np.pi) - np.pi)
                        dr2 = np.hypot(jeta - lp_eta, (jphi - lp_phi + np.pi) % (2 * np.pi) - np.pi)
                        jok = (jpt >= 30.0) & (np.abs(jeta) < 4.4) & (dr1 > 0.4) & (dr2 > 0.4)
                        nj = ak.to_numpy(ak.num(jpt[jok], axis=1)).astype(np.int32)
                        nb = ak.to_numpy(ak.sum(jb[jok], axis=1)).astype(np.int32)
                        met = ak.to_numpy(sub["MET_pt"]).astype(np.float64)

                        keep = ok_cs & (m_ll >= 81.0) & (m_ll <= 101.0) & (pt_z >= 20.0) & (met < 60.0) & (nb == 0)
                        if not np.any(keep):
                            continue
                        loc["split"].append(sc[keep])
                        loc["w"].append(ws[keep])
                        loc["pt_z"].append(pt_z[keep])
                        loc["cos_th"].append(cos_th[keep])
                        loc["phi_cs"].append(phi_cs[keep])
                        loc["n_jet"].append(nj[keep])
            except Exception as exc:
                print(f"  [warn M2 CMS] {u[-45:]}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
            print(f"  [M2 CMS] done {u.split('/')[-1]} (reco={sum(len(x) for x in loc['w'])}, truth={sum(len(x) for x in tloc['w'])})", file=sys.stderr, flush=True)
            return loc, tloc, lb

        with ThreadPoolExecutor(max_workers=2) as ex:
            for loc, tloc, lb in ex.map(_proc, urls):
                if not is_mc:
                    blind_skipped["cms"] += lb
                for k in cols:
                    cols[k].extend(loc[k])
                for k in tcols:
                    tcols[k].extend(tloc[k])
        res: dict[str, Any] = {}
        if cols["w"]:
            M = {k: np.concatenate(cols[k]) for k in cols}
            if is_mc:
                res["MC_RECO"] = summarize_z_arrays(M["pt_z"], M["cos_th"], M["phi_cs"], M["n_jet"], M["w"])
            else:
                for nm, code in (("DISCOVERY", 0), ("TRANSFER", 1)):
                    s = M["split"] == code
                    res[nm] = summarize_z_arrays(M["pt_z"][s], M["cos_th"][s], M["phi_cs"][s], M["n_jet"][s], M["w"][s])
        if is_mc and tcols["w"]:
            T = {k: np.concatenate(tcols[k]) for k in tcols}
            res["MC_GEN_TRUTH"] = summarize_z_arrays(T["pt_z"], T["cos_th"], T["phi_cs"], T["n_jet"], T["w"])
        return res

    atl_data = _run_atlas_z(payload["atlas_2lep_data"], False, 250_000)
    atl_mc = _run_atlas_z(payload["atlas_z_mc_sherpa"], True, 200_000)
    cms_data = _run_cms_z(payload["cms_doublemuon_data"], False, 300_000)
    cms_mc = _run_cms_z(payload["cms_dy_mc"], True, 200_000)
    gc.collect()
    print(f"[M2] Complete in {time.time()-t0:.1f}s (blind skipped: {blind_skipped})", file=sys.stderr, flush=True)
    return {
        "elapsed_s": round(time.time() - t0, 1),
        "blind_events_skipped": blind_skipped,
        "ATLAS_DATA": atl_data,
        "ATLAS_MC_SHERPA": atl_mc,
        "CMS_DATA": cms_data,
        "CMS_MC_DY_FXFX": cms_mc,
    }


# ===========================================================================
# MODULE 3: RAW ZZ -> 4l (Law III f_00 <= 2/15 + Polarized Z0Z0/ZTZT Templates)
# ===========================================================================
def extract_zz4l_angles_vec(Lpt, Leta, Lphi, Lq, Lfl):
    n = len(Lpt)
    if n == 0:
        return None
    best_d = np.full(n, 1e9)
    idx_z1m = np.zeros(n, dtype=np.int32); idx_z1p = np.zeros(n, dtype=np.int32)
    idx_z2m = np.zeros(n, dtype=np.int32); idx_z2p = np.zeros(n, dtype=np.int32)
    m_z1 = np.full(n, np.nan); m_z2 = np.full(n, np.nan)
    ok_any = np.zeros(n, dtype=bool)
    z0 = np.zeros(n)

    es, pxs, pys, pzs = [], [], [], []
    for k in range(4):
        e, px, py, pz = _p4(Lpt[:, k], Leta[:, k], Lphi[:, k], z0)
        es.append(e); pxs.append(px); pys.append(py); pzs.append(pz)

    def pair_m(i, j):
        ee = es[i] + es[j]; pxx = pxs[i] + pxs[j]; pyy = pys[i] + pys[j]; pzz = pzs[i] + pzs[j]
        return np.sqrt(np.maximum(0.0, ee * ee - (pxx * pxx + pyy * pyy + pzz * pzz)))

    for (a, b, c, d) in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        ok = (Lq[:, a] * Lq[:, b] < 0) & (Lfl[:, a] == Lfl[:, b]) & (Lq[:, c] * Lq[:, d] < 0) & (Lfl[:, c] == Lfl[:, d])
        mab, mcd = pair_m(a, b), pair_m(c, d)
        da, dc = np.abs(mab - MZ_GEV), np.abs(mcd - MZ_GEV)
        z1_is_ab = da <= dc
        dm = np.minimum(da, dc)
        bt = ok & (dm < best_d)
        ok_any |= ok
        best_d = np.where(bt, dm, best_d)
        m_z1 = np.where(bt, np.where(z1_is_ab, mab, mcd), m_z1)
        m_z2 = np.where(bt, np.where(z1_is_ab, mcd, mab), m_z2)
        a1 = np.where(z1_is_ab, a, c); b1 = np.where(z1_is_ab, b, d)
        a2 = np.where(z1_is_ab, c, a); b2 = np.where(z1_is_ab, d, b)
        rows = np.arange(n)
        a1_neg = Lq[rows, a1] < 0
        a2_neg = Lq[rows, a2] < 0
        idx_z1m = np.where(bt, np.where(a1_neg, a1, b1), idx_z1m)
        idx_z1p = np.where(bt, np.where(a1_neg, b1, a1), idx_z1p)
        idx_z2m = np.where(bt, np.where(a2_neg, a2, b2), idx_z2m)
        idx_z2p = np.where(bt, np.where(a2_neg, b2, a2), idx_z2p)

    E4 = es[0] + es[1] + es[2] + es[3]
    PX4 = pxs[0] + pxs[1] + pxs[2] + pxs[3]
    PY4 = pys[0] + pys[1] + pys[2] + pys[3]
    PZ4 = pzs[0] + pzs[1] + pzs[2] + pzs[3]
    m_4l = np.sqrt(np.maximum(0.0, E4**2 - (PX4**2 + PY4**2 + PZ4**2)))
    keep = ok_any & (m_z1 > 40.0) & (m_z1 < 120.0) & (m_z2 > 12.0) & (m_z2 < 120.0) & (m_4l > 70.0)
    if not np.any(keep):
        return None
    ik = np.flatnonzero(keep)
    nk = len(ik)
    E_a = np.stack(es, axis=1)[ik]; PX_a = np.stack(pxs, axis=1)[ik]; PY_a = np.stack(pys, axis=1)[ik]; PZ_a = np.stack(pzs, axis=1)[ik]
    rk = np.arange(nk)
    i1m, i1p, i2m, i2p = idx_z1m[ik], idx_z1p[ik], idx_z2m[ik], idx_z2p[ik]
    b4x, b4y, b4z = PX4[ik] / np.maximum(E4[ik], 1e-9), PY4[ik] / np.maximum(E4[ik], 1e-9), PZ4[ik] / np.maximum(E4[ik], 1e-9)
    e1m_c, px1m_c, py1m_c, pz1m_c = _boost_vec(E_a[rk, i1m], PX_a[rk, i1m], PY_a[rk, i1m], PZ_a[rk, i1m], b4x, b4y, b4z)
    e1p_c, px1p_c, py1p_c, pz1p_c = _boost_vec(E_a[rk, i1p], PX_a[rk, i1p], PY_a[rk, i1p], PZ_a[rk, i1p], b4x, b4y, b4z)
    e2m_c, px2m_c, py2m_c, pz2m_c = _boost_vec(E_a[rk, i2m], PX_a[rk, i2m], PY_a[rk, i2m], PZ_a[rk, i2m], b4x, b4y, b4z)
    e2p_c, px2p_c, py2p_c, pz2p_c = _boost_vec(E_a[rk, i2p], PX_a[rk, i2p], PY_a[rk, i2p], PZ_a[rk, i2p], b4x, b4y, b4z)

    ez1, pxz1, pyz1, pzz1 = e1m_c + e1p_c, px1m_c + px1p_c, py1m_c + py1p_c, pz1m_c + pz1p_c
    ez2, pxz2, pyz2, pzz2 = e2m_c + e2p_c, px2m_c + px2p_c, py2m_c + py2p_c, pz2m_c + pz2p_c
    pz1_mag = np.maximum(np.sqrt(pxz1**2 + pyz1**2 + pzz1**2), 1e-9)
    z1hx, z1hy, z1hz = pxz1 / pz1_mag, pyz1 / pz1_mag, pzz1 / pz1_mag
    _, px1r, py1r, pz1r = _boost_vec(e1m_c, px1m_c, py1m_c, pz1m_c, pxz1 / np.maximum(ez1, 1e-9), pyz1 / np.maximum(ez1, 1e-9), pzz1 / np.maximum(ez1, 1e-9))
    _, px2r, py2r, pz2r = _boost_vec(e2m_c, px2m_c, py2m_c, pz2m_c, pxz2 / np.maximum(ez2, 1e-9), pyz2 / np.maximum(ez2, 1e-9), pzz2 / np.maximum(ez2, 1e-9))
    m1r = np.maximum(np.sqrt(px1r**2 + py1r**2 + pz1r**2), 1e-9)
    m2r = np.maximum(np.sqrt(px2r**2 + py2r**2 + pz2r**2), 1e-9)
    c1 = np.clip(-(px1r * z1hx + py1r * z1hy + pz1r * z1hz) / m1r, -1.0, 1.0)
    c2 = np.clip((px2r * z1hx + py2r * z1hy + pz2r * z1hz) / m2r, -1.0, 1.0)
    return ik, m_4l[ik], m_z1[ik], m_z2[ik], c1, c2


def summarize_zz4l(m_4l: np.ndarray, m_z1: np.ndarray, m_z2: np.ndarray, c1: np.ndarray, c2: np.ndarray, w: np.ndarray) -> dict[str, Any]:
    w0_1 = 2.0 - 5.0 * (c1 ** 2)
    w0_2 = 2.0 - 5.0 * (c2 ** 2)
    f0_avg_ev = 0.5 * (w0_1 + w0_2)
    f00_ev = w0_1 * w0_2
    regs = {
        "onshell_ZZ_gt180": (m_4l >= 180.0) & (m_z1 >= 60.0) & (m_z1 <= 120.0) & (m_z2 >= 60.0) & (m_z2 <= 120.0),
        "high_m4l_400_1500_eft_ctrl": (m_4l >= 400.0) & (m_4l <= 1500.0) & (m_z1 >= 60.0) & (m_z1 <= 120.0) & (m_z2 >= 60.0) & (m_z2 <= 120.0),
        "H125_spin0_ctrl_118_130": (m_4l >= 118.0) & (m_4l <= 130.0),
    }
    out: dict[str, Any] = {}
    for rname, sel in regs.items():
        f0, sf0, n = _wmean_se(f0_avg_ev[sel], w[sel])
        f00, sf00, _ = _wmean_se(f00_ev[sel], w[sel])
        out[rname] = {
            "N": int(np.sum(sel)),
            "f0_raw_moment": round(f0, 5) if f0 is not None else None,
            "se_f0": round(sf0, 5) if sf0 is not None else None,
            "f00_raw_moment": round(f00, 5) if f00 is not None else None,
            "se_f00": round(sf00, 5) if sf00 is not None else None,
        }
    return out


def run_module3_zz4l(payload: dict[str, Any]) -> dict[str, Any]:
    t0 = time.time()
    print("[M3] Starting blinded ATLAS+CMS ZZ -> 4l & Polarized Z0Z0/ZTZT templates...", file=sys.stderr, flush=True)
    cert = {int(k): [(int(a), int(b)) for a, b in v] for k, v in payload["cms_golden_2016"].items()}
    blind_skipped = {"atlas": 0, "cms": 0}

    def _run_atlas_4l(urls: list[str], is_mc: bool, max_per_file: int) -> dict[str, Any]:
        cols = {k: [] for k in ("split", "w", "m_4l", "m_z1", "m_z2", "c1", "c2")}
        b_list = ["runNumber", "eventNumber", "lep_pt", "lep_eta", "lep_phi", "lep_charge", "lep_type", "lep_isLooseID", "lep_isLooseIso"]
        if is_mc:
            b_list += ["mcWeight", "ScaleFactor_ELE", "ScaleFactor_MUON", "ScaleFactor_LepTRIGGER", "ScaleFactor_PILEUP"]

        def _proc(u: str):
            loc = {k: [] for k in cols}
            lb = 0
            try:
                with open_eos_root(u) as f:
                    tr = f["analysis"]
                    keep_b = [b for b in b_list if b in set(tr.keys())]
                    for arr in tr.iterate(keep_b, step_size=250_000, entry_stop=min(tr.num_entries, max_per_file), library="ak"):
                        nc = len(arr)
                        if is_mc and "mcWeight" in arr.fields:
                            w_mc = ak.to_numpy(arr["mcWeight"]).astype(np.float64)
                            for sf in ("ScaleFactor_ELE", "ScaleFactor_MUON", "ScaleFactor_LepTRIGGER", "ScaleFactor_PILEUP"):
                                if sf in arr.fields:
                                    w_mc = w_mc * ak.to_numpy(arr[sf]).astype(np.float64)
                        else:
                            w_mc = np.ones(nc, dtype=np.float64)
                        lok = (arr["lep_pt"] >= 7.0) & (np.abs(arr["lep_eta"]) < 2.5) & (arr["lep_isLooseID"] == 1) & (arr["lep_isLooseIso"] == 1)
                        lpt, leta, lphi, lq, lfl = arr["lep_pt"][lok], arr["lep_eta"][lok], arr["lep_phi"][lok], arr["lep_charge"][lok], arr["lep_type"][lok]
                        lo = ak.argsort(lpt, axis=1, ascending=False)
                        lpt, leta, lphi, lq, lfl = lpt[lo], leta[lo], lphi[lo], lq[lo], lfl[lo]
                        ev_m = ak.to_numpy(ak.num(lpt, axis=1)) >= 4
                        if not np.any(ev_m):
                            continue
                        arr, w_mc = arr[ev_m], w_mc[ev_m]
                        Lpt, Leta, Lphi, Lq, Lfl = _pad2d(lpt[ev_m], 4), _pad2d(leta[ev_m], 4), _pad2d(lphi[ev_m], 4), _pad2d(lq[ev_m], 4), _pad2d(lfl[ev_m], 4)
                        lad = (Lpt[:, 0] >= 20.0) & (Lpt[:, 1] >= 15.0) & (Lpt[:, 2] >= 10.0) & (Lpt[:, 3] >= 7.0)
                        if not np.any(lad):
                            continue
                        arr, w_mc = arr[lad], w_mc[lad]
                        Lpt, Leta, Lphi, Lq, Lfl = Lpt[lad], Leta[lad], Lphi[lad], Lq[lad], Lfl[lad]

                        if not is_mc:
                            runs = ak.to_numpy(arr["runNumber"]).astype(np.int64)
                            evts = ak.to_numpy(arr["eventNumber"]).astype(np.int64)
                            sc = assign_split_code(runs, np.zeros(len(runs), dtype=np.int64), evts)
                            lb += int(np.sum(sc == 2))
                            unb = sc != 2
                            if not np.any(unb):
                                continue
                            w_mc, sc = w_mc[unb], sc[unb]
                            Lpt, Leta, Lphi, Lq, Lfl = Lpt[unb], Leta[unb], Lphi[unb], Lq[unb], Lfl[unb]
                            assert np.all(sc != 2)
                        else:
                            sc = np.full(len(w_mc), -1, dtype=np.int8)

                        res4 = extract_zz4l_angles_vec(Lpt, Leta, Lphi, Lq, Lfl)
                        if res4 is None:
                            continue
                        ik, m4, mz1, mz2, c1, c2 = res4
                        loc["split"].append(sc[ik]); loc["w"].append(w_mc[ik])
                        loc["m_4l"].append(m4); loc["m_z1"].append(mz1); loc["m_z2"].append(mz2); loc["c1"].append(c1); loc["c2"].append(c2)
            except Exception as exc:
                print(f"  [warn M3 ATL] {u[-45:]}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
            print(f"  [M3 ATL] done {u.split('/')[-1]} (n={sum(len(x) for x in loc['w'])})", file=sys.stderr, flush=True)
            return loc, lb

        with ThreadPoolExecutor(max_workers=2) as ex:
            for loc, lb in ex.map(_proc, urls):
                if not is_mc:
                    blind_skipped["atlas"] += lb
                for k in cols:
                    cols[k].extend(loc[k])
        if not cols["w"]:
            return {}
        M = {k: np.concatenate(cols[k]) for k in cols}
        if is_mc:
            return {"MC_RECO": summarize_zz4l(M["m_4l"], M["m_z1"], M["m_z2"], M["c1"], M["c2"], M["w"])}
        return {
            nm: summarize_zz4l(M["m_4l"][M["split"] == code], M["m_z1"][M["split"] == code], M["m_z2"][M["split"] == code], M["c1"][M["split"] == code], M["c2"][M["split"] == code], M["w"][M["split"] == code])
            for nm, code in (("DISCOVERY", 0), ("TRANSFER", 1))
        }

    def _run_cms_4l(urls: list[str], is_mc: bool, max_per_file: int) -> dict[str, Any]:
        cols = {k: [] for k in ("split", "w", "m_4l", "m_z1", "m_z2", "c1", "c2")}
        tcols = {k: [] for k in ("w", "m_4l", "m_z1", "m_z2", "c1", "c2")}
        b_list = [
            "run", "luminosityBlock", "event",
            "Muon_pt", "Muon_eta", "Muon_phi", "Muon_charge", "Muon_mediumId", "Muon_pfRelIso04_all",
            "Electron_pt", "Electron_eta", "Electron_phi", "Electron_charge", "Electron_cutBased", "Electron_pfRelIso03_all",
        ]
        if is_mc:
            b_list += ["genWeight", "GenPart_pdgId", "GenPart_status", "GenPart_statusFlags", "GenPart_pt", "GenPart_eta", "GenPart_phi"]

        def _proc(u: str):
            loc = {k: [] for k in cols}
            tloc = {k: [] for k in tcols}
            lb = 0
            try:
                with open_eos_root(u) as f:
                    tr = f["Events"]
                    keep_b = [b for b in b_list if b in set(tr.keys())]
                    for arr in tr.iterate(keep_b, step_size=150_000, entry_stop=min(tr.num_entries, max_per_file), library="ak"):
                        nc = len(arr)
                        w_mc = ak.to_numpy(arr["genWeight"]).astype(np.float64) if (is_mc and "genWeight" in arr.fields) else np.ones(nc, dtype=np.float64)

                        # Gen-Level Truth 4l extraction (full 4pi acceptance!)
                        if is_mc and "GenPart_pdgId" in arr.fields:
                            gp = arr["GenPart_pdgId"]; gs = arr["GenPart_status"]; gf = arr["GenPart_statusFlags"]
                            is_gl = ((np.abs(gp) == 11) | (np.abs(gp) == 13)) & (gs == 1) & ((gf & 1) != 0) & ((gf & 256) != 0)
                            gl_n = ak.to_numpy(ak.num(gp[is_gl], axis=1))
                            ok_g = gl_n >= 4
                            if np.any(ok_g):
                                ga = arr[ok_g]; gw = w_mc[ok_g]
                                ig = ((np.abs(ga["GenPart_pdgId"]) == 11) | (np.abs(ga["GenPart_pdgId"]) == 13)) & (ga["GenPart_status"] == 1) & ((ga["GenPart_statusFlags"] & 1) != 0) & ((ga["GenPart_statusFlags"] & 256) != 0)
                                gpt = ga["GenPart_pt"][ig]; geta = ga["GenPart_eta"][ig]; gphi = ga["GenPart_phi"][ig]; gpid = ga["GenPart_pdgId"][ig]
                                go = ak.argsort(gpt, axis=1, ascending=False)
                                Lpt = _pad2d(gpt[go], 4); Leta = _pad2d(geta[go], 4); Lphi = _pad2d(gphi[go], 4)
                                Gpid = _pad2d(gpid[go], 4)
                                Lq = np.where(Gpid > 0, -1.0, 1.0); Lfl = np.abs(Gpid)
                                r4g = extract_zz4l_angles_vec(Lpt, Leta, Lphi, Lq, Lfl)
                                if r4g is not None:
                                    ikg, m4g, mz1g, mz2g, c1g, c2g = r4g
                                    tloc["w"].append(gw[ikg]); tloc["m_4l"].append(m4g); tloc["m_z1"].append(mz1g); tloc["m_z2"].append(mz2g); tloc["c1"].append(c1g); tloc["c2"].append(c2g)

                        # Reco 4l
                        m4 = (arr["Muon_pt"] >= 7.0) & (np.abs(arr["Muon_eta"]) < 2.4) & arr["Muon_mediumId"] & (arr["Muon_pfRelIso04_all"] < 0.35)
                        e4 = (arr["Electron_pt"] >= 7.0) & (np.abs(arr["Electron_eta"]) < 2.5) & (arr["Electron_cutBased"] >= 2) & (arr["Electron_pfRelIso03_all"] < 0.35)
                        n4 = ak.to_numpy(ak.num(arr["Muon_pt"][m4], axis=1)) + ak.to_numpy(ak.num(arr["Electron_pt"][e4], axis=1))
                        ev4 = n4 >= 4
                        if not np.any(ev4):
                            continue
                        sub, ws = arr[ev4], w_mc[ev4]
                        runs = ak.to_numpy(sub["run"]).astype(np.int64)
                        lumis = ak.to_numpy(sub["luminosityBlock"]).astype(np.int64)
                        evts = ak.to_numpy(sub["event"]).astype(np.int64)
                        if not is_mc:
                            cm = golden_mask(runs, lumis, cert)
                            if not np.any(cm):
                                continue
                            sub, ws, runs, lumis, evts = sub[cm], ws[cm], runs[cm], lumis[cm], evts[cm]
                            sc = assign_split_code(runs, lumis, evts)
                            lb += int(np.sum(sc == 2))
                            unb = sc != 2
                            if not np.any(unb):
                                continue
                            sub, ws, sc = sub[unb], ws[unb], sc[unb]
                            assert np.all(sc != 2)
                        else:
                            sc = np.full(len(sub), -1, dtype=np.int8)

                        m4s = (sub["Muon_pt"] >= 7.0) & (np.abs(sub["Muon_eta"]) < 2.4) & sub["Muon_mediumId"] & (sub["Muon_pfRelIso04_all"] < 0.35)
                        e4s = (sub["Electron_pt"] >= 7.0) & (np.abs(sub["Electron_eta"]) < 2.5) & (sub["Electron_cutBased"] >= 2) & (sub["Electron_pfRelIso03_all"] < 0.35)
                        lpt = ak.concatenate([sub["Muon_pt"][m4s], sub["Electron_pt"][e4s]], axis=1)
                        leta = ak.concatenate([sub["Muon_eta"][m4s], sub["Electron_eta"][e4s]], axis=1)
                        lphi = ak.concatenate([sub["Muon_phi"][m4s], sub["Electron_phi"][e4s]], axis=1)
                        lq = ak.concatenate([sub["Muon_charge"][m4s], sub["Electron_charge"][e4s]], axis=1)
                        lfl = ak.concatenate([ak.ones_like(sub["Muon_pt"][m4s]) * 13, ak.ones_like(sub["Electron_pt"][e4s]) * 11], axis=1)
                        lo = ak.argsort(lpt, axis=1, ascending=False)
                        Lpt, Leta, Lphi, Lq, Lfl = _pad2d(lpt[lo], 4), _pad2d(leta[lo], 4), _pad2d(lphi[lo], 4), _pad2d(lq[lo], 4), _pad2d(lfl[lo], 4)
                        lad = (Lpt[:, 0] >= 20.0) & (Lpt[:, 1] >= 15.0) & (Lpt[:, 2] >= 10.0) & (Lpt[:, 3] >= 7.0)
                        if not np.any(lad):
                            continue
                        r4 = extract_zz4l_angles_vec(Lpt[lad], Leta[lad], Lphi[lad], Lq[lad], Lfl[lad])
                        if r4 is None:
                            continue
                        ik, m4o, mz1, mz2, c1, c2 = r4
                        loc["split"].append(sc[lad][ik]); loc["w"].append(ws[lad][ik])
                        loc["m_4l"].append(m4o); loc["m_z1"].append(mz1); loc["m_z2"].append(mz2); loc["c1"].append(c1); loc["c2"].append(c2)
            except Exception as exc:
                print(f"  [warn M3 CMS] {u[-45:]}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
            print(f"  [M3 CMS] done {u.split('/')[-1]} (reco={sum(len(x) for x in loc['w'])}, truth={sum(len(x) for x in tloc['w'])})", file=sys.stderr, flush=True)
            return loc, tloc, lb

        with ThreadPoolExecutor(max_workers=2) as ex:
            for loc, tloc, lb in ex.map(_proc, urls):
                if not is_mc:
                    blind_skipped["cms"] += lb
                for k in cols:
                    cols[k].extend(loc[k])
                for k in tcols:
                    tcols[k].extend(tloc[k])
        res: dict[str, Any] = {}
        if cols["w"]:
            M = {k: np.concatenate(cols[k]) for k in cols}
            if is_mc:
                res["MC_RECO"] = summarize_zz4l(M["m_4l"], M["m_z1"], M["m_z2"], M["c1"], M["c2"], M["w"])
            else:
                for nm, code in (("DISCOVERY", 0), ("TRANSFER", 1)):
                    s = M["split"] == code
                    res[nm] = summarize_zz4l(M["m_4l"][s], M["m_z1"][s], M["m_z2"][s], M["c1"][s], M["c2"][s], M["w"][s])
        if is_mc and tcols["w"]:
            T = {k: np.concatenate(tcols[k]) for k in tcols}
            res["MC_GEN_TRUTH"] = summarize_zz4l(T["m_4l"], T["m_z1"], T["m_z2"], T["c1"], T["c2"], T["w"])
        return res

    atl_data = _run_atlas_4l(payload["atlas_4lep_data"], False, 350_000)
    atl_mc_zz = _run_atlas_4l(payload["atlas_4lep_mc_sherpa"], True, 250_000)
    atl_mc_h125 = _run_atlas_4l(payload["atlas_4lep_mc_ggh125"], True, 150_000)
    cms_data = _run_cms_4l(payload["cms_4l_data"], False, 350_000)
    cms_mc_zz = _run_cms_4l(payload["cms_zz4l_mc_powheg"], True, 200_000)
    cms_mc_z0z0 = _run_cms_4l(payload["cms_zz4l_mc_z0z0"], True, 200_000)
    cms_mc_z0zt = _run_cms_4l(payload["cms_zz4l_mc_z0zt"], True, 200_000)
    cms_mc_ztzt = _run_cms_4l(payload["cms_zz4l_mc_ztzt"], True, 200_000)
    gc.collect()
    print(f"[M3] Complete in {time.time()-t0:.1f}s (blind skipped: {blind_skipped})", file=sys.stderr, flush=True)
    return {
        "elapsed_s": round(time.time() - t0, 1),
        "blind_events_skipped": blind_skipped,
        "ATLAS_DATA": atl_data,
        "ATLAS_MC_SHERPA_ZZ": atl_mc_zz,
        "ATLAS_MC_GGH125": atl_mc_h125,
        "CMS_DATA": cms_data,
        "CMS_MC_POWHEG_ZZ": cms_mc_zz,
        "CMS_MC_POL_Z0Z0": cms_mc_z0z0,
        "CMS_MC_POL_Z0ZT": cms_mc_z0zt,
        "CMS_MC_POL_ZTZT": cms_mc_ztzt,
    }


def main() -> None:
    t_start = time.time()
    payload = load_payload()
    out = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "blinding_salt": "cern-tb-v1",
        "splits_evaluated": ["DISCOVERY (20%)", "TRANSFER (40%)", "MATCHED_MC_RECO_AND_TRUTH"],
        "blind_40_untouched": True,
        "module1_ttbar_law1_and_ogtilde": run_module1_ttbar(payload),
        "module2_zjets_law2_and_p3thm03": run_module2_zjets(payload),
        "module3_zz4l_law3_and_eft_ctrl": run_module3_zz4l(payload),
        "total_elapsed_s": round(time.time() - t_start, 1),
    }
    print("===P3_COLAB_JSON_START===")
    print(json.dumps(out, indent=2))
    print("===P3_COLAB_JSON_END===")


if __name__ == "__main__":
    main()
