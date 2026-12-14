#!/usr/bin/env python3
"""
auto_refine_latp.py — Automated Parsimonious GSAS-II Rietveld Refinement Pipeline for Sintered LATP
====================================================================================================

Features
--------
1. Universal XRD Input Loader:
   - Directly decodes Rigaku Ultima IV binary `.raw` files (`FI\x00\x00` header, extracting exact
     goniometer radius, Cu Ka1/Ka2 wavelengths, 2theta range, step size, and float32 counts) and
     exports counting-statistics `.xye` files for GSAS-II without requiring HighScore Plus.
   - Also natively supports PANalytical `.xrdml`, GSAS-STD ASCII `.RAW`, Bruker `.raw`/`.brml`,
     and `.xye`/`.xy`/`.dat` powder patterns.
2. Curated Li2O-TiO2-P2O5(-Al2O3) Phase Library:
   - Host NASICON LATP: automatically extracts `data_002` (CCDC 2363483, Li1.32Al0.3Ti1.7(PO4)3,
     R-3c) from `d4qi01545b3_suppl.cif`.
   - Secondary phases (local `./phases/` + `./phases/MP_downloaded/`):
     `LiTiPO5_Pnma`, `o_LATP_Pbcn` (orthorhombic Pbcn anti-NASICON Al-rich LATP, MP-1197890),
     `AlPO4_C2221`, `AlPO4_berlinite`, `Li4P2O7_P21c`, `Li4P2O7_beta_P-1`, `TiO2_anatase`,
     `TiO2_rutile`, `Li3PO4_Pnma`, `TiP2O7_Pa-3`.
3. Evidence-Gated Parsimonious Forward Phase Selection (<5 wt% Reliability Discipline):
   - Starts from 1-phase LATP (`R-3c`) and adds secondary phases iteratively ONLY when unexplained
     Bragg peaks remain and the candidate delivers a statistically & physically meaningful drop in
     `Rwp` with bounded unit-cell drift (`|dV/V0| <= 6%`).
   - Stops adding phases as soon as fewer phases already achieve a good fit (`Rwp <= --good-rwp`
     and no prominent unexplained peak remains).
   - Flags every refined secondary phase below 5 wt% as `SEMI-QUANT (<5 wt%)` per Rietveld limits.
4. Production Outputs:
   - Per-sample: `.gpx`, `.lst`, `.xye`, `refine.log`, `summary.json`, and 2-panel Rietveld PNG.
   - Batch-level: `batch_summary.csv`, `batch_summary.json`, `batch_summary.md`, and
     `batch_phase_summary.png`.

Usage
-----
  python -u auto_refine_latp.py --input-dir "./xrd_data" --output-dir "./refinement_output" --workers 4
"""

import os
import sys

# --- Mandatory Windows Conda/GSAS-II DLL bootstrap (must precede numpy/scipy/GSASII imports) ---
_GSAS_ROOT = os.environ.get("GSAS2_CONDA_ROOT", r"D:\gsas2")
for _dll_dir in (
    os.path.join(_GSAS_ROOT, "Library", "bin"),
    os.path.join(_GSAS_ROOT, "Scripts"),
    _GSAS_ROOT,
):
    if os.path.isdir(_dll_dir):
        os.environ["PATH"] = _dll_dir + os.pathsep + os.environ.get("PATH", "")
        if hasattr(os, "add_dll_directory"):
            os.add_dll_directory(_dll_dir)

_GSAS_PKG = os.path.join(_GSAS_ROOT, "GSAS-II")
if os.path.isdir(_GSAS_PKG) and _GSAS_PKG not in sys.path:
    sys.path.insert(0, _GSAS_PKG)

import argparse
import concurrent.futures
import contextlib
import csv
import json
import math
import re
import shutil
import struct
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from GSASII import GSASIIscriptable as G2sc

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")


# ==============================================================================================
# 1. Universal XRD Input Reader (Rigaku Ultima IV binary FI\x00\x00, PANalytical, GSAS-STD, XYE)
# ==============================================================================================

def detect_and_prepare_xrd(src_path: Path, work_dir: Path) -> Dict:
    """Detect raw XRD format, convert Rigaku FI binary `.raw` to `.xye` if needed,
    and return metadata + GSAS-II import path, fmthint, and matching instprm settings.
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    raw_head = src_path.read_bytes()[:4096]
    ext = src_path.suffix.lower()

    meta = {
        "source_file": str(src_path),
        "detected_format": "unknown",
        "gonio_radius_mm": 285.0,
        "lam1": 1.540593,
        "lam2": 1.544427,
        "iratio": 0.50,
        "tth_min": 10.0,
        "tth_max": 80.0,
        "step": 0.02,
        "npts": 0,
        "import_path": str(src_path),
        "fmthint": None,
    }

    # Case 1: Rigaku Ultima IV binary .raw (magic b"FI\x00\x00")
    if raw_head[:4] == b"FI\x00\x00":
        buf = src_path.read_bytes()
        gonio = float(struct.unpack_from("<f", buf, 0x0128)[0])
        lam1 = float(struct.unpack_from("<d", buf, 0x04BC)[0])
        lam2 = float(struct.unpack_from("<d", buf, 0x04C4)[0])
        start = float(struct.unpack_from("<f", buf, 0x0B92)[0])
        stop = float(struct.unpack_from("<f", buf, 0x0B96)[0])
        step = float(struct.unpack_from("<f", buf, 0x0B9A)[0])
        npts = int(struct.unpack_from("<I", buf, 0x0C52)[0])
        y = np.frombuffer(buf, dtype="<f4", count=npts, offset=0x0C56).astype(np.float64)
        x = start + step * np.arange(npts, dtype=np.float64)
        e = np.sqrt(np.maximum(y, 1.0))

        xye_path = work_dir / f"{src_path.stem}.xye"
        np.savetxt(xye_path, np.column_stack((x, y, e)), fmt=["%.5f", "%.4f", "%.5f"])

        meta.update({
            "detected_format": "Rigaku_UltimaIV_FI_binary_raw",
            "gonio_radius_mm": gonio if 100.0 <= gonio <= 500.0 else 285.0,
            "lam1": lam1 if 0.5 <= lam1 <= 3.0 else 1.540593,
            "lam2": lam2 if 0.5 <= lam2 <= 3.0 else 1.544427,
            "tth_min": start,
            "tth_max": stop,
            "step": step,
            "npts": npts,
            "import_path": str(xye_path),
            "fmthint": "xye",
        })
        return meta

    # Case 2: PANalytical XRDML
    if ext == ".xrdml" or b"<xrdMeasurements" in raw_head:
        meta["detected_format"] = "PANalytical_XRDML"
        meta["gonio_radius_mm"] = 240.0
        meta["fmthint"] = "XRDML"
        return meta

    # Case 3: GSAS-STD ASCII .RAW (e.g., HighScore Plus GSAS export)
    if b"BANK " in raw_head:
        meta["detected_format"] = "GSAS_STD_ASCII"
        meta["gonio_radius_mm"] = 240.0
        meta["fmthint"] = "GSAS powder"
        return meta

    # Case 4: Bruker binary RAW (RAW1.01 / RAW2 / RAW4)
    if raw_head[:4] in (b"RAW ", b"RAW1", b"RAW2", b"RAW4"):
        meta["detected_format"] = "Bruker_binary_RAW"
        meta["gonio_radius_mm"] = 250.0
        meta["fmthint"] = "Bruker RAW"
        return meta

    # Case 5: Plain text .xye / .xy / .dat / .csv
    if ext in (".xye", ".xy", ".dat", ".txt", ".csv"):
        meta["detected_format"] = "ASCII_XYE"
        meta["fmthint"] = "xye"
        return meta

    # Fallback: let GSAS-II auto-detect
    meta["detected_format"] = f"GSASII_auto({ext})"
    meta["fmthint"] = None
    return meta


def write_sharp_instprm(out_path: Path, lam1: float = 1.540593, lam2: float = 1.544427,
                        iratio: float = 0.50) -> Path:
    """Create a sharp-initial Bragg-Brentano Cu Ka GSAS-II instrument parameter file
    tuned for sintered ceramic pellets (prevents over-broadening traps on sharp patterns).
    """
    txt = f"""#GSAS-II instrument parameter file; auto-generated by auto_refine_latp.py
Type:PXC
Bank:1
Lam1:{lam1:.6f}
Lam2:{lam2:.6f}
I(L2)/I(L1):{iratio:.4f}
Zero:0.0
Polariz.:0.70
U:0.50
V:-0.50
W:1.00
X:0.0
Y:0.0
Z:0.0
SH/L:0.020
Azimuth:0.0
"""
    out_path.write_text(txt, encoding="utf-8")
    return out_path


# ==============================================================================================
# 2. Phase Library Discovery & Reference Pattern Cache
# ==============================================================================================

def extract_latp_data002(suppl_cif: Path, out_cif: Path) -> Path:
    """Extract `data_002` (CCDC 2363483, Li1.32Al0.3Ti1.7(PO4)3, R-3c) from multi-block
    Argonne/ORNL supplementary CIF `d4qi01545b3_suppl.cif`.
    """
    if out_cif.exists() and out_cif.stat().st_size > 500:
        return out_cif
    out_cif.parent.mkdir(parents=True, exist_ok=True)
    lines = suppl_cif.read_text(encoding="utf-8", errors="replace").splitlines()
    cur, buf = None, []
    for ln in lines:
        if ln.strip().startswith("data_"):
            if cur == "data_002":
                out_cif.write_text("\n".join(buf) + "\n", encoding="utf-8")
                return out_cif
            cur, buf = ln.strip(), [ln]
        elif cur is not None:
            buf.append(ln)
    if cur == "data_002":
        out_cif.write_text("\n".join(buf) + "\n", encoding="utf-8")
        return out_cif
    raise RuntimeError(f"Could not find data_002 block in {suppl_cif}")


def build_phase_library(phases_dir: Path, assets_dir: Path) -> Tuple[Path, Dict[str, Dict]]:
    """Locate host LATP CIF and all curated secondary candidate CIFs."""
    suppl = phases_dir / "d4qi01545b3_suppl.cif"
    if not suppl.exists():
        raise FileNotFoundError(f"Missing host supplementary CIF: {suppl}")
    latp_cif = extract_latp_data002(suppl, assets_dir / "LATP_data002_CCDC2363483.cif")

    mp_dir = phases_dir / "MP_downloaded"

    # Candidate definitions: (key, list of candidate paths in priority order, metadata)
    spec_list = [
        ("LiTiPO5_Pnma", [phases_dir / "LiTiPO5_Pnma_experimental.cif", phases_dir / "LiTiPO5.cif"],
         {"formula": "LiTiOPO4", "sg": "Pnma", "priority": 1, "pseudo_tet": False, "is_oxide_trace": False}),
        ("o_LATP_Pbcn", [mp_dir / "o_LATP_Pbcn_MP1197890.cif", phases_dir / "o_LATP_Pbcn_MP1197890.cif"],
         {"formula": "Li1.8Al0.8Ti1.2(PO4)3", "sg": "Pbcn", "priority": 1, "pseudo_tet": False, "is_oxide_trace": False}),
        ("AlPO4_C2221", [phases_dir / "AlPO4.cif"],
         {"formula": "AlPO4", "sg": "C2221", "priority": 2, "pseudo_tet": True, "is_oxide_trace": False}),
        ("AlPO4_berlinite", [phases_dir / "AlPO4_berlinite.cif"],
         {"formula": "AlPO4", "sg": "P3121", "priority": 3, "pseudo_tet": False, "is_oxide_trace": False}),
        ("Li4P2O7_P21c", [phases_dir / "Li4P2O7.cif"],
         {"formula": "Li4P2O7", "sg": "P21/c", "priority": 2, "pseudo_tet": False, "is_oxide_trace": False}),
        ("Li4P2O7_beta_P-1", [mp_dir / "beta_Li4P2O7_P-1_MP28450.cif"],
         {"formula": "beta-Li4P2O7", "sg": "P-1", "priority": 2, "pseudo_tet": False, "is_oxide_trace": False}),
        ("TiO2_anatase", [phases_dir / "TiO₂ anatase.cif", phases_dir / "TiO2_anatase.cif"],
         {"formula": "TiO2 (anatase)", "sg": "I41/amd", "priority": 3, "pseudo_tet": False, "is_oxide_trace": True}),
        ("TiO2_rutile", [phases_dir / "TiO₂ rutile.cif", phases_dir / "TiO2_rutile.cif"],
         {"formula": "TiO2 (rutile)", "sg": "P42/mnm", "priority": 3, "pseudo_tet": False, "is_oxide_trace": True}),
        ("Li3PO4_Pnma", [mp_dir / "gamma_Li3PO4_Pnma_MP2878.cif"],
         {"formula": "gamma-Li3PO4", "sg": "Pnma", "priority": 3, "pseudo_tet": False, "is_oxide_trace": False}),
        ("TiP2O7_Pa-3", [mp_dir / "TiP2O7_Pa-3_MP1200136.cif"],
         {"formula": "TiP2O7", "sg": "Pa-3", "priority": 3, "pseudo_tet": False, "is_oxide_trace": False}),
    ]

    candidates = {}
    for key, paths, info in spec_list:
        found = next((p for p in paths if p.exists()), None)
        if found is not None:
            entry = dict(info)
            entry["cif"] = found
            candidates[key] = entry

    return latp_cif, candidates


def build_simulated_fingerprints(candidates: Dict[str, Dict], instprm: Path, assets_dir: Path) -> Dict[str, Dict]:
    """Pre-simulate every candidate phase once on a standard 10-70 deg (0.02 deg) grid
    for ultra-fast residual cosine pre-screening, and record reference cell volumes.
    """
    cache_file = assets_dir / "candidate_fingerprints.npz"
    ref_vols_file = assets_dir / "candidate_ref_vols.json"
    x_grid = np.arange(10.0, 70.001, 0.02, dtype=np.float64)

    need_build = not (cache_file.exists() and ref_vols_file.exists())
    if not need_build:
        ref_vols = json.loads(ref_vols_file.read_text(encoding="utf-8"))
        npz = np.load(cache_file)
        if all(k in ref_vols and k in npz for k in candidates):
            out = {}
            for k in candidates:
                out[k] = {"x": x_grid, "y": npz[k], "ref_vol": float(ref_vols[k])}
            return out

    sim_map = {}
    ref_vols = {}
    tmp_gpx = assets_dir / "_sim_tmp.gpx"
    for key, info in candidates.items():
        with open(os.devnull, "w") as dn, contextlib.redirect_stdout(dn), contextlib.redirect_stderr(dn):
            ps = G2sc.G2Project(newgpx=str(tmp_gpx))
            ph = ps.add_phase(str(info["cif"]), phasename=key, fmthint="CIF")
            hs = ps.add_simulated_powder_histogram("sim", str(instprm), 10.0, 70.0, 0.02, phases=[ph])
            ps.do_refinements([{}])
            ys = np.array(hs.getdata("Ycalc"), dtype=np.float64)
            vol = float(ph.get_cell()["volume"])
        if len(ys) != len(x_grid):
            xs = np.array(hs.getdata("X"), dtype=np.float64)
            ys = np.interp(x_grid, xs, ys)
        if ys.max() > 0:
            ys = ys / ys.max()
        sim_map[key] = ys
        ref_vols[key] = vol

    if tmp_gpx.exists():
        try:
            tmp_gpx.unlink()
        except OSError:
            pass

    np.savez_compressed(cache_file, **sim_map)
    ref_vols_file.write_text(json.dumps(ref_vols, indent=2), encoding="utf-8")
    return {k: {"x": x_grid, "y": sim_map[k], "ref_vol": ref_vols[k]} for k in candidates}


# ==============================================================================================
# 3. Core GSAS-II Staged Refinement & QA Audit Helpers
# ==============================================================================================

def safe_refine(p: G2sc.G2Project, logf, max_passes: int = 3, tol_sh: float = 0.15) -> bool:
    """Run GSAS-II refinement with automatic convergence passes and failure trapping."""
    ok_any = False
    for _ in range(max_passes):
        p.data["Controls"]["data"]["parmFrozen"] = {}
        try:
            with contextlib.redirect_stdout(logf), contextlib.redirect_stderr(logf):
                p.refine(makeBack=False)
            ok_any = True
        except Exception as exc:
            logf.write(f"\n[auto_refine] caught exception during refine: {exc}\n")
            return ok_any
        cov = p.data.get("Covariance", {}).get("data", {})
        rvals = cov.get("Rvals", {})
        if not rvals:
            return ok_any
        sh = abs(float(rvals.get("Max shft/sig", rvals.get("max_sh/sig", 99.0))))
        if sh <= tol_sh:
            break
    return ok_any


def estimate_initial_shift_um(x: np.ndarray, y: np.ndarray, gonio_mm: float = 285.0) -> float:
    """Estimate Bragg-Brentano specimen displacement (in microns) from LATP (113) near 24.55 deg."""
    m = (x >= 24.15) & (x <= 24.85)
    if not np.any(m):
        return 0.0
    xm, ym = x[m], y[m]
    imax = int(np.argmax(ym))
    tth_obs = float(xm[imax])
    # 3-point parabolic interpolation around peak apex (crucial for coarse 0.05-0.10 deg scans)
    if 0 < imax < len(xm) - 1:
        y0, y1, y2 = float(ym[imax - 1]), float(ym[imax]), float(ym[imax + 1])
        denom = (y0 - 2.0 * y1 + y2)
        if denom < -1e-9:
            delta = 0.5 * (y0 - y2) / denom
            delta = max(-0.5, min(0.5, delta))
            step_loc = 0.5 * float(xm[imax + 1] - xm[imax - 1])
            tth_obs = float(xm[imax] + delta * step_loc)
    tth_ref = 24.555
    # Bragg-Brentano displacement: d(2th)_rad = -2 * s / R * cos(th)
    # GSAS-II Shift sign: positive Shift (um) shifts peaks to LOWER 2theta!
    # Example: tth_obs = 24.58 (+0.025 deg higher) corresponds to Shift = -98 um -> consistent!
    dtth_rad = math.radians(tth_obs - tth_ref)
    cos_th = math.cos(math.radians(tth_ref / 2.0))
    s_mm = -dtth_rad * gonio_mm / (2.0 * cos_th)
    s_um = float(np.clip(s_mm * 1000.0, -250.0, 250.0))
    return s_um


def compute_weight_fractions(p: G2sc.G2Project, h) -> Dict[str, Dict]:
    """Extract phase weight fractions (wt%) and ESDs from GSAS-II covariance/phase data."""
    phases = p.phases()
    cov = p.data.get("Covariance", {}).get("data", {})
    vary_list = list(cov.get("varyList", []))
    cov_mat = cov.get("covMatrix", None)

    raw_w = []
    masses = []
    scales = []
    scale_vars = []
    for ph in phases:
        sc = max(0.0, float(ph.data["Histograms"][h.name]["Scale"][0]))
        mass = float(ph.data["General"]["Mass"])
        scales.append(sc)
        masses.append(mass)
        raw_w.append(sc * mass)
        scale_vars.append(f"{ph.id}:{h.id}:Scale")

    tot_w = sum(raw_w)
    res = {}
    if tot_w <= 0:
        for ph in phases:
            res[ph.name] = {"wt_pct": 0.0, "esd_pct": 0.0, "scale": 0.0}
        return res

    # Propagate covariance of scale factors cleanly to wt% ESDs
    n = len(phases)
    w_arr = np.array(raw_w, dtype=float) / tot_w
    esd_arr = np.zeros(n, dtype=float)

    if cov_mat is not None and len(vary_list) > 0:
        try:
            C = np.array(cov_mat, dtype=float)
            # Build covariance submatrix over scales (fixed scales have 0 variance)
            Sc_cov = np.zeros((n, n), dtype=float)
            vidx = [vary_list.index(vn) if vn in vary_list else -1 for vn in scale_vars]
            for i in range(n):
                for j in range(n):
                    if vidx[i] >= 0 and vidx[j] >= 0:
                        Sc_cov[i, j] = C[vidx[i], vidx[j]]
            # Jacobian d(w_k)/d(s_j) = (delta_kj * M_k * tot - w_k*tot * M_j) / tot^2
            M = np.array(masses, dtype=float)
            for k in range(n):
                J = np.zeros(n, dtype=float)
                for j in range(n):
                    J[j] = ((1.0 if j == k else 0.0) * M[k] - w_arr[k] * M[j]) / tot_w
                var_wk = float(J @ Sc_cov @ J)
                esd_arr[k] = math.sqrt(max(0.0, var_wk))
        except Exception:
            pass

    for k, ph in enumerate(phases):
        wt_pct = float(w_arr[k] * 100.0)
        esd_pct = float(esd_arr[k] * 100.0)
        res[ph.name] = {
            "wt_pct": wt_pct,
            "esd_pct": esd_pct,
            "scale": float(scales[k]),
            "below_5wt_flag": (k > 0 and wt_pct < 5.0),
        }
    return res


def extract_audit(p: G2sc.G2Project, h, ref_vols: Dict[str, float]) -> Dict:
    """Comprehensive convergence, fit-quality, cell, and physicality audit of a GSAS-II project."""
    cov = p.data.get("Covariance", {}).get("data", {})
    rvals = cov.get("Rvals", {})
    h_res = h.residuals or {}

    rwp = float(h_res.get("wR", 100.0))
    rp = float(h_res.get("R", 100.0))
    rexp = float(h_res.get("wRmin", 0.0))
    gof = float(rvals.get("GOF", rwp / rexp if rexp > 0 else 0.0))
    max_sh_sig = float(rvals.get("Max shft/sig", rvals.get("max_sh/sig", 99.0)))
    n_vars = len(cov.get("varyList", []))

    wts = compute_weight_fractions(p, h)
    phases_info = {}
    max_vol_drift = 0.0

    for ph in p.phases():
        c = ph.get_cell()
        hap = ph.data["Histograms"][h.name]
        vol = float(c["volume"])
        v0 = ref_vols.get(ph.name, vol)
        dv_pct = ((vol - v0) / v0 * 100.0) if v0 > 0 else 0.0
        if ph.name in ref_vols:
            max_vol_drift = max(max_vol_drift, abs(dv_pct))

        # Phase RF from Reflections or lst
        rf = float(hap.get("RF", float("nan")))
        if math.isnan(rf):
            rf = float(ph.data["Histograms"][h.name].get("Rvals", {}).get("RF", float("nan")))

        occ_info = {}
        if ph.name == "o_LATP_Pbcn":
            for a in ph.atoms():
                if a.label in ("Ti1", "Al1"):
                    occ_info[a.label] = round(float(a.occupancy), 4)

        phases_info[ph.name] = {
            "wt_pct": round(wts[ph.name]["wt_pct"], 2),
            "esd_pct": round(wts[ph.name]["esd_pct"], 2),
            "below_5wt_semi_quant": bool(wts[ph.name].get("below_5wt_flag", False)),
            "a": round(float(c["length_a"]), 5),
            "b": round(float(c["length_b"]), 5),
            "c": round(float(c["length_c"]), 5),
            "alpha": round(float(c["angle_alpha"]), 3),
            "beta": round(float(c["angle_beta"]), 3),
            "gamma": round(float(c["angle_gamma"]), 3),
            "volume": round(vol, 2),
            "vol_drift_pct": round(dv_pct, 2),
            "size_um": round(float(hap["Size"][1][0]), 4),
            "mustrain": round(float(hap["Mustrain"][1][0]), 1),
            "site_occ": occ_info,
        }

    # Analyze remaining unexplained positive residual peaks (masking +-0.14 deg around strong Ycalc peaks)
    x = np.array(h.getdata("X"), dtype=float)
    yo = np.array(h.getdata("Yobs"), dtype=float)
    yc = np.array(h.getdata("Ycalc"), dtype=float)
    yb = np.array(h.getdata("Background"), dtype=float)
    net_max = max(1.0, float(np.max(yo - yb)))
    diff_pos = np.maximum(yo - yc, 0.0)

    # Mask narrow +-0.12 deg windows directly on top of intense calculated Bragg peaks (>12% net_max)
    # so tiny peak-shape asymmetry spikes on huge LATP/LiTiPO5 lines don't masquerade as unknown phases!
    calc_net = np.maximum(yc - yb, 0.0)
    cpks, _ = find_peaks(calc_net, height=0.12 * net_max, distance=5)
    diff_clean = diff_pos.copy()
    for ci in cpks:
        diff_clean[np.abs(x - x[ci]) <= 0.12] = 0.0
    # Also ignore tiny <1.2% Cu Kbeta artifact near 18.85-18.98 deg or 22.15 deg if LATP dominates
    diff_clean[(x >= 18.80) & (x <= 19.00)] = np.minimum(diff_clean[(x >= 18.80) & (x <= 19.00)], 0.015 * net_max)

    upks, _ = find_peaks(diff_clean, height=max(180.0, 0.018 * net_max), prominence=max(140.0, 0.015 * net_max), distance=6)
    unexplained = sorted(
        [(round(float(x[i]), 2), round(float(diff_clean[i]), 1), round(float(diff_clean[i] / net_max * 100.0), 2))
         for i in upks if 12.0 <= x[i] <= 68.0],
        key=lambda t: -t[1],
    )[:10]
    max_unexp_rel = unexplained[0][2] if unexplained else 0.0
    max_unexp_cnt = unexplained[0][1] if unexplained else 0.0

    # Check amorphous hump ratio (average background at 18-32 deg vs 55-68 deg)
    b_mid = float(np.mean(yb[(x >= 18.0) & (x <= 32.0)])) if np.any((x >= 18.0) & (x <= 32.0)) else 0.0
    b_hi = float(np.mean(yb[(x >= 55.0) & (x <= 68.0)])) if np.any((x >= 55.0) & (x <= 68.0)) else 1.0
    hump_ratio = b_mid / max(1.0, b_hi)

    return {
        "rwp": round(rwp, 3),
        "rp": round(rp, 3),
        "rexp": round(rexp, 3),
        "gof": round(gof, 3),
        "max_sh_sig": round(max_sh_sig, 4),
        "n_vars": int(n_vars),
        "shift_um": round(float(h.SampleParameters["Shift"][0]), 2),
        "sh_l": round(float(h.InstrumentParameters["SH/L"][1]), 4),
        "surf_rough_a": round(float(h.SampleParameters["SurfRoughA"][0]), 4),
        "bkg_hump_ratio": round(hump_ratio, 2),
        "max_vol_drift_pct": round(max_vol_drift, 2),
        "max_unexplained_rel_pct": round(max_unexp_rel, 2),
        "max_unexplained_counts": round(max_unexp_cnt, 1),
        "top_unexplained_peaks": unexplained[:6],
        "phases": phases_info,
        "converged_ok": (rwp < 90.0 and not math.isnan(rwp) and gof > 0.0),
    }


def run_staged_refinement(
    gpx_path: Path,
    xrd_meta: Dict,
    instprm: Path,
    latp_cif: Path,
    sec_phase_names: List[str],
    candidates: Dict[str, Dict],
    ref_vols: Dict[str, float],
    fast_screen: bool = False,
    polish_structure: bool = False,
    n_bkg: int = 10,
    init_shift_override: Optional[float] = None,
) -> Tuple[G2sc.G2Project, object, Dict]:
    """Build and converge a clean GSAS-II refinement from scratch for LATP + `sec_phase_names`.
    Guaranteed clean HAP initialization (Size=1.0, Mustrain=1500, LGmix=0.5), Size-collapse guard,
    proper pre-constraint refine flags, and bounded cell stability.
    """
    log_path = gpx_path.with_suffix(".log")
    with log_path.open("w", encoding="utf-8") as logf:
        with contextlib.redirect_stdout(logf), contextlib.redirect_stderr(logf):
            p = G2sc.G2Project(newgpx=str(gpx_path))
            h = p.add_powder_histogram(
                xrd_meta["import_path"], str(instprm), fmthint=xrd_meta["fmthint"]
            )
            h.SampleParameters["Type"] = "Bragg-Brentano"
            h.SampleParameters["Gonio. radius"] = float(xrd_meta["gonio_radius_mm"])
            x = np.array(h.getdata("X"), dtype=float)
            yobs = np.array(h.getdata("Yobs"), dtype=float)
            # Auto-scale Histogram Scale to actual peak intensity (handles 10k-count to 500k+ count scans!)
            init_hscale = max(1.0, float(np.max(yobs)) / 2500.0)
            h.SampleParameters["Scale"] = [init_hscale, True]
            h.SampleParameters["SurfRoughA"] = [0.0, False]
            h.SampleParameters["SurfRoughB"] = [0.0, False]

            if init_shift_override is not None:
                init_shift = float(init_shift_override)
            else:
                init_shift = estimate_initial_shift_um(x, yobs, float(xrd_meta["gonio_radius_mm"]))
            h.SampleParameters["Shift"] = [init_shift, False]

            # Restrict refinement to 10-78 deg (clean Cu Ka powder range)
            t_lo = max(10.0, float(x.min()))
            t_hi = min(78.0, float(x.max()))
            h.set_refinements({"Limits": [t_lo, t_hi]})
            h.set_refinements({"Background": {"type": "chebyschev-1", "no. coeffs": n_bkg, "refine": True}})
            h.data["Background"][0][3] = float(np.percentile(yobs, 10))
            for bi in range(4, 3 + n_bkg):
                h.data["Background"][0][bi] = 0.0

            # Add host LATP phase
            ph_host = p.add_phase(str(latp_cif), phasename="LATP_R3c", histograms=[h], fmthint="CIF")
            hap_h = ph_host.data["Histograms"][h.name]
            hap_h["Scale"] = [1.0, False]
            hap_h["Size"][0] = "isotropic"; hap_h["Size"][1][0] = 1.0; hap_h["Size"][4][0] = 0.5
            hap_h["Mustrain"][0] = "isotropic"; hap_h["Mustrain"][1][0] = 1500.0; hap_h["Mustrain"][4][0] = 0.5

            # Add requested secondary phases
            sec_objs = []
            for sname in sec_phase_names:
                cinfo = candidates[sname]
                ph_s = p.add_phase(str(cinfo["cif"]), phasename=sname, histograms=[h], fmthint="CIF")
                hap_s = ph_s.data["Histograms"][h.name]
                hap_s["Scale"] = [0.15, True]
                hap_s["Size"][0] = "isotropic"; hap_s["Size"][1][0] = 1.0; hap_s["Size"][4][0] = 0.5
                hap_s["Mustrain"][0] = "isotropic"; hap_s["Mustrain"][1][0] = 1500.0; hap_s["Mustrain"][4][0] = 0.5
                p.set_Controls("parmMin", 0.0, variable=f"{ph_s.id}:{h.id}:Scale")
                sec_objs.append((sname, ph_s))

            p.data["Controls"]["data"]["max cyc"] = 12 if fast_screen else 18

        # --- Stage 1: Scales + Background ---
        safe_refine(p, logf, max_passes=2)

        # --- Stage 2: Specimen Shift + Unit Cells ---
        # First refine Shift + host cell + phase scales (keeping low-wt secondary cells fixed
        # until secondary scale stabilizes, preventing metric-tensor blowup on coarse scans).
        wts_s1 = compute_weight_fractions(p, h)
        ph_host.data["General"]["Cell"][0] = True
        h.SampleParameters["Shift"][1] = True
        coarse_scan = float(xrd_meta.get("step", 0.02)) >= 0.045
        for sname, ph_s in sec_objs:
            hap_s = ph_s.data["Histograms"][h.name]
            if float(hap_s["Scale"][0]) < 1e-4:
                hap_s["Scale"][0] = 0.03
            wt_now = wts_s1[sname]["wt_pct"]
            sg = candidates[sname]["sg"]
            is_high_sym = sg in ("I41/amd", "P42/mnm", "Pa-3")
            # Keep triclinic P-1 cell fixed during fast_screen, and keep low-wt secondary cells
            # fixed on coarse-step scans to avoid metric-tensor singularities
            if fast_screen and sg == "P-1":
                continue
            min_wt_cell = 3.0 if coarse_scan else 0.8
            if wt_now >= min_wt_cell or (is_high_sym and not coarse_scan and wt_now >= 0.35):
                ph_s.data["General"]["Cell"][0] = True
                if candidates[sname].get("pseudo_tet") and wt_now < 4.0:
                    p.add_EquivConstr((f"{ph_s.id}::A0", f"{ph_s.id}::A1"))
        s2_ok = safe_refine(p, logf, max_passes=1 if fast_screen else 2)
        if not s2_ok and sec_objs:
            # Fallback: freeze secondary cells and re-converge scales + host cell + Shift cleanly
            for _, ph_s in sec_objs:
                ph_s.data["General"]["Cell"][0] = False
            safe_refine(p, logf, max_passes=2)

        # Now check if the newly added secondary phase dropped straight to ~0 after Shift+Cell converged
        wts_s2_chk = compute_weight_fractions(p, h)
        if fast_screen and sec_objs:
            last_name = sec_objs[-1][0]
            if wts_s2_chk[last_name]["wt_pct"] < 0.25:
                p.save()
                return p, h, extract_audit(p, h, ref_vols)

        # Cell-drift safety check: revert any secondary phase whose volume drifted > 6%
        reverted_cell = False
        for sname, ph_s in sec_objs:
            vol = float(ph_s.get_cell()["volume"])
            v0 = ref_vols.get(sname, vol)
            if v0 > 0 and abs(vol - v0) / v0 > 0.06:
                ph_s.data["General"]["Cell"][0] = False
                reverted_cell = True
        if reverted_cell:
            safe_refine(p, logf, max_passes=2)

        # --- Stage 3: Axial Asymmetry (SH/L, physically bounded >0) + Microstrain ---
        h.InstrumentParameters["SH/L"][1] = 0.04
        h.InstrumentParameters["SH/L"][2] = True
        p.set_Controls("parmMin", 0.005, variable=f":{h.id}:SH/L")
        p.set_Controls("parmMax", 0.12, variable=f":{h.id}:SH/L")
        hap_h["Mustrain"][2] = [True, False, False]

        wts_s2 = compute_weight_fractions(p, h)
        for sname, ph_s in sec_objs:
            hap_s = ph_s.data["Histograms"][h.name]
            hap_s["Mustrain"][1][0] = float(hap_h["Mustrain"][1][0])
            hap_s["Mustrain"][2] = [True, False, False]
            if wts_s2[sname]["wt_pct"] < 8.0 or fast_screen:
                # Link minor phase (or all phases during fast_screen) microstrain to host LATP
                p.add_EquivConstr((f"{ph_host.id}:{h.id}:Mustrain;i", f"{ph_s.id}:{h.id}:Mustrain;i"))
        safe_refine(p, logf, max_passes=2)

        # During fast_screen, stop right here (Scale+Bkg+Cells+Shift+SH/L+Mustrain is fast & apples-to-apples!)
        if fast_screen:
            p.save()
            return p, h, extract_audit(p, h, ref_vols)

        # --- Stage 4: Isotropic Crystallite Size (linked, collapse-guarded) + Safe Surface Roughness ---
        rwp_pre_size = float(h.residuals.get("wR", 100.0))
        hap_h["Size"][2] = [True, False, False]
        for sname, ph_s in sec_objs:
            hap_s = ph_s.data["Histograms"][h.name]
            hap_s["Size"][1][0] = float(hap_h["Size"][1][0])
            hap_s["Size"][2] = [True, False, False]
            p.add_EquivConstr((f"{ph_host.id}:{h.id}:Size;i", f"{ph_s.id}:{h.id}:Size;i"))
        safe_refine(p, logf, max_passes=2)

        # Guard against GSAS-II Size floor collapse (<0.05 um)
        sz_val = float(hap_h["Size"][1][0])
        rwp_post_size = float(h.residuals.get("wR", 100.0))
        if sz_val < 0.05 or rwp_post_size > rwp_pre_size + 0.5:
            hap_h["Size"][1][0] = 1.0
            hap_h["Size"][2] = [False, False, False]
            for _, ph_s in sec_objs:
                ph_s.data["Histograms"][h.name]["Size"][1][0] = 1.0
                ph_s.data["Histograms"][h.name]["Size"][2] = [False, False, False]
            safe_refine(p, logf, max_passes=2)

        # Checkpoint BEFORE SurfRoughA to a separate file (GSAS-II overwrites gpx_path inside p.refine!)
        # In GSAS-II Suortti roughness: R(th) = (A + (1-A)*exp(-B/sin th)) / (A + (1-A)*exp(-B)).
        # Note: A = 1.0 is the exact zero-roughness identity! Starting at A=0.98 with B=0.25 gives
        # zero initial chi^2 shock and smooth physical attenuation for A in [0.15, 1.60].
        p.save()
        ckpt_sr = gpx_path.with_suffix(".sr_ckpt.gpx")
        shutil.copy2(gpx_path, ckpt_sr)
        rwp_pre_sr = float(h.residuals.get("wR", 100.0))
        h.SampleParameters["SurfRoughB"] = [0.25, False]
        h.SampleParameters["SurfRoughA"] = [0.98, True]
        p.set_Controls("parmMin", 0.15, variable=f":{h.id}:SurfRoughA")
        p.set_Controls("parmMax", 1.60, variable=f":{h.id}:SurfRoughA")
        ok_sr = safe_refine(p, logf, max_passes=2, tol_sh=0.10)
        sr_a = float(h.SampleParameters["SurfRoughA"][0])
        rwp_post_sr = float(h.residuals.get("wR", 100.0))
        sz_post_sr = float(ph_host.data["Histograms"][h.name]["Size"][1][0])
        if (not ok_sr) or (rwp_post_sr > rwp_pre_sr + 0.05) or (rwp_post_sr >= 90.0) or (sz_post_sr < 0.05):
            logf.write(
                f"\n[auto_refine] SurfRoughA unstable/unhelpful (A={sr_a:.3f}, Size={sz_post_sr:.4f}, "
                f"Rwp {rwp_pre_sr:.2f}%->{rwp_post_sr:.2f}%); restoring clean checkpoint.\n"
            )
            shutil.copy2(ckpt_sr, gpx_path)
            p = G2sc.G2Project(str(gpx_path))
            h = p.histograms()[0]
            ph_host = p.phases()[0]
            sec_objs = [(ph.name, ph) for ph in p.phases()[1:]]
        try:
            ckpt_sr.unlink()
        except OSError:
            pass

        # --- Stage 5 (Optional Final Structural Polish) ---
        if polish_structure and not fast_screen:
            p.save()
            ckpt_pol = gpx_path.with_suffix(".pol_ckpt.gpx")
            shutil.copy2(gpx_path, ckpt_pol)
            rwp_before_pol = float(h.residuals.get("wR", 100.0))
            wts_pre = compute_weight_fractions(p, h)

            # 5a) Relax LATP (R-3c) framework coordinates (Al1/Ti1 tied on 12c, Uiso fixed) if LATP >= 20 wt%
            if wts_pre["LATP_R3c"]["wt_pct"] >= 20.0:
                atoms_h = ph_host.atoms()
                idx_al = next((i for i, a in enumerate(atoms_h) if a.label == "Al1"), None)
                idx_ti = next((i for i, a in enumerate(atoms_h) if a.label == "Ti1"), None)
                for a in atoms_h:
                    if a.label in ("Al1", "Ti1", "P1", "O1", "O2"):
                        a.refinement_flags = "X"
                if idx_al is not None and idx_ti is not None:
                    p.add_EquivConstr((f"{ph_host.id}::dAz:{idx_ti}", f"{ph_host.id}::dAz:{idx_al}"))

            # 5b) Refine o_LATP_Pbcn octahedral Ti1/Al1 occupancy (sum=1.0) if present at >= 10 wt%
            for sname, ph_s in sec_objs:
                if sname == "o_LATP_Pbcn" and wts_pre[sname]["wt_pct"] >= 10.0:
                    atoms_s = ph_s.atoms()
                    idx_ti = next((i for i, a in enumerate(atoms_s) if a.label == "Ti1"), None)
                    idx_al = next((i for i, a in enumerate(atoms_s) if a.label == "Al1"), None)
                    if idx_ti is not None and idx_al is not None:
                        atoms_s[idx_ti].refinement_flags = "F"
                        atoms_s[idx_al].refinement_flags = "F"
                        p.add_EqnConstr(
                            1.0,
                            [f"{ph_s.id}::Afrac:{idx_ti}", f"{ph_s.id}::Afrac:{idx_al}"],
                            [1.0, 1.0],
                        )
                        p.set_Controls("parmMin", 0.05, variable=f"{ph_s.id}::Afrac:{idx_ti}")
                        p.set_Controls("parmMin", 0.05, variable=f"{ph_s.id}::Afrac:{idx_al}")

            p.data["Controls"]["data"]["max cyc"] = 20
            ok_pol = safe_refine(p, logf, max_passes=3, tol_sh=0.05)

            # Verify polish converged cleanly and did not degrade; otherwise restore clean pre-polish GPX
            rwp_after_pol = float(h.residuals.get("wR", 100.0))
            if (not ok_pol) or (rwp_after_pol > rwp_before_pol + 0.10) or (rwp_after_pol >= 90.0):
                logf.write(
                    f"\n[auto_refine] Polish degraded/failed (Rwp {rwp_before_pol:.2f}%->{rwp_after_pol:.2f}%); restoring clean checkpoint.\n"
                )
                shutil.copy2(ckpt_pol, gpx_path)
                p = G2sc.G2Project(str(gpx_path))
                h = p.histograms()[0]
                safe_refine(p, logf, max_passes=2, tol_sh=0.05)
            else:
                # One short final verification pass so reported Max shft/sig reflects the converged minimum
                p.data["Controls"]["data"]["max cyc"] = 6
                safe_refine(p, logf, max_passes=1, tol_sh=0.05)
                p.save()
            try:
                ckpt_pol.unlink()
            except OSError:
                pass
        else:
            p.save()

    audit = extract_audit(p, h, ref_vols)
    return p, h, audit


# ==============================================================================================
# 4. Evidence-Gated Parsimonious Forward Phase Selector
# ==============================================================================================

def rank_candidates_against_residual(
    h, fingerprints: Dict[str, Dict], unused_keys: List[str]
) -> List[Tuple[float, str]]:
    """Fast (0.05 s) Gaussian-smoothed cosine ranking of unused candidate phases against
    the masked positive residual of the current GSAS-II model.
    """
    x = np.array(h.getdata("X"), dtype=float)
    yo = np.array(h.getdata("Yobs"), dtype=float)
    yc = np.array(h.getdata("Ycalc"), dtype=float)
    yb = np.array(h.getdata("Background"), dtype=float)
    net_max = max(1.0, float(np.max(yo - yb)))

    diff_pos = np.maximum(yo - yc, 0.0)
    calc_net = np.maximum(yc - yb, 0.0)
    cpks, _ = find_peaks(calc_net, height=0.12 * net_max, distance=5)
    for ci in cpks:
        diff_pos[np.abs(x - x[ci]) <= 0.12] = 0.0
    # Suppress minor Cu Kbeta bleed at 18.8-19.0 deg
    diff_pos[(x >= 18.80) & (x <= 19.00)] = 0.0

    xg = fingerprints[unused_keys[0]]["x"]
    mask = (xg >= 14.0) & (xg <= 62.0)
    diff_interp = np.interp(xg, x, diff_pos, left=0.0, right=0.0)
    rv = gaussian_filter1d(diff_interp[mask], sigma=5.0)
    rn = float(np.linalg.norm(rv))
    if rn <= 1e-9:
        return [(0.0, k) for k in unused_keys]

    ranked = []
    for k in unused_keys:
        sv = gaussian_filter1d(fingerprints[k]["y"][mask], sigma=5.0)
        sn = float(np.linalg.norm(sv))
        score = float(np.dot(rv, sv) / (rn * sn)) if sn > 0 else 0.0
        ranked.append((score, k))
    ranked.sort(key=lambda t: -t[0])
    return ranked


def auto_refine_single_sample(
    src_path: Path,
    sample_out_dir: Path,
    latp_cif: Path,
    candidates: Dict[str, Dict],
    fingerprints: Dict[str, Dict],
    args,
) -> Dict:
    """Execute full parsimonious auto-refinement pipeline on one XRD dataset."""
    t0 = time.time()
    sample_name = src_path.stem
    sample_out_dir.mkdir(parents=True, exist_ok=True)
    trials_dir = sample_out_dir / "_trials"
    trials_dir.mkdir(exist_ok=True)

    xrd_meta = detect_and_prepare_xrd(src_path, sample_out_dir)
    instprm = write_sharp_instprm(
        sample_out_dir / f"{sample_name}.instprm",
        lam1=xrd_meta["lam1"],
        lam2=xrd_meta["lam2"],
        iratio=xrd_meta["iratio"],
    )
    ref_vols = {k: fingerprints[k]["ref_vol"] for k in candidates}

    print(f"\n{'='*86}", flush=True)
    print(f"SAMPLE: {sample_name}  |  Format: {xrd_meta['detected_format']}  |  R_gonio={xrd_meta['gonio_radius_mm']:.1f} mm", flush=True)
    print(f"{'='*86}", flush=True)

    # --- Step 1: 1-phase LATP baseline ---
    selected: List[str] = []
    step_history = []
    p_cur, h_cur, aud_cur = run_staged_refinement(
        trials_dir / "step0_LATP_only.gpx",
        xrd_meta, instprm, latp_cif, [], candidates, ref_vols,
        fast_screen=True, polish_structure=False, n_bkg=args.n_bkg,
    )
    print(
        f"  [Step 0 | 1-phase LATP] Rwp={aud_cur['rwp']:5.2f}%, GOF={aud_cur['gof']:4.2f}, "
        f"Shift={aud_cur['shift_um']:+6.1f} um, max_unexp={aud_cur['max_unexplained_rel_pct']:4.1f}% "
        f"(top: {aud_cur['top_unexplained_peaks'][:3]})",
        flush=True,
    )
    step_history.append({"step": 0, "phases": ["LATP_R3c"], "rwp": aud_cur["rwp"], "gof": aud_cur["gof"], "action": "baseline"})

    # --- Step 2: Iterative Parsimonious Forward Selection ---
    for step_idx in range(1, args.max_phases):
        unused = [k for k in candidates if k not in selected]
        if not unused:
            break

        # Parsimony Early-Stop Gate: do NOT add another impurity phase if fewer phases
        # ALREADY achieved a good result with no prominent unexplained peak!
        # Note: fast_screen skips Size/SurfRough/xyz polish (~1.0-1.5% higher Rwp than FINAL),
        # so compare against good_rwp + 1.5% during fast screening!
        if (
            aud_cur["converged_ok"]
            and aud_cur["rwp"] <= (args.good_rwp + 1.5)
            and aud_cur["max_unexplained_rel_pct"] < args.unexplained_peak_pct
        ):
            print(
                f"  [Parsimony Stop] Already achieved good fit (screen Rwp={aud_cur['rwp']:.2f}% <= {args.good_rwp+1.5:.1f}%, "
                f"max unexplained peak={aud_cur['max_unexplained_rel_pct']:.1f}% < {args.unexplained_peak_pct:.1f}%). "
                f"Stopping at {1 + len(selected)} phase(s).",
                flush=True,
            )
            break

        ranked = rank_candidates_against_residual(h_cur, fingerprints, unused)
        shortlist = [k for sc, k in ranked[:args.top_k_screen] if sc >= 0.12]
        if not shortlist:
            shortlist = [k for _, k in ranked[:2]]

        print(
            f"  [Step {step_idx} Screen] Residual top matches: "
            + ", ".join(f"{k}({sc:.2f})" for sc, k in ranked[:5]),
            flush=True,
        )

        # Dominant-hit fast-path: if top residual match is clearly dominant (score >= 0.70 and >= 1.4x #2),
        # test it first and immediately accept if it yields a massive drop (dRwp <= -3.0%, wt >= 5%)!
        dominant_first = (
            len(ranked) >= 2
            and ranked[0][0] >= 0.70
            and ranked[0][0] >= 1.4 * max(ranked[1][0], 0.01)
        )

        best_cand = None
        best_tuple = None  # (drwp, cand_name, p_t, h_t, aud_t)

        for idx_c, cname in enumerate(shortlist):
            trial_phases = selected + [cname]
            p_t, h_t, aud_t = run_staged_refinement(
                trials_dir / f"step{step_idx}_try_{cname}.gpx",
                xrd_meta, instprm, latp_cif, trial_phases, candidates, ref_vols,
                fast_screen=True, polish_structure=False, n_bkg=args.n_bkg,
                init_shift_override=aud_cur.get("shift_um"),
            )
            if not aud_t["converged_ok"]:
                print(f"    try +{cname:18s}: FAILED/DIVERGED -> rejected", flush=True)
                continue

            drwp = aud_t["rwp"] - aud_cur["rwp"]
            wt_c = aud_t["phases"][cname]["wt_pct"]
            dv_c = abs(aud_t["phases"][cname]["vol_drift_pct"])
            unexp_drop = aud_cur["max_unexplained_rel_pct"] - aud_t["max_unexplained_rel_pct"]

            # Strict Parsimony Acceptance Rules (honoring <5 wt% quantitative caveat!)
            accept = False
            reason = "insufficient_gain"
            if dv_c > 6.5:
                reason = f"cell_drift({dv_c:.1f}%)"
            elif wt_c < args.min_wt_trace:
                reason = f"trace_wt({wt_c:.2f}%)"
            elif wt_c >= 2.5 and drwp <= -0.35:
                accept = True
                reason = "major_or_clear_phase"
            elif wt_c >= args.min_wt_minor and drwp <= -args.min_drwp_minor:
                accept = True
                reason = "minor_phase_clear_gain"
            elif (
                wt_c >= args.min_wt_trace
                and drwp <= -0.45
                and (aud_cur["rwp"] > args.good_rwp or unexp_drop >= 2.0)
                and (not args.strict_5wt)
            ):
                accept = True
                reason = "trace_high_scattering_peak"

            tag_acc = "ACCEPT_CAND" if accept else f"reject:{reason}"
            print(
                f"    try +{cname:18s}: Rwp={aud_t['rwp']:5.2f}% (dRwp={drwp:+6.2f}%), "
                f"wt%={wt_c:5.2f}%, |dV|={dv_c:4.1f}%, unexp={aud_t['max_unexplained_rel_pct']:4.1f}% [{tag_acc}]",
                flush=True,
            )
            if accept and (best_tuple is None or drwp < best_tuple[0]):
                best_cand = cname
                best_tuple = (drwp, cname, p_t, h_t, aud_t)
                if idx_c == 0 and dominant_first and drwp <= -2.0 and wt_c >= 5.0:
                    print(f"    [Fast-Path] Dominant match +{cname} cleared dRwp={drwp:+.2f}%; skipping weaker trials.", flush=True)
                    break

        if best_cand is None:
            print(f"  [Step {step_idx}] No candidate cleared parsimony criteria. Finalizing with {1 + len(selected)} phase(s).", flush=True)
            break

        drwp_win, cname_win, p_cur, h_cur, aud_cur = best_tuple
        selected.append(cname_win)
        step_history.append({
            "step": step_idx,
            "phases": ["LATP_R3c"] + list(selected),
            "added": cname_win,
            "rwp": aud_cur["rwp"],
            "drwp": round(drwp_win, 3),
            "wt_added_pct": aud_cur["phases"][cname_win]["wt_pct"],
            "gof": aud_cur["gof"],
        })
        print(
            f"  >>> SELECTED +{cname_win} (wt%={aud_cur['phases'][cname_win]['wt_pct']:.2f}%, "
            f"Rwp -> {aud_cur['rwp']:.2f}%, dRwp={drwp_win:+.2f}%)",
            flush=True,
        )

    # --- Step 3: Final High-Precision Polished Model ---
    final_gpx = sample_out_dir / f"{sample_name}_FINAL.gpx"
    p_fin, h_fin, aud_fin = run_staged_refinement(
        final_gpx,
        xrd_meta, instprm, latp_cif, selected, candidates, ref_vols,
        fast_screen=False, polish_structure=args.polish_structure, n_bkg=args.n_bkg,
        init_shift_override=aud_cur.get("shift_um"),
    )

    # Generate publication-quality 2-panel Rietveld plot
    plot_path = sample_out_dir / f"{sample_name}_Rietveld.png"
    make_rietveld_plot(sample_name, p_fin, h_fin, aud_fin, plot_path)

    elapsed = round(time.time() - t0, 1)
    result = {
        "sample": sample_name,
        "source_file": str(src_path),
        "detected_format": xrd_meta["detected_format"],
        "gpx_file": str(final_gpx),
        "lst_file": str(final_gpx.with_suffix(".lst")),
        "plot_file": str(plot_path),
        "selected_phases": ["LATP_R3c"] + selected,
        "n_phases": 1 + len(selected),
        "elapsed_sec": elapsed,
        "audit": aud_fin,
        "selection_history": step_history,
    }
    (sample_out_dir / "summary.json").write_text(json.dumps(result, indent=2), encoding="utf-8")

    ph_summary = " | ".join(
        f"{pn}: {info['wt_pct']:.2f}±{info['esd_pct']:.2f}%"
        + (" [<5% semi-quant]" if info["below_5wt_semi_quant"] else "")
        for pn, info in aud_fin["phases"].items()
    )
    print(
        f"  [FINAL] Rwp={aud_fin['rwp']:.2f}% (Rp={aud_fin['rp']:.2f}%, Rexp={aud_fin['rexp']:.2f}%, "
        f"GOF={aud_fin['gof']:.2f}, max_sh/sig={aud_fin['max_sh_sig']:.3f}) [{elapsed:.1f}s]\n"
        f"          {ph_summary}",
        flush=True,
    )
    return result


# ==============================================================================================
# 5. Publication-Quality Plotting & Batch Reporting
# ==============================================================================================

PHASE_COLORS = {
    "LATP_R3c": "#1b9e77",
    "LiTiPO5_Pnma": "#d95f02",
    "o_LATP_Pbcn": "#7570b3",
    "AlPO4_C2221": "#e7298a",
    "AlPO4_berlinite": "#66a61e",
    "Li4P2O7_P21c": "#e6ab02",
    "Li4P2O7_beta_P-1": "#a6761d",
    "TiO2_anatase": "#e41a1c",
    "TiO2_rutile": "#377eb8",
    "Li3PO4_Pnma": "#984ea3",
    "TiP2O7_Pa-3": "#ff7f00",
}


def get_phase_bragg_tth(p: G2sc.G2Project, h, phase_name: str) -> np.ndarray:
    """Extract Bragg reflection 2theta positions for a phase from GSAS-II Reflection Lists."""
    try:
        rdict = h.data.get("Reflection Lists", {})
        if phase_name in rdict:
            ref_list = rdict[phase_name].get("RefList", [])
            if len(ref_list) > 0:
                return np.array([float(r[5]) for r in ref_list], dtype=float)
    except Exception:
        pass
    return np.array([], dtype=float)


def make_rietveld_plot(sample_name: str, p: G2sc.G2Project, h, aud: Dict, out_png: Path):
    """Create a clean 2-panel (full 10-75 deg + 15-38 deg diagnostic zoom) Rietveld plot
    with Bragg tick bars, difference curve, and quantitative summary callout box.
    """
    x = np.array(h.getdata("X"), dtype=float)
    yo = np.array(h.getdata("Yobs"), dtype=float)
    yc = np.array(h.getdata("Ycalc"), dtype=float)
    yb = np.array(h.getdata("Background"), dtype=float)
    diff = yo - yc

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12.5, 8.2), dpi=140)
    phases = list(aud["phases"].keys())

    for ax, (x1, x2, subtitle) in zip(
        (ax1, ax2),
        [
            (10.0, 75.0, f"{sample_name} — Automated GSAS-II Rietveld Fit (Full Range 10–75°)"),
            (15.0, 38.0, "Diagnostic Low/Mid-Angle Zoom (15–38° 2θ)"),
        ],
    ):
        m = (x >= x1) & (x <= x2)
        ymax = float(np.max(yo[m])) if np.any(m) else 1000.0
        ax.plot(x[m], yo[m], "o", color="#222222", ms=1.8, alpha=0.65, label="Yobs", zorder=2)
        ax.plot(x[m], yc[m], "-", color="#d62728", lw=1.15, label="Ycalc", zorder=3)
        ax.plot(x[m], yb[m], "--", color="#2ca02c", lw=0.85, alpha=0.8, label="Background", zorder=2)

        # Phase Bragg ticks neatly stacked below 0, above difference curve
        tick_step = 0.048 * ymax
        for idx_p, pname in enumerate(phases):
            tths = get_phase_bragg_tth(p, h, pname)
            tths = tths[(tths >= x1) & (tths <= x2)]
            y_tick = -(idx_p + 1) * tick_step
            col = PHASE_COLORS.get(pname, "#555555")
            if len(tths) > 0:
                ax.vlines(tths, y_tick - 0.32 * tick_step, y_tick + 0.32 * tick_step,
                          colors=col, lw=0.75, alpha=0.85,
                          label=pname if ax is ax2 else None)

        diff_offset = -(len(phases) + 2.1) * tick_step
        ax.axhline(diff_offset, color="#888888", lw=0.55, ls=":")
        ax.plot(x[m], diff[m] + diff_offset, "-", color="#1f77b4", lw=0.75, label="Yobs − Ycalc", zorder=3)

        ax.set_xlim(x1, x2)
        ax.set_ylim(diff_offset - 0.16 * ymax, 1.07 * ymax)
        ax.set_ylabel("Intensity (counts)", fontsize=9.5)
        ax.set_title(subtitle, fontsize=10.5, fontweight="bold")
        ax.grid(alpha=0.22, ls="--")

    ax1.legend(loc="upper right", fontsize=8.5, ncol=4, framealpha=0.92)
    ax2.legend(loc="upper right", fontsize=8.0, ncol=min(5, len(phases) + 2), framealpha=0.92)
    ax2.set_xlabel("2θ (degrees, Cu Kα)", fontsize=10)

    # Quantitative summary text box on top panel
    box_lines = [
        f"Rwp = {aud['rwp']:.2f}%  |  Rp = {aud['rp']:.2f}%  |  Rexp = {aud['rexp']:.2f}%  |  GOF = {aud['gof']:.2f}",
        f"Shift = {aud['shift_um']:+.1f} µm  |  SH/L = {aud['sh_l']:.4f}  |  max|sh/σ| = {aud['max_sh_sig']:.3f}",
        "─" * 52,
    ]
    for pname, info in aud["phases"].items():
        flag = "  [semi-quant <5%]" if info["below_5wt_semi_quant"] else ""
        extra = ""
        if pname == "LATP_R3c":
            extra = f"  (a={info['a']:.4f}, c={info['c']:.4f} Å)"
        elif pname == "o_LATP_Pbcn" and info.get("site_occ"):
            al_x = 2.0 * info["site_occ"].get("Al1", 0.4)
            extra = f"  (V={info['volume']:.1f} Å³, x_Al≈{al_x:.2f})"
        box_lines.append(f"{pname:14s}: {info['wt_pct']:5.2f} ± {info['esd_pct']:.2f} wt%{extra}{flag}")

    ax1.text(
        0.99, 0.80, "\n".join(box_lines),
        transform=ax1.transAxes, ha="right", va="top", multialignment="left",
        fontsize=8.0, family="monospace",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#bbbbbb", alpha=0.93),
    )

    fig.tight_layout()
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def write_batch_reports(results: List[Dict], out_dir: Path, all_phase_names: List[str]):
    """Write batch_summary.json, batch_summary.csv, batch_summary.md, and stacked bar overview chart."""
    (out_dir / "batch_summary.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    # Identify all phases actually selected in at least one sample
    used_phases = ["LATP_R3c"]
    for pname in all_phase_names:
        if pname != "LATP_R3c" and any(pname in r["audit"]["phases"] for r in results):
            used_phases.append(pname)

    # CSV
    csv_path = out_dir / "batch_summary.csv"
    fieldnames = [
        "sample", "format", "n_phases", "rwp_pct", "rp_pct", "rexp_pct", "gof",
        "max_sh_sig", "shift_um", "LATP_a_A", "LATP_c_A", "LATP_V_A3",
    ]
    for pn in used_phases:
        fieldnames.extend([f"{pn}_wt_pct", f"{pn}_esd_pct"])
    fieldnames.append("semi_quant_flags")

    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in results:
            a = r["audit"]
            latp_i = a["phases"]["LATP_R3c"]
            row = {
                "sample": r["sample"],
                "format": r["detected_format"],
                "n_phases": r["n_phases"],
                "rwp_pct": a["rwp"],
                "rp_pct": a["rp"],
                "rexp_pct": a["rexp"],
                "gof": a["gof"],
                "max_sh_sig": a["max_sh_sig"],
                "shift_um": a["shift_um"],
                "LATP_a_A": latp_i["a"],
                "LATP_c_A": latp_i["c"],
                "LATP_V_A3": latp_i["volume"],
            }
            flags = []
            for pn in used_phases:
                if pn in a["phases"]:
                    row[f"{pn}_wt_pct"] = a["phases"][pn]["wt_pct"]
                    row[f"{pn}_esd_pct"] = a["phases"][pn]["esd_pct"]
                    if a["phases"][pn]["below_5wt_semi_quant"]:
                        flags.append(f"{pn}<5%")
                else:
                    row[f"{pn}_wt_pct"] = 0.0
                    row[f"{pn}_esd_pct"] = 0.0
            row["semi_quant_flags"] = "; ".join(flags) if flags else "none"
            w.writerow(row)

    # Markdown table
    md_lines = [
        "# Automated LATP Rietveld Refinement Batch Summary",
        "",
        "| Sample | Phases | Rwp (%) | Rp (%) | GOF | LATP a / c (Å) | "
        + " | ".join(f"{pn} (wt%)" for pn in used_phases) + " | Notes |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | "
        + " | ".join(":---:" for _ in used_phases) + " | :--- |",
    ]
    for r in results:
        a = r["audit"]
        li = a["phases"]["LATP_R3c"]
        pcols = []
        notes = []
        for pn in used_phases:
            if pn in a["phases"]:
                pi = a["phases"][pn]
                s = f"{pi['wt_pct']:.2f} ± {pi['esd_pct']:.2f}"
                if pi["below_5wt_semi_quant"]:
                    s += "*"
                    notes.append(f"{pn} <5 wt% (semi-quant)")
                pcols.append(s)
            else:
                pcols.append("—")
        if "o_LATP_Pbcn" in a["phases"] and a["phases"]["o_LATP_Pbcn"].get("site_occ"):
            al_x = 2.0 * a["phases"]["o_LATP_Pbcn"]["site_occ"].get("Al1", 0.4)
            notes.append(f"o-LATP x_Al≈{al_x:.2f}")
        md_lines.append(
            f"| {r['sample']} | {r['n_phases']} | {a['rwp']:.2f} | {a['rp']:.2f} | {a['gof']:.2f} | "
            f"{li['a']:.4f} / {li['c']:.4f} | " + " | ".join(pcols) + f" | {'; '.join(notes) or 'clean'} |"
        )
    md_lines.append("")
    md_lines.append("*Note: Secondary phases marked with `*` are below 5 wt% and should be treated as semi-quantitative.*")
    (out_dir / "batch_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # Stacked phase composition + Rwp summary chart
    if len(results) >= 2:
        labels = [r["sample"] for r in results]
        x_idx = np.arange(len(results))
        fig, (ax_top, ax_bot) = plt.subplots(
            2, 1, figsize=(max(10.5, 0.9 * len(results)), 7.2), dpi=140,
            gridspec_kw={"height_ratios": [2.6, 1.0]}, sharex=True,
        )
        bottom = np.zeros(len(results), dtype=float)
        for pn in used_phases:
            vals = np.array([r["audit"]["phases"].get(pn, {}).get("wt_pct", 0.0) for r in results])
            col = PHASE_COLORS.get(pn, "#777777")
            bars = ax_top.bar(x_idx, vals, bottom=bottom, width=0.68, label=pn, color=col, edgecolor="white", lw=0.6)
            for xi, v, b0 in zip(x_idx, vals, bottom):
                if v >= 5.5:
                    ax_top.text(xi, b0 + v / 2.0, f"{v:.1f}%", ha="center", va="center",
                                fontsize=7.5, color="white", fontweight="bold")
            bottom += vals
        ax_top.set_ylim(0, 108)
        ax_top.set_ylabel("Crystalline Phase Fraction (wt%)", fontsize=10)
        ax_top.set_title("Automated GSAS-II Rietveld Phase Quantification & Fit Quality", fontsize=11.5, fontweight="bold")
        ax_top.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=min(5, len(used_phases)), fontsize=8.5, frameon=True)
        ax_top.grid(axis="y", alpha=0.25, ls="--")

        rwps = [r["audit"]["rwp"] for r in results]
        gofs = [r["audit"]["gof"] for r in results]
        ax_bot.plot(x_idx, rwps, "o-", color="#d62728", lw=1.6, ms=6, label="Rwp (%)")
        for xi, rv in zip(x_idx, rwps):
            ax_bot.text(xi, rv + 0.35, f"{rv:.2f}%", ha="center", va="bottom", fontsize=7.8, color="#b22222")
        ax_bot.axhline(10.0, color="#888888", ls="--", lw=0.8, label="10% guideline")
        ax_bot.set_ylabel("Rwp (%)", fontsize=10)
        ax_bot.set_ylim(0, max(12.0, max(rwps) + 2.5))
        ax_bot.set_xticks(x_idx)
        ax_bot.set_xticklabels(labels, rotation=28, ha="right", fontsize=8.5)
        ax_bot.legend(loc="upper right", fontsize=8.0)
        ax_bot.grid(alpha=0.25, ls="--")

        fig.tight_layout()
        fig.savefig(out_dir / "batch_phase_summary.png", bbox_inches="tight")
        plt.close(fig)


# ==============================================================================================
# 6. CLI Entry Point
# ==============================================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Automated Parsimonious GSAS-II Rietveld Refinement for LATP Powder XRD"
    )
    script_dir = Path(__file__).resolve().parent
    parser.add_argument("--input-dir", type=Path, required=True, help="Directory (or single file) with raw XRD files")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory to write GPX, plots, and summary tables")
    parser.add_argument("--phases-dir", type=Path, default=script_dir / "phases", help="Directory containing phase CIFs")
    parser.add_argument("--max-phases", type=int, default=4, help="Maximum total phases per sample (default: 4)")
    parser.add_argument("--good-rwp", type=float, default=8.0, help="Parsimony Rwp threshold below which refinement stops if no strong peak remains (default: 8.0%%)")
    parser.add_argument("--unexplained-peak-pct", type=float, default=4.5, help="Unexplained residual peak height (%% of pattern max) that overrides early stop (default: 4.5%%)")
    parser.add_argument("--min-wt-minor", type=float, default=1.0, help="Min wt%% for accepting minor phase with clear Rwp gain (default: 1.0%%)")
    parser.add_argument("--min-drwp-minor", type=float, default=0.60, help="Min Rwp drop (%%) required to accept a 1-2.5 wt%% minor phase (default: 0.60%%)")
    parser.add_argument("--min-wt-trace", type=float, default=0.60, help="Absolute floor wt%% for high-scattering trace oxides (default: 0.60%%)")
    parser.add_argument("--strict-5wt", action="store_true", help="Strict mode: reject any candidate phase refining below ~2.5 wt%%")
    parser.add_argument("--top-k-screen", type=int, default=4, help="Number of top residual-matched candidates to trial per step (default: 4)")
    parser.add_argument("--n-bkg", type=int, default=10, help="Number of Chebyshev-1 background terms (default: 10)")
    parser.add_argument("--polish-structure", action="store_true", default=True, help="Enable Stage-5 LATP xyz & o-LATP Al/Ti occupancy polish (default: True)")
    parser.add_argument("--no-polish-structure", dest="polish_structure", action="store_false")
    parser.add_argument("--pattern", type=str, default="*", help="Optional glob filter for input filenames (e.g. 'sample_*')")
    parser.add_argument("--workers", type=int, default=1, help="Number of parallel worker processes (default: 1; e.g. 4 for fast batches)")
    args = parser.parse_args()

    out_dir = args.output_dir.resolve()
    assets_dir = out_dir / "_assets"
    assets_dir.mkdir(parents=True, exist_ok=True)

    # Collect XRD input files
    in_path = args.input_dir.resolve()
    valid_exts = {".raw", ".xrdml", ".xye", ".xy", ".dat", ".brml"}
    if in_path.is_file():
        xrd_files = [in_path]
    else:
        xrd_files = sorted(
            p for p in in_path.glob(args.pattern)
            if p.is_file() and p.suffix.lower() in valid_exts
        )
    if not xrd_files:
        raise FileNotFoundError(f"No supported XRD files found in {in_path} (pattern={args.pattern})")

    print(f"Found {len(xrd_files)} XRD dataset(s) in {in_path}", flush=True)
    latp_cif, candidates = build_phase_library(args.phases_dir.resolve(), assets_dir)
    print(f"Host LATP CIF: {latp_cif.name}", flush=True)
    print(f"Candidate secondary library ({len(candidates)}): {', '.join(candidates.keys())}", flush=True)

    ref_inst = write_sharp_instprm(assets_dir / "ref_CuKa.instprm")
    fingerprints = build_simulated_fingerprints(candidates, ref_inst, assets_dir)

    t_batch = time.time()
    n_workers = max(1, min(int(args.workers), len(xrd_files)))
    if n_workers == 1:
        results = [
            auto_refine_single_sample(fpath, out_dir / fpath.stem, latp_cif, candidates, fingerprints, args)
            for fpath in xrd_files
        ]
    else:
        print(f"Launching parallel batch refinement with {n_workers} workers...", flush=True)
        res_by_name = {}
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as pool:
            futs = {
                pool.submit(
                    auto_refine_single_sample,
                    fpath, out_dir / fpath.stem, latp_cif, candidates, fingerprints, args
                ): fpath.stem
                for fpath in xrd_files
            }
            for fut in concurrent.futures.as_completed(futs):
                sname = futs[fut]
                res_by_name[sname] = fut.result()
        results = [res_by_name[f.stem] for f in xrd_files]

    write_batch_reports(results, out_dir, list(candidates.keys()))
    print(f"\n{'='*86}", flush=True)
    print(f"BATCH COMPLETE: {len(results)} sample(s) finished in {time.time() - t_batch:.1f}s", flush=True)
    print(f"Summary table : {out_dir / 'batch_summary.md'}", flush=True)
    print(f"CSV / JSON    : {out_dir / 'batch_summary.csv'}", flush=True)
    print(f"Overview chart: {out_dir / 'batch_phase_summary.png'}", flush=True)
    print(f"{'='*86}", flush=True)


if __name__ == "__main__":
    main()
