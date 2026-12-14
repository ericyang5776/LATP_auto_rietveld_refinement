# Automated GSAS-II Rietveld Refinement for LATP Solid Electrolytes

An automated, physics-informed **GSAS-II** Rietveld refinement pipeline for powder X-ray diffraction (XRD) analysis of sintered **LATP** ($\text{Li}_{1+x}\text{Al}_x\text{Ti}_{2-x}(\text{PO}_4)_3$) NASICON solid-state electrolytes.

Built on subsolidus phase-equilibrium principles of the $\text{Li}_2\text{O}\text{–}\text{TiO}_2\text{–}\text{P}_2\text{O}_5(\text{–}\text{Al}_2\text{O}_3)$ system, `auto_refine_latp.py` performs end-to-end raw XRD ingestion, residual-guided forward phase selection, guarded multi-stage Rietveld refinement, and publication-quality batch reporting—while strictly respecting the **5 wt% semi-quantitative reliability boundary** of laboratory powder XRD.

---

## Theoretical Foundation

The phase selection rules and curated crystallographic library in this repository are grounded in the companion technical mini-review, [`docs/Mini_Review_Li2O-TiO2-P2O5_Ternary_System_and_LATP_SSR.pdf`](./docs/Mini_Review_Li2O-TiO2-P2O5_Ternary_System_and_LATP_SSR.pdf), which covers:
- **Subsolidus phase equilibria** in the $\text{Li}_2\text{O}\text{–}\text{TiO}_2\text{–}\text{P}_2\text{O}_5$ ternary system and solid-state reaction (SSR) pathways for LATP synthesis.
- **Secondary-phase formation mechanisms** arising from $\text{Li}_2\text{O}$ volatilization, local P/Ti/Al non-stoichiometry, and sintering kinetics (e.g., $\text{LiTiOPO}_4$, $\text{AlPO}_4$, $\text{Li}_4\text{P}_2\text{O}_7$, $\text{TiO}_2$, $\text{Li}_3\text{PO}_4$, $\text{TiP}_2\text{O}_7$).
- **Al-rich anti-NASICON polymorphism** ($\text{Li}_{1.8}\text{Al}_{0.8}\text{Ti}_{1.2}(\text{PO}_4)_3$, orthorhombic $Pbcn$) formed when local $\text{Al}^{3+}$ incorporation exceeds the rhombohedral $R\bar{3}c$ solubility limit.

---

## Key Features

- **Universal Raw XRD Loader (No Intermediate Export Required)**
  - Natively decodes **Rigaku Ultima IV binary `.raw`** files (`FI\x00\x00` header—automatically extracting goniometer radius, $\text{Cu } K\alpha_1/K\alpha_2$ wavelengths, $2\theta$ range, step size, and `float32` counts into counting-statistics `.xye` files without HighScore Plus).
  - Directly ingests **PANalytical `.xrdml`**, **GSAS-STD ASCII `.RAW`**, **Bruker binary `.raw`/`.brml`**, and standard ASCII **`.xye`/`.xy`/`.dat`**.
- **Evidence-Gated Parsimonious Forward Phase Selection**
  - Starts from a 1-phase rhombohedral LATP ($R\bar{3}c$) baseline and adds candidate secondary phases iteratively **only** when statistically and crystallographically justified.
  - Enforces an early-stop parsimony gate: stops adding phases once fewer phases already achieve a clean fit ($R_\text{wp} \le \text{threshold}$ and no prominent unexplained Bragg peak remains).
  - Enforces physical unit-cell drift bounds ($|\Delta V / V_0| \le 6.5\%$) and flags all refined secondary phases below **5 wt%** as `SEMI-QUANT (<5 wt%)`.
- **Guarded 5-Stage GSAS-II Refinement Engine**
  - Automatically adapts to both high-resolution (`0.02°`) and coarse-step/high-count (`0.05°–0.10°`) scans via 3-point parabolic specimen-displacement estimation and conservative low-wt% secondary-cell locking.
  - Includes automatic collapse guards for GSAS-II isotropic crystallite size, checkpoint/rollback protection for Suortti surface roughness (`SurfRoughA`), and optional Stage-5 structural polishing (LATP framework `xyz` coordinates and `o_LATP_Pbcn` octahedral $\text{Al}/\text{Ti}$ site occupancy).
- **Parallel Batch Execution & Automated Reporting**
  - Multi-process execution (`--workers N`) producing per-sample `.gpx`, `.lst`, `.xye`, `summary.json`, and 2-panel Rietveld fit plots, plus batch-level `batch_summary.csv`, `batch_summary.json`, `batch_summary.md`, and stacked-bar `batch_phase_summary.png`.

---

## Curated Phase Library

All structural CIF models are stored in [`phases/`](./phases/) and [`phases/MP_downloaded/`](./phases/MP_downloaded/).

| Role | Phase Key | Composition | Space Group | CIF Source |
| :--- | :--- | :--- | :---: | :--- |
| **Host** | `LATP_R3c` | $\text{Li}_{1.32}\text{Al}_{0.3}\text{Ti}_{1.7}(\text{PO}_4)_3$ | $R\bar{3}c$ | `d4qi01545b3_suppl.cif` (`data_002`, CCDC 2363483, auto-extracted) |
| **Candidate** | `LiTiPO5_Pnma` | $\text{LiTiOPO}_4$ | $Pnma$ | `LiTiPO5_Pnma_experimental.cif` (fallback: `LiTiPO5.cif`) |
| **Candidate** | `o_LATP_Pbcn` | $\text{Li}_{1.8}\text{Al}_{0.8}\text{Ti}_{1.2}(\text{PO}_4)_3$ | $Pbcn$ | `MP_downloaded/o_LATP_Pbcn_MP1197890.cif` (Materials Project `mp-1197890`) |
| **Candidate** | `AlPO4_C2221` | $\text{AlPO}_4$ (cristobalite-type) | $C222_1$ | `AlPO4.cif` |
| **Candidate** | `AlPO4_berlinite` | $\text{AlPO}_4$ (berlinite) | $P3_121$ | `AlPO4_berlinite.cif` |
| **Candidate** | `Li4P2O7_P21c` | $\text{Li}_4\text{P}_2\text{O}_7$ (HT monoclinic) | $P2_1/c$ | `Li4P2O7.cif` |
| **Candidate** | `Li4P2O7_beta_P-1` | $\beta\text{-Li}_4\text{P}_2\text{O}_7$ (LT triclinic) | $P\bar{1}$ | `MP_downloaded/beta_Li4P2O7_P-1_MP28450.cif` (`mp-28450`) |
| **Candidate** | `TiO2_anatase` | $\text{TiO}_2$ (anatase) | $I4_1/amd$ | `TiO2_anatase.cif` |
| **Candidate** | `TiO2_rutile` | $\text{TiO}_2$ (rutile) | $P4_2/mnm$ | `TiO2_rutile.cif` |
| **Candidate** | `Li3PO4_Pnma` | $\gamma\text{-Li}_3\text{PO}_4$ | $Pnma$ | `MP_downloaded/gamma_Li3PO4_Pnma_MP2878.cif` (`mp-2878`) |
| **Candidate** | `TiP2O7_Pa-3` | $\text{TiP}_2\text{O}_7$ | $Pa\bar{3}$ | `MP_downloaded/TiP2O7_Pa-3_MP1200136.cif` (`mp-1200136`) |

> **Why `o_LATP_Pbcn` ($\text{Li}_{1.8}\text{Al}_{0.8}\text{Ti}_{1.2}(\text{PO}_4)_3$, $Pbcn$) is included:**
> In poorly homogenized or non-stoichiometric LATP synthesis routes, local Al-rich regions frequently crystallize into the orthorhombic $Pbcn$ anti-NASICON polymorph rather than (or alongside) $\text{AlPO}_4$. Its diagnostic reflections (`16.5°`, `21.1°`, `23.5°`, `24.8°`, `27.8°`, `28.5°`, `33.3°` $2\theta$, $\text{Cu } K\alpha$) cannot be indexed by standard $R\bar{3}c$ LATP, $\text{LiTiOPO}_4$, or $\text{AlPO}_4$. During Stage 5 polishing (when present at $\ge 10\text{ wt\%}$), the pipeline constrains and refines its octahedral $\text{Ti}/\text{Al}$ occupancy ($\text{occ}_\text{Ti} + \text{occ}_\text{Al} = 1$) to reflect the sample-specific Al enrichment.

---

## Pipeline Architecture

```mermaid
flowchart TD
    A["Raw XRD Input (.raw / .xrdml / .xye / .brml)"] --> B["Universal Loader & Parabolic Shift Estimation"]
    B --> C["Step 0: 1-Phase Host LATP (R-3c) Baseline"]
    C --> D{"Parsimony Gate:\nRwp <= good_rwp + 1.5%\nAND max unexplained peak < 4.5%?"}
    D -- Yes --> H["Stage 4–5 Final Polished Refinement\n(Size, Suortti Roughness, LATP xyz, o-LATP Al/Ti occ)"]
    D -- No --> E["Masked Residual Cosine Pre-Screening\nvs. Pre-Simulated Candidate Library (~0.05 s)"]
    E --> F["Top-K Fast-Screen GSAS-II Trials\n(Stages 1–3: Scale, Bkg, Shift, Cell, SH/L, Mustrain)"]
    F --> G{"Acceptance Gate:\n|dV/V0| <= 6.5% & meaningful dRwp\n(honoring <5 wt% discipline)?"}
    G -- "Accept Best Candidate\n(up to --max-phases)" --> D
    G -- "No Candidate Passes" --> H
    H --> I["Per-Sample Outputs (.gpx, .lst, summary.json, _Rietveld.png)\n& Batch Reports (.csv, .json, .md, batch_phase_summary.png)"]
```

### Guarded 5-Stage Refinement Sequence
1. **Stage 1 (Scales + Background):** 10-term Chebyshev-1 background + non-negative phase scale factors.
2. **Stage 2 (Specimen Displacement + Unit Cells):** Bragg-Brentano specimen `Shift` ($\mu\text{m}$) initialized from LATP `(113)` + host/secondary cell refinement with pseudo-tetragonal constraints on trace $C222_1\text{-AlPO}_4$ and automatic `$|\Delta V / V_0| > 6\%$` rollback.
3. **Stage 3 (Axial Asymmetry + Microstrain):** Bounded Finger-Cox-Jephcoat `SH/L` $\in [0.005, 0.12]$ and isotropic microstrain (minor phases $< 8\text{ wt\%}$ linked to host LATP to prevent profile divergence).
4. **Stage 4 (Crystallite Size + Surface Roughness):** Linked isotropic crystallite size with collapse guard (`Size < 0.05 µm` revert), followed by checkpointed Suortti surface roughness (`SurfRoughA` $\in [0.15, 1.60]$, `SurfRoughB = 0.25`) with automatic rollback if unstable.
5. **Stage 5 (Optional Structural Polish):** Checkpointed refinement of LATP ($R\bar{3}c$) framework `xyz` positions (when LATP $\ge 20\text{ wt\%}$, $\text{Al}_1/\text{Ti}_1$ tied on $12c$) and `o_LATP_Pbcn` octahedral $\text{Ti}_1/\text{Al}_1$ occupancy (when $\ge 10\text{ wt\%}$).

---

## Repository Structure

```text
LATP_auto_rietveld_refinement/
├── auto_refine_latp.py            # Main automated GSAS-II Rietveld pipeline (CLI)
├── README.md                      # Project documentation
├── LICENSE                        # MIT License
├── requirements.txt               # Core Python package dependencies
├── .gitignore                     # Excludes raw XRD datasets, GPX/LST outputs, and caches
├── docs/
│   └── Mini_Review_Li2O-TiO2-P2O5_Ternary_System_and_LATP_SSR.pdf  # Theoretical basis: ternary phase equilibria & LATP SSR
└── phases/
    ├── d4qi01545b3_suppl.cif      # Host NASICON LATP (CCDC 2363483, data_002)
    ├── LiTiPO5_Pnma_experimental.cif
    ├── LiTiPO5.cif
    ├── AlPO4.cif
    ├── AlPO4_berlinite.cif
    ├── Li4P2O7.cif
    ├── LiTi2(PO4)3.cif
    ├── TiO2_anatase.cif
    ├── TiO2_rutile.cif
    └── MP_downloaded/
        ├── o_LATP_Pbcn_MP1197890.cif
        ├── beta_Li4P2O7_P-1_MP28450.cif
        ├── gamma_Li3PO4_Pnma_MP2878.cif
        └── TiP2O7_Pa-3_MP1200136.cif
```

---

## Installation & Setup

### Prerequisites
- **Python 3.9+** with **GSAS-II** installed (recommended: official GSAS-II Conda environment or standalone GSAS-II installation, which already bundles `numpy`, `scipy`, and `matplotlib`).
- Install any missing scientific packages if using a custom environment:
  ```bash
  pip install -r requirements.txt
  ```

### Configuring the GSAS-II Path (Windows)
On Windows, `auto_refine_latp.py` bootstraps GSAS-II DLLs and `GSASIIscriptable` via the `GSAS2_CONDA_ROOT` environment variable (defaulting to `D:\gsas2` if unset):

```powershell
# PowerShell example
$env:GSAS2_CONDA_ROOT = "C:\path\to\your\gsas2"
& "$env:GSAS2_CONDA_ROOT\python.exe" -u auto_refine_latp.py --help
```

On Linux/macOS, simply activate your GSAS-II Conda environment and run `python -u auto_refine_latp.py ...`.

---

## Usage

### Refine a Single XRD File
```bash
python -u auto_refine_latp.py \
  --input-dir "./xrd_data/sample_01.raw" \
  --output-dir "./refinement_output"
```

### Parallel Batch Refinement (Recommended)
```bash
python -u auto_refine_latp.py \
  --input-dir "./xrd_data" \
  --output-dir "./refinement_output" \
  --workers 4
```

### Strict Quantitative Mode (Reject Trace Phases Below ~2.5 wt%)
```bash
python -u auto_refine_latp.py \
  --input-dir "./xrd_data" \
  --output-dir "./refinement_output" \
  --strict-5wt \
  --workers 4
```

### CLI Options

| Argument | Default | Description |
| :--- | :---: | :--- |
| `--input-dir` | *(required)* | Path to a single XRD file or a directory of XRD files (`.raw`, `.xrdml`, `.xye`, `.xy`, `.dat`, `.brml`) |
| `--output-dir` | *(required)* | Output directory for `.gpx`, plots, logs, and batch summary tables |
| `--phases-dir` | `./phases` | Directory containing host and candidate `.cif` files |
| `--max-phases` | `4` | Maximum total phases allowed per sample (host + secondary) |
| `--good-rwp` | `8.0` | Parsimony early-stop $R_\text{wp}$ threshold (%) when no prominent unexplained peak remains |
| `--unexplained-peak-pct` | `4.5` | Unexplained residual peak height (% of pattern max) that overrides early stopping |
| `--min-wt-minor` | `1.0` | Minimum weight fraction (%) for accepting a minor phase with clear $R_\text{wp}$ reduction |
| `--min-drwp-minor` | `0.60` | Minimum $\Delta R_\text{wp}$ (%) required to accept a 1.0–2.5 wt% minor phase |
| `--min-wt-trace` | `0.60` | Absolute floor weight fraction (%) for high-scattering trace oxides (e.g., $\text{TiO}_2$) |
| `--strict-5wt` | `False` | Reject any candidate phase refining below ~2.5 wt% |
| `--top-k-screen` | `4` | Number of top cosine-matched candidates trialed in GSAS-II per forward step |
| `--n-bkg` | `10` | Number of Chebyshev-1 background coefficients |
| `--polish-structure` / `--no-polish-structure` | `True` | Toggle Stage-5 LATP framework `xyz` & `o_LATP_Pbcn` $\text{Al}/\text{Ti}$ occupancy polish |
| `--pattern` | `*` | Glob filter for selecting a subset of filenames (e.g., `'batchA_*'`) |
| `--workers` | `1` | Number of parallel worker processes for batch runs |

---

## Output Artifacts

### Per-Sample Folder (`<output-dir>/<sample_name>/`)
- `<sample_name>_FINAL.gpx` & `.lst` — Converged GSAS-II project and full refinement listing.
- `<sample_name>_Rietveld.png` — 2-panel Rietveld plot (full `10–75°` range + `15–38°` diagnostic zoom, Bragg ticks, difference curve, lattice parameters, and quantitative wt% ± ESD box).
- `summary.json` — Structured audit JSON (fit metrics, phase wt% & covariance-propagated ESDs, lattice parameters, cell-volume drift, and forward-selection history).
- `<sample_name>.xye` & `.instprm` — Converted pattern (for binary inputs) and generated instrument parameter file.
- `_trials/` — Intermediate step-by-step GSAS-II screening trials for full auditability.

### Batch Summary (`<output-dir>/`)
- `batch_summary.csv` & `batch_summary.json` — Machine-readable phase quantification and fit-quality table.
- `batch_summary.md` — Clean Markdown report with `<5 wt%` semi-quantitative flags (`*`).
- `batch_phase_summary.png` — Stacked phase-fraction bar chart paired with an $R_\text{wp}$ quality trend panel.

---

## Crystallographic Scope & Caveats

1. **Semi-Quantitative Boundary (`< 5 wt%`):** Standard laboratory Bragg-Brentano Rietveld refinement loses quantitative accuracy below ~5 wt% due to peak overlap, background correlation, and microabsorption. Any secondary phase refined below 5 wt% is automatically tagged `[semi-quant <5%]` and should be interpreted as presence/trend evidence rather than exact mass fraction.
2. **Crystalline Phases Only:** Weight fractions sum to 100% of the *crystalline* phases. If a sample contains substantial amorphous glassy grain-boundary phases (e.g., amorphous lithium phosphate), an internal standard (e.g., $\text{Si}$ or $\alpha\text{-Al}_2\text{O}_3$) is required for absolute amorphous quantification.
3. **Out-of-Library Foreign Phases:** If a sample exhibits persistent unexplained peaks (`max_unexplained_rel_pct > 5%`) and elevated $R_\text{wp}$ after screening the curated `Li–Al–Ti–P–O` library, inspect the difference curve and verify elemental purity (e.g., SEM-EDS / ICP-OES) for foreign dopants, sintering aids, or furnace/milling cross-contamination rather than forcing extra library phases.

---

## References & Data Attribution

- **GSAS-II:** B. H. Toby & R. B. Von Dreele, *"GSAS-II: the genesis of a modern open-source all purpose crystallography software package"*, *J. Appl. Cryst.* **46**, 544–549 (2013).
- **Host LATP Crystal Structure (`d4qi01545b3_suppl.cif`, CCDC 2363483):** M. S. Chambers et al., *Inorg. Chem. Front.*, 2024, DOI: [10.1039/D4QI01545B](https://doi.org/10.1039/D4QI01545B).
- **Computed Secondary Reference Structures (`phases/MP_downloaded/`):** Sourced from the [Materials Project](https://next-gen.materialsproject.org/) (CC BY 4.0): `mp-1197890` (`o_LATP_Pbcn`), `mp-28450` ($\beta\text{-Li}_4\text{P}_2\text{O}_7$), `mp-2878` ($\gamma\text{-Li}_3\text{PO}_4$), and `mp-1200136` ($\text{TiP}_2\text{O}_7$).

---

## License

This project is licensed under the **MIT License** — see [LICENSE](./LICENSE) for details. Third-party `.cif` structural data retain their original provenance and licensing terms (CCDC / Materials Project CC BY 4.0).
