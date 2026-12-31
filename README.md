# FUSION v3.0: Floquet qUasinormal-mode Solver for Inhomogeneous Open Nanoresonators

**100% Standalone and Self-Contained Package** (no external `MAN 8.3` dependency, no `WeakFormPDE`, no built-in COMSOL `pml1`).

- **Code Archive DOI**: [https://doi.org/10.5281/zenodo.25828592](https://doi.org/10.5281/zenodo.25828592)
- **Associated Manuscript**: Y. Sun and G. Hu, *FUSION: a fast and universal physics-aware computational algorithm for time-varying Floquet photonic systems*, Physical Review E (revised manuscript EX12592/Sun).

All static Quasinormal Mode (QNM) bases are extracted directly in native COMSOL Multiphysics 6.4 (`emw` / `ewfd`) using a single, fixed **causal dual dispersive PML** that preserves a linear operator formulation and positive/negative-frequency symmetry (full PML derivations will be reported in *Y. Sun and G. Hu, in preparation*). Broadband time-domain external-field synthesis via free-space Green's functions and causal Bromwich-shifted Laplace inversion is detailed in **Appendix G** of the manuscript.

## Key Features
- **100% Self-Contained**: Pure-MATLAB Floquet-QNM core, exact analytical Floquet-Mie solver (`Floquet_Mie_Sphere_Exact.m`), analytical three-layer Fresnel background solver (`compute_multilayer_bg_field.m`), and programmatic COMSOL 6.4 LiveLink model builders.
- **Negative-Frequency Conjugate-Twin Pairing**: Automatic zero-cost pairing of positive- and negative-frequency QNMs (`pair_negative_freq_QNMs.m`, `Fmatrix.m`) with exact product-rule frequency-domain exchange (`Calculate_exchange.m`).
- **Broadband Time-Domain External-Field Benchmarks**: Supports both non-dispersive dielectric 2D Open-PTC cavities (including above parametric-amplification thresholds via Bromwich contour shift) and 3D dispersive modulated Lorentz spheres (sparse Block-Thomas resolvent + 3D dyadic Green's function + causal IDFT).
- **Publication-Grade Vector Figures**: Built-in `Plot/add_panel_labels.m` (column- and row-aligned ~10 pt Times New Roman labels `(a)-(f)`) and `Plot/export_fusion_figure.m` (true vector `.pdf` + 400-DPI `.png` export).

## Directory Structure
- `init_FUSION.m`: Registers all standalone FUSION paths (no external toolboxes required).
- `run_all_manuscript_figures.m`: One-click reproduction of all 11 computational figures (Figs. 2-12, vector `.pdf` + 400-DPI `.png`) and Table I (`Table01_Computational_Cost.csv`).
- `run_extract_all_dual_pml_QNMs.m`: Full COMSOL 6.4 LiveLink static QNM extractor for all 7 resonators using the standalone causal dual dispersive PML.
- `Core/`: Self-contained Floquet Hamiltonian, excitation, exact exchange, analytical three-layer Fresnel background solver, exact Floquet-Mie solver, COMSOL `.mph` auto-saver (`save_comsol_model.m`), and PML helper functions.
- `Models/`: Pure-`emw`/`ewfd` COMSOL 6.4 model builders (`SphereF`, `NanorodF`, `BowtieF`, `DolmenF`, `CubesubstrateF`, `OpenPTC_2D`, `LorentzSphere_3D`). Each builder saves a `.mph` file to `Saved_Models/` after construction, and once solved (`emw` eigenfrequency or `ewte` transient benchmark), the `.mph` is updated in-place with full solution data, native COMSOL field/probe plots, and evaluation tables for GUI inspection (override via `opts.save_mph = false` or `opts.save_dir`).
- `Plot/`: Unified plotting utilities (`add_panel_labels.m`, `export_fusion_figure.m`, `plot_cached_mode_maps.m`, `plot_floquet_panel_stack.m`, `floquet_plot_theme.m`, `apply_custom_style.m`).
- `Figures/`: Manuscript-ordered figure and benchmark scripts (`Fig02` through `Fig12` and `Table01_Computational_Cost.m`).
- `Examples/`: Broadband time-domain external-field benchmarks:
  - `Benchmark_with_CanosValero_LPR2026_20_e71318_Fig6/` (2D Open-PTC cavity; Canos Valero *et al.*, *Laser Photonics Rev.* **20**, e71318, 2026, Fig. 6(c)).
  - `Benchmark_with_Ptitcyn_LPR2023_17_2100683_Fig5e/` (3D dispersive modulated Lorentz sphere; Ptitcyn *et al.*, *Laser Photonics Rev.* **17**, 2100683, 2023, Fig. 5(e)).
- `Cached_Data/`, `Saved_Models/`, `Reference_Data/`, `Schematics/`, `Output_Figures/`: Data caches, auto-saved COMSOL `.mph` models, reference curves, schematics, and exported figures (empty placeholder folders in the lightweight code-only `FUSION.zip` distribution).

## Quick Start
```matlab
% 1. One-click reproduction of ALL manuscript figures (Figs. 2-12, vector PDF + 400-DPI PNG)
%    and Table I. If any static QNM cache is missing (e.g., on a fresh checkout of FUSION.zip),
%    FUSION automatically connects to COMSOL 6.4 Server (port 2036), extracts and caches the
%    static QNMs, and saves each solved .mph model (with plots and tables) to Saved_Models/:
run_all_manuscript_figures();

% 2. (Optional) Explicitly pre-extract or re-extract all 7 static QNM bases from scratch:
run_extract_all_dual_pml_QNMs();

% 3. Run only the Table I timing benchmark (M = 10, 1000, 2000, 10000 + TD rows):
Table01_Computational_Cost();
```

## Reference Computational Cost (Manuscript Table I)
Measured on a Dell OptiPlex Desktop (Intel Core i7-13700K, 16 cores / 24 threads, 64 GiB DDR5, COMSOL 6.4 + MATLAB R2025a):

| Model | $N_{\text{QNM}}$ (incl. conj. twins) | Numerical time (s) | $M = 10$ (s) | $M = 1000$ (s) | $M = 2000$ (s) | $M = 10000$ (s) | Notes |
|---|---:|---:|---:|---:|---:|---:|---|
| Sphere | 4 | 91.59 | 0.02 | 0.06 | 0.09 | 0.41 | $N_f = 41$ |
| Nanorod | 2 | 42.09 | 0.02 | 0.02 | 0.03 | 0.14 | $N_f = 41$ |
| Bowtie | 24 | 39.01 | 0.70 | 0.70 | 0.75 | 1.34 | $N_f = 41$ |
| Dolmen | 6 | 71.97 | 0.03 | 0.04 | 0.05 | 0.14 | $N_f = 41$ |
| Cube-on-mirror | 6 | 222.96 | 0.04 | 0.09 | 0.15 | 0.68 | $N_f = 41$ |
| 2D Open-PTC (TD, $N_f = 5$) | 932 | 130.2 | — | — | — | — | 147.5 s (3 cases, $N_{\text{FFT}} = 4096$, Appendix G) |
| 3D Lorentz sphere (TD, $N_f = 13$) | 360 | 217.7 | — | — | — | — | 5.0 s ($N_{\text{FFT}} = 2048$, Appendix G) |

## References
- Y. Sun and G. Hu, *FUSION: a fast and universal physics-aware computational algorithm for time-varying Floquet photonic systems*, Physical Review E (revised manuscript EX12592/Sun).
- Y. Sun and G. Hu, *in preparation* (theoretical formulation of the causal dual dispersive PML).

## License
GNU General Public License v3.0 (GPL-3.0). Copyright (C) 2026 Yuchen Sun and Guangwei Hu, Nanyang Technological University (NTU Singapore).

## Note on Previous Release (1.0.0)
The initial 1.0.0 release (which required the external MAN 8.3 toolbox) remains archived under Git tag 1.0.0. Starting from 2.0.0 (FUSION v3.0), all code resides in FUSION/ and is 100% self-contained with zero external toolbox dependencies.

## Acknowledgments
We thank T. Wu, D. Arrivault, W. Yan, and P. Lalanne (IOGS-CNRS / Westlake University) for developing the open-source MAN package (*Comput. Phys. Commun.* 284, 108627, 2023), which inspired and served as a cross-verification reference for the static QNM calculations in this work.