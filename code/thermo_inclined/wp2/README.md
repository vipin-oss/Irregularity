# WP2: material-property verification and thermal-model admissibility

Reuses the WP1 solver (`../wp1/solver_v2.py`). `../materials.py` is **not changed**. Every alternative
value is a copy made with `variant()` in `common2.py`.

| Script | Output | What it checks |
|---|---|---|
| `check_materials.py` | `out/check_materials.txt` | A1 provenance of every constant; A2 PZT-4 stiffness from the published compliances; A3 6mm symmetry; A4 positive definiteness; A5 pyroelectric coefficient in strain form |
| `check_heat_laws.py` | `out/check_heat_laws.txt` | B1 passivity (Re K_eff ≥ 0); B2 bulk-wave stability (all roots Im ω ≤ 0); B3 closed-form Fourier thermoelastic benchmark; B4 law limits on the layered guide; B5 MGT K* sweep with branch check (MAC) |
| `sensitivity.py` | `out/sensitivity.txt` | C0 the γ = 0 (Liu) SH branch is independent of the in-plane stiffness; effect of each unverified input on the two 45° roots at k~ = 1 (h = 1 µm and 10 nm), followed by continuation in the material parameter with a MAC check |

| `pzt4_provenance.py checks / map 0 / map 45 / fine / heat` | `out/pzt4_checks.txt`, `out/pzt4c_map_g0.*`, `out/pzt4c_map_g45.*`, `out/pzt4c_fine45.*`, `out/pzt4_heat.txt` | PZT-4 provenance: the historical in-plane stiffness is PZT-2; consistent PZT-4 set (PZT4C) checked for e, ε, convention, d's; branch-tracked maps with PZT4C (historical maps in `wp1/out/` untouched); heat-on damping HIST vs PZT4C vs assumed thermal set. Report: `docs/12_PZT4_provenance_decision.md` |

Run each script from this folder with `python3 <script>.py`. Each run takes a few minutes.
The report is in `docs/11_WP2_report.md`.

Sources used. The publisher PDFs are not in the repository.
- [L08] Liu, Fang & Liu 2008, J. Sound Vib., Table 1. The author's own copy was used.
- [N91] Fabunmi, NASA CR-4350 (1991), Appendix Tables III and VI. These are manufacturer data for PZT-4. Read via NTRS.
- [Y06] Yang, Analysis of Piezoelectric Devices (World Scientific 2006), Appendix 2: PZT-4 c^E, e, ε.
- [eF] eFunda piezo material pages (2004 printed copy): used only to identify PZT-2.
- [TM21] Tocci Monaco et al. 2021, Nanomaterials 11:87, Table 1. Read via PMC7824299.
- [G07] Ganesan, Kumaravel & Sethuraman 2007, J. Mech. Mater. Struct. 2(4), Table 1. Its α and K come from Ootao & Tanigawa 2005.
