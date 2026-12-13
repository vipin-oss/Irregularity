# WP2: material-property verification and thermal-model admissibility

Reuses the WP1 solver (`../wp1/solver_v2.py`). `../materials.py` is **not changed**. Every alternative
value is a copy made with `variant()` in `common2.py`.

| Script | Output | What it checks |
|---|---|---|
| `check_materials.py` | `out/check_materials.txt` | A1 provenance of every constant; A2 PZT-4 stiffness from the published compliances; A3 6mm symmetry; A4 positive definiteness; A5 pyroelectric coefficient in strain form |
| `check_heat_laws.py` | `out/check_heat_laws.txt` | B1 passivity (Re K_eff ≥ 0); B2 bulk-wave stability (all roots Im ω ≤ 0); B3 closed-form Fourier thermoelastic benchmark; B4 law limits on the layered guide; B5 MGT K* sweep with branch check (MAC) |
| `sensitivity.py` | `out/sensitivity.txt` | C0 the γ = 0 (Liu) SH branch is independent of the in-plane stiffness; effect of each unverified input on the two 45° roots at k~ = 1 (h = 1 µm and 10 nm), followed by continuation in the material parameter with a MAC check |

Run each script from this folder with `python3 <script>.py`. Each run takes a few minutes.
The report is in `docs/11_WP2_report.md`.

Sources used. The publisher PDFs are not in the repository.
- [L08] Liu, Fang & Liu 2008, J. Sound Vib., Table 1. The author's own copy was used.
- [N91] Fabunmi, NASA CR-4350 (1991), Appendix Tables III and VI. These are manufacturer data for PZT-4. Read via NTRS.
- [TM21] Tocci Monaco et al. 2021, Nanomaterials 11:87, Table 1. Read via PMC7824299.
- [G07] Ganesan, Kumaravel & Sethuraman 2007, J. Mech. Mater. Struct. 2(4), Table 1. Its α and K come from Ootao & Tanigawa 2005.
