# Independent technical review and Q1 roadmap — 13 December 2026

Status: read-only assessment of repository and literature, not an independent solver execution. Preserve existing results as baseline. All proposed changes require numerical evidence; no invented constants or citations. Target JSV or Applied Mathematical Modelling.

## 1. Mode tracking
At gamma=45°, flat dT=0 scan selects normalized speeds 1.050188, 1.010116, 0.979386, 0.962745, 0.988157 at k~=0.2,0.3,0.5,0.75,1.0. Interface SH fractions 0.995,0.844,0.815,0.967,0.140. Mode map at 1.0 has roots 0.942693 (SH 0.725), 0.988150 (0.140), 1.098346 (0.674). First is plausible continuation, not proven. Track multiple roots with adaptive step initially 0.005, reconstructed mass-weighted mode overlap (MAC), and left/right biorthogonal modes where needed. Distinguish adiabatic eigenbranch from SH-character tracking. Use depth-integrated kinetic SH fraction, not interface value alone. Reference Gravenkamp et al., Ultrasonics 135,107112, DOI 10.1016/j.ultras.2023.107112 (verify metadata).

## 2. Dip scattering
WKB valid only for s/lambda >>1, max slope 4|H0|/s <<1, and small intermodal derivative coupling relative to modal wavenumber separation. Near avoided crossings geometry alone insufficient. Truncated parabola has endpoint slope jumps. Develop flux-normalized forward/backward coupled-mode or SAFE mode-matching formulation; include radiation where applicable. Independent frequency-domain FEM validation with absorbing boundaries and convergence. Proposed s/lambda=5,20,100; H0/h=0.1,0.3; isolated and hybrid branches. Compare phase, reflection, same-mode and converted transmission, flux balance including radiation and thermal loss. Reference Pagneux & Maurel DOI 10.1121/1.1786293. Do not claim scattering from WKB alone.

## 3. AMM 2026 relationship
Gupta et al. DOI 10.1016/j.apm.2025.116393. At fixed real omega, mean k=k0+(2H0/3)k_h+(4H0^2/15)k_hh+O(H0^3). Thus equivalent uniform thickness h+2H0/3 at first order for isolated smooth branch. Earlier Eq54 E0(k)[1-4H0Y/(3pi(D1+D2))]=0 does not shift an E0 root if bracket regular and nonzero; examine poles/cancellations and source-driven vs intrinsic dispersion before claiming equivalence. Compare identical supported materials, H0/h=.01,.025,.05,.1, source-depth dependence, flat and average thickness, WKB, perturbation and FEM phase. Original derivation not independently inspected.

## 4. Materials
Keep Liu benchmark dataset separate from internally consistent physical dataset. PZT-4 c44 25.6 GPa in Liu vs 22.2 in TP-226. Pyroelectric measurement lead Lang & Steckel DOI 10.1063/1.1719787; obtain actual paper, sign and constraint before use. p^sigma=p^strain+e:alpha under consistent electrical conditions. Exploratory |p3|=0,100,200,400 microC/m²/K, not measured values. Generic PZT C=420 J/kg/K; NASA Berlincourt report https://ntrs.nasa.gov/api/citations/19910020766/downloads/19910020766.pdf gives K about 1.8 W/m/K; reconcile current 1.25. CoFe2O4 m3=-36.2e-5 T/K reported in DOI 10.3390/nano11010087 but primary measurement not verified; sensitivity only. C=640 assumed; exploratory 500–750, Dulong-Petit limit ~744 not a measurement. Negative static diagonal permeability incompatible with current passive model; do not flip sign arbitrarily. mu33=mu11=157e-6 is assumption. Specify magnetic bias/linearization state. LS/DPL/MGT times not measured for these ceramics; use dimensionless omega*tau and K*/(omega*K). K* units W/(m K s); code kstar_ratio=K*/K in s^-1. Check MGT K-tau*K*>0 (tensor equivalent), DPL admissibility and passivity. References: Lord-Shulman 10.1016/0022-5096(67)90024-5; MGT 10.1177/1081286519862007; dielectrics 10.1007/s10483-021-2703-9; convergence 10.1007/s00707-023-03537-y. Verify all DOI metadata and primary evidence.

## 5. Naming
Quasi-Love for branches originating from Love modes; hybrid guided modes for general spectrum. Integrated SH fraction = integral rho|u3|² / integral rho sum|ui|² over layer and substrate for trapped modes. Plot full dispersion colored by fraction and profiles before/at/after crossings.

## 6. Thermal effect
Reported inclination ~6%, dip ~2.1%, prestress ~0.09%, dynamic speed ~7 ppm; preliminary and branch-dependent. compare_laws at gamma45,k~=1 potentially wrong branch. Fourier vs MGT normalized attenuation at 1 mm 1.043e-9 vs 2.654e-7 (~254x); at 1 um 5.294e-8 vs 1.472e-7; at 100 nm 2.947e-7 vs 3.385e-7; at 10 nm 1.757e-6 vs 1.126e-6. Do not claim all laws differ only below 100 nm: MGT K*/(omega K) increases at low frequency. Repeat on tracked branches, verify limits and error floor. Main physical thickness 1 um–1 mm, 100 nm exploratory; avoid 1 nm bulk continuum claims. Size-effect reference 10.1016/j.mechrescom.2025.104390. Do not add unverified nonlocal parameters merely for novelty.

## 7. Thermal BC
Insulated surface and perfect thermal contact reasonable. Compare isothermal using existing option; Robin optional, Bi=h_c*h/K; use actual generalized flux. Thermal resistance jump R_th*q_n may matter at nanoscale. Reference 10.1007/s00707-024-04035-5.

## 8. Prestress
Tangential strains follow free substrate; eliminate normal/shear tractions. At gamma0,dT100 K hand calculation gives sigma11~90.6 MPa. Only sigma11 contributes in simplified geometric stiffness for x3-invariant flat model. Not complete small-on-large acoustoelasticity. Check static E=H=0 assumption vs open electrical conditions, temperature dependence of alpha. Curved interface uniform layer stress gives traction proportional to -sigma11 H', incompatible with strictly stress-free substrate; assess static thermoelastic FEM equilibrium or bound neglected effect. Reproduce Nie et al. planar prestress benchmark DOI 10.3970/cmc.2015.048.133; cylindrical alternative 10.1016/j.ultras.2015.06.012. Neither alone validates thermal mismatch.

## 9. Liu benchmark
Recalculate stiffened CoFe2O4 modulus 45.3+550²/(157e-6)/1e9=47.22675 GPa, not printed 48.33. Figure 2 2.589 vs 2.663 requires original figure/normalization check; do not assert error prematurely. State B2=0 explicitly rather than relying on open/closed terminology; actual vacuum exterior may require solving exterior fields, likewise D2=0. Report discrepancies politely. Liu DOI 10.1016/j.jsv.2008.01.055.

## 10. Signs and numerical reliability
exp(i(kx-omega t)): Im k>0 spatial decay at real omega; Im c<0 temporal decay at real positive k. At fixed real omega Im k=-omega Im c/|c|². Weak damping conversion k_I≈-omega_I/v_g, not generally phase velocity. For substrate exp(i k p x2), enforce Im(kp)>0, not merely Im p>0; check count, distinguish radiation from trapped modes. Start dip continuation with converged real-frequency flat root. Total attenuation exp(-integral Im k dx); excess relative to flat exp(-integral(Im k-Im k0)dx). Muller must return convergence status, not silently accept last iterate. Record scaled boundary residual, singular value, iteration count, overlap and decay. Prefer generalized QZ over explicit A2 inverse where ill-conditioned; check determinant normalization near repeated partial waves and exponential scaling analyticity.

## 11. Novelty and literature
No exact combination identified in preliminary search, not exhaustive. Strongest mechanism is symmetry-breaking hybridization enabling thermal coupling and potentially polarization conversion through dip. Verify DOI metadata and relevance before citing. Related leads: 10.1016/j.ijengsci.2014.11.008; 10.1016/j.ultras.2016.03.006; 10.1080/14786435.2017.1378825; 10.1007/s10483-018-2295-6; 10.1080/15376494.2022.2067923; 10.1121/10.0022572; 10.1177/10775463251411747; 10.1016/j.wavemoti.2025.103688; 10.1007/s10338-026-00723-y. Avoid worldwide-first claim.

## 12. Journal fit
JSV preferred with scattering and FEM; AMM for mathematical/asymptotic development; EJM A/Solids for mechanics; IJMS ambitious with strong physical mechanism; Applied Mathematics and Mechanics and IJSS alternatives. Wave Motion may not be JCR Q1; verify current category and university ranking requirements before submission.

## Execution gates for Claude
WP1: baseline snapshot, reproduce existing outputs, fix root solver and tracking, rerun all affected scans. Report before/after data and convergence. Stop for independent review.
WP2: material provenance and sensitivity; independent bulk thermoelastic benchmark; Fourier/LS/DPL/MGT limits (DPL equal lags -> Fourier, MGT K*=0 -> LS); passivity and precision checks; Nie prestress reproduction. Stop for review.
WP3: derive and test WKB asymptotics, AMM comparison if common model possible, static curved prestress check. Stop for review.
WP4: coupled-mode scattering and independent FEM/SAFE validation, convergence and flux balance. Stop for review.
WP5: final figures, verified novelty and journal selection, manuscript only after approval.

For every WP preserve old files/results, use separate branch and small commits, include reproducible scripts, raw outputs, plots, test commands and actual results, limitations and unresolved questions. No invented values, references, or successful tests. No force push or merge to main without author approval. Do not tune parameters to obtain desired trends. No manuscript drafting until numerical gates pass.

Proposed final figures: geometry; Liu/Nie validation; full spectrum SH fraction; avoided crossing profiles; prestress; thermal attenuation; local k; WKB vs scattering phase; reflection/transmission/conversion; sensitivity/validity map.
Proposed title if scattering demonstrated: Hybridization and mode conversion of thermoelastic quasi-Love waves in piezoelectric–piezomagnetic waveguides with a parabolic interface.
