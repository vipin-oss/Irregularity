# Language and calculation-exposition pass: private before/after log (not part of the manuscript)

Baseline: commit d638b7c (Gupta_multimode_conversion_manuscript_3.pdf). Work branch: q1-language-pass.

| # | Where | Change | Evidence |
|---|-------|--------|----------|
| 1 | sec1, para 1 | "natural candidates for tunable waveguides and sensors" replaced by a statement of the coupled fields | wording only |
| 2 | sec1, converter paragraph | generic "of practical interest" and unsupported "without electrodes or added masses" removed | wording only |
| 3 | sec3 "Modes of the uniform structure" (B1) | derivation lead-in: strong form with exp(ikx1), integration by parts in x2, boundary terms vanish (J2=0, interface continuity, clamped end), Q21=Q12^T gives -lambda K12^T and -K22; flux F=int N^T J1 | checked against wp3/fe2d.py `safe_matrices`, `Modes` (B=K12-K12^T, K0=K22-Om^2 M, F=(ik K11+K12)W) and the `assert Q==Q.transpose(1,0,3,2)` in `qmat` |
| 4 | sec3 DtN ports | sign convention of outward flux stated (left -F, right +F) | wp3/fe2d.py `scatter_schur`: Zt[:nb,:nb]+=DL, Zt[nb:,nb:]-=DR; rhs=-(Ff-DL Wf) |
| 5 | sec3 "Scattering coefficients" (B2) | new Eq. (tmn): a_R=Wf^-1 w_R, a_L=Wb^-1(w_L-W_m), flux normalisation sqrt(P_n/P_m), phase factor exp(-i(k_m+k_n)L), first index = incident; phase convention of profiles | wp4/core.py `solve` (t, r lines) and `Problem.__init__` (phase of largest interface component) |
| 6 | sec3 independent FEM | "A second program was written ... in the same way as the first program" replaced by a description of what the program does and a reference to the Schur elimination subsection | wording only |
| 7 | sec4 | "the long dips ... are harder" replaced by the numerical issue (non-monotone differences, accumulated phase error, memory limit of global factorisation) | existing table_indep / table_longfem |
| 8 | sec4 (B5) | one worked radiation balance for the long-dip run: 0.00025 + 0.01940 + 2.9e-7 = 0.01965 = 1 - 0.98035 - 5.5e-8 | data/radiation_chain.json key x34_r0.9206_s58.6 (unrounded 0.000250537 + 0.0193968 + 2.9e-7 = 0.0196476; deficit 0.0196476) |
| 9 | sec5 (B3) | worked example at set A, Omega/Omega0=0.9206, s/lambda0=58.6: |t|^2 from stored complex amplitudes; power excesses 0.0281 (two-mode), 0.0201 (M2-M4); amplitude errors 0.0224, 0.0148 | data/mech_detuned.json x34_r0.9206/58.6: 0.028050, 0.020107; dt 0.022409, 0.014767 (verified from unrounded values) |
| 10 | sec5 | "further modes do not help" replaced by the all-mode numbers: excess 0.020, amplitude error 0.018 | mech_detuned.json "all": dT 0.019988, dt 0.017517 |
| 11 | sec5 (B4) | step-by-step edge estimate for M1->M2 at Omega0: slopes +-4H0/s, phases 0 and Delta phi, modulus 8H0|C|/(s dk)|cos|, E=28.82 from stored edge term, envelope 0.231 at s/lambda0=60; detuned pair E=28.73 gives 0.240 against 0.971 | data/edge_decomp_x12_r1.0.csv, edge_decomp_x34_r0.9206.csv (K=|E| s/(2|cos|) constant, 14.411 and 14.366); edge_analysis.json (exact 0.2409 at s=58, 0.1843 at s=70) |
| 12 | sec5, sec6 App. B | signed offsets: "displaced from" replaced by "lie below the even multiples 2 pi N", delta defined as 2 pi N - Delta phi | edge_analysis.json dphi_over_pi list |
| 13 | all | "Appendix Appendix B" duplicates removed (\ref already prints "Appendix"); literal "Appendix C" replaced by \ref{app:round} | pdftotext check |

Not changed: figures, tables, constants, numerical results, both declarations.
