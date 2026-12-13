# Instructions for AI assistants and collaborators

## Who and what
- Owner: Dr. Vipin Gupta, Assistant Professor of Mathematics, Gurugram University. Usually writes in Hinglish; reply in simple Hinglish unless asked otherwise.
- Field: SH/Love wave propagation in layered smart materials (porous, piezo/flexo-magnetic, nonlocal), irregular interfaces, perturbation method.
- Target: SCI Q1 journal (e.g. Applied Mathematical Modelling, Eur. J. Mech. A/Solids, Int. J. Eng. Sci., Mech. Adv. Mater. Struct.).

## Reading order
1. `README.md` — status table.
2. `docs/01_base_paper.md` — the AMM 2026 model this work extends. All notation follows it.
3. `docs/05_formulation_outline.md` — the chosen new problem. This is the working document.
4. `docs/02_literature.md`, `docs/03_gap_map.md` — novelty claims rest on these.
5. `docs/06_next_steps.md` — what to do next.

## Rules
- Keep the AMM 2026 notation (u_z^(1), u_z^(2), φ, a₁, a₂, f₄₁ (flexomagnetic), e₁₅ (piezomagnetic), c₄₄, the permeability coefficient of eq. (28), ρ₇, H, H₀, s, d_s, ε = H₀/s).
- Every new term must have a switch (a parameter that can be set to 0 or ∞) so the model reduces to AMM 2026 eq. (54). Do not add physics that breaks this chain.
- Do not claim novelty for things AMM 2026 already has: the strain-gradient (higher-order stress) term in the flexomagnetic substrate and the phase vs group velocity plot (its Fig. 2).
- Only cite DOIs that were checked at the publisher or an official listing. Unchecked ones are marked as such in `docs/02_literature.md`.
- Do not commit copyrighted PDFs. Reference by DOI.
- Update the status table in `README.md` and `docs/06_next_steps.md` whenever a step finishes.
- Record decisions with a date in `docs/06_next_steps.md` under "Decision log".
