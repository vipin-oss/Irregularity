# Applied Mathematical Modelling: items only the author can supply (private, not part of the manuscript)

Format set up here (checked against the journal's guide for authors as retrieved from the publisher listing; the full guide page itself could not be opened from the sandbox, so confirm on the submission site):
- elsarticle class, review option, numbered references in square brackets (elsarticle-num).
- Abstract 192 words (limit 250). Six keywords.
- Highlights: `submission/Highlights.txt`, five bullets, each at most 85 characters including spaces (upload as a separate editable file).
- Declarations in the manuscript: competing interests, generative AI (before the references), data availability.

Needed from the author:
1. **Corresponding author e-mail and ORCID.** None is stored anywhere in the repository, so the title page has name and affiliation only. Add `\ead{...}` and `\cortext[cor]{Corresponding author}` in `main.tex`.
2. **CRediT author statement.** The journal asks for it. The roles are the author's to state. For a sole author the usual form is "Vipin Gupta: Conceptualization, Methodology, ..." with the roles that apply.
3. **Funding statement.** None is recorded. If there is no funding, the usual wording is "This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors."
4. **Generative AI declaration.** The text in the manuscript names Claude (Anthropic) for the computations, verification scripts, drafting and editing. Confirm that this is how you want it stated, or change the wording. The journal requires a truthful statement.
5. **Reference ordering.** The class uses numbering in order of first citation. If the submission system asks for an alphabetical list, change the style file.
6. **Reference 26** (Marical et al., Ultrasonics 47, 2007) has no page or article number in `refs.bib`. Add it from the publisher record.
7. Cover letter, suggested reviewers and any journal-specific submission questions (not prepared here).

Optional: a graphical abstract is not required by the journal.
