# Numbering, draft 7 to draft 8

No result, equation, table or section was renumbered. Added, all unnumbered or new floats:
- Boxes ("jbox", unnumbered): the block of a route (Section 4), the block J_1, J_2, J_3 in the Route 1, 2 and 3 sections, the master J, and a box showing how the master J is assembled in each case (complementary with and without a shared nuisance, validation, the three pairs, Route 1 alone), all in Section 8.
- Figures 1 to 4 (new, from checks/figures_paper1.py): Figure 1 identified sets (Section 3), Figure 2 angle law (Section 5.2), Figure 3 memory horizon (Section 5.2), Figure 4 two routes with a shared nuisance (Section 8). The tables keep their numbers.
- Title is "Reference State Recovery".

Length: main text 26 pp (22 in draft 7), supplement 7 pp.
- Abstract rewritten for grammar and clarity, opening with the question (Nelson approved); 251 words (was 253), same claims.
- Abstract and Section 1 now state the method: four regimes for using the routes together (complementary routes, concurrent validation, two routes, Route 1 alone), with a three-step paragraph "How the routes work together" in Section 1 (Nelson asked); abstract 294 words; nothing renumbered.
- Supplement merged into main.tex after the References as "Supplementary material" (S1 proofs, S2 checks), one document; each "See the supplement" proof now points to Supplementary Section S1 with a page reference; xr-hyper dropped; separate supplement files retired (kept as draft8a_*). "How the routes work together" list uses "use cases" and "Use case: applied where ..." (Nelson asked). Nothing renumbered; declarations untouched.
- Section 1 "How the routes work together": one illustrative scenario per use case (bridge strain gauge with drifted offset; dammed lake with sediment core and comparable lakes; pump fleet / commissioning log / forest inventory for the pairs; battery cell with a known fade law). Non-human settings, no numbers (Nelson asked). Still 33 pp: main 1-27, supplementary 28-33.
- Readiness fixes 2-5 (Nelson: "fix all except 1"): credit at the statement for Prop 3.2(d) (Hinrichsen-Pritchard), Prop 4.3 (omitted-variable bias), Thm 5.10/Cor 5.11 (Famili-Palsson 2003, new ref), Prop 5.17 (Nicolaysen isochron), Prop 5.20 (Peters et al 2016, new ref), Thm 6.2 (Hoerl-Kennard 1970, new ref), Prop 6.5 (split conformal, Vovk; Lei); Cochran Q as Wald test of equality; Wedin proof uses retained triplets L1,R1; Code availability line added with placeholder; date Draft 8; caption fixes (simulated, (a)-(b) illustrate, strips either side, known gain and intercept, about 14 degrees). AI-use, competing interests, funding unchanged. Nothing renumbered. 40 references.
- Figure script now applies the plot style itself (STYLE dict, 400 dpi, tight bbox): running python figures_paper1.py figs reproduces the four shipped PNGs pixel for pixel, twice in a row; the hard-coded 0.588 line is now computed; figures_paper1_output.txt is the raw stdout. Seed unchanged; all caption numbers still match.

## Audit fixes (independent audit AUDIT_independent_draft8b.md, 17 Dec 2026)

No result was added, removed or renumbered: every label resolves to the same number as before (checked against the compiled .aux files, 64 labels). Changes are to wording, hypotheses and one formula:

- Thm 5.7(c): sign of the clock information corrected, statement and proof.
- Sec 2: new unnumbered paragraph "What identified means" (five senses; priors never count).
- Sec 5.3: invariant law renamed psi_t -> chi_t, loading rho -> varpi; Def 5.6 adds "invariant at time t"; Thm 5.8 and its proof use it.
- Thm 4.1, 5.14, 5.15(a), 5.16, 8.3(c), 8.4(a)(c), 9.1(iii)(vii): hypotheses or wording corrected (see the audit-fixes diff PDF).
- Table 1 gains a row (chi_t, varpi) and a wider "reused locally" row; S2 gains a row "Audit fixes" (checks/checks_audit8b.py, seed 20261222).
- References now begin on p. 27 and the Supplementary material on p. 30; 35 pp in all (was 33).
