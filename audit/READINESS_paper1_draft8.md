# Is Paper 1 ready for publication? Draft 8 readiness check

Checked 17 December 2026 against `rsr_split/paper1_pure/main.tex` (draft 8, 33 pages; byte-identical to the copy in `RSR_paper1_draft8.zip`). Read-only: nothing in the paper was changed.

## Verdict: not ready yet, but close

The bibliography is clean. All 37 references exist, their authors, years, venues and pages are right, none is retracted, and each one supports what it is cited for. That part needs no work.

What stops submission is everything around the references. The AI-use statement still under-describes what Claude did. Seven results that are known or partly known still carry no credit at the point where they are stated. The paper points readers to code they cannot reach. The front matter is unfinished. None of the fixes in the originality audit written earlier today (`AUDIT_originality_draft8.md`) has been applied yet. I'd put the work at one focused revision, not a rewrite.

## Blockers, most serious first

**1. The AI-use statement (needs your decision).** The current line says Claude was used "to check derivations, to write the numerical checks and to locate references". The project record shows Claude also drafted and revised the text, built proofs and wrote the figure code. Most publishers (COPE, Springer Nature, Elsevier, IEEE, Taylor & Francis) treat under-disclosure as a misconduct question. A desk editor would see it as one too. I have left the text unchanged, per your standing rule. Proposed wording, for you to accept, edit or reject:

> A large language model (Claude, Anthropic) was used throughout this work: to draft and revise the manuscript text, to develop and check proofs, to write the code for the numerical checks and the figures, and to locate and check references. The author defined the research question and the central thesis, directed and reviewed every step, and takes full responsibility for the content. No AI system is listed as an author.

If you worked some derivations out by hand first, the statement can say which. Only add that if there is a record of it.

**2. Known results stated without credit at the statement.** The "What is borrowed and what is added" paragraph credits the tools as a group, but a referee who lands on these sees them presented as new:

| Result | What it is | Credit to add at the statement | Checked |
|---|---|---|---|
| Prop 4.3 Misspecified nuisance | Omitted-variable bias | "standard" plus a textbook | n/a |
| Thm 6.2 Shrinkage | Generalised ridge / Tikhonov estimate | Hoerl and Kennard (1970), *Technometrics* 12(1), 55–67 | Crossref, doi 10.1080/00401706.1970.10488634 |
| Prop 6.5 Cohort-centred channel | Split conformal prediction | Vovk et al. (2005) and Lei et al. (2018), now only in the supplement proof | already in the bibliography |
| Prop 5.17 Common initial composition | The classical isochron equation | Label it as Nicolaysen's (1961) result, cited in the paragraph before | already in the bibliography |
| Thm 5.10 and Cor 5.11 Linear invariants, conservation laws | Conservation laws as left null vectors (moiety conservation) | e.g. Famili and Palsson (2003), *Biophysical Journal* 85(1), 16–26 | Crossref, doi 10.1016/s0006-3495(03)74450-6; found via Consensus |
| Prop 3.2(d) | Uses the complex stability radius | Hinrichsen and Pritchard (1986), now only in the supplement | already in the bibliography |
| Prop 5.20 Invariance across contexts | Same move as invariant causal prediction | Peters, Bühlmann and Meinshausen (2016), *JRSS B* 78(5), 947–1012 | Crossref, doi 10.1111/rssb.12167 |

**3. No code availability statement.** The Fig. 1 caption says "Code: checks/figures_paper1.py" and Section S2 reports numerical checks, but the paper gives the reader no way to get the code. It needs a public repository or a Zenodo DOI, plus a one-line Code availability statement under Declarations. That is a new declaration, so it needs your wording; a neutral form is "The code for the numerical checks and figures is available at [DOI]." The audit also found that the shipped PNGs are not reproduced byte-for-byte by the shipped script, because the style sheet and tight bounding box are applied outside it. Fix the script before depositing it.

**4. Front matter.** `\date` still reads "Draft 7". There is no affiliation, contact email or ORCID, and no keywords or MSC codes. Most journals require all of these at submission.

**5. Figure captions.** None of the caption fixes from the earlier audit is applied. Fig. 2 says the strips are "one standard deviation wide" when they are one standard deviation either side. Fig. 4 says "information that one draw carries" where it should say "with gain and intercept known". Figs 1 and 2 should say the systems are simulated. Fig. 1(a) and (b) illustrate the statements; they are not computed. All are one-line fixes.

**6. No independent mathematical reader.** I'd treat this as strongly advised, not a formal blocker. Every proof and check so far has been written or audited in Claude sessions. The checks pass (`checks_paper1.py` exits 0, re-run in the originality audit today) and I found no error. But the results that are genuinely new (Thm 3.1(b) half-line gauge, Thm 5.1 drift, Thms 5.7 and 5.8 invariants, the Section 8 pooling theorems) have not been read by a human mathematician. One colleague reading Sections 3, 5 and 8 before submission would remove the largest risk a referee report can carry.

## Smaller citation points (not blockers)

- **Hausman (1978).** The text says Cochran's Q "for K=2 is Hausman's (1978) test". Hausman's contrast assumes one estimator is efficient under the null, so its variance is V1 − V0. For two independent route estimates the statistic is a Wald test of equality with variance V1 + V2. Safer: "which for K=2 is a Wald test of equality, the same idea as Hausman's (1978) contrast". The Hansen (1982) J-test link is correct.
- **Wedin (1972).** The supplement proof of Prop 7.3 names E^T L̂ and E R̂ where Wedin's theorem uses the retained singular vectors. The final bound is unaffected. This was flagged in the earlier audit and is still there.
- **Fieller (1954).** The journal is now titled *JRSS Series B: Statistical Methodology*. "Series B" is the period form and is fine.
- **Nicolaysen (1961)** is issue 2 of volume 91, and **Wedin (1972)** was in *BIT* (renamed *BIT Numerical Mathematics* later). Add the issue numbers if the venue wants them.
- **DOIs.** None of the 37 references carries a DOI. Most journals now want them; the DOIs are listed below.

## Open items the paper states about itself

The paper lists these as open, honestly and in one place each: no general nonlinear gauge theorem (Scope); the three-route sorting is a convention, not a theorem (Remark 9.2); the conformal channel is only approximate when the members' alterations are estimated (after Prop 6.5); the scalar Claim B form needs the nuisance known; no real data (abstract). For a theory paper these are acceptable stated limits, not blockers. The undecided question from the project note, whether to add a real-data illustration that is not about the body, stays your call. A theory journal will not require one.

## Target venue

No venue has been chosen, so formatting cannot be finished. The draft is a plain 11pt `article` with author-year references and the supplement after the references. That matches no journal template. Once you pick a journal: move to its class file, check its page limit (main text is 27 pages), and decide whether the supplement stays in the same PDF or goes in a separate file. Most statistics and control journals want it separate. The draft-7 split exists and could be restored.

## Reference check, one line each

Method: **C** = Crossref record matched (through the Phở reference checker for the first ten, and through Firecrawl's Crossref provider for the others); **F** = Firecrawl web search of the publisher or catalogue page; **Cs** = Consensus record matched. Crossref shows no retraction, correction or expression of concern for any reference with a DOI. "Supports the claim" is my reading of what each work is known for. I did not read the full texts.

| # | Reference | Exists, details right | How verified | Supports the claim |
|---|---|---|---|---|
| 1 | Almon 1965, Econometrica 33(1) | Yes; 10.2307/1911894 | C | Yes (distributed lag) |
| 2 | Ando 1979, LAA 26 | Yes; 10.1016/0024-3795(79)90179-4 | C | Yes (Schur-complement concavity, with Zhang) |
| 3 | Bellman & Åström 1970, Math Biosci 7(3–4) | Yes; 10.1016/0025-5564(70)90132-x | C | Yes |
| 4 | Calafiore & El Ghaoui 2004, Automatica 40(5) | Yes; 10.1016/j.automatica.2004.01.001 | C | Yes |
| 5 | Casella & Berger 2002, Duxbury, 2nd ed. | Yes | F (Crossref could not be reached for it) | Yes (law of total variance) |
| 6 | Cochran 1954, Biometrics 10(1) | Yes; 10.2307/3001666 | C | Yes |
| 7 | Efron & Morris 1973, JASA 68(341) | Yes; 10.1080/01621459.1973.10481350 | C | Yes |
| 8 | El Ghaoui & Lebret 1997, SIMAX 18(4) | Yes; 10.1137/s0895479896298130 | C | Yes |
| 9 | Faure & Mensing 2005, Wiley, 3rd ed. | Yes (Wiley lists Oct 2004, © 2005) | F | Yes (isochron) |
| 10 | Fieller 1954, JRSS B 16(2) | Yes; 10.1111/j.2517-6161.1954.tb00159.x | C | Yes |
| 11 | Frisch & Waugh 1933, Econometrica 1(4) | Yes; 10.2307/1907330 | C (not in Consensus's index) | Yes |
| 12 | Gill & Levit 1995, Bernoulli 1(1–2) | Yes; 10.2307/3318681 | C, Cs | Yes (van Trees) |
| 13 | Gorman & Hero 1990, IEEE TIT 36(6) | Yes; 10.1109/18.59929 | C | Yes (constrained CRB) |
| 14 | Hansen 1982, Econometrica 50(4) | Yes; 10.2307/1912775 | C | Yes |
| 15 | Harris 2015, Freeman, 9th ed. | Yes | F | Yes (internal standard) |
| 16 | Hausman 1978, Econometrica 46(6) | Yes; 10.2307/1913827 | C | Partly; see wording point above |
| 17 | Hinrichsen & Pritchard 1986, SCL 7(1) | Yes; 10.1016/0167-6911(86)90094-0 | C | Yes |
| 18 | Lei et al. 2018, JASA 113(523) | Yes; 10.1080/01621459.2017.1307116 | C | Yes |
| 19 | Lovell 1963, JASA 58(304) | Yes; 10.1080/01621459.1963.10480682 | C | Yes |
| 20 | Manski 2003, Springer | Yes; 10.1007/b97478 | F | Yes |
| 21 | Milanese & Vicino 1991, Automatica 27(6) | Yes; 10.1016/0005-1098(91)90134-n | C | Yes |
| 22 | Nicolaysen 1961, Ann NY Acad Sci 91 | Yes (issue 2); 10.1111/j.1749-6632.1961.tb35452.x | C | Yes |
| 23 | Oettli & Prager 1964, Numer Math 6 | Yes; 10.1007/bf01386090 | C | Yes |
| 24 | Raue et al. 2009, Bioinformatics 25(15) | Yes; 10.1093/bioinformatics/btp358 | C | Yes |
| 25 | Rigal & Gaches 1967, J ACM 14(3) | Yes; 10.1145/321406.321416 | C | Yes |
| 26 | Robbins 1956, 3rd Berkeley Symp. Vol 1 | Yes (Project Euclid) | F | Yes |
| 27 | Rothenberg 1971, Econometrica 39(3) | Yes; 10.2307/1913267 | C | Yes |
| 28 | Schweppe 1968, IEEE TAC 13(1) | Yes; 10.1109/tac.1968.1098790 | C | Yes |
| 29 | Stoica & Marzetta 2001, IEEE TSP 49(1) | Yes; 10.1109/78.890346 | C | Yes (from the abstract; full text not read) |
| 30 | Stoica & Ng 1998, IEEE SPL 5(7) | Yes; 10.1109/97.700921 | C | Yes |
| 31 | Tamer 2010, Annu Rev Econ 2 | Yes; 10.1146/annurev.economics.050708.143401 | C | Yes |
| 32 | Triggs et al. 2000, LNCS 1883 | Yes; 10.1007/3-540-44480-7_21 | C | Yes (gauge freedom) |
| 33 | Van Trees 1968, Wiley, Part I | Yes | F | Yes |
| 34 | Vovk, Gammerman & Shafer 2005, Springer | Yes; 10.1007/b106715 | F | Yes |
| 35 | Walter & Pronzato 1997, Springer | Yes | F | Yes |
| 36 | Wedin 1972, BIT 12 | Yes (issue 1); 10.1007/bf01932678 | C | Yes; see wording point above |
| 37 | Zhang (ed.) 2005, Springer | Yes; 10.1007/b105056 | F | Yes |

Every bibliography entry is cited in the text, and every citation in the text has an entry.

**What I could not do.** Consensus rate-limited most lookups, so it confirmed only Gill & Levit directly. It also surfaced the moiety-conservation literature for blocker 2. Every other article was confirmed through Crossref, which is the stronger check for bibliographic details. I did not read full texts, so "supports the claim" rests on each work's abstract and its standard use.
