# Originality and figure audit: Paper 1, draft 8

Audited 17 December 2026. Read-only: nothing in `main.tex`, `supplement.tex` or the scripts was changed.

**Material audited.** `RSR_paper1_draft8.zip` (paper/main.tex, paper/supplement.tex, paper/figs/*.png, checks/figures_paper1.py, checks/figures_paper1_output.txt, checks/checks_paper1.py). The copies in `rsr_split/paper1_pure/` of `main.tex`, `figures_paper1.py` and `checks_paper1.py` are byte-identical to the zip.

**What was done.** I read `figures_paper1.py` line by line, re-ran it (seed 20261221), re-ran `checks_paper1.py` in full, re-derived the angle-law bound independently on 2,000 random designs, searched for counterexamples to the half-line gauge theorem, checked every caption number against the printed output, read the whole main text for provenance and attribution, checked 10 of the 37 references against Crossref/PubMed/OpenAlex, and ran targeted literature searches.

## Bottom line

The figures are original. Every plotted quantity is computed in the script from the paper's own equations, from seeded random draws or from fixed parameters written in the script. Nothing is imported, downloaded or read from a data file, and no figure is adapted from anyone else's work. Every number quoted in the four captions matches what the code prints. There is no real data anywhere in Paper 1.

The two things that need fixing before submission are not about the figures. The **AI-use statement understates Claude's role**, and **five known results are stated in the main text without being marked as known or credited at the point of use**. Neither is plagiarism of a published text that I could find, but both would be the first things an editor or referee would challenge.

"Original to me alone" is not an accurate description of the paper as a whole, and the paper should not claim it. The mathematical tools are standard and credited. The manuscript, proofs and code were produced with Claude. The original contribution is the problem, its formulation, and the way the results are assembled and proved for it. That is a legitimate contribution, provided the disclosure says so.

---

## HIGH

### H1. The AI-use statement does not describe what Claude did

Current text (`main.tex` line 650):

> A large language model (Claude, Anthropic) was used to check derivations, to write the numerical checks and to locate references. The author specified the research question, directed the work and takes responsibility for the content. No AI system is listed as an author.

**Confirmed problem.** The project record shows that drafts 1 to 8 of the manuscript text, the proofs in the supplement, `checks_paper1.py` and `figures_paper1.py` (and so all four figures) were written in Claude sessions. The statement mentions only checking derivations, writing the checks and locating references. It omits drafting and revising the text, constructing proofs, and writing the figure code. Project memory notes that a drafting clause was left out earlier and was already flagged as a disclosure risk; it is still missing.

Most publishers (COPE guidance, Springer Nature, Elsevier, Taylor & Francis, IEEE) require disclosure of AI use in writing the manuscript, and treat under-disclosure as a misconduct issue rather than a style choice. A statement that lists lesser uses while omitting drafting is worse than a short complete one.

**Suggested wording** (adjust to what is true):

> A large language model (Claude, Anthropic) was used throughout this work: to draft and revise the manuscript text, to develop and check proofs, to write the code for the numerical checks and the figures, and to locate references. The author defined the research question and the central thesis, directed and reviewed every step, verified the results and takes full responsibility for the content. No AI system is listed as an author.

**Could not verify:** which individual derivations Nelson worked out by hand before Claude wrote them up. If some were his own, the statement can say so specifically. Do not claim that without a record.

---

## MEDIUM

### M1. Known results stated as propositions without a credit at the statement

The "What is borrowed and what is added" paragraph (line 53) credits the standard tools collectively, which is good. But a reader who lands on an individual result sees it presented as the paper's own. These five need "(known; see …)" in the statement title or the sentence after it:

| Result | What it is | Fix |
|---|---|---|
| Prop. 4.3 Misspecified nuisance | Omitted-variable bias formula, textbook regression | Mark as standard; cite e.g. Theil (1957) or any econometrics text |
| Thm 6.2 Shrinkage | $m_\lambda$ is a generalised Tikhonov / ridge solution | Cite Tikhonov (1963) or Hoerl and Kennard (1970) at the statement |
| Prop. 6.5 Cohort-centred channel | Split conformal prediction applied to the alteration scores | Vovk et al. (2005) and Lei et al. (2018) are cited only in the supplement proof; put them in the main-text statement |
| Prop. 5.17 Common initial composition | The isochron equation of geochronology | The preceding paragraph cites Nicolaysen (1961), but the proposition reads as new. Label it as the classical isochron result |
| Cor. 5.11 Conservation and balance laws; Thm 5.10 Linear invariants | Conservation laws as left null vectors of the system matrix; standard in compartmental analysis and chemical reaction network theory (moiety conservation) | Add a citation, e.g. Jacquez's compartmental analysis text or Reder (1988) / Sauro and Ingalls (2004) |

Also: the complex stability radius in Prop. 3.2(d) is Hinrichsen and Pritchard (1986), cited only in the supplement proof. Cite it at the statement.

### M2. "Invariance across contexts" overlaps a well-known literature that is not cited

Prop. 5.20 (Invariance across contexts) distinguishes rows invariant across contexts from truly preserved rows and shows they can differ by a common offset. This is the same conceptual move as invariant causal prediction (Peters, Bühlmann and Meinshausen, 2016, JRSS-B 78(5), 947–1012), which uses "invariance across environments" in nearly the same words. The result itself is not copied, but a referee from statistics will expect the connection to be acknowledged. Add one sentence and the citation.

### M3. The accumulating kernel has a domain-specific precedent

Theorem 5.4 gives the "accumulating read-out" kernel $k(u)=(2/L)(1-u/L)$ with $\bar K(t)=(1-t/L)^2$. This weighting is long established in the glycated-haemoglobin kinetics literature (a uniformly aged red-cell pool accumulating glucose exposure; see for instance the model review in [Xu et al., eLife 2021](https://elifesciences.org/articles/69456) and the earlier kinetic work it cites). Paper 1 is domain-free by design, so this is not a credit problem in the strict sense, but one sentence saying the kernel is the standard pool-accumulation weighting, with one citation, removes any appearance that it is new.

### M4. Shipped figures are not reproduced byte-for-byte by the shipped script

Re-running `figures_paper1.py` gives exactly the same numbers and the same plotted content, but different image sizes and fonts (e.g. fig1 2240×2400 from the script vs 2267×2396 shipped). The shipped PNGs were saved with a style sheet and tight bounding box that the script does not contain (the re-run gives overlapping panel titles in Fig. 1 and Fig. 2). Not a data problem, but "Code: checks/figures_paper1.py" in the Fig. 1 caption implies the script makes these exact files. Either add the style and `bbox_inches="tight"` to the script, or state that the style is applied separately.

Similarly, `figures_paper1_output.txt` is a tidied version of the script's printout, not its raw output: same numbers, reworded lines, and one printed line omitted (see L3). Make the file the raw stdout.

---

## LOW

### L1. Captions do not use the word "simulated" everywhere, but none implies real data

| Figure | What it shows | Says simulated? |
|---|---|---|
| Fig. 1 | Sets from the theorems; 6,000 random Hurwitz matrices, 4,000 sampled admissible systems | "random", "sampled"; not "simulated" |
| Fig. 2 | Efficient information from a 2-parameter example; Monte Carlo over 400,000 draws | "draws"; not "simulated" |
| Fig. 3 | Angle-law bound vs Monte Carlo over 400,000 data sets | Yes, "simulated data sets" |
| Fig. 4 | Closed forms checked by quadrature; no random data | Not applicable |

The introduction already says the paper contains "no simulation of a disease" and no physiology. Nothing suggests measured data. For a reader skimming figures, add one clause to Figs. 1 and 2: "all systems and data are simulated".

### L2. Panels 1(a) and 1(b) are drawn from the theorem, not computed

The shaded regions in Fig. 1(a) and (b) are drawn as uniform fills of the whole plane minus the origin or the half-line, i.e. a picture of the theorem's statement. The 6,000 random references in (b) are computed but not plotted. Only (c) and (d) are computed sets. That is acceptable for an illustration, but the caption should say "(a) and (b) illustrate the statements". Plotting the 6,000 points in (b) would make the panel evidence rather than illustration. Note that those 6,000 draws cover 34 of 36 ten-degree sectors; the empty ones sit next to the excluded ray, where random sampling rarely lands. The constructive check in `checks_paper1.py` (2,000/2,000) is the real evidence for Theorem 3.1(b), and my own search found no counterexample.

### L3. One printed "check" in the figure script is a hard-coded sentence

`figures_paper1.py` line 90 prints "m = c g with c=-1.7 needs A g = -g/c = +0.588 g, eigenvalue > 0 …". The 0.588 is typed in, not computed. It is arithmetically right (1/1.7 = 0.588) and is not quoted in any caption, but a reader auditing the code will see a printed "check" that checks nothing. Compute it or drop it.

### L4. Fig. 2 caption: strip width

"The strips are one standard deviation wide." The code shades $|y-\mu|\le s$, i.e. one standard deviation either side, two wide. Reword.

### L5. Fig. 4 shows information with gain and intercept known

The curves are $\bar K(t)^2$, the per-draw information when $\kappa$ and $c$ are known. With them unknown, as in Theorem 5.4, the information is lower. The caption says it follows Theorem 5.4(c), which is the known-nuisance bound, so it is correct, but "information that one draw carries" overstates slightly. Say "at most" or "with gain and intercept known".

### L6. The date line still says Draft 7

`main.tex` line 36: `\date{Draft 7, 17 December 2026}` in the draft 8 source.

### L7. Wedin citation detail

The supplement proof of Prop. 7.3 (learned preserved law) names $E^\top\hat L$ and $E\hat R$ in Wedin's bound, where Wedin's theorem uses the retained singular vectors (the $p-k$ largest). The final bound $\|E\|/\hat\sigma_{p-k}$ is unaffected, since both norms are at most $\|E\|$. Fix the wording.

---

## Figure-by-figure: code against captions

All values below are from my re-run on 17 Dec 2026 and are identical to `figures_paper1_output.txt`.

| Caption claim | Code prints | Match |
|---|---|---|
| Fig. 1(b): 6000 random Hurwitz matrices, nearest at 14.3° | 6000; min angle 14.25° | Yes (rounds to 14.2 or 14.3; say 14.25 or "about 14") |
| Fig. 1(c): 1500 of 4000 shown; max ratio 0.995 < 1 | 4000 systems; max 0.9950; 1500 plotted | Yes |
| Fig. 1(d): n=6, s=0.3, κ=1.2, x₀=1, c=0.5; 95% ellipse | Same parameters; χ²₂ 95% quantile 5.991; rank 1 vs 2 | Yes |
| Fig. 2: s₁=0.6, s₂=0.8; I_eff 0, 0, 0, 1.00; 68% ellipse; diamond 0.9988 over 400000 | Same; pooled 1.0 = 1/(s₁²+s₂²); level 2.296 = χ²₂ 68.3%; MC 0.9988, n=400000 | Yes |
| Fig. 3: κ=x₀=1, s=0.05, unit loadings, 400000 sets, MC 1.3% to 12% above bound; 1.7071e-2 at 45° | Ratios 1.013 to 1.124; 1.7071e-02 both ways | Yes |
| Fig. 4: turnover λL=3 gives 0.0025 at t=L; quadrature within 1.2e-4 | 0.0024665; max error 1.23e-04 | Yes |
| Main text, closure example: factors 1.11, 4.69, 331 | `checks_paper1.py`: 1.105, 4.694, 330.7 | Yes |

**Provenance of every plotted quantity.** Fig. 1: matrices `Ap`, `gt` typed in the script; set S from the inequality of Prop. 3.2; dots from 4,000 seeded random perturbations; ellipse from the Fisher information of the angle-law Jacobian. Fig. 2: closed-form Schur complements and 400,000 seeded normal draws. Fig. 3: bound formula of Thm 5.2(c) and 400,000 seeded data sets per angle. Fig. 4: three kernels from Thm 5.4, integrated by trapezoid quadrature. The only fixed constants that are not parameters are 5.991 and 2.296 (χ² quantiles) and the hard-coded string in L3. Imports are numpy, matplotlib and scipy only.

**Independent checks I added.** The angle-law bound equals $1/I^{\rm eff}$ from the Jacobian to within 5e-9 over 2,000 random designs with mixed signs, sizes and noise. A grid search over Hurwitz matrices with $Am=-g$ found one for 398 of 400 random points; the two misses lay 0.02° and 0.9° from the excluded ray, where the required matrices fall outside the search grid. That is consistent with Theorem 3.1(b). `checks_paper1.py` runs clean (exit 0) and every value in its output is consistent with the supplement's table.

---

## Provenance of each result

New = not found in the literature I know or searched. Known = a published result restated. Known, new form = known mathematics, stated or proved here for this problem. My judgment, not a systematic novelty search; treat "New" as "not found", not "proved new".

| Result | Status | Credit in paper | Adequate? |
|---|---|---|---|
| Prop. 2.2 Master identity | Known, new form (perturbation identity for linear systems) | No | Minor; it is elementary |
| Thm 3.1 Gauge (a) | New, elementary | n/a | Yes |
| Thm 3.1 Gauge (b), half-line | New as far as I found; plausibly folklore in matrix theory | n/a | Searched; no prior statement found. Keep the claim modest |
| Prop. 3.2 Norm class (a)–(c) | Known (Rigal and Gaches 1967; Oettli and Prager 1964; Calafiore and El Ghaoui 2004) | Yes, in title and text | Yes |
| Prop. 3.2(d) | Known tool, new statement | Hinrichsen and Pritchard only in supplement | See M1 |
| Thm 4.1 Local identification | Known (Rothenberg 1971; structural identifiability) | Yes | Yes |
| Thm 4.2 Efficient information | Known (Cramér–Rao with nuisance, Frisch–Waugh–Lovell) | In the borrowed paragraph | Yes |
| Prop. 4.3 Misspecified nuisance | Known (omitted-variable bias) | No | See M1 |
| Thm 5.1 Drift | New | n/a | Yes |
| Thm 5.2 Angle law (a), (b) | Known linear algebra, new statement | Fieller credited | Yes |
| Thm 5.2(c) Angle law bound | Known CRB, new geometric form | Fieller; delta method | Yes |
| Cor. 5.3 Orthogonal loadings | New, elementary | n/a | Yes |
| Thm 5.4 Kernel memory | Known model (distributed lag) and kernel, new results (flat path, horizon) | Almon | See M3 |
| Thm 5.5 Shared gain | Known principle (internal standard), new form | Harris | Yes |
| Def. 5.6, Thms 5.7 and 5.8: invariant sufficiency, necessity | New framing; necessity close to tautology (paper says so) | n/a | Yes |
| Thm 5.10 Linear invariants; Cor. 5.11 conservation | Known (left null space conservation) | No | See M1 |
| Cor. 5.12 Regulated state has no lasting invariant | New, elementary | n/a | Yes |
| Prop. 5.13 Leaky invariant | New, elementary | n/a | Yes |
| Thm 5.14 Horizon dichotomy | Known linear-systems tools, new statement | No | Acceptable |
| Thm 5.15 What an invariant escapes | New | n/a | Yes |
| Thm 5.16 Element resolution | New statement of an isochron-type design | Nicolaysen, Faure and Mensing | Yes |
| Prop. 5.17 Common initial composition | Known (isochron equation) | Cited in the paragraph before | See M1 |
| Cor. 5.18 Closure plus shared gain | New | n/a | Yes |
| Prop. 5.20 Invariance across contexts | New statement, overlaps invariant causal prediction | No | See M2 |
| Thm 6.1 Cohort-centred estimate | New, elementary | n/a | Yes |
| Thm 6.2 Shrinkage | Known form (Tikhonov / ridge) | No | See M1 |
| Lemma 6.3 Route 2 limit | Known (textbook; paper says so) | Casella and Berger in supplement | Yes |
| Prop. 6.4 Prior plus own data | Known (van Trees; conjugate normal) | Van Trees, Gill and Levit | Yes |
| Prop. 6.5 Cohort-centred channel | Known method (split conformal), new application | Supplement only | See M1 |
| Prop. 7.1 Counting rule | Known linear algebra | n/a | Yes |
| Prop. 7.2 Combining constraints | Known (union bound, set membership, projection) | Schweppe, Milanese and Vicino | Yes |
| Prop. 7.3 Learned preserved law | Known bound (Wedin 1972), new application | Wedin in supplement | Yes, with L7 |
| Lemma 8.1 Pooled identification | Known (Schur complement, Rothenberg) | Yes | Yes |
| Thm 8.2 Complementary routes | Known inequality (Ando 1979; Zhang 2005), new use | Yes | Yes |
| Thm 8.3 Concurrent validation | Known (Cochran's Q, Hausman, Hansen) | Yes | Yes |
| Thm 8.4 Two routes | (a) known algebra; (b) known constrained CRB, credited; (c) textbook Gaussian conditioning, said so | Yes | Yes |
| Thm 8.5 Route 1 alone | Known regression theory, new framing | No | Acceptable |
| Thm 9.1 Central thesis | Restatement of the above | n/a | Yes |

**Close paraphrase.** I found no passage that reads like a lifted sentence from a published source. The classical formulas (isochron equation, Cochran's Q, Gaussian conditioning, the van Trees bound) appear as standard formulas, which is normal, and the prose around them is the paper's own terse style. **Not verified:** I had no similarity-checking service (iThenticate or Crossref Similarity Check), so this is a reading, not a scan. Run one before submission; most journals do it on receipt anyway.

## References

10 of 37 checked against Crossref/PubMed/OpenAlex before the tool's daily allowance ran out: Almon 1965, Ando 1979, Bellman and Åström 1970, Calafiore and El Ghaoui 2004, Cochran 1954, Efron and Morris 1973, El Ghaoui and Lebret 1997, Fieller 1954, Frisch and Waugh 1933, Gill and Levit 1995. All exist with the stated details (Fieller's journal is fine as written). The remaining 27 are well-known works whose details match what I know of them, but they were **not machine-checked**. Every in-text citation has a reference-list entry and every entry is cited somewhere (four only in the supplement, which shares the main reference list).

## What I could not verify

- Which proofs Nelson derived himself, and so how much of the mathematics the AI statement should attribute to him.
- Textual similarity against the published literature (no plagiarism-check service available).
- 27 of 37 references against bibliographic databases.
- Whether Theorem 3.1(b) appears in matrix-theory literature under another name. One web search found nothing; a referee in linear algebra may know more.

## Literature consulted

- [Peters, Bühlmann and Meinshausen, Causal inference using invariant prediction (arXiv 1501.01332)](https://arxiv.org/abs/1501.01332v3)
- [Xu et al., Addressing shortfalls of laboratory HbA1c using a model that incorporates red cell lifespan, eLife 2021](https://elifesciences.org/articles/69456)
- [Hurwitz-stable matrix, Wikipedia (search for the half-line lemma, no match)](https://en.wikipedia.org/wiki/Hurwitz-stable_matrix)
