# Response to the 19 Dec critique of Paper 1 (draft 8 + audit fixes)

19 December 2026. Source checked: `rsr_split/final_paper1/main.tex` and its PDF. Nothing in the paper was edited, no declaration was touched, nothing was pushed. Every wording below is a proposal for Nelson's yes.

## 1. Theorem 3.1(b) and its credit (the citation the critique had not checked)

**Short answer: the theorem is correct and the claim to extend prior work is fair, but one of the two citations points at the wrong result.**

What the sources actually prove (full text read, arXiv PDFs):

- **Bierly, Garcia and Horn, "The linear targeting problem", arXiv:2408.10036v4 (24 Apr 2025).** Corollary 5.3: for X of full column rank, a positive definite A (Hermitian, in their usage) with AX = Y exists if and only if X\*Y > 0. With one column this is x\*y > 0. Applied to −A with x = m, y = g̃, it is exactly the open half-space m^T g̃ > 0 for negative definite A. They treat no stable (Hurwitz) class. The paper's citation of Corollary 5.3 is **accurate**. First author is Kyle Bierly, so the bib's "K." is right. No journal version found.
- **Baghel and Sharma, arXiv:2208.12429 (2022), Theorem 16.** This is a *doubly* structured problem: a dissipative Δ with Δx = y **and** Δ\*z = w, with z = αx. Its conditions are x\*w = y\*z and Re(x\*y) > 0. That is not the single-vector half-space. The single-vector dissipative result in that paper is their Theorem 8, which they quote from an earlier paper: **Baghel, Gillis and Sharma (2021), Numer. Linear Algebra Appl., doi:10.1002/nla.2402 (arXiv:2104.01170), Corollary 3.3**: a dissipative Δ (Δ + Δ\* ⪰ 0) with Δx = y exists iff Re(x\*y) ≥ 0. Note the closed inequality.
  So "its dissipative form (Baghel and Sharma, 2022, Theorem 16)" is **inaccurate** and should cite Baghel, Gillis and Sharma (2021).
- Positive semidefinite single-vector version: Mehl, Mehrmann and Sharma (2016, SIMAX 37, Theorem 2.3), as quoted in Baghel–Sharma Theorem 7. Optional extra credit.

Is the Hurwitz case really an extension? Yes in the sense that matters: symmetric negative definite ⊂ strictly dissipative ⊂ Hurwitz, so the Hurwitz answer is for a strictly larger class, and the answer changes (half-space → everything but a closed ray). The 18 Dec check (`THM3b_gauge_check.md`, `thm3b_check.py`) confirmed the proof line by line and numerically. But the proof is a two-line 2×2 Routh–Hurwitz construction. What is new is the answer, not the difficulty, and the remark should not suggest otherwise.

The critique calls the citation "load-bearing for the whole thesis". It is not: Theorem 3.1(b) is proved in full in S1 and stands without either paper. The citations carry priority credit only. Getting one wrong is an embarrassment in review, not a hole in the argument.

**Proposed wording (main.tex line 128).** Replace

> This is the vector case of the positive definite targeting theorem (Bierly et al., 2025, Corollary~5.3), and of its dissipative form (Baghel and Sharma, 2022, Theorem~16);

with

> This is the vector case of the positive definite targeting theorem (Bierly et al., 2025, Corollary~5.3). If only $A+A^\top\preceq 0$ is required, the half-space becomes closed (Baghel et al., 2021, Corollary~3.3);

and after "everything except the closed ray $\{c\gtil: c\le 0\}$." add

> The proof is short; what changes is the answer, because the larger class admits non-normal matrices that the definite classes exclude.

Bibliography: replace the Baghel–Sharma 2022 entry with

> Baghel, M. K., Gillis, N. and Sharma, P. (2021). Characterization of the dissipative mappings and their application to perturbations of dissipative-Hamiltonian systems. Numerical Linear Algebra with Applications, doi:10.1002/nla.2402.

(Volume, issue and the corollary's number in the journal version not checked; the number above is from arXiv:2104.01170. Check against the journal PDF before submission.)

## 2. Theorem 8.5(c) (`thm:r1alone`, "What the data cannot see")

**The critique reads it correctly, and the result is slightly stronger than stated.**

Statement and proof (S1) check out. If δ = Xa, then Xφ + ηδ = X(φ + ηa), so the data have exactly the working law at another parameter. Every test on Route 1 data then has power equal to its size, not only the specification test. The least-squares bias is η(X^T X)^{-1}X^T δ = ηa, so the whole shift lands in the estimate.

Two refinements the paper does not draw out:

1. **Bias and detectability come from orthogonal parts of δ.** The bias depends only on P_X δ; the residual noncentrality depends only on (I − P_X)δ. So even when a fault *is* detected, the size of the test statistic says nothing about the size of the bias. This is the sharper practical message.
2. **An in-span fault can be harmless.** If the coefficient vector a has zero ψ-component (the fault lies in the span of the nuisance columns Z only), it is invisible and does not bias ψ. "Enters the estimate in full" is true of φ, and of ψ only through a's ψ-part.

On the critique's analogy: the theorem is about a rule fixed in advance, not an adaptive or self-re-estimating baseline. The EWMA analogy holds where the fault has a shape the model's own terms can imitate (a drift that looks like the growth law). I'd avoid "adapting baseline" in the paper's wording.

Note also that the blindness is not unique to Route 1: Theorem 8.3(d) already says every overidentified pooled model's specification test is blind to in-span faults. What is specific to Route 1 alone is that no second design exists to move δ out of the span.

## 3. Verdicts on the other suggestions

**Named empirical-grounding subsection. Worth doing, as a replacement, not an addition.** The checks exist (Thm 5.1(d) rank test, 8.5(b)/(c) residual test, Q in Thm 8.3, Lemma 6.3(a) for cohorts) but are scattered. A short "What can be checked on data, and what cannot" subsection in Section 10 turns them into a protocol. It should absorb the single sentence now in Scope, so the limits are still stated once (your style rule). Draft in §4.

**Promote 8.5(c) to a boxed corollary. Worth doing,** using the orthogonality point above, which is more useful than a restatement. Draft in §4. The critique's suggested line ("no amount of internal testing on an adapting baseline...") misstates the setting; my draft avoids "adapting".

**Nonlinear gauge conjecture. Worth doing, but the conjecture as framed is mostly settled, and in the paper's favour.** Under the natural nonlinear analogue of A0 (the alteration keeps the drift at the origin, f(0) = f'(0) = g̃), take any linear stable flow toward m and conjugate it by a smooth twist that fixes m and rotates the plane near the origin. The result is a smooth system with a single, globally attracting equilibrium at m and f(0) = g̃, for **any** m ≠ 0 when p ≥ 2, including m on the ray that Theorem 3.1(b) excludes. I checked one case numerically (p = 2, m = −g̃, exactly on the excluded ray): f(0) = g̃ to 1e−16, f(m) = 0, Df(m) has eigenvalues −1, −1, and 200 random starts in [−3, 3]² all end within 3.3e−9 of m by t = 40. For p = 1 the intermediate value theorem restores the linear half-line when m must be the unique equilibrium. So the unrestricted nonlinear gauge excludes only the origin for p ≥ 2: the altered equilibrium says even less than in the linear case, which strengthens the thesis. The excluded ray is an artefact of linearity. The truly open problem is restricted nonlinear classes (Lipschitz-bounded or monotone alterations beyond the one bound already in Scope). This is my construction, checked numerically for one case and by hand; no mathematician has read it. Draft wording in §4.

**Estimation remarks for Theorems 5.2 and 5.4. Low value, one sentence each.** The critique partly misreads them: the loadings a, a' and the kernel k (hence L and the angle) are part of the rule, known in advance, not estimated; Theorem 5.2(c) already gives the attained variance and Fieller sets. The useful sentence is what happens when they are *not* known: they become nuisances, and Theorem 4.2's efficient-information formula prices them in. Draft in §4.

**Stress-test Remark 9.2. Worth doing, cheap.** The hard cases all have one answer: a model element that was itself estimated from data takes the route of the data that estimated it. A cohort-trained prior is Route 2 used as a prior (adds precision, never identification). A simulator calibrated on other units is Route 2; one calibrated on the unit's own pre-alteration log is Route 3. A machine-learned preserved law is Route 2 (Proposition 7.3 already treats it as the pair 2 and 3). This gives a rule rather than a list. Draft in §4.

**Toy worked example with units. Worth doing, after the above.** It is the biggest job (new code, new checks in S2) and adds most for applied readers. Keep it domain-free in spirit: e.g. a two-tank thermal or hydraulic system with named units, run from gauge set to pooled estimate to Q. It should sit in the supplement so the main text keeps its length.

**Reader's map. Worth doing, five lines.** Section 1 already points to Table 2 and the four regimes but not to Theorem 9.1 as the assembled thesis or to a "can I use this" path. Draft in §4.

Two points in the critique I'd not act on: "conditional proofs, not existence proofs" is what an identification paper is, and Scope already says so; and the pharmacogenomic ancestry example belongs in Paper 2, not the domain-free paper. Its reading of Lemma 6.3(a) (a cohort is a prior unless m₀ is a.s. a function of θ' under the cohort's law) is correct and already stated.

## 4. Draft wordings (none applied)

**(a) Boxed corollary after Theorem 8.5.**

> \begin{corollary}[What Route 1 alone cannot see] In the setting of Theorem~\ref{thm:r1alone}(c), split the fault as $\delta=P_X\delta+(I-P_X)\delta$. The bias of the least-squares estimate depends only on $P_X\delta$; the power of any specification test depends only on $(I-P_X)\delta$. A fault the model can imitate is therefore invisible to every test on the unit's own data, and the size of a detected fault says nothing about the size of the bias.\end{corollary}
>
> In words: checking a rule against the unit's own data can show that the rule is wrong in some way the model cannot imitate, but never how wrong the estimate is.

(Proof: both facts are the formulas already in Theorem 8.5(c). One line in S1.)

**(b) New subsection in Section 10, replacing the sentence "Nothing here says that a given system satisfies a route's premise ... companion paper."**

> \paragraph{What can be checked on data.} Each route rests on a premise that the data can test only in part. Testable: the rank condition of Theorem~\ref{thm:drift}(d); the residual test of an overidentified model (Theorem~\ref{thm:r1alone}(c)); the agreement statistic $Q$ between routes that each identify the reference (Theorem~\ref{thm:validate}). Not testable from the same data: a fault in the column space of the working model (Corollary~X), a bias common to all routes (Theorem~\ref{thm:validate}(c)), and, for Route 2, whether the reference is a function of the altered system under the cohort's law (Lemma~\ref{thm:r2limit}(a)); a cohort that fails this is a prior, however large. Whether a given system satisfies a route's premise is therefore partly empirical and partly an assumption to be argued from outside the data. For human baselines this is the subject of the companion paper.

**(c) Scope, replacing "A general nonlinear version of the gauge theorem is open."** (Only if you accept the construction in §3 after a human check.)

> Without a bound on the alteration, nonlinearity widens the gauge rather than narrowing it. If the alteration keeps the drift at the origin, $f(0)=f'(0)=\gtil$, then for $p\ge2$ every $m\ne0$ is the unique globally attracting equilibrium of some smooth $f$: conjugate the flow $\dot y=-(y-m)$ by a diffeomorphism that fixes $m$ and has a suitable derivative at the origin. The half-line excluded by Theorem~\ref{thm:gauge}(b) is therefore a property of the linear class. What remains open is the gauge for restricted nonlinear classes beyond the bound above.

**(d) Remark 9.2, add before "We have found no item that the convention cannot place":**

> A part of the model that was itself estimated from data takes the route of the data that estimated it: a prior trained on a cohort, a simulator calibrated on other units, or a preserved law learned by a machine from other units is Route 2; a simulator calibrated on the unit's own pre-alteration log is Route 3. Such a part adds identification only if its source does (Lemma~\ref{lem:pooled}).

**(e) After Theorem 5.2 and Theorem 5.4, one sentence each.**

> 5.2: The loadings are part of the rule. If they are estimated, their errors enter as nuisances and the bound in (c) is replaced by the efficient information of Theorem~\ref{thm:info} with those nuisances included.
>
> 5.4: The kernel, and so $L$, is part of the rule. An estimated kernel adds its parameters to the nuisance, and a horizon estimated too short inflates the variance in (c) while one estimated too long sends post-horizon draws into the estimate with no information.

(The second clause of the 5.4 sentence is my inference; check it before use, or keep only the first sentence.)

**(f) Reader's map, end of Section 1:**

> \paragraph{How to read this paper.} Theorem~\ref{thm:central} states everything proved, with pointers. To decide whether the results apply to a given system, start from Table~\ref{tab:regimes}: find the row whose data condition matches the sources available, then read the theorem it names and the checks in Section~10. Sections~3 and~4 are needed for every route; Sections~5 to~7 can be read in any order.

## 5. Sources read

- `final_paper1/main.tex` lines 46–64, 117–128, 226–262, 581–660, 769, 825–829; built PDF for numbering.
- arXiv:2408.10036v4 full text (Corollary 5.3, Theorem 5.1) and abstract page.
- arXiv:2208.12429 full text (Theorems 7, 8, 15, 16; Section 5; reference list) and abstract page.
- arXiv:2104.01170 full text (Corollary 3.3, Theorems 3.2, 4.1); Wiley DOI 10.1002/nla.2402 from search results only.
- Earlier check `audit/THM3b_gauge_check.md`.
- New numerical check of the nonlinear construction (seed 20261219), run in the Claude Science kernel.

## 6. Inferred, not checked

- The nonlinear-gauge construction for general p ≥ 2 (existence of the needed diffeomorphism) is a standard argument I sketched, not a written proof; numerics cover one p = 2 case.
- The journal version's numbering of Baghel–Gillis–Sharma Corollary 3.3, and its volume/issue.
- Whether Bierly et al. has since appeared in a journal (none found in one search).
- The second clause of draft (e) for Theorem 5.4.
