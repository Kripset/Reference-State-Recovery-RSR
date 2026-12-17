# Referee audit of Paper 1, draft 3.1 (17 December 2026)

Audited: `rsr_split/paper1_pure/main.tex` (500 lines), `checks_paper1.py`, `checks_paper1.json`. Nothing in main.tex was changed. My own re-derivations are in `audit_checks.py` beside this file, and their output is quoted in Section D.

Numbering follows the built draft: Def 2.1, Prop 2.2, Thm 3.1, Prop 3.2, Thm 4.1, Thm 4.2, Prop 4.3, Thms 5.1 to 5.5 with Cor 5.3, Thms 6.1 to 6.4, Prop 6.5, Thm 7.1, Prop 7.2, Lemma 8.1, Thms 8.2 to 8.5, Thm 9.1, Def 9.2, Prop 9.3. The partition result is a Proposition (9.3), not a Theorem.

## Verdict

As a hostile referee I would return this for major revision. Most individual proofs are correct, and the linear-Gaussian machinery of Sections 4 and 8 is sound. The problem is the layer that makes it a paper. Three of the seven items of the central thesis (Thm 9.1) state more than the cited results prove, and one of them is false. The "only three routes" claim (Prop 9.3) is true by definition, and the definition does not cover several of the paper's own results. The proof of Thm 9.1 is "each item is the cited result", but items (i), (iii), (iv) and (vii) are stronger than what they cite, so the proof does not establish the theorem as stated.

The second problem is credit. A large share of what the paper lists as "what I add" is textbook: the law of total variance (Thm 6.3(b)), Gaussian conditioning (Thm 8.4(c)), the constrained Cramér-Rao bound (Thm 8.4(b)), concavity of the Schur complement (Thm 8.2(b)), Cochran's Q (Thm 8.3), internal-standard ratio methods (Thm 5.5). A referee from statistics or system identification will see these first and read the rest less charitably.

What survives cleanly: the gauge theorem 3.1(b) (a neat, correct result), the local identification criterion 4.1 as stated, the angle law 5.2(c), the kernel results 5.4(a), (b), (d), the Route 2 identity 6.1, the validation statistic 8.3(a) to (c), and Thm 8.5(c).

## A. Errors (a statement is false or not proved as stated)

**A1. Thm 9.1(iv) and the abstract: "Other units identify $m_0$ pointwise only when the change is common to all units." False.**
Thm 6.1(b) proves sufficiency only. The necessary and sufficient condition is Thm 6.3(a): $m_0$ is almost surely a function of $\theta'$. These differ. Counterexample: every unit has $A=-I$, $b=0$, $g_i$ varies, and $\Delta_i=-d_iI$ with $d_i$ varying. Then $A'_i=-(1+d_i)I$, $\gtil_i=g_i$, and $m_{0,i}=g_i=\gtil_i$ is read off $\theta'$ exactly, though the change is not common. The cohort-centred estimate is wrong for these units (error from 0.06 to 13.1 in my check) while $E[m_0\mid\theta']$ is exact. Fix: state (iv) with the condition of Thm 6.3(a), and keep "common change" as the sufficient condition for the specific estimator $m_c$.

**A2. Thm 9.1(iii), Table 3 and the paragraph after Thm 5.1: the drift "if and only if an anchor" claim is not proved, and the sentence "Without the anchor no number of visits identifies $m_0$" is false.**
Thm 5.1 proves sufficiency for $r=1$ only, and nothing for $r>1$. More seriously, when the growth law is known up to scale but the start is unknown, the increments of three visits are proportional matrices whose ratio $(\phi(s_3)-\phi(s_1))/(\phi(s_2)-\phi(s_1))$ is observed, and for any nonlinear $\phi$ that ratio pins the start. My check with $\phi(s)=(s+d)^{1.5}$, $d$ unknown, three visits: one root, $\hat d=0.700$ against true $0.7$, and $m_0$ recovered to relative error $3\times10^{-16}$. The same works with known start and unknown exponent. So the "anchor" is not needed for parametric growth laws, and the claim that the start time is a nuisance "with exactly the signature of $c$" holds only for a nonparametric $\phi$ or a linear one. Separately, "an old coordinate" gives at most $p$ candidates (Thm 5.1(c)), which is not identification, yet Table 3 lists it under "identifies $m_0$ exactly when".

**A3. Assumption A3 has two meanings.**
The assumption environment numbers "Observation" as A3. The text then says "I write A3 for the special case $b=0$", and Thm 3.1(b), Thm 6.2(a) and the Wedin paragraph use A3 in that second sense. Prop 2.2 and Thm 9.1 are stated "Under A1 to A3". Read with A3 as $b=0$, Prop 2.2 contradicts itself (it carries $b$) and Thm 9.1 silently restricts the whole thesis to $b=0$, against the stated policy of never assuming it. Read with A3 as Observation, Thm 3.1(b) and 9.1(i) are not what was proved: with $b$ free the identified set is $\R^p\setminus\{0\}$ (Thm 3.1(a)), and "minus one closed half-line" is the $b=0$ case. A referee will treat this as an error in the theorem statements, not a typo. Fix: give $b=0$ its own label (say A0) and restate 9.1(i) for both classes.

**A4. Lemma 8.1, last paragraph: "(b) ... is local identification wherever $J$ has constant rank." False.**
Take $\mu(\psi,\nu)=\psi+\nu^3$. $J=[1,\ 3\nu^2]$ has constant rank 1. At $(0,0)$, $J_\nu=0$, so $I^{\mathrm{eff}}=1>0$. But along the level set $\psi=-\nu^3$, $\psi$ changes, so $\psi$ is not locally identified. Thm 4.1 is correct because it asks for the kernel inclusion at every point of $Z$; the Lemma checks it at one point. Fix: require constant rank of both $J$ and $J_\nu$ near $\varphi^*$ (Rothenberg's regular-point condition), or state that $I^{\mathrm{eff}}\succ0$ is first-order identification only. This matters because Sections 8 and 9 define "identifies" as $I^{\mathrm{eff}}\succ0$ and then speak of identification without qualification.

**A5. Prop 9.3 and Def 9.2: the partition is a tautology, and the definition does not contain the paper's own routes.**
(i) Def 9.2 models a measurement as $y=h(\theta_u(t),\eta)+\varepsilon$, a function of the system at one time. A memory read-out (Thms 5.2, 5.4) is a functional of the driver's whole path, including $u<0$. It is not of that form, so the memory form of Route 1 is not an information item at all under the definition. If the state is augmented to make it one, the read-out carries pre-alteration information exactly as a stored sample does, and the definition offers no rule for why one is Route 1 and the other Route 3.
(ii) The paper classifies the same result two ways. Thm 5.5 is "Route 1" in Section 5 and a sufficient condition for "Route 1 alone" in Thm 8.5(a), but after Thm 8.4 it is "an earlier instance of the pair 1 and 3" (a stored sample is Route 3 by Def 9.2). The drift anchor "one old coordinate" is a Route 3 record, yet Thm 9.1(iii) counts it as Route 1.
(iii) A type-(ii) item is "a deterministic constraint on the target unit that holds for every unit of the class". Every modelling rule qualifies: the norm bound of Prop 3.2, the drift model D, the known kernel $k$, the growth law. So Prop 3.2 is a Route 3 item, against the text's "needs no route", and "Route 1 alone with a rule fixed in advance" (Thm 8.5) is Route 1 plus Route 3 by the paper's own definition.
(iv) The proof is one line because the content is in the definition, which the paper admits. That is fine for a remark. It cannot carry the word "only" in the central thesis. Recommendation: demote Prop 9.3 to a remark or a definition of terms, drop "can only come from" from the thesis, and decide explicitly where modelling rules and memory units sit. This matches open item 2 in PROJECT_NOTE_PAPER1.md; the audit says the answer is "keep it as a remark".

**A6. Thm 8.3(d), Table 2 and the "Use when" for concurrent validation: the claim that validation needs two disjoint identifying groups, and that it is "the only regime in which a recovery is checked by the data", is contradicted inside the paper.**
Thm 5.1(d) gives a rank test of D from one unit's own visits, and Thm 8.5(c) gives a residual $\chi^2$ test that detects any fault outside the column space of the design. Both are data checks without a second identifying group. Any overidentified model has a goodness-of-fit test; that is what Hansen's J is. Thm 8.3(d) survives only through the words "of this kind", which make it empty. Table 2's "Check df 0" for the "none alone, pooled" and "exactly one" rows is wrong whenever the pooled model is overidentified. Fix: distinguish a cross-route agreement test (needs two groups) from a specification test (needs overidentification), and drop "the only regime".

**A7. Thm 9.1(i) and the sentence after Prop 3.2: "leaves every point of it admissible" is not proved.**
Prop 3.2 shows $m_0\in S$. The converse needs, for each $m\in S$, a $\Delta$ with $\|\Delta\|\le\rho$, $(A'-\Delta)m=-\gtil$ and $A'-\Delta$ Hurwitz. The rank-one $\Delta=r(m)m^\top/\|m\|^2$ meets the first two, but $\rho<\smin(A')$ does not imply that $A'-\Delta$ is Hurwitz: for non-normal $A'$ the stability radius can be far below $\smin(A')$. I searched for a counterexample with $A'=\left(\begin{smallmatrix}-0.05&1\\-1&-0.05\end{smallmatrix}\right)$, $\rho=0.5$, and found a Hurwitz admissible system for all 60 points of $S$ tested, so the claim may well be true. It is still unproved, and it is stated as proved twice. Either prove it (show the free part of $\Delta$ can always restore stability) or write $I_\Gamma\subseteq S$ and call $S$ an outer bound.

**A8. Thm 5.4, last sentence: "the bound in (c) grows like $e^{\lambda t}$." The variance bound grows like $e^{2\lambda t}$.** My check: ratio of the bound at $t_0=40$ to $t_0=0$ is 54.6, which is $e^{2\lambda\cdot40}$, not $e^{\lambda\cdot40}=7.39$. The script checks the standard deviation, which does grow like $e^{\lambda t}$, so the check and the text disagree. Say "the standard error grows like $e^{\lambda t}$".

**A9. Thm 5.5 is described as "the $\theta=90^\circ$ case of Theorem 5.2". That holds only when $b_1=0$.** With loadings $a=(a_1,0)$ and $b=(b_1,b_2)$, $\cos\theta=a_1b_1/(\|a\|\|b\|)\neq0$ whenever $b_1\neq0$, which the theorem allows and the paragraph discusses ("leaks into the archive unit"). The error models also differ (multiplicative in 5.5, additive in 5.2).

## B. Gaps (true or probably true, but a step or hypothesis is missing)

**B1. Thm 9.1's proof.** "Each item is the cited result" is not a proof of items (i), (iii), (iv), (vii), for the reasons in A1, A2, A4, A7. After the fixes, either restate each item exactly as its source theorem, or prove the extra strength.

**B2. Prop 6.5 (conformal channel).** (a) The target unit's $\hat\Delta$ is undefined: the target's $\Delta$ is the unknown that the whole paper is about, since only $\theta'$ is observed. (b) Exchangeability is asserted between the members' estimated scores and the target's score, which come from different error processes. (c) $S_c$ also needs $\|b-\bar b\|\le\beta_c$, which the proposition never calibrates; the result holds only under $b=0$ or with a second conformal bound on $b$. As written the coverage claim does not follow.

**B3. Thm 6.4 (prior plus own data).** (a) The expectation in (a) is the Bayes risk under $\pi$, averaged over units. It is not a bound for the target unit. Say so, because the "Use when" text reads it as a per-unit guarantee. (b) "With further unknowns, the multivariate van Trees inequality gives the same form with a joint prior" is asserted, not shown, and the scalar form $E_\pi I+J(\pi)$ does not carry over directly once the own data carry a nuisance. (c) "Any route with $I>0$ strictly improves on it ... which is why prior-assisted recovery succeeds where strict recovery cannot" assumes the cohort prior is the true law of the target. Under a misspecified prior the posterior mean can do worse than the prior mean for the target unit. (d) Part (b) is the conjugate normal model; claim nothing new for it.

**B4. Wedin step (Section 7, unnumbered).** Not proved, and "every proof is given" in the abstract is therefore false. The tolerance bound also needs an unstated hypothesis: the target's $\Delta$ has its column space inside the members' common column space (that is, the target shares the preserved space). The same applies to the nonlinear claim in Section 10 ("holds with $\tilde\sigma$ ... by Cauchy-Schwarz"), which needs a definition of the nonlinear alteration class before it means anything.

**B5. Thm 5.1, hypotheses.** (b) needs $\phi(s_2)\neq\phi(s_1)$ and $g\neq0$. (a) is vacuous unless the stacked $[G_j\ h_j]$ have a nontrivial left null space; for a generic full-rank $G_1$ there is no $\ell$. Say this, because (a) is presented as a recovery mechanism. (e) reuses $\kappa$ for a constant that is not a gain.

**B6. Thm 5.2.** "Every unbiased estimator": the ratio of least-squares coefficients has no finite variance (its denominator is Gaussian), so the bound is attained only "to first order". Use "locally unbiased". Part (c) divides by $x_0^2$ and needs $x_0\neq0$. Part (b) covers $a=cb$ but not the other dependent case $b=0$, $a\neq0$. Prior art: Fieller (1954) for ratio estimation should be cited.

**B7. Thm 6.3.** (a) restates the definition of point identification and needs no theorem. (b) is the law of total variance. Both are fine as a lemma with a textbook citation, not as a contribution. The comment after it cites "the earlier pre-registered benchmarks", which do not exist in this paper.

**B8. Thm 8.4(c).** Conditions on the records alone and ignores $\theta'$. The natural Route 2 + 3 estimate is $E[m_0\mid\theta',v]$, which is never smaller in error. Also $\mu,\Omega$ are treated as known though they are cohort estimates.

**B9. Thm 5.4, triangular kernel.** $k(u)=(2/L)(1-u/L)$ is the kernel of a marker that each element accumulates over its life in a uniformly aged pool. For a snapshot marker (each element records the driver at its birth) the kernel is uniform, $1/L$. The domain-free wording drops the "accumulating" premise.

**B10. Prop 4.3** needs $X$ of full column rank (unstated). **Thm 7.1(c)**: "no estimator places $m_0$ within the set" should say what is meant (the set is unbounded in $p-q$ directions).

**B11. The "use when" texts** present Thm 6.4's gain as computable before data, which is true only for the Gaussian conjugate case of part (b).

## C. Prior art: attributions checked, and what is missing

**Cited and correct as references:** Rothenberg (1971) Econometrica 39(3) 577–591; Frisch and Waugh (1933) Econometrica 1(4) 387–401; Gill and Levit (1995) Bernoulli 1(1–2) 59–79; Hansen (1982) Econometrica 50(4) 1029–1054; Stoica and Marzetta (2001) IEEE TSP 49(1) 87–90; Lei et al. (2018) JASA 113(523) 1094–1111; Wedin (1972) BIT 12 99–111; Vovk, Gammerman and Shafer (2005). Calafiore and El Ghaoui (2004) Automatica 40(5) 773–787 is the right paper, with one caveat: their uncertainty bounds the augmented matrix $[\Delta\ b]$ jointly, so their set is $\{x:\|A'x+\gtil\|\le\rho\|(x,1)\|\}$. The paper's $S$ with separate bounds $\rho\|m\|+\beta$ is a different set and is not an ellipsoid when $\beta>0$. The ellipsoid statement for $\beta=0$ is right, and my check confirms the relative-diameter bound $2\xi/(1-\xi^2)$ (2,000 random anisotropic cases, largest ratio to the bound 1.000). Check the precise proposition in their paper before citing it for $\xi=1$ as "the threshold".

**Attribution problems.**
- Rothenberg's theorem is for the parameters at a regular point. The paper's form (a function of the parameters, condition along the level set) is a standard extension, but the credit sentence says only "in a constant-rank form". Acceptable; add a line on the extension.
- Frisch-Waugh should be Frisch-Waugh-Lovell (Lovell 1963, JASA).
- The van Trees inequality should also cite Van Trees (1968), *Detection, Estimation and Modulation Theory, Part I*.
- Manski (2003) is in the reference list but never cited in the text. The "identified set" terminology is his (and Tamer 2010, Annual Review of Economics); cite it where Def 2.1 introduces the term.

**Standard results used without credit, which a referee will name:**
- Prop 3.2(a) and the exactness of $S$: the normwise backward-error theorem of Rigal and Gaches (1967, J. ACM), with Oettli and Prager (1964, Numer. Math.) for the componentwise case. These predate Calafiore and El Ghaoui by 40 years. Also El Ghaoui and Lebret (1997) on robust least squares.
- The whole problem: structural identifiability of ODE models (Bellman and Åström 1970, Math. Biosci.; Walter and Pronzato 1997; Raue et al. 2009, Bioinformatics). Identifying $(A,g)$ of a linear system from observations is the core subject of that literature and it is not mentioned. This is the largest gap in the literature position.
- Set-membership estimation (Schweppe 1968, IEEE TAC; Milanese and Vicino 1991, Automatica) for Props 3.2 and 7.2.
- Thm 8.2(b): superadditivity is concavity of the Schur complement (Ando 1979, Linear Algebra Appl.; Zhang 2005, *The Schur Complement and its Applications*).
- Thm 8.3: Cochran's Q (Cochran 1954, Biometrics) for the agreement statistic, Hausman (1978) for the $K=2$ form, minimum-distance estimation for the pooled estimate. Hansen is fine but Cochran is the direct ancestor.
- Thm 8.4(b): the constrained Cramér-Rao bound (Gorman and Hero 1990, IEEE Trans. IT; Stoica and Ng 1998, IEEE SPL). The formula $N(N^\top IN)^{-1}N^\top$ is theirs.
- Thm 8.4(c): Gaussian conditioning, textbook.
- Thm 6.2 and the Route 2 shrinkage story: empirical Bayes (Robbins 1956; Efron and Morris 1973).
- Thm 5.5: internal standard, standard addition and isotope dilution in analytical chemistry. The paper itself calls it "standard addition done in time" but cites nothing.
- Thm 5.4: distributed-lag and deconvolution models; the flat-path result is collinearity of a constant input.
- "Gauge": the term has prior use for exactly this kind of unobservable freedom (gauge freedom in bundle adjustment and structure from motion, e.g. Triggs et al. 2000). Worth a footnote so nobody thinks it is borrowed from physics loosely.

Net effect: the defensible novelty is the problem formulation, Thm 3.1(b), the drift and memory results of Section 5, Thm 6.1 as an identity for this problem, and the assembly in Section 8. The "what is borrowed and what is added" paragraph currently claims Thms 6.1 to 6.4 and the whole of Section 8 as added; it should claim the application, not the tools.

## D. Numerical checks

**Checks that genuinely test a closed form against an independent computation:** angle-law Monte Carlo (Thm 5.2(c), both signs of $x_0$); triangular kernel share by quadrature; varying-path rank; Schur superadditivity on random matrices; Lemma 8.1 kernel test against Schur test; validation $Q$ by Monte Carlo (mean, size, noncentrality, common bias); Thm 8.4(b) against the limit of heavy record weights; Thm 8.4(c) by Monte Carlo; Thm 8.5(c) by Monte Carlo; Thm 6.4(b) by Monte Carlo.

**Checks that restate the closed form or are too weak to test it:**
- `flat_path_rank` and `flat_path_x0_spread`: $P$ is built as $x_1(1-\bar K)$, which is the identity Thm 5.4(b) claims. It should be computed by integrating $k$ against a flat $x$, as the varying path already is.
- `exp_kernel_sd_ratio`: $\|e^{-\lambda(t_0+t)}\|=e^{-\lambda t_0}\|e^{-\lambda t}\|$ is an algebraic identity, so the ratio is 1 by construction. It also checks the standard deviation while the text speaks of the variance bound (A8).
- `angle_f_increasing`: evaluates the paper's own formula on a grid. Harmless but not a test.
- `stamp_max_err`: noise-free substitution. The first-order variance formula, which is the only nontrivial claim, is untested. (I tested it: Monte Carlo $5.991\times10^{-4}$ against formula $5.981\times10^{-4}$. It holds.)
- `complementary_each_singular_pool_pd`: the two routes are built on complementary subspaces with no nuisance, so success is guaranteed by construction. Thm 8.2(c) with nuisance is untested.
- `p1_rule` is a string, not a check.
- `route2_gain_mc_vs_theory`: tests the law of total variance on a generic linear-Gaussian model with no RSR structure. It does not involve $\theta'$ as a dynamical system.
- `calibration_transfer_closed_form_maxerr`: checks the Schur algebra (useful as a code check) but not the identification condition $X_1u\notin Z_1(\ker Z_2)$, since $Z_2$ is random full rank.
- `gauge_construction_success`: tests the construction (sufficiency) only. The necessity part (no Hurwitz $A$ for $m=c\gtil$, $c\le0$) and part (a) are untested.

**Untested results:** Thm 3.1(a); Prop 3.2 entirely; Thm 4.1; Prop 4.3; Thm 5.1(a), (b), (c) anchor, (d), (e); Thm 5.4(c); Thm 6.1; Thm 6.2; Prop 6.5; the Wedin step; Prop 7.2(b), (d); Prop 9.3.

**My independent re-derivations** (`audit_checks.py`, seed 7):
- Thm 5.2(c) re-derived by finite-difference Fisher information in the original parameters $(\kappa,x_0)$, not the paper's $(\alpha,\beta)$: largest relative difference from the paper's formula over 200 random designs $4.7\times10^{-9}$. The formula is right.
- Prop 3.2, relative diameter of the exact ellipsoid against $2\xi/(1-\xi^2)$ for random anisotropic $A'$: 0 of 2,000 exceed it. The bound is right.
- Thm 8.4(b) when $I_1^{\mathrm{eff}}$ is itself singular (the case that matters): closed form against heavy-record limit, relative difference $6.9\times10^{-4}$ at weight $10^8$. Right.
- Thm 5.5 variance formula: right (above).
- Counterexamples for A1, A2, A4 and the $e^{2\lambda t}$ correction in A8: as stated in Section A.

## E. Presentation

**Notation clashes** (the notation table admits two; there are many more):
- A3: Observation and $b=0$ (A3 above).
- $\tau$: target map (Section 4), record allowance (Thm 7.1), prior s.d. (Thm 6.4), drift deviations $\tau_A,\tau_g$ (Thm 5.1(e)). Thm 9.1 uses two of these in consecutive items.
- $b$: forcing offset, post-alteration loadings (Thms 5.2, 5.5).
- $\kappa$: gain, sum of intercept weights.
- $\theta$: system, loading angle.
- $\Phi$: parameter space, increment matrix.
- $P$: post-alteration exposure, population law (Thm 6.3), projectors $P_X$, $P_J$, $P$.
- $I$: identity matrix, Fisher information, identified set $I_\Gamma$, all in the same formulas of Lemma 8.1.
- $J$: Jacobian, intersection set (Prop 7.2), prior information $J(\pi)$.
- $c$: drift parameter, intercept, proportionality constant, shared nuisance, ray scale.
- $q$: target dimension (Section 8), rank of $C$ with target dimension $p$ (Thm 7.1).
- $\alpha$, $\beta$, $\lambda$, $\delta$, $K$, $S$, $D$, $M$, $L$, $r$, $e$ each carry two to four meanings.
- "(H2)" in Section 6 is a leftover label from the earlier manuscript's hypothesis list and is undefined here.

**Domain and project leakage** in a paper that says it has no physiology: "HbA1c memory", "a free assay calibration", "every negative result in the project" (after Thm 4.2); "the earlier manuscript" (after Thm 3.1); "the earlier pre-registered benchmarks" (after Thm 6.3); "an assay intercept" (after Prop 4.3); "human physiology" (Section 10). Each refers to work the reader cannot see.

**Cross-references.** "Wedin step" is cited by name from Sections 7 and 8 but is not a numbered result. The coordinator's brief and the project memory call the partition "Thm 9.3"; in the draft it is Prop 9.3. Paper 2's handoff map should use the draft's numbers.

**Other.**
- Several "Theorems" are textbook lemmas (6.3, 6.4(b), 7.1(a), 8.4(c)). Demote them, which also shrinks the novelty claim to something defensible.
- "Route 1 is ... the only route in two situations: no pre-alteration value ... and no comparable units": that is one situation with two conditions.
- The abstract is 380 words and lists six results; journals in this area cap at 200 to 250.
- The abstract's "Every proof is given" is false (B4).

## F. What to fix first

1. Rewrite Thm 9.1 so each item says exactly what its source proves: (iv) with the measurability condition, (iii) with "sufficient" and the parametric-growth-law caveat, (i) with the two classes separated and "admissible" proved or dropped, (vii) with first-order identification. Then the one-line proof is honest.
2. Split A3 into two labels.
3. Demote Prop 9.3 to a remark and resolve where memory units, stored samples and modelling rules sit. Remove "can only come from" from the thesis and abstract.
4. Fix Lemma 8.1's last sentence and Thm 8.3(d) and Table 2's check counts.
5. Rewrite the credit paragraph with Section C's list, above all the structural identifiability literature and Rigal and Gaches.
6. Repair Prop 6.5 or remove it.
7. Replace the circular checks with independent ones and add checks for Prop 3.2, Thm 5.1 and Thm 6.1.
8. Clean the notation and the domain leakage.
