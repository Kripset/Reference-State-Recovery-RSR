# Independent audit of Paper 1, draft 8 ("Reference State Recovery")

Auditor: Claude (Opus 5.5), a separate project thread, 17 December 2026.
Source audited: `rsr_split/paper1_pure/main.tex` as of 19:20 on 17 Dec (851 lines; main text, references, Supplementary S1 proofs and S2 checks in one file). The paper was not edited.
Earlier audits (`AUDIT_*`, `READINESS_*`) were not read until after the findings below were formed; a final grep showed that none of the findings ranked 1 to 6 appears in them.
Re-derivation script: `rsr_split/audit/audit_independent_checks.py` (seed 20261231; output quoted below).

## Verdict

**Major revision, of the framing rather than the mathematics.**

The mathematics is in good shape. I checked all 42 numbered items (results, definitions, examples, the remark) and every proof line by line. Apart from the items below, every proof is correct as written. One displayed formula is wrong: the Fisher information in Theorem 5.7(c) has its sign flipped, and Monte Carlo confirms it. Two statements are missing a hypothesis (Theorems 5.16 and 4.1), and two are worded more strongly than the proof supports. None of this touches the core: the gauge theorem, the norm class, the local criterion, the angle law, the kernel horizon, Route 2, Route 3 and the pooled-information machinery of Section 8 are all sound.

The framing is the problem, and it is the part a referee reads first. The abstract, Section 1 and Theorem 9.1 make three claims that the results do not deliver as stated:

1. "One pooled information matrix sorts every case into four regimes." The four use cases are not a partition, and Table 2 has six rows.
2. Route 2 "identifies" the reference. That word means five different things in the paper, and under the Section 8 criterion a cohort prior always counts as identifying on its own, which contradicts Lemma 6.3.
3. "Only conserved quantities keep their information indefinitely." This holds only under additive noise and a restricted spectrum. Theorem 5.15(b) itself gives a counterexample, a clock read with relative error.

Each can be fixed with a few sentences, with no new mathematics. Until they are, a careful referee will find the headline weaker than the paper.

## Coverage and method

| Scope | What I did | Status |
|---|---|---|
| Abstract, Sec 1 (thesis, four use cases, borrowed/added) | Read against every cited result | Done |
| Sec 2 to 10, all 42 numbered items, 7 boxes, 2 tables | Statement vs proof, hypotheses, quantifiers, boundary cases | Done |
| S1 proofs (all) | Line by line | Done |
| S2 checks table | Read; spot-checked numbers independently (below) | Partly. I did not rerun `checks_paper1.py` or `figures_paper1.py` |
| Figures 1 to 4 | Captions checked against statements and against my own arithmetic for the numbers I could recompute | Partly |
| References | Not checked (the readiness audit verified all 40) | Not done |
| Declarations | Not reviewed for wording, per the standing rule. No change proposed | Excluded |

**Method.** These were sequential self-review passes by one model covering correctness, adversarial cases, notation, claims and exposition. No subagents were used. I am a separate thread from the one that drafted the paper and had not seen the earlier audits, but I am the same model family that helped write it, so this is not a substitute for a human mathematician. The readiness audit already lists "no human math reader" as a blocker, and that still stands.

**Verified directly** means re-derived by hand, by a counterexample, or by the numerical script. **Inferred** means the argument reads correctly but I did not independently reproduce it.

## Findings, ranked by severity

### 1. MAJOR (correctness). Theorem 5.7(c) has the wrong sign in the Fisher information. *Verified directly.*

Location: main.tex L293 (statement) and L775 (proof).

The statement says the information for $m_0$ is $D_m\rho^\top e^{-\Lambda^\top t}\Sigma^{-1}e^{-\Lambda t}D_m\rho$. The proof argues that $R(z_0)=e^{-\Lambda t}(r-c_t)$ is an affine image of the observation, "so the information for $R(z_0)$ is $e^{-\Lambda^\top t}\Sigma^{-1}e^{-\Lambda t}$". That is the inverse of the wrong thing. The transformed estimate has covariance $e^{-\Lambda t}\Sigma e^{-\Lambda^\top t}$, so its information is

$$e^{\Lambda^\top t}\,\Sigma^{-1}\,e^{\Lambda t}, \qquad\text{and}\qquad I(m_0)=D_m\rho^\top e^{\Lambda^\top t}\Sigma^{-1}e^{\Lambda t}D_m\rho .$$

Check: with a stable $2\times2$ $\Lambda$, $t=3$ and $\Sigma=0.01I$, the trace of the inverse information is 0.330 by the corrected formula, 0.00132 by the paper's, and 0.330 by Monte Carlo over 200,000 draws.

Why it matters: as printed, the information of a decaying clock grows like $e^{2\lambda t}$. That contradicts Corollary 5.12(b) ("the invariant fades"), Theorem 5.14(a) and Figure 4. The conservation and balance case ($\Lambda=0$), which is the one Theorem 5.15(b) uses, is unaffected.

Fix: flip both signs in the display and change "is $e^{-\Lambda^\top t}\Sigma^{-1}e^{-\Lambda t}$" in the proof to "the estimate $e^{-\Lambda t}(r-c_t)$ has covariance $e^{-\Lambda t}\Sigma e^{-\Lambda^\top t}$, whose inverse is …".

### 2. MAJOR (concepts). "Identify" has five meanings, and under the Section 8 criterion a Route 2 prior always identifies. *Verified directly (by the definitions).*

Locations:
- Def 2.1 (L76): set-valued over a class Γ.
- Thm 4.1 (L147): local.
- Lemma 8.1 and the master-$J$ box (L521, L550): first-order, $I^{\rm eff}\succ0$.
- Thms 5.2, 5.4, 5.15, 5.16: "at every value", i.e. global injectivity.
- Lemma 6.3 (L425): distributional, a degenerate conditional law.
- Route 2 box (L402) and Table 2.

The Route 2 box gives a prior block with $I_2^{\rm eff}=\Omega^{-1}\succ0$. The master-$J$ box then says "the set $S$ identifies $\psi$ exactly when $I_S^{\rm eff}\succ0$". Taken together, a cohort prior "identifies the target alone". That contradicts:

- the Route 2 box's own sentence: prior-assisted, "not strict recovery";
- Lemma 6.3(a): Route 2 identifies only when $m_0$ is a function of $\theta'$;
- the "none / singular" row of Table 2, which can never occur once a Route 2 prior is present.

The same confusion runs into the examples:
- Sec 1(ii), lake example: "comparable undammed lakes from which that level can also be read". A cohort of unaltered lakes gives a prior, not an identified estimate, unless Lemma 6.3(a) holds.
- Theorem 8.4(c): Routes 2 and 3 are classed as a "pair", although by the stated criterion Route 2 already succeeds alone.

Counterexample: $q=1$, Route 2 prior $N(\mu,\tau^2)$, no other data. Then $I_S^{\rm eff}=1/\tau^2>0$, so the set "identifies" $\psi$. Yet the posterior is $N(\mu,\tau^2)$ for every unit, and $\psi$ is not identified in any frequentist sense.

Fix:
- State once, in Section 2, which notion "identified" means in each section.
- Exclude prior blocks from the identification criterion: $S$ identifies when the non-prior blocks give $I^{\rm eff}\succ0$. Priors enter only the precision, as in Proposition 6.4.
- Re-label the lake example and the 2+3 pair as prior-assisted, or give Route 2 a data block that meets Lemma 6.3(a).

### 3. MAJOR (claims). The "four regimes" are not a partition, and the abstract says they sort every case. *Verified directly.*

Locations: abstract (L42, "One pooled information matrix then sorts every case into four regimes"); Sec 1, "How the routes work together" (L53 to L59); Table 2 (L609 to L624).

The four use cases mix two different criteria:
- by what identifies: complementary routes, concurrent validation;
- by what data exist: two routes, Route 1 alone.

So they overlap, and they are not exhaustive. A pair of routes can be complementary (8.2(d)) or validating (8.3), so "two routes" overlaps both. Two cases are missing from the four: "exactly one route identifies, the others add precision" and "nothing identifies even pooled". Table 2 correctly has six rows sorted by a single criterion, so the table and the abstract disagree.

Fix (my wording, for Nelson to accept or change):
- In the abstract, replace "sorts every case into four regimes" with "decides, for any set of available routes, whether they identify the reference together, alone or not at all. Four uses follow: …".
- In Sec 1, call the four items "uses" or "use cases", the word Nelson already uses there, and drop "regimes" for them.
- Keep "regimes" for the six rows of Table 2.

### 4. MAJOR (claims). "Only conserved quantities keep their information indefinitely" is stronger than Theorem 5.14. *Verified directly.*

Locations: abstract (L42); Sec 5.3 after Thm 5.14 (L329, "and nothing else"); Thm 9.1(iii) (L632).

Theorem 5.14 assumes three things: a fixed, known alteration; additive Gaussian noise; and either a Hurwitz spectrum or a spectrum in $\{0\}\cup\{\mathrm{Re}<0\}$ with a semisimple zero. Outside those:

- **Clock with relative error.** Theorem 5.15(b) itself says the recovered value has relative error $v$ at every $t$. So a fading clock read with multiplicative error keeps its information indefinitely without being conserved. My script gives a relative SD of 0.02 at $t=0$, 10 and 50 under relative error. Under additive error of the same size it gives 0.004, 0.011 and 0.594.
- **Spectra not covered.** A non-semisimple zero eigenvalue, such as a store that integrates another store, or an imaginary-axis pair, such as an undamped clock with $\Lambda$ having eigenvalues $\pm i\omega$, retains or grows information. Neither case is covered by (a) or (b), yet "dichotomy" and "nothing else" imply they are.

Fix: "Under additive noise, and for dynamics whose spectrum is Hurwitz apart from a semisimple zero, only conserved quantities keep their information indefinitely." Add one sentence noting that relative error or undamped modes give the other exceptions.

### 5. MODERATE (hidden assumption). Theorem 5.16 needs $x_1\neq0$. *Verified directly.*

Location: L341 to L348. The theorem recovers $x_0=x_1\beta_0/\beta_1$ with $\beta_1=\kappa x_1/\omega$. If $x_1=0$, so that the post-alteration driver is off, then $\beta_1=0$. Only $\kappa x_0/\omega$ is identified, and $x_0$ is not, because $\kappa/\omega$ is free. Parts (a) and (b) as stated still claim identification "at every value".

Check: with six elements and $C_T$ known, the efficient information for $x_0$ in $(c,\kappa,\omega,x_0)$ is 2.49 at $x_1=2$ and $5.6\times10^{-18}$ at $x_1=0$.

Fix: add "$x_1\ne0$" to the hypotheses. The same applies to the kernel memory when the measured driver is identically zero, but Theorem 5.4(a) already handles that through the rank condition.

### 6. MODERATE (Route 2 premise). The calibrator form needs a nuisance that is equal across units, not just exchangeable. *Inferred from the model; not simulated.*

Locations: Route 2 box (L401), Theorem 8.4(a) (L585, "a nuisance shared by the class"), Sec 1(i) bridge-gauge example and (iii) pump example. Sec 6 says exchangeability is Route 2's "only premise" (L395, L397).

Under exchangeability alone, the cohort's gains are draws from a law. They give a prior on the target's gain, not the gain itself, so $y_2=Z_2c$ with the *same* $c$ needs a stronger premise: identical calibration across units, as with one sensor batch or one assay run. Without it, Theorem 8.2(d)'s "jointly exact" becomes prior-assisted, and the $1/(s_1^2+s_2^2)$ of Figure 2 picks up the between-unit variance of $c$.

Fix: state the premise in Theorem 8.4(a) and Sec 1(i) and (iii), for example "$c$ takes the same value in the target and the members". Also amend "exchangeability is its only premise" to name the second form.

### 7. MINOR (statement vs proof). Theorem 4.1: the last sentence claims necessity for "any route" without constant rank. *Verified directly.*

L149: "it is necessary for identification by any route." For $\mu(\varphi)=\varphi^3$, $\varphi$ is identified, but $D\mu(0)=0$, so $\ker D\mu(0)=\mathbb R$ and the pointwise condition fails at $\varphi^*=0$. Necessity needs the constant-rank hypothesis, which the proof uses. Fix: "under the constant-rank hypothesis it is necessary …". Lemma 8.1 already handles this correctly; this sentence lags it.

### 8. MINOR (definitions). Theorem 5.8 uses "invariant at time $t$", which Definition 5.6 does not define. *Verified directly.*

L297 and L777. Definition 5.6 requires $R(\Phi_t z)=\psi_t(R(z))$ on an interval $[0,T]$. The proof shows only $R(\Phi^\gamma_t z_0)=M(z_0)$. With $\psi_t=\mathrm{id}$ that would also need $R(z_0)=M(z_0)$, i.e. $\mathcal T(h(z_0))=M(z_0)$. But $\mathcal T$ is defined only on the range of the time-$t$ data, and $h(z_0)$ need not lie in it.

Fix: define a time-$t$ invariant directly by $R(\Phi^\gamma_t z_0)=\psi_t(\rho(m_0,\eta))$ for all $\gamma$ and $z_0$, and state Theorem 5.8 with that.

### 9. MINOR. Theorem 9.1(iii) restates Theorem 5.1 more strongly than 5.1(b). *Verified directly.*

L632: "the visits identify $m_0$ if and only if what is known about the growth law fixes the last free parameter". Theorem 5.1(b) correctly says: if and only if $m(\cdot)$ is constant on $\mathcal C$. These differ when the alteration direction leaves the equilibrium unchanged ($Gm_0+h=0$). Then $m(c)=m_0$ for every $c$ (checked: zero difference at $c=0.1$, 0.5 and 2), so $m_0$ is identified with $c$ free. Fix: copy 5.1(b)'s wording into 9.1(iii), or add "unless the alteration leaves the equilibrium fixed".

### 10. MINOR. Theorem 5.15(a) is stated for known $\eta$ but read generally. *Inferred.*

L333: with $\eta$ unknown the set should be $\bigcup_\eta\{m\in I_\Gamma:\rho(m,\eta)=\psi_t^{-1}(r)\}$. Fix: add "for known $\eta$; for unknown $\eta$ take the union over $\eta$".

### 11. MINOR. Theorem 9.1(iii) says a memory "identifies $m_0$". *Verified directly.*

Theorems 5.2 and 5.4 recover the scalar $x_0$ (one coordinate or functional), not $m_0$. Fix: write $x_0$.

### 12. MINOR. The abstract's "bounding the alteration's size shrinks this to a bounded set" omits the condition. *Verified directly.*

Proposition 3.2(b) and (c) give a bounded set only when $\rho<\sigma_{\min}(A')$; at $\rho\ge\sigma_{\min}$ it is unbounded. Fix: add "when the bound is below the smallest singular value of the altered dynamics". Theorem 9.1(i) already states this correctly.

### 13. MINOR. Theorem 8.3 / Section 1(ii): "detects any failure that moves the routes apart". *Verified directly.*

Theorem 8.3(c) gives positive noncentrality, not detection. The power depends on $\lambda$ and the level. Fix: "has power against any failure …".

### 14. MINOR. S2 table and Figure 3: Monte Carlo variances fall below the "bound" without comment. *Verified directly from the paper's own numbers.*

L835 gives a median ratio of 1.007, with a range from 0.971, and pairs such as 0.280 against 0.281 and 0.201 against 0.203. The ratio estimator is neither unbiased nor of finite variance (Theorem 5.2(c) says so), so values under the bound are not a contradiction. A reader will still ask. Fix: one clause in S2, for example "ratios below 1 are possible because the ratio estimator is not unbiased; they lie within Monte Carlo error".

### 15. MINOR (setting). The master-$J$ box and Table 2 use $\Sigma_3=0$, but Section 8 assumes $\Sigma_k\succ0$. *Verified directly.*

L511 ("$\Sigma_k$ positive definite") against L468 ("$\Sigma_3\to0$") and L536 ("$\operatorname{blockdiag}(\Omega,0)$"). The text does say that exact records enter as constraints, but the box treats them as a degenerate data block. Fix: write the 2+3 and 1+3 rows as "constraint $Cm_0=v$" rather than with $\Sigma=0$.

### 16. MINOR (notation). Heavy symbol reuse beyond what Table 1 admits. *Verified directly.*

- $\psi$ is both the target and the invariant law $\psi_t$, and the two appear together in Sec 5.3.
- $\rho$ is the norm bound, the loading map and again the bound in Prop 7.3(c).
- $s$ is the noise SD, the time since alteration (Assumption D), the singular values $s_k$ (Thm 6.2) and the cohort centre $\bar s$.
- $\Phi$ is the parameter space, the flow $\Phi^\gamma_t$ and $\Phi_{\rm inc}$.
- $J$ is the Jacobian, the prior information $J(\pi)$, the flux $J(t)$ and $J(x^*)$.
- $D$, $S$, $C$, $K$, $c$ and $\lambda$ each carry three or four meanings.

Table 1 lists only some of these as "reused locally". Fix:
- Rename the invariant law to $\chi_t$ and the loading map to $\ell$ or $\varpi$.
- Use $\varsigma$ or $\sigma_\varepsilon$ for the noise SD.
- Extend the "reused locally" row to cover the rest.

## Results checked and found correct

All verified directly unless marked inferred.

- **Prop 2.2** (master identity).
- **Thm 3.1(a), (b).** For (b) I also constructed Hurwitz $A$ for points at angle $10^{-3}$ from the excluded half-line: 3 of 3 valid.
- **Prop 3.2(a) to (d).**
  - For (c) I checked the edge case $\xi=1$ with $A'v\perp\tilde g$. The proof's ray $m_a+tv$ still works.
  - For (d), with a strongly non-normal $A'$, 1,612 of 1,612 sampled points of $S$ were attained by an admissible Hurwitz system.
- **Thm 4.1** (apart from finding 7) and **Thm 4.2**.
- **Prop 4.3.**
- **Thm 5.1(a) to (e).**
- **Thm 5.2(a) to (c).** The display re-derived by hand. Numerically, the Fisher inverse and the formula agree to $10^{-16}$ (0.0141603 against 0.0141603).
- **Cor 5.3.**
- **Thm 5.4(a) to (d).** Both kernel shares, including the "at most one value" claim.
- **Thm 5.5.**
- **Thm 5.10.**
- **Cor 5.11, 5.12.**
- **Prop 5.13.**
- **Thm 5.14** within its stated hypotheses.
- **Thm 5.15(b), (c).**
- **Prop 5.17.**
- **Cor 5.18.** Variance factors 1.105, 4.694 and 330.7, matching the text's 1.11, 4.69 and 331.
- **Ex 5.19.**
- **Prop 5.20.**
- **Thm 6.1**, including the counterexample in (b).
- **Thm 6.2.**
- **Lemma 6.3.**
- **Prop 6.4.**
- **Prop 6.5** (inferred: a standard split-conformal argument, read only).
- **Props 7.1, 7.2.**
- **Prop 7.3.** Wedin's bound, with the gap correctly $\hat\sigma_{p-k}-0$. No violations in 500 random perturbations.
- **Lemma 8.1.** Including the $\psi+\nu^3$ example.
- **Thm 8.2(a) to (d).**
- **Thm 8.3(a) to (d).** Including the $K=2$ algebra.
- **Thm 8.4(a) to (c).**
- **Thm 8.5(a) to (c).**
- **The nonlinear bound in Sec 10.**
- **Figure arithmetic.** Fig 3's $1.7071\times10^{-2}$ at 45° and Fig 4's $e^{-6}=0.0025$.

## Central thesis: does it follow?

The italic thesis in Sec 1 (L51) has four parts.

1. **"The altered equilibrium carries essentially no information".** Follows from Thm 3.1. It is stated in the set-valued sense and should say so, since Prop 3.2 shows a size bound restores a lot.
2. **"For each route an exact identification condition, an exact description of what is left, a precision bound".** Follows route by route, but the "identification conditions" are of different kinds (finding 2). That is acceptable once the notions are labelled.
3. **"One pooled information matrix decides when routes that fail alone succeed together".** Follows from Lemma 8.1 and Thm 8.2, for first-order identification and for data blocks. It does not follow once prior blocks are counted (finding 2).
4. **"Routes that succeed alone can check one another".** Follows from Thm 8.3, with the stated blindness to a common bias.

The three-way sorting of information is, as Remark 9.2 says honestly, a convention. That is fine, and the remark's last sentence is the right level of claim.

Theorem 9.1 is a restatement theorem with a one-line proof. Each item matches its source, apart from findings 4, 9 and 11. A referee may object to calling a summary a theorem. One option is to call it "Summary of results" and keep the numbering.

## What I did not do

- I did not rerun the paper's own `checks_paper1.py` or the figure script. The S2 numbers I quote as the paper's are not recomputed, except where listed above.
- I did not check references, prior-art claims or novelty.
- I did not review the declarations, per the standing rule. No wording change is proposed.
- One-model self-review is not a substitute for a human reader.

## Re-derivation output (seed 20261231)

```
invsuff_c  trace inv I: corrected 0.32995, paper 0.00132, Monte Carlo 0.32966
gauge_b_near_halfline_ok 3 / 3
norm_d     rC 0.0598, sigma 0.0598, attained 1612 / 1612 in S
angle      Fisher 0.0141603, formula 0.0141603
elements   Ieff(x0) 2.49 at x1=2;  5.6e-18 at x1=0
closure    1.1052, 4.6944, 330.70
wedin      0 violations / 500
clock      relative error 0.02 at t=0,10,50;  additive 0.004, 0.011, 0.594
norm_c_edge  ray m_a + t v stays in S: True
drift_const  m(c) - m0 = 0 at c = 0.1, 0.5, 2 when G m0 + h = 0
```
