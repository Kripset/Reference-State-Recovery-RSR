# Theorem 3(b), the half-line gauge: proof check, nearest prior work, proposed wording

18 December 2026. Paper 1, draft 8 plus audit fixes (`paper1_pure/main.tex`; Theorem 3 at line 118, the remark after it at line 127, proof in Supplementary S1). Nothing in the paper was edited. The declarations were not touched.

## 1. Verdict

The theorem is correct. The proof is correct, with one sentence worth tightening. The nearest prior results are matrix "mapping" or "targeting" theorems. They give the half-space {m : mᵀg̃ > 0} when A is negative definite (dissipative). No checked source states the Hurwitz version. So the Hurwitz statement is **apparently new within the search scope**, and it should be presented as extending those results, with credit, rather than standing alone. The remark at line 127 already makes the comparison but cites no one. Section 5 below gives replacement wording.

## 2. The statement being checked

Under A0 (b = 0, rates only), with Δ unrestricted and A required to be Hurwitz, the set of references consistent with the altered equilibrium g̃ is

- I = ℝᵖ \ {c g̃ : c ≤ 0} for p ≥ 2,
- I = {m : m g̃ > 0} for p = 1.

Membership means some Hurwitz A satisfies A m = −g̃. Then g = −A m and A' = A + Δ.

## 3. Line-by-line check of the proof

| Step in the proof | Check | Status |
|---|---|---|
| (a) Take A = A', g = −A'm. | Trivially consistent. | Correct |
| Collinear case m = c g̃: "c ≠ 0 because g̃ ≠ 0". | The conclusion is right but the reason is slightly off. c ≠ 0 holds because A m = −g̃ ≠ 0 forces m ≠ 0. | Correct; wording fix below |
| A g̃ = −g̃/c, so −1/c is an eigenvalue of A. | From A(c g̃) = −g̃. Since g̃ ≠ 0 it is an eigenvector. | Correct |
| Hurwitz needs −1/c < 0, so c > 0. | A real eigenvalue of a Hurwitz matrix is negative. | Correct |
| Converse: A = −(1/c) I works for c > 0. | A m = −g̃ and spectrum {−1/c}. | Correct |
| p = 1 case. | Here every m is collinear with g̃, so I = {c g̃ : c > 0} = {m : m g̃ > 0}. | Correct |
| Independent case, p ≥ 2: basis (m, g̃, w₃..w_p); A m = −g̃, A g̃ = α m + β g̃, A wᵢ = −wᵢ, with α > 0 and β < 0. | In these coordinates A is block diagonal: the 2×2 block [[0, α], [−1, β]] (columns are the images of m and g̃) and −I. | Correct |
| Block has trace β < 0 and determinant α > 0, so it is Hurwitz. | Routh–Hurwitz for 2×2. Both eigenvalues have negative real part. Hurwitz is invariant under the change of basis. | Correct |
| Δ = A' − A is allowed and the set is unbounded, so worst-case error is unbounded. | Δ is unrestricted by hypothesis. I contains every m off a closed ray. | Correct |

**Suggested one-line wording fix in S1 (not applied):** replace "c ≠ 0 because g̃ ≠ 0" with "c ≠ 0, since A m = −g̃ ≠ 0 forces m ≠ 0".

### Numerical check

The script is `audit/thm3b_check.py` (numpy only, seed 20261218). Its output is in this report and was reproduced twice.

- We ran 10,000 random draws, 2,000 at each p = 2..6, with random g̃, m, α ∈ (0.01, 10) and β ∈ (−10, −0.01). The largest real part of any eigenvalue was −0.00107. The largest relative residual ‖A m + g̃‖/‖g̃‖ was 1.4 × 10⁻¹². Every constructed A was Hurwitz and mapped m to −g̃.
- In 4,968 of those 10,000 draws m lay outside the half-space (mᵀg̃ < 0), and each was still reached by a Hurwitz A. This is the gap between the negative-definite answer and the Hurwitz answer.
- Worked example, p = 2: g̃ = (1, 0) and m = (−1, 0.1), so mᵀg̃ = −1. The construction gives A = [[−2, −30], [0.1, 1]], with eigenvalues −0.5 ± 0.866i and A m + g̃ = 0. The symmetric part has eigenvalues −15.53 and +14.53, so A is Hurwitz but not negative definite. That is why it escapes the half-space.
- On the excluded ray, m = c g̃ with c = −0.7 forces the eigenvalue −1/c = 1.43 > 0. No Hurwitz A exists there, as the proof says.
- Approaching the ray, take m = (−1, ε). With α = 1 and β = −1 fixed, ‖A‖₂ is 30.08, 300.01 and 3000.0 at ε = 0.1, 0.01 and 0.001. The eigenvalues stay at −0.5 ± 0.866i. Points near the excluded ray are reachable only by large, strongly non-normal systems.

### A remark that may be worth adding (our observation, checked by hand only)

The last bullet has a short general form. Write m = c g̃ + e with c < 0. If a Hurwitz A satisfies A m = −g̃, then (A + I/c) g̃ = −A e / c. The rank-one perturbation Δ₁ = (A e / c) g̃ᵀ/‖g̃‖² makes −1/c > 0 an eigenvalue of A + Δ₁, and ‖Δ₁‖ ≤ ‖A‖ ‖e‖ / (|c| ‖g̃‖). Hence the complex stability radius obeys

  r_C(A) ≤ ‖A‖ ‖e‖ / (|c| ‖g̃‖).

So a reference close to the excluded ray can be explained only by a system that is large, or close to instability, or both. This ties Theorem 3(b) to the norm-class result (Prop 3.2(d), Hinrichsen and Pritchard) and explains why restricting the class by size is what removes the gauge. It is optional. It is not in the paper, and a human reader should check it before it goes in.

## 4. Nearest prior work, stated exactly

All three were read in full text (arXiv versions via Firecrawl; the SIAM metadata via Crossref).

1. **Bierly, Garcia and Horn, "The linear targeting problem", arXiv:2408.10036 (v4, 24 Apr 2025; no journal version found).** Corollary 5.3: for X of full column rank, a positive definite A with A X = Y exists if and only if X*Y > 0 (positive definite). For single vectors this reads x*y > 0. Applied to −A with x = m and y = g̃, this is exactly the half-space for negative definite A. Theorem 5.1 treats the semidefinite case. The paper treats no stable or Hurwitz class.
   Translation: their A ↔ our −A; their x ↔ m; their y ↔ g̃. Classification: **known after translation** for the negative-definite half-space; the Hurwitz case is not covered.
2. **Baghel and Sharma, "Doubly structured mapping problems of the form Δx = y and Δ*z = w", arXiv:2208.12429.** Theorem 15 (dissipative Δ, Δ + Δ* ⪰ 0, with ΔX = Y and Δ*Z = W) needs X*Y + Y*X ⪰ 0. Theorem 16, the vector case, needs Re(x*y) > 0. This is the dissipative (field-of-values) version of the same half-space. No stable class is treated.
3. **Mackey, Mackey and Tisseur (2008), "Structured mapping problems for matrices associated with scalar products. Part I: Lie and Jordan algebras", SIAM J. Matrix Anal. Appl. 29(4):1389–1410, doi:10.1137/060657856.** This is the general framework for "which structured A map x to y". It covers symmetric, skew and Hamiltonian classes, not stable ones. Cite it as the framework.
4. **Classical special case.** A symmetric positive definite B with B s = y exists if and only if sᵀy > 0. This is the curvature condition of quasi-Newton updates (Dennis and Moré 1977, SIAM Review 19(1):46–89, doi:10.1137/1019005, verified on Crossref). It is the oldest statement of the half-space in this form. The exact page where they state it was not checked, so cite it as background ("the curvature condition of quasi-Newton methods"), not for a numbered result.

**Search boundary.** The scrub of 18 December (see `RSR_novelty_scrub_paper1.md`) plus the targeted searches for this check: structured mapping problems, matrix targeting, dissipative and passive mapping, stable matrix interpolation, and "Hurwitz matrix mapping a vector". We used Consensus, Firecrawl research search, Lacuna, Phở and web search. Elicit was unavailable (plan has no API access). We found no source stating the Hurwitz version. It is short enough that it may be folklore in control or matrix-theory teaching, so the wording below claims an extension, not a discovery.

## 5. Proposed wording (not applied; for Nelson's yes)

**Replace the paragraph at main.tex line 127** ("Theorem~\ref{thm:gauge}(b) is sharper than the half-space ... (Triggs et al., 2000).") with:

> Theorem~\ref{thm:gauge}(b) extends a known result on structured mapping problems. If $A$ is required to be negative definite, a matrix with $Am=-\gtil$ exists if and only if $m^\top\gtil>0$, so the consistent references fill an open half-space. This is the vector case of the positive definite targeting theorem (Bierly et al., 2025, Corollary~5.3), and of its dissipative form (Baghel and Sharma, 2022, Theorem~16); for symmetric matrices it is the curvature condition of quasi-Newton methods (Dennis and Moré, 1977). Structured mapping problems in general are treated by Mackey et al.\ (2008). We need the Hurwitz class instead, and there the answer changes: a Hurwitz matrix need not be negative definite, and the consistent set grows from a half-space to everything except the closed ray $\{c\gtil: c\le 0\}$. The difference matters for recovery. The Jacobian of a regulated system at its equilibrium is stable but is rarely negative definite, because feedback couples the states asymmetrically. If we used the negative definite answer, the altered equilibrium would appear to rule out half of the candidate references. Under the class that real systems actually belong to, it rules out only a ray. An altered equilibrium, however precisely measured, therefore carries no usable information about the reference until the class is restricted or information is added. We call this family of indistinguishable pre-alteration systems the \emph{gauge}, in the sense of the gauge freedom of bundle adjustment (Triggs et al., 2000).

Optional sentence to append if the remark in Section 3 is accepted:

> Points near the excluded ray are reachable only by systems close to instability or of large norm: if $m=c\gtil+e$ with $c<0$, then $r_{\mathbb C}(A)\le \|A\|\,\|e\|/(|c|\,\|\gtil\|)$, which links the gauge to the norm-bounded set below.

**Proposed bibliography entries** (all verified; author lists as on the source page):

- Baghel, M. and Sharma, P. (2022). Doubly structured mapping problems of the form Δx = y and Δ*z = w. arXiv:2208.12429.
- Bierly, J., Garcia, S. R. and Horn, R. A. (2025). The linear targeting problem. arXiv:2408.10036v4.
- Dennis, J. E., Jr. and Moré, J. J. (1977). Quasi-Newton methods, motivation and theory. SIAM Review 19(1), 46–89. doi:10.1137/1019005.
- Mackey, D. S., Mackey, N. and Tisseur, F. (2008). Structured mapping problems for matrices associated with scalar products. Part I: Lie and Jordan algebras. SIAM J. Matrix Anal. Appl. 29(4), 1389–1410. doi:10.1137/060657856.

Before submission, check whether either arXiv paper has appeared in a journal, and cite that version if so. Bierly–Garcia–Horn author initials should be checked against the arXiv listing when the bib is built.

## 6. What was not done

- main.tex, the supplement and all declarations are unchanged.
- No human mathematician has read the proof or the optional stability-radius remark.
- The Dennis–Moré page for the curvature condition was not located; the wording cites them for the idea only.
