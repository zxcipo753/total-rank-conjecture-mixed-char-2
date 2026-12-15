# The Total Rank Conjecture in Mixed Characteristic (0,2)

**Qian Peng** ([0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485), [corresponding author](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu** ([0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

[Preprint](main.pdf) · [LaTeX](main.tex) · [Repository](https://github.com/zxcipo753/total-rank-conjecture-mixed-char-2) · [Concept DOI](https://doi.org/10.5281/zenodo.25217578) · Release v1.1.0 · December 15, 2026

## Main results

* **Theorem 1.1 (Total Rank Conjecture in mixed characteristic $(0,2)$).** Let $(R,\mathfrak m,k)$ be a commutative Noetherian local ring of dimension $d$ with $\operatorname{char} R = 0$ and $\operatorname{char} k = 2$. Every non-exact complex of finite free $R$-modules
  $$F_\bullet = \bigl(0 \longrightarrow R^{b_d} \longrightarrow \cdots \longrightarrow R^{b_1} \longrightarrow R^{b_0} \longrightarrow 0\bigr)$$
  with finite-length homology in every degree satisfies $\sum_{i=0}^d b_i \ge 2^d$.
* **Corollary 1.2 (The Total Rank Conjecture in all characteristics).** Over every commutative Noetherian local ring $(R,\mathfrak m,k)$ of dimension $d$, every non-exact complex $F_\bullet$ as above satisfies $\sum_{i=0}^d b_i \ge 2^d$. In particular, every nonzero finite-length $R$-module $M$ of finite projective dimension satisfies $\sum_{i=0}^d \beta_i^R(M) \ge 2^d$.

## Proof outline and attribution

VandeBogert and Walker (*Duke Math. J.*, 2025) proved the conjecture for rings containing a field, and Linquan Ma (*Lech's conjecture in all characteristics*, 2026, Corollary 2.11 and Remark 2.12) resolved mixed characteristic $(0,p)$ for $p > 2$ while isolating mixed characteristic $(0,2)$ as the sole remaining open case.

At residue characteristic $2$, the simplicial exact sequence $0 \to E \to T \to S \to 0$ linking the derived exterior, tensor, and symmetric squares does not split, and connecting homomorphisms can be nonzero even for the Koszul complex on $(2,x)$. Following Ma's formulation of the perfectoid length estimate (proved from Cai–Lee–Ma–Schwede–Tucker, *Invent. Math.* 2026, in Section 2) and rational Galois descent for $K$-theory with support (proved in Appendix A directly from ordinary Čech $h$-descent and the orbit presheaf without hypercompleteness), we establish:

1. **Euler characteristic identity (Section 3):** After passing to a finite normal Galois extension $D$ of a Cohen normalization $A = W(k_0)[[x_2,\dots,x_d]]$ and base-changing to $B = (D \otimes_A A_\infty)_{\mathrm{perfd}}$, Galois averaging gives $\chi_B(S(P)) - \chi_B(E(P)) = 2^d \chi_B(P)$ with $\chi_B(P) = h_0(P) > 0$.
2. **Two-torsion comparison (Section 4):** Applying the mod-$2$ Frobenius sequence $0 \to Q \to S/2S \to E/2E \to 0$ over $\overline{D} = D/2D$, the Frobenius pullback $Q$ admits a finite free $D$-resolution in degrees $0,\dots,d+1$, so $h_i(Q) = 0$ for $i \ge 2$. Derived base change of $C/2C \simeq \operatorname{Cone}(2: C \to C)$ yields $h_i(C/2C) = u_i(C) + u_{i-1}(C)$, and descending induction from the terminal equation $0 = v_{2d+1} + v_{2d} = v_{2d}$ gives $u_i(S) = u_i(E)$ for every $i \ge 2$.
3. **Connecting-map accounting and total rank bound (Section 4):** The norm map $xy \mapsto x \otimes y + y \otimes x$ lifts multiplication by $2$ on $S$ through $T$, forcing $2\partial_i = 0$ on every connecting map $H_i(S \otimes_D B) \to H_{i-1}(E \otimes_D B)$. Hence $c_i \le u_i(S) \le s_i$ for all $i$ and $c_i \le u_i(E) \le e_i$ for all $i \ge 2$, yielding
   $$2^d h_0(P) + 2 e_0 \le h(T) \le h_0(P) \sum_{i=0}^d b_i,$$
   and division by $h_0(P) > 0$ proves $\sum_{i=0}^d b_i \ge 2^d$.

## Computational sanity checks

Section 5 documents offline exact checks over $\mathbb Z_{(2)}[x_1,\dots,x_s]$ implemented in [`verify_mixed.py`](verify_mixed.py). Using only the Python standard library, run:

```sh
python3 -O -I -W error -B verify_mixed.py
```

The script verifies ten explicit multigraded free resolutions across 72 multidegrees (checking chain equations, Smith normal forms over $\mathbb Z_{(2)}$, independent $\mathbb F_2$-ranks, Eilenberg–Zilber agreement, mod-$2$ comparison above degree $2$, descending two-torsion equality $u_i(S)=u_i(E)$ for $i \ge 2$, connecting-image bounds, Adams scaling, and negative controls). These calculations are finite checks of the simplicial algebra over the original rings; the theorem itself is proved unconditionally in the text.

## Build the paper

With Tectonic installed, run `tectonic main.tex` in the repository root. The bibliography is embedded in `main.tex`.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
