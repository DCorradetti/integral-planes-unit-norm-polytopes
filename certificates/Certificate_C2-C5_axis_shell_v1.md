# Certificate C2–C5 — Axis shell: inclusion, root-shell doubling, free-sum hull — v1

## Statement

Let $\mathcal{O}$ be an $R$-order in a composition algebra $A$ ($R \in \{\mathbb{Z},\mathbb{Z}[\varphi]\}$), with unit shell $S = \mathcal{S}_1(\mathcal{O}) = \{x \in \mathcal{O} : N(x) = 1\}$. Set
$$
\mathcal{A}(\mathcal{O}) \;=\; \bigl(S \times \{0\}\bigr) \cup \bigl(\{0\} \times S\bigr) \;\subset\; \mathcal{O}^2.
$$
Then the following four claims hold.

**C2 (Axis inclusion).** $\mathcal{A}(\mathcal{O}) \subseteq \mathcal{S}_1(\mathcal{O}^2)$.

**C3 (No-splitting criterion).** If the only solutions of $1 = a + b$ with $a, b \in N(\mathcal{O})$ totally positive or zero are $(1,0)$ and $(0,1)$, then
$$
\mathcal{S}_1(\mathcal{O}^2) \;=\; \mathcal{A}(\mathcal{O}).
$$

**C4 (Root-shell doubling).** If $S$ is a root-shell system $R_S$ in the ambient real Euclidean space of $\mathcal{O}$, then $\mathcal{A}(\mathcal{O})$ is a root-shell system in the ambient real Euclidean space of $\mathcal{O}^2$, of type $R_S \oplus R_S$ (orthogonal direct sum). Cartan integrality is preserved: if the Cartan coefficients of $R_S$ lie in $R$, then so do those of $R_S \oplus R_S$.

**C5 (Convex hull is a free sum).** Let $P = \mathrm{conv}(S) \subset \mathbb{R}^d$ where $d = \mathrm{rk}_R\,\mathcal{O}$. Then
$$
\mathrm{conv}(\mathcal{A}(\mathcal{O})) \;=\; P \oplus_{\mathrm{free}} P,
$$
the free sum (also called direct sum) of $P$ with itself placed in orthogonal subspaces.

## Notation

- $N(\mathcal{O}) = \{N(x) : x \in \mathcal{O}\} \subseteq R_{\ge 0}$ (resp. $\subseteq R_{\ge 0,\mathrm{tot}}$ for $R = \mathbb{Z}[\varphi]$, where "$\ge 0,\mathrm{tot}$" means totally positive or zero).
- "Root-shell system": a finite subset $T \subset V$ of a Euclidean space, central-symmetric, contained in a single norm-shell of $V$, closed under the reflection $r_\alpha(x) = x - \frac{2\langle x,\alpha\rangle}{\langle \alpha,\alpha\rangle}\alpha$ for every $\alpha \in T$, with all Cartan coefficients $\frac{2\langle \alpha,\beta\rangle}{\langle \alpha,\alpha\rangle}$ in $R$.
- "Free sum" of two polytopes $P_1 \subset V_1$ and $P_2 \subset V_2$, with $V_1 \perp V_2$: the convex hull of $P_1 \cup P_2$ inside $V_1 \oplus V_2$.

## Dependencies

- Certificate C1 (integral plane is integral quadratic module).
- The unit shell $S$ is a root-shell system in each of the 12 cases (verified in [unit_shell_summary.json](unit_shell_summary.json) by cardinality, central symmetry, and norm constancy; the reflection closure is the classical fact that $S$ realises the named root system).

## Proof

**Proof of C2.** Let $u \in S$. Then $Q(u,0) = N(u) + N(0) = 1 + 0 = 1$, so $(u,0) \in \mathcal{S}_1(\mathcal{O}^2)$. Similarly $(0,u) \in \mathcal{S}_1(\mathcal{O}^2)$. The union of these two sets is $\mathcal{A}(\mathcal{O})$.

$\square$

**Proof of C3.** Conversely, let $(x,y) \in \mathcal{S}_1(\mathcal{O}^2)$, so $N(x) + N(y) = 1$ in $R$. Both $N(x)$ and $N(y)$ lie in $N(\mathcal{O})$. By the no-splitting hypothesis, $(N(x), N(y)) \in \{(1,0), (0,1)\}$. In the first case $N(y) = 0$; since the norm $N$ on $\mathcal{O} \subset A$ is anisotropic (a composition algebra has $N$ injective on the kernel of $N$ in characteristic 0; equivalently, $N(z) = 0 \Rightarrow z\bar z = 0 \Rightarrow z = 0$ in the real ambient space), $y = 0$. Symmetrically in the other case. Hence $(x,y) \in \mathcal{A}(\mathcal{O})$.

$\square$

**Proof of C4.** The Gram matrix of the polar form on $\mathcal{O}^2$ is block-diagonal $\mathrm{diag}(G_\mathcal{O}, G_\mathcal{O})$ by Certificate C1. Hence the embedded Euclidean spaces of the two factors $\mathcal{O} \times \{0\}$ and $\{0\} \times \mathcal{O}$ are orthogonal.

For $\alpha = (a,0) \in S \times \{0\}$ and $\beta = (b,0) \in S \times \{0\}$:
- the Cartan coefficient $\frac{2\langle \alpha,\beta\rangle}{\langle \alpha,\alpha\rangle} = \frac{2\langle a,b\rangle}{\langle a,a\rangle}$ is the Cartan coefficient of $S$, hence in $R$;
- the reflection $r_\alpha((c,d)) = (c - \frac{2\langle c,a\rangle}{\langle a,a\rangle} a,\; d)$ acts as $r_a$ on the first factor and trivially on the second; it therefore stabilises $\mathcal{A}(\mathcal{O})$.

For $\alpha = (a,0)$ and $\beta = (0,b)$ in orthogonal factors, $\langle \alpha,\beta\rangle = 0$, so the Cartan coefficient is $0 \in R$.

This exhausts the cases. The full set of Cartan coefficients of $\mathcal{A}(\mathcal{O})$ consists of the Cartan coefficients of $S$ (within each factor) and zeros (across factors), hence lies in $R$. The reflections generate the group $W(R_S) \times W(R_S)$ acting on the orthogonal direct sum, so $\mathcal{A}(\mathcal{O})$ is the root-shell system $R_S \oplus R_S$.

$\square$

**Proof of C5.** Let $V_1, V_2$ be the ambient Euclidean spaces of the two factors $\mathcal{O} \times \{0\}$ and $\{0\} \times \mathcal{O}$. By C1, $V_1 \perp V_2$ inside the Euclidean space of $\mathcal{O}^2$. The vertex set of $P_1 \oplus_{\mathrm{free}} P_2$ is, by definition of the free sum, $(\mathrm{vert}(P_1)\times\{0\}) \cup (\{0\}\times \mathrm{vert}(P_2))$ (Grünbaum, *Convex Polytopes*, 2nd ed., §15.1; Ziegler, *Lectures on Polytopes*, Lemma 9.8).

Take $P_1 = P_2 = P = \mathrm{conv}(S)$. Since $P$ has vertex set $S$ (the unit shell is in convex position because all points lie on a single sphere), the vertex set of $P \oplus_{\mathrm{free}} P$ is exactly $\mathcal{A}(\mathcal{O})$. The convex hull of the vertex set of a polytope equals the polytope, so $\mathrm{conv}(\mathcal{A}(\mathcal{O})) = P \oplus_{\mathrm{free}} P$.

$\square$

## Verification of hypotheses

- $N$ anisotropic on $\mathcal{O}\subset A$: real composition algebras have anisotropic norms; standard fact.
- $S$ in convex position on a single sphere: holds because $S \subset \{x : N(x) = 1\}$; this is the same level set in all 12 orders.
- No-splitting (hypothesis of C3): verified by the script `script_unit_shell_summary_v1.py` for each of the 10 crystallographic and 2 golden orders; see `unit_shell_summary.json[orders[*].no_splitting_ok]`. For Z[$\varphi$], the script provides an exhaustive search over $|a|,|b| \le 12$ that no totally-positive non-trivial decomposition of $1 \in \mathbb{Z}[\varphi]$ exists; for the crystallographic cases the conclusion follows because $N(\mathcal{O})\subseteq\mathbb{Z}_{\ge 0}$ and the only integer decomposition of $1$ into a sum of two non-negative integers is the trivial one.

## Computational support

- `unit_shell_summary.json` records cardinality, axis-shell cardinality, and no-splitting flag for all 12 orders. All flags are `true` in the canonical run.

## Failure modes / limitations

- C3 depends on the no-splitting hypothesis. Should a non-trivial decomposition $1 = a+b$ with $a,b \in N(\mathcal{O})$ totally positive or zero be found for some $\mathcal{O}$ outside the article's list, the conclusion would fail for that $\mathcal{O}$. For the 12 orders listed in the article, no such decomposition exists.
- C5 uses the fact that the unit shell is in convex position. This is automatic on a sphere; should one work with non-spherical shells (e.g. level sets of $N$ that pass through degenerate configurations), the convex hull may have a different vertex set than the shell itself.

## Public-manuscript status

The full proofs of C2, C3, C4, C5 are reproduced in §3.3 (Lemma 1, Lemma 2, Proposition 1, Proposition 2) of [Article_001_v1.tex](../../1.%20Drafts/Article_001/Article_001_v1.tex).

## Changelog

- **v1 (2026-05-17).** Initial certificate consolidating C2, C3, C4, C5.
