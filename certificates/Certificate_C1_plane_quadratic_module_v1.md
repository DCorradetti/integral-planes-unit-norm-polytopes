# Certificate C1 — Integral plane is an integral quadratic $R$-module — v1

## Statement

Let $R \in \{\mathbb{Z}, \mathbb{Z}[\varphi]\}$ and let $\mathcal{O}$ be an $R$-order in a real composition algebra $A$, with quadratic norm $N \colon A \to R$ and polar form $B(x,y) = N(x+y) - N(x) - N(y)$. Let $\mathcal{O}^2 = \mathcal{O} \oplus \mathcal{O}$ and define
$$
Q \colon \mathcal{O}^2 \to R, \qquad Q(x,y) = N(x) + N(y).
$$
Then:

1. $Q$ is a quadratic $R$-form on the $R$-module $\mathcal{O}^2$;
2. its polar form $B_Q$ satisfies
$$
B_Q\bigl((x,y),(x',y')\bigr) = B(x,x') + B(y,y');
$$
3. the Gram matrix of $B_Q$, in the natural concatenated basis of $\mathcal{O}^2 = \mathcal{O}\oplus\mathcal{O}$, is the block diagonal matrix $\mathrm{diag}(G_\mathcal{O}, G_\mathcal{O})$ where $G_\mathcal{O}$ is the Gram matrix of $B$.
4. If $\mathcal{O}$ is closed under conjugation, then so is $\mathcal{O}^2$ (componentwise), and the involution commutes with $Q$.

## Notation

- $\bar{\cdot}$ — the involution of $A$, restricted to $\mathcal{O}$.
- $N(x) = x\bar x$ — the norm.
- $B(x,y) = N(x+y) - N(x) - N(y) = x\bar y + y\bar x = 2\,\mathrm{Re}(x\bar y)$ — the polar form.
- All identities are in the real composition algebra $A$ and do not use associativity.

## Dependencies

None. The proof uses only the bilinearity of the polar form and the definition of $Q$.

## Proof

*Quadratic form.* For any $x,y \in \mathcal{O}$ and any $r \in R$,
$$
Q(rx, ry) = N(rx) + N(ry) = r^2 N(x) + r^2 N(y) = r^2 Q(x,y),
$$
so $Q$ is homogeneous of degree 2.

*Polar form.* By definition,
$$
B_Q((x,y),(x',y')) = Q((x,y)+(x',y')) - Q(x,y) - Q(x',y')
$$
$$
= N(x+x') + N(y+y') - N(x) - N(y) - N(x') - N(y')
$$
$$
= B(x,x') + B(y,y'),
$$
proving (2) and, since $B$ is $R$-bilinear, $B_Q$ is $R$-bilinear on $\mathcal{O}^2$. Hence $Q$ is genuinely quadratic.

*Block-diagonal Gram matrix.* Choose an $R$-basis $\{e_1,\dots,e_d\}$ of $\mathcal{O}$. The concatenated basis $\{(e_1,0),\dots,(e_d,0),(0,e_1),\dots,(0,e_d)\}$ is an $R$-basis of $\mathcal{O}^2$. By (2), the Gram matrix has $B(e_i,e_j)$ in the upper-left block, $B(e_i,e_j)$ in the lower-right block, and zero off-diagonal blocks.

*Integrality.* Since $N \colon \mathcal{O} \to R$ (by hypothesis on $\mathcal{O}$ being an $R$-order with integral norm), $Q$ takes values in $R$. By the polar identity, $B_Q$ then takes values in $R$ as well, hence $(\mathcal{O}^2, Q)$ is an integral quadratic $R$-module.

*Conjugation.* The componentwise involution $(x,y) \mapsto (\bar x, \bar y)$ stabilises $\mathcal{O}^2$ since $\mathcal{O}$ is conjugation-stable. It commutes with $Q$ because $N$ commutes with conjugation:
$$
Q(\bar x, \bar y) = N(\bar x) + N(\bar y) = N(x) + N(y) = Q(x,y).
$$

$\square$

## Verification of hypotheses

- $\mathcal{O}$ is an $R$-order: hypothesis.
- $N(\mathcal{O}) \subseteq R$: hypothesis.
- $\mathcal{O}$ closed under conjugation: hypothesis (required for clause 4 only).

These hypotheses hold for each of the 12 explicit orders in the article's synoptic table, as listed in [unit_shell_summary.json](unit_shell_summary.json) under the `orders[*].name` keys.

## Computational support

None required for this certificate; the statement is purely algebraic. The block-diagonal Gram structure is implicit in the unit-shell enumeration of [unit_shell_summary.json](unit_shell_summary.json), which only ever uses sums of $N$-values on the two components.

## Failure modes / limitations

The proof does **not** assume associativity of $A$. Hence it covers the octonionic and Moufang cases on the same footing as the associative ones. There is no failure mode within the stated hypotheses.

## Public-manuscript status

The full proof of this certificate is reproduced in §3.2 (Theorem 1) of [Article_001_v1.tex](../../1.%20Drafts/Article_001/Article_001_v1.tex). It is **not** an internal-only result.

## Changelog

- **v1 (2026-05-17).** Initial certificate.
