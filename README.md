# Integral Planes and Unit-Norm Polytopes

Reproducibility supplement for the article

> *Integral Planes and Unit-Norm Polytopes*

by D. Corradetti, submitted to *Advances in Geometry* (2026).

This repository contains the exact-arithmetic scripts and the analytic
certificates that back the cardinality, root-shell, no-splitting,
principal-fibration, and rank-obstruction claims of the article.

## What the article proves

The article introduces the *integral plane* $\mathcal{O}^{2}$ over an
integral order $\mathcal{O}$ in a real composition algebra, with the natural
quadratic form $Q(x,y) = N(x) + N(y)$. It develops:

- a **uniform classification** of unit-norm polytopes for ten
  crystallographic and two non-crystallographic orders, recovering the
  orthogonal-direct-sum root systems $2A_{1}$, $A_{2}{\oplus}A_{2}$, $4A_{1}$,
  $D_{4}{\oplus}D_{4}$, $16A_{1}$, $E_{8}{\oplus}E_{8}$ (crystallographic) and
  $H_{2}{\oplus}H_{2}$, $H_{4}{\oplus}H_{4}$ (over $\mathbb{Z}[\varphi]$),
  with classical-polytope realisations including the 16-cell, 24-cell,
  600-cell, and Gosset polytope $4_{21}$;

- a **rank-obstruction theorem**: by a purely Coxeter-theoretic argument,
  every indecomposable non-crystallographic root-shell system over
  $\mathbb{Z}[\varphi]$ has rank $\le 4$. As a corollary, no full-rank-$8$
  indecomposable golden octonion order exists. This unconditional result
  closes a question that recent papers had only addressed by bounded
  computational searches;

- a **finite principal fibration** on the balanced shell, valid both in
  the associative case (subgroups of the unit loop) and in the alternative
  Moufang case via Artin's two-generated associativity, applying in
  particular to the Coxeter–Dickson Moufang loop $M_{240}(E_{8})$.

## Repository contents

```
.
├── README.md                 # this file
├── LICENSE                   # MIT License
├── CITATION.cff              # citation metadata (citation file format)
├── .gitignore                # Python cache files and editor scratch
├── paper/
│   └── main.tex              # full LaTeX source of the manuscript
├── scripts/
│   ├── script_unit_shell_summary_v1.py
│   └── script_hopf_image_v1.py
└── certificates/
    ├── Certificate_C1_plane_quadratic_module_v1.md
    ├── Certificate_C2-C5_axis_shell_v1.md
    ├── Certificate_C10_C11_hopf_fibres_v1.md
    ├── Certificate_C13_rank_obstruction_v1.md
    ├── unit_shell_summary.json
    └── hopf_image_v1.json
```

## Running the scripts

Requirements: Python 3.8 or later. No external packages — the scripts use
only the standard library (`fractions`, `itertools`, `json`, `hashlib`).

From the repository root:

```bash
python scripts/script_unit_shell_summary_v1.py
python scripts/script_hopf_image_v1.py
```

Each script writes a fresh canonical JSON file into `certificates/`
overwriting the version checked in here, and prints a human-readable
log to standard output. All arithmetic is exact: integer arithmetic over
$\mathbb{Z}$, custom $\mathbb{Z}[\varphi]$ arithmetic for the icosian case,
and exact `Fraction`-coordinate octonion multiplication for the
Cayley–Graves case. Floating-point appears only in optional visualisation
or sanity-radius checks.

For the optional smoke test that skips the heavy Wilson Moufang enumeration:

```bash
python scripts/script_hopf_image_v1.py --quick
```

## What the certificates contain

| Certificate | Statements covered |
|---|---|
| `Certificate_C1_*` | Integral plane is an integral quadratic $R$-module (Theorem 3.1 of the paper). |
| `Certificate_C2-C5_*` | Axis inclusion, no-splitting criterion, root-shell doubling, free-sum convex hull (§3.3–3.4 of the paper). |
| `Certificate_C10_C11_*` | Finite principal fibration, associative and Moufang cases via Artin (§7.4–7.5). |
| `Certificate_C13_*` | Rank obstruction theorem and corollary closing the rank-8 golden octonion question (§6). |
| `unit_shell_summary.json` | Canonical computational output: cardinalities, axis-shell sizes, no-splitting flags, principal-fibration fibre profiles. |
| `hopf_image_v1.json` | Canonical computational output: algebraic Hopf map norm identity verification, Hopf-image multiplicity profile per order. |

## Citation

If you use this code or certificates in a published work, please cite the
article:

```bibtex
@article{Corradetti2026IntegralPlanes,
  author    = {Daniele Corradetti},
  title     = {Integral Planes and Unit-Norm Polytopes},
  journal   = {Advances in Geometry},
  year      = {2026},
  note      = {Submitted}
}
```

A machine-readable citation file is provided in `CITATION.cff`.

## License

The scripts and certificates in this repository are released under the
**MIT License** (see `LICENSE`). The LaTeX source `paper/main.tex` is also
included for the convenience of readers wishing to compile the article
locally; usage rights for the article itself are governed by the journal
agreement once accepted.

## Related work

- D.~Corradetti, *Non-crystallographic systems of integers over composition
  algebras*, arXiv:2605.15075 (May 2026). The present article subsumes the
  bounded computational searches reported there by the unconditional
  rank-obstruction theorem.
- J.~H.~Conway and D.~A.~Smith, *On Quaternions and Octonions* (A K Peters,
  2003) — Coxeter–Dickson integral octonions and the Moufang loop $M_{240}(E_8)$.
- R.~A.~Wilson, *Octonions and the Leech lattice*, J. Algebra **322** (2009),
  2186–2190 — twisted multiplication on $E_8$ integer octonions.

## Contact

Daniele Corradetti
Grupo de Física Matemática, Instituto Superior Técnico
Av. Rovisco Pais, 1049-001 Lisboa, Portugal
[danielecorradetti@tecnico.ulisboa.pt](mailto:danielecorradetti@tecnico.ulisboa.pt)
[github.com/DCorradetti](https://github.com/DCorradetti)
