# Upload Instructions

This directory is a ready-to-upload Git repository skeleton for
`https://github.com/DCorradetti/integral-planes-unit-norm-polytopes`.

The directory is **not** initialised as a Git repository yet, because that
requires running git commands with your local credentials. The simplest
paths are below.

## Option A — One-shot upload via the GitHub CLI (recommended)

Prerequisites: the GitHub CLI `gh` installed and authenticated as
`DCorradetti`.

From this directory (`5. Varie/github_DCorradetti_integral-planes/`):

```bash
git init
git add .
git commit -m "Initial commit: reproducibility supplement for Integral Planes and Unit-Norm Polytopes"
gh repo create DCorradetti/integral-planes-unit-norm-polytopes \
    --public \
    --source=. \
    --description "Scripts and certificates for the article 'Integral Planes and Unit-Norm Polytopes' (Adv. Geom., submitted 2026)." \
    --push
```

The `gh repo create … --push` step creates the remote, sets it as `origin`,
and pushes the initial commit in a single call.

## Option B — Manual upload through the GitHub web UI

1. Visit <https://github.com/new>.
2. Owner: `DCorradetti`. Repository name: `integral-planes-unit-norm-polytopes`.
3. Description: *Scripts and certificates for the article "Integral Planes and Unit-Norm Polytopes" (Adv. Geom., submitted 2026).*
4. Public.
5. **Do not** initialise with a README, .gitignore, or LICENSE (the skeleton already provides them).
6. Create the repository, then on the empty-repo landing page click **uploading an existing file** and drag the contents of this directory in. Keep the directory structure (drag the folders `scripts/`, `certificates/`, `paper/` as folders, plus the three files at the root).
7. Commit message: *Initial commit: reproducibility supplement*.

## Option C — Standard `git remote add` flow

```bash
git init
git add .
git commit -m "Initial commit: reproducibility supplement"
git branch -M main
git remote add origin https://github.com/DCorradetti/integral-planes-unit-norm-polytopes.git
git push -u origin main
```

(Requires the empty repository to already exist on GitHub.)

## After uploading

- Add a topic on the repo's settings page: `non-associative-algebra`, `octonions`, `root-systems`, `polytopes`, `reproducibility`.
- Enable GitHub Pages from the repository **Settings → Pages** if you want to publish the README as a static site at
  `https://dcorradetti.github.io/integral-planes-unit-norm-polytopes/`. Source: `main` branch, root.
- Add a link from your existing repo `https://github.com/DCorradetti/` profile README, if any.

## What to delete from this skeleton before pushing (nothing)

The skeleton is already minimal. The only file specific to this hand-off is
`UPLOAD_INSTRUCTIONS.md` (the file you are reading). You can include or
exclude it from the commit at your discretion; it does no harm to leave it in.

## Suggested README updates after the article is accepted

When the article is accepted by *Advances in Geometry*, update the README's
"Citation" block to include the journal volume, year, and DOI, and update
`CITATION.cff` accordingly.
