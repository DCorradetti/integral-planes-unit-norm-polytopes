# Upload Instructions (PowerShell + git, no `gh` required)

## Current local state

The repository skeleton in this directory is **already initialised** and the
files **already committed** to the local `main` branch. The remote `origin`
points to `https://github.com/DCorradetti/integral-planes-unit-norm-polytopes.git`.

You can verify with:

```powershell
git -C "I:\O meu disco\SCIENZA\(2026) Z0517 Polytopes and Integral Systems\5. Varie\github_DCorradetti_integral-planes" status
git -C "I:\O meu disco\SCIENZA\(2026) Z0517 Polytopes and Integral Systems\5. Varie\github_DCorradetti_integral-planes" log --oneline
git -C "I:\O meu disco\SCIENZA\(2026) Z0517 Polytopes and Integral Systems\5. Varie\github_DCorradetti_integral-planes" remote -v
```

The only step left is the **push** to GitHub, which requires the remote
repository to already exist (since `gh` is not installed locally to create
it from the CLI).

## Final step: create the empty repo on GitHub, then push

### A. Create the empty repository on GitHub (web UI, ~30 seconds)

1. Open <https://github.com/new>.
2. Owner: `DCorradetti`.
3. Repository name: `integral-planes-unit-norm-polytopes`.
4. Description (paste verbatim):
   > Scripts and certificates for the article *Integral Planes and Unit-Norm Polytopes* (Advances in Geometry, submitted 2026).
5. Visibility: **Public**.
6. **IMPORTANT**: leave the *Initialize this repository* checkboxes **unchecked** (no README, no .gitignore, no LICENSE) — the local repo already has these and the push will fail if the remote has different initial commits.
7. Click **Create repository**.

### B. Push from PowerShell

Open PowerShell, then run **either** of the following:

**One-liner (recommended):**

```powershell
git -C "I:\O meu disco\SCIENZA\(2026) Z0517 Polytopes and Integral Systems\5. Varie\github_DCorradetti_integral-planes" push -u origin main
```

**Or cd then push:**

```powershell
cd "I:\O meu disco\SCIENZA\(2026) Z0517 Polytopes and Integral Systems\5. Varie\github_DCorradetti_integral-planes"
git push -u origin main
```

If you have not authenticated git for GitHub on this machine, the first
push will pop a Git Credential Manager browser dialog asking you to sign in
as `DCorradetti`. Approve it; the credential will be cached for future
pushes.

## What went wrong the first time

The earlier instructions used bash-style line continuation `\` at end-of-line.
PowerShell uses backtick `` ` `` for line continuation, not backslash. The
correct multi-line PowerShell form would be:

```powershell
gh repo create DCorradetti/integral-planes-unit-norm-polytopes `
    --public `
    --source=. `
    --description "Scripts and certificates for the article 'Integral Planes and Unit-Norm Polytopes' (Adv. Geom., submitted 2026)." `
    --push
```

Note the backticks at end of each continued line. **This still requires `gh`
to be installed**, which is not the case on this machine. If you want the
one-shot `gh` flow in the future, install it with
`winget install GitHub.cli`, then run the block above.

## After uploading

- Add topics in **Settings → Topics**: `non-associative-algebra`, `octonions`, `root-systems`, `polytopes`, `reproducibility`, `coxeter-groups`.
- Optionally enable GitHub Pages (**Settings → Pages**, source: `main` / root) to serve the README at
  `https://dcorradetti.github.io/integral-planes-unit-norm-polytopes/`.

## When the article is accepted

Update the README's "Citation" block and `CITATION.cff` with the journal volume, year, and DOI.
