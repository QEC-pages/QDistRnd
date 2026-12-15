# Agent Guidelines for QDistRnd

## Interaction Rules

- **No unsolicited code edits on questions**: When the user asks a question,
  requests an explanation, discusses architecture, or asks for advice, provide
  a clear, concise answer first. Do NOT edit code or modify repository files
  without explicit instructions from the user to proceed.
- **Clarifying questions**: If in doubt about the prompt meaning or intent, ask
  clarifying questions early to save time.

## Agent Effort

- Use high- or extra-high effort agents both for coding and for code reviews.

## Code, Formatting, and Documentation Integrity

- **Line length**: Keep existing line-length conventions in modified files
  (typically ~70-80 columns for Markdown and AutoDoc documentation prose, and
  up to ~100-120 columns for GAP source code and YAML workflows).
- **Documentation integrity**: Keep AutoDoc comments in `lib/qdistrnd.gd` and
  `lib/qdistrnd.gi`, `doc/body.autodoc`, `examples/`, `README.md`,
  `PackageInfo.g`, and extracted `tst/*.tst` examples up-to-date and consistent.
  Rebuild documentation with `gap makedoc.g` and verify there are no
  AutoDoc/GAPDoc warnings or test regressions.

## Temporary Files

- Reports, scripts, and intermediate results should all be created in the
  `scratch/` directory within the repository (ignored by git). Files in
  `scratch/` may be updated or removed as needed.

## Version Updates

When incrementing the package version, update every item in this checklist:

1. `PackageInfo.g`: update `Version` (`"X.Y.Z"`), `Date` (`"DD/MM/YYYY"`),
   `AutoDoc.TitlePage.Copyright` year range (`2021--YYYY` when the year
   changes), and `Dependencies`/`NeededOtherPackages` if requirements changed.
2. `CITATION.cff`: update `version` (`vX.Y.Z`) and `date-released`
   (`YYYY-MM-DD`).
3. Documentation and tests: run `gap --quitonbreak -A -q makedoc.g`, check
   `git status` and `git diff tst/` (commit any valid regenerated
   `tst/qdistrnd*.tst` updates), run `tst/testall.g` in both default and `-A`
   (`onlyneeded`) modes, and verify `ValidatePackageInfo("PackageInfo.g")`
   returns `true`.
4. `.zenodo.json` *(optional / historical note)*: stores `version` and
   `publication_date` (historically kept at `v0.8.5` since 2022; update only if
   intentionally refreshing Zenodo metadata).

## Release & PR Workflow (`GitHubPagesForGap` and `ReleaseTools`)

- Up-to-date clones live in sibling directories `../GitHubPagesForGap` and
  `../ReleaseTools`, and the website lives in the `gh-pages/` git worktree (use
  `../GitHubPagesForGap/setup-gh-pages` to recreate `gh-pages/` in a fresh
  clone if missing).
- For any PR / package update:
  - Run `gap --quitonbreak -A -q makedoc.g`,
    `gap --quitonbreak -A --packagedirs ".;" tst/testall.g` (plus default GAP
    mode), and `ValidatePackageInfo("PackageInfo.g")`.
  - When updating `gh-pages/` templates from `../GitHubPagesForGap`, fetch and
    merge `../GitHubPagesForGap` (`gh-pages`) into `gh-pages/`, keep
    QDistRnd's `PackageInfo.g` and `README.md` (`git checkout --ours`), and run
    `gap --quitonbreak -A -q update.g` inside `gh-pages/`.
  - For any PR preparing a release (after bumping version/date and committing
    cleanly on `main`), test the release archive locally via
    `../ReleaseTools/release-gap-package --only-tarball` (verifies clean git
    tree, runs `makedoc.g`, creates local tag `vX.Y.Z`, validates
    `PackageInfo.g`, and builds `tmp/qdistrnd-X.Y.Z.tar.gz` without pushing).
    Do not reuse an already-published version number for a non-release PR.
  - When publishing (only with explicit user confirmation), run
    `../ReleaseTools/release-gap-package --no-push` to push `main` + tag,
    publish the GitHub Release + assets, and update/commit `gh-pages/` locally
    for inspection before `git -C gh-pages push` (or omit `--no-push` to push
    `gh-pages` as well).
- Never push commits/tags or publish GitHub releases without explicit
  confirmation from the user.
