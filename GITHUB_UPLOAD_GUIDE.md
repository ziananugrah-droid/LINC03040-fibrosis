# Publish repository on GitHub

1. Verify and review all repository files, especially `notebooks/` and recovered scripts. Remove any identifiers, tokens, local paths, or unauthorized content.
2. Create a new EMPTY repository at https://github.com/new named `LINC03040-fibrosis` (do NOT select an initial README, license, or .gitignore).
3. Install git if necessary. In Terminal, `cd` to the unzipped upload-ready folder.
4. Run `git init && git branch -M main && git add . && git status --short`.
5. Review the staged files. Only if appropriate, run `git commit -m "Initial reproducible LINC03040 analysis release"`.
6. Run `git remote add origin https://github.com/YOUR_USERNAME/LINC03040-fibrosis.git`.
7. Run `git push -u origin main`. GitHub authentication requires your account; use your configured credential manager or `gh auth login` (never paste a token in chat).
8. Open the repo URL and verify README and files are visible.

Keep the repository private until manual privacy, licensing and provenance review is complete. The original raw and processed matrices are intentionally excluded; download directions and references should be provided for reproducibility.
