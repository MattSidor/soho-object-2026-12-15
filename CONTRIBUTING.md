# Corrections and contributions

Anyone can check this work, and corrections are welcome, above all ones that weaken or overturn a conclusion.

**Found a mistake?** [Open an issue](https://github.com/MattSidor/soho-object-2026-12-15/issues). Say which sentence, number or figure is affected, and how you found it. A failing command or a short script helps.

**Want to change something?** Fork the repository, make a branch and open a pull request.

- Never edit anything in `data/raw/`. Add new raw files with their source and date in `data/raw/README.md`, then run `python code/raw_manifest.py`.
- Every number in the report should come from a script in `code/`, with its output in `results/`. Update `code/README.md` if you add one.
- Rerun the scripts your change touches, and include the changed files in `data/` and `results/`.
- Keep changes to the report's text in separate commits from changes to the analysis, and note both in `CHANGELOG.md`.
- The report is `index.html`, edited by hand. There is no other master copy.

**Ideas worth testing** are in the report under "What remains uncertain", and in the README's [known limits](README.md#known-limits).

By contributing, you agree that your work is shared under the repository's CC BY 4.0 license.
