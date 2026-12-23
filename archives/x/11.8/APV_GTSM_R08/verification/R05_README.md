# APV–GTSM R05 cumulative authority
3 December 2026 (KST). Han Jae Jun, Chungnam National University.

- `APV_GTSM_R05.pdf` / `.tex`: English cumulative article, A4, 34 pages; includes prior R01–R04 and R05. Main LaTeX source depends on included `data/` files; extract the full ZIP before compiling.
- `code/`, `data/`: prior computations, new scalar-X2C EOM-EA-CCSD spectra, exact/numerical local regressions, spectral summary, and vector optical/electronic blueprint. `code/workflows/` contains matching GitHub workflow inputs. `verification/github_r05/` stores the original downloaded artifacts and stdout. Old initial-failure scripts/logs remain for audit, not final production.
- `verification/STATUS.md` and `verification/GITHUB_R05.md`: scientific limits and external provenance. Historical ledgers retained.
- Local reproduction: `python code/r05_local.py`, `python code/r05_spectral_summary.py`, `python code/r05_blueprint.py`. For the specialist computations, use GitHub runner workflows and pinned `code/requirements_r05_github.txt`, run in writable output directory. Do not use the initial failing NumPy 2.4.6 environment. No Deepnote needed.
- Build twice from root: `pdflatex -interaction=nonstopmode -halt-on-error APV_GTSM_R05.tex`. Verify `sha256sum -c SHA256SUMS.txt` before changing any files. Data and code in the same package; manuscript not uploaded to a public repository.
- Overall physical research NOT CLOSED: complete spinorial weak response and full matching, actual nuclear and hardware uncertainty remain open.
