# Macroscopic Quantum Optomechanics R8 (cumulative)
12 December 2026 KST. English A4 manuscript, 91 pages, 61 numbered sections. All prior proof sections retained. R8 adds a distinct hybrid force-controlled candidate at the R7 mass and separation target, not a validated replacement device.

## Files and reproduction
- `main.pdf`, `main.tex`: current cumulative paper, all LaTeX inputs included.
- `r8_blueprint.tex`, `r8_design.json`: functional circuit, exact ideal current-sheet benchmark and design targets. The final numerical check follows the blueprint; the later preparation example is explicitly identified.
- `r8_extension.tex`: six theorems and two propositions, proofs, numerical results and limitations.
- `verify_r8.py`, `r8_results.json`, `r8_results.tex`, `r8_run.log`, `r8_visibility.pdf`, `r8_trajectory.pdf`: executed local exact-rational assertions and separate floating checks.
- `STATUS.txt`: current scope, outstanding physical obligations and design failures. `r8_baseline_hashcheck.log`, `r8_inherited_recheck.log`, `r8_build.log`: actual validation logs. Historical R7 README, STATUS, hash manifest and abstract retained separately.

Verify `sha256sum -c SHA256SUMS.txt` before changing files. Install pinned Python dependencies in `requirements.txt`; run `python verify_r8.py` in the extracted directory. The rational directed-decimal strings in JSON bound the key quantities without relying on binary floating-point rounding. Prior scripts `verify.py`, `interval_verify.py`, `verify_r2.py` through `verify_r7.py` were separately rerun, all exit 0. Reproduce them in a separate copy to preserve the historical output bytes. Compile `main.tex` with pdflatex twice or until references settle. No external solver, GitHub run, or experiment occurred. No total physical efficiency or unrestricted solution is claimed.
