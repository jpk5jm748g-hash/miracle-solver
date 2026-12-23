# QST manuscript / Science strategy audit supplement — 2026-12-11

Original reviewed archive: QST_Quantum_Uncertainty_Final.zip (175 entries; 331-page PDF). This is a separate audit supplement, not a replacement manuscript. The original is unmodified.

- replay_audit.py: restores historical script names only inside temporary copies; replays all 27 tests independently.
- replay_results.json: actual local replay log; 27/27 scripts returned success after name mapping. Does not certify every proof or hardware.
- measurement_extension.md: analytical rank-one instrument symmetrization extension, proof, assumptions, sample counts and priority limitations.
- check_extension.py / extension_results.json: local numerical cross-check and Mathieu comparison.

Run with Python, NumPy, SciPy and original numerical dependencies. No external solver or experimental dataset used. The randomizer certificate concerns an actively transformed instrument, with trusted controls/verification, not the original unmodified hardware. The analysis does not establish a Nobel-level discovery, universal physical performance, or journal acceptance.
