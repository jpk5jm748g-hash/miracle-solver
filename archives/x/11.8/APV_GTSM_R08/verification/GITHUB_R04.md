# R04 external solver ledger — 2 December 2026 KST
Repository: `jpk5jm748g-hash/miracle-solver`; public branch `public-benchmark/cs-apv-table-2021`. Only generic public Cs model and workflow code were registered. No unpublished manuscript, author identity, or private research data was uploaded. No Deepnote run in R04. Standard ubuntu-latest runner, two threads, 4 min timeout, no paid hardware requested. Python 3.11.18, PySCF 2.8.0, NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0.

| Stage | Run / job | Commit | Conclusion |
|---|---|---|---|
| Trapezoid radial Dirac | [46781474606](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46781474606) / 143120501111 | `478a6388012cfe71c9d235bf194d8a7c3fc5ca22` | success |
| Initial Simpson diagnostic | [46781811886](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46781811886) / 143121651685 | `68562081ba0cba8d1f93bb7aff707f9572cd2924` | success, diagnostic bug |
| Corrected Simpson diagnostic | [46782089858](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46782089858) / 143122606771 | `d645e29171ed4f54b8e6126e6cd1756ba9f06f69` | success |

Source Git blob SHA-1, independently matched locally with git hash-object:
- `code/cs_central_dirac.py`: `5019284b81cc7dfb2f5bc5ce6838b5d86ee437f8`
- `code/cs_central_refined_initial.py`: `8646c3d4de240d35cd38551c2d492845b9b72dee`
- `code/cs_central_refined.py`: `e003406d4f1fa7951e05559e9312fcbaa251c519`

All three downloaded artifact ZIPs were verified against GitHub metadata SHA-256 before extracting their original JSON and stdout log. Original ZIPs need not be duplicated in slim archive; extracted bytes retained.
- 15555873656: `782fd208486d8ebbdc11353b2c1ba3f8e844ec84228ddc4f23f4cb4c145e02fd`
- 15557317271: `0862a307b23107092f9b1a9776af22609be14893729cafeebac0a1cd376ae076`
- 15557292141: `0f20394fa84a1fad3399125bda9e5a4341b0d5a1cd4c5ebaa4f868f3870e11c3`

The initial strong residual mistakenly applied the kappa/r contribution twice in its lower component; eigenproblem unchanged. Fixed intermediate variable, reran all cases, retained bad diagnostic with explicit initial label. Floating point eigenpairs and amplitudes vary slightly between runs; initial residual values must not be used. The corrected runs did not compute complete neutral-Cs Dirac-Coulomb RCCSDT. The direct model neglects exchange and core polarization and uses scalar-X2C AO density without a picture-change correction. It has a 33% transition-energy discrepancy from NIST, so no precision physical APV extraction is authorized. No solver result is implied by an unexecuted input.
