# R03 public GitHub Actions, 2026-12-01

Public repository: jpk5jm748g-hash/miracle-solver. Existing branch public-benchmark/cs-apv-table-2021; no merge to main, no unpublished manuscript or private research uploaded. Standard ubuntu-latest runners, no larger paid runner. Generic publicly known Cs model only.

1. Contracted and augmented ionic four-component response: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46564004759 . Commit 4f78a21e9ba3e957827da7ae13773d827ce20f99, job 142358283787. Source blob 5418cf474201c623563821d51c9d50d69fc208d2 (local git hash-object matches). PySCF 2.8.0, NumPy 2.4.6, SciPy 1.17.1 specified in install step; installation succeeded; Python 3.11 selected. Eight-minute job limit. Concluded CANCELLED after the first case converged and printed the JSON response; augmented case did not finish. data/cs_dhf_github.json transcribes the actual RESULT output. Key raw log lines:

```
2026-12-01T02:57:33.5632689Z converged SCF energy = -8051.57081863539
2026-12-01T02:57:33.5642878Z s_virtuals [(158, -0.1312017351768503, 0.9999915318107722), (159, -0.13120173517321065, 0.9999915318107698), (186, 0.3722132113471897, 0.9998811514774751), (187, 0.37221321136658836, 0.9998811514774756)]
2026-12-01T02:58:01.3591691Z ##[error]The operation was canceled.
```

2. Compact four-component independent test: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46564458572 . Commit b808cb0ee923f0dc65ae0747a9f5446e3c810f79, job 142359805431. Source blob 3511dad83c5650b3cf1994e3788b8b5785089535 (local git hash-object matches). Same pinned solver versions; five-minute job limit. Concluded CANCELLED, no converged output obtained. Raw log: `2026-12-01T02:58:41.4509550Z ##[error]The operation was canceled.`

Both job conclusions and decoded logs retrieved. The first case is a successful finite-basis SCF and response subcalculation, not a successful full workflow or a physical 7s APV prediction. The positive second s-like orbital is a pseudostate. The numerical result has no full correlated basis/excitation uncertainty certificate. Historical R02 successful runs remain documented separately in GITHUB.md. No new external result is claimed beyond these verified outputs.
