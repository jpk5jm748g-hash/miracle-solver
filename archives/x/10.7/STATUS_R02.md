# QRNG–GTSM R02 — final verification ledger (2026-11-30 KST)

CLOSED means a mathematical obligation has been established in its explicitly stated domain; it never means that laboratory assumptions have been measured. R02 retains R01's proofs as historical baselines in the cumulative manuscript.

| Obligation | R02 status |
|---|---|
| Bell constraints, min-entropy and conditional von Neumann entropy | CLOSED in the quantum causal model; sharp single-round guessing result and imported CHSH entropy theorem |
| Exact polynomial tangent and centered EAT extension | CLOSED; analytic rational proof and exact arithmetic |
| Finite blocks with arbitrary inter-round quantum memory | CLOSED in the EAT model; no iid adversary assumption |
| Finite design optimization | CLOSED for 3,200 declared pairs, fixed block length and budgets; not all protocols |
| Fixed seed scheduler | CLOSED for the exact dynamic-programming reference and TV bound; full-scale efficient implementation OPEN |
| Quantum-proof short-seed extractor | CLOSED as an imported existence/construction theorem; full-scale production implementation OPEN |
| Toeplitz alternative | CLOSED analytically; 2,380 exhaustive small convolution comparisons; timing, memory and side-channel certification OPEN |
| Trial record verifier | CLOSED for specified structural tests only; hardware authenticity and timing OPEN |
| Ring coupling | CLOSED for the stated switched single-pair model, including uniform low-gain error and exact unique optimum |
| Resource-scoped rate/energy frontier | CLOSED for jointly attainable independent caps and stated energy model; actual cap measurements OPEN |
| Universal absolute hardware optimum | Not defined without resource constraints; no resource-independent maximum bits/s |
| Public benchmark | Primary publication and repository metadata verified; 3,435.92 MB data/code archive not acquired or reanalyzed |
| Laboratory implementation | OPEN: actual Bell record, causal isolation, source loss, seed provenance, power, extraction throughput, adversarial leakage |

## Exact results
- n = 10^10; gamma = 27/2000; s0 = 263/100; test wins = 113234991.
- k = 6263155617; output = 6263154593; setting seed = 1342737093; extraction seed = 20000000; net = 4900417500 bits on acceptance.
- Abort-weighted security error < 2^-37; honest abort <= 2^-80 in the independent ideal-schedule model; schedule TV < 2^-127.
- Exact local Python 3.13.5 run PASS. All 3,200 candidate values calculated via integer/rational operations. Finite decoder tests: 1,024 seeds each. See verification_r02.json.
- R01 Deepnote runs preserved; not new R02 external validation.
- GitHub private repo metadata access succeeded, but the connector has no workflow-dispatch action. No private runner quota verified, no commits, no workflow run, no public disclosure. External solver not required for the analytic rational proofs. Supplied workflow is a template, not an executed job.
- PDF: 20 pages A4, compiled twice and rendered all pages; contact sheets inspected.

## Design choices / limitations
Retained R01 model efficiencies eta=.99 and v=.98 (not measured), n=10^10, security exponents 40. Selected polynomial truncation 16, rational ln2 upper bound, gamma and tangent grids, tail exponent 56, seed margins, and switched-ring/capacity models for transparent proof and resource accounting. Public benchmark is a different protocol. No actual random bits or energy measurements were created; no private or public repository data were mutated. All numerical outputs are theoretical design certificates.
