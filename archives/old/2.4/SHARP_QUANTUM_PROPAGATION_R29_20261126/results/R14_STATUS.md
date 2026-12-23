# R14 Proof and Reproducibility STATUS

**Reference date (KST):** 2026-11-23. **Author:** Han Jae Jun, Chungnam National University. **Cumulative:** R01--R14.

| Scope / assertion | Status | Evidence |
|---|---|---|
| R14.1: trusted quality-flagged phase-Bell instrument and exact input-output visibility | CLOSED in defined model | CPTP state preparation + Bell phase-error composition + Lindblad phase semigroup; R14 module |
| R14.2: label-conditioned renewal probability, duration, expected distillable ebits | CLOSED in defined protocol | First nonempty event law, independent Bernoulli stopping, flagged phase-Bell distillation converse |
| R14.3: global optimum among all label-dependent cutoff vectors | CLOSED | Necessary and sufficient seven applicable marginal inequalities; fractional-programming proof |
| Global optimum among all causal history-dependent randomized retain/discard decisions | CLOSED in restricted action class | Conditional benefit-minus-time argument; all other actions explicitly excluded |
| Global throughput of synthetic 4-class configuration | INTERVAL-CERTIFIED in defined model | Outward-rounded high-precision mpmath interval arithmetic over seven strict inequalities |
| Global optimum ignoring available quality labels | INTERVAL-CERTIFIED | Independently verified common-within-link cutoff switch certificate |
| First-acceptance generating function and physical-time transform | CLOSED | Direct geometric first-event conditioning and renewal identity; rational cross-check |
| Rational renewal, symbolic PGF, Bellman DP, interval comparisons | PASS | source/verify_r14_quality_aware.py; 10,033 checks |
| R01--R13 prior verification scripts rerun | PASS 15/15 | results/r14_reruns/*.log; includes previously timed-out R07 graph-noise |
| A4 page size and clipped text | PASS | 95/95 portrait A4; PyMuPDF bounding boxes; rendered page spot-check |
| Modular LaTeX compile | PASS | source/main.tex; two pdflatex passes |
| Standalone expanded LaTeX source compile | PASS | 95 A4 pages; three pages have minor paragraph/ToC reflow, with no missing theorem text |
| R01--R13 prior source proof modules retained | PASS | All predecessor .tex modules carried without editing |
| Real-device quantitative validation, general many-link optimal scheduling | NOT CLAIMED | No OEM/sensor readouts, multiplexing, swap errors or non-Markovian baths |

## Certified R14 synthetic instance

- Inputs qA=3/10, qB=1/5, Delta=1/1000 s, latency=1/2500 s, output dephasing 80/s.
- A labels: (good, poor), probabilities (1/2, 1/2), visibility (1,47/50), dephasing rates (50,450)/s.
- B labels: (good, poor), probabilities (13/20,7/20), visibility (1,24/25), dephasing rates (20,300)/s.
- Optimal K_A=(4,0), K_B=(18,1); rate 88.1406388187677 ebit/s.
- Best quality-blind policy K_A=1,K_B=11; rate 77.9106792644769 ebit/s.
- Synthetic quality-flag gain 13.13036884%; no-reset reference 65.48984621 ebit/s.
- Strict outward interval comparisons and numeric/interval metadata: results/r14_verified_results.json.
- No claim that the herald quality labels can be extracted for free from an arbitrary uncharacterized device. They are explicit success-instrument outcomes.

## Historical priority and limitations

The general themes of finite-memory quantum repeater cutoffs, adaptive quality-aware scheduling, and Markov decision process policies predate R14. See the cited 2021 Quantum, 2023 npj Quantum Information and 2024 Physical Review Applied works. The exact four-class synthetic certificate is model-specific and does not establish practical experimental supremacy. Numerical matrix tests are not substituted for analytic proof.
