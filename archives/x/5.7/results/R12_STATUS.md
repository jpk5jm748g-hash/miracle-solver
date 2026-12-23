# R12 cumulative validation ledger — 1 December 2026 (KST)
Han Jae Jun | Chungnam National University

## Provenance and actual work
R11 source archive SHA-256 ff09bb6338a62db708d49ec75612fe8302fe0b465185f4efe3f95b181faa8ebb; all 141 payload hashes verified before editing. Previous status preserved in results/R11_STATUS.md. No claim that earlier proofs or all historical programs were freshly revalidated. New programs executed: optimize_r12_control.py (two iteration caps), certify_r12_control.py (all exact assertions pass), replay_r12_control.py (independent DOP853 ledger), verify_r12_bulk.py (exact local CAR and algebra tests), verify_r12_experiment.py (transcribed external data and numerical multistart fits). Public GitHub runs 46586992304 and 46587393870 succeeded, after run 46586703245 failed on missing values. No specialized external solver was necessary; public-data access used GitHub due to local DNS restriction. No private research repository changes.

## CLOSED within stated mathematical scopes
* Full unprojected homogeneous centered HH: finite-fraction doping penalty, two-sided virtual-defect density estimate at specified conditions, adjacent-sector charge-gap UPPER bound and cubic-symmetrized optical-contact/instantaneous phase-step work lower bound. The analytic proofs use the R11 hopping/form estimates. Local exact CAR algebra executed; infinite-volume statements are analytic. Neither an adjacent-sector lower gap nor a cyclic Gaussian absorption theorem follows.
* Full Gaussian preparation with integrable tails, outgoing state, subsequential stationary Cesaro limits under stated homogeneous local-dynamics and finite-frequency oscillator hypotheses; fixed positive Abel resolution response along subsequences. Not a uniqueness or regular dc theorem.
* Four-site control upper witness: exact field cost 18753041771042935893407553109780554999/12500000000000000000000000000000000000. Interval state error <=1.703e-11, target error <=3.504e-8, kinetic excess <=.018980124. Independent double-precision work-ledger residual 1.2515e-12. Global bracket .111 <= F_* <= 1.50024334168344. Optimizer did not certify convergence; interval checker independently verifies feasibility.
* Public VO2 sampled optical threshold/recovery audit: actual data processed using source article's criterion -1.95 at 2 eV. Five of ten sampled conditions cross; censoring and missing terminal delays preserved. The sensitivity +/-0.10 is not an error bar. Paired-angle baseline reconstruction is a numerical internal consistency check, not a certified inversion or an independent experimental replication.

## OPEN original targets
1. Uniform positive adjacent-sector gap of the original nonzero-hopping 3D full HH model. Finite-density bounds do not resolve delta=1/V; order-one virtual correlation-energy differences remain unbounded from below.
2. Positive regular dc density and a suitable stationary spectral representation of the actual Gaussian-prepared bulk state. Existence of stationary averaged subsequences is proved but no unique asymptotic state or regular positive dc transport.
3. Exact global control optimum and full Maxwell incident-power optimum. The interval remains nondegenerate; 120-interval search is not exhaustive.
4. Calibrated material prediction of transition/recovery, intrinsic film conductivity, microscopic parameter identification, physical uncertainty and low-frequency/structural validation. The optical threshold reproduction and local baseline fit are real-data advances, but no calibrated slab inversion is claimed.

## Production validation
72 A4 pages; final LaTeX compile had no overfull or unresolved-reference warnings; all pages rendered and text-block edge scan passed. Source, codes, logs, public summary data and figures included; raw external data via DOI and successful run links. Previous scripts and datasets preserved. The final manifest checks every payload except itself.
