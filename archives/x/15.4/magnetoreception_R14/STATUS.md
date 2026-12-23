# Quantum Magnetoreception R14 — 14 December 2026 KST

## Authority and preservation
- R13 archive external SHA-256 `5002c68e89997d9216000ae341a03708e5ecc2da0d2c6284832e9caf5335cabc` matches the R13 manifest. All R13 internal manifest entries passed before editing. The mounted separate R13 PDF hash `77d58db6ef2aaa33e8e91db812aff35a2ef4a9ff47cabc80fb46f5eb7cdb4d2e` differs from its external recorded hash `6571d67df61f419de0e45475a68d9a04325a807b97cf7d639924f14e49fcdb34`; the verified cumulative archive was used as authority.
- R13 internal manifest and status are kept historically. Prior numerical sources, candidates, outputs, certificates, historical logs and drawings are preserved; the cumulative manuscript and status are updated. Inherited author and affiliation not independently authenticated.

## R14 results and limits
- Adaptive support completion: original eight-nucleus 3456-dimensional proxy and reaction rates unchanged. Seven selected fourth-order nuclear support sectors (masks 240,135,153,149,177,180,212); 266592 retained coordinates and 2103552 complete residual coordinates, including all possible fifth-order neighbors. Four 70-iteration CG corrections stopped at iteration cap, not tolerance. Exact integer/rational certificate and a frozen-input recheck agree on all residual forms and endpoints. Contrast [-0.17044392630738311, 0.1700797342952922], width 0.3405236606026753; about 7.76% smaller than R13. This includes zero; original-lifetime integrated contrast sign remains OPEN. No full degree-four or full Liouville solve.
- Coupled 3-axis reference linear control: imaginary-axis exclusion and positive-definite inductance homotopy theorem. Exact rational lower real-part margins 26.3118333333, 29.267850, 32.2713681818 ohm. Prescribed 0.5 A, 0.5 A/s trajectory voltage demand <=20.973004 V (outward-rounded); not a general nonlinear bound. 104 sampled linear coupled cases and 104 saturated ramp cases; max sampled voltage 20.8995778 V, max sampled current 0.500030785 A (slight nominal overshoot, below modeled trip), endpoint current error 4.48871e-10 A. No vendor SOA/PCB certification.
- ABBA constant and linear additive common drift cancellation; sharp curvature bias <= M h^2. Independent bounded-observation wrong-sign error bound and conservative rational sample-count calculation for the R13 reduced proxy only. Calibrated factorial H^T H=4I, singular value >=2-epsilon, inverse error bound; 1000 synthetic stress tests. No measured optical gain, neural gain or native interventions. R14 four-sheet blueprint is an engineering reference, not fabrication release.

## Actual GitHub external solver execution
- Public repository `jpk5jm748g-hash/miracle-solver`; added `.github/workflows/public-coupled-rl-spice.yml` on main. Standard public ubuntu-latest runner, generic publicly shareable RL benchmark only. No unpublished manuscript, project-specific parameters or native molecular inputs uploaded. No private runner or Deepnote used.
- Commit `af494d3c59d402ca22333aa6ba6efe0ec1de9eb9`; Run ID `49197473859`; Job ID `151346805790` completed successfully; Artifact ID `16710478944` (72864 bytes); ngspice 45.2. Retention 90 days requested and metadata expiry `2027-03-14T02:18:08Z` confirmed. Original artifact digest `65fd05ad540ff341c1f3d0f0c11be70763432693e1965d88d8b98979596d9125` matches GitHub metadata; all nine internal manifest entries verified. Artifact raw ZIP and all original extracted files are retained in this cumulative package, including exact workflow, generic circuit, solver version, environment, raw 5021-row time series and solver log. Full runner setup log beyond preserved solver log not separately archived.
- Generic final current [0.1,0.1,0.09999999] A, endpoint error about 1e-8 A vs 1e-6 A target; independent state-space comparison of all raw time rows max current difference 4.6835743734e-6 A. Matrix-exponential cross-check 1.50713e-13 state-coordinate difference. Generic regression PASS only, not R14 vendor-specific SPICE qualification. The workflow was actually executed and the original outputs downloaded; no future delivery promised.
- R13 private project-specific workflow remains unexecuted; private free quota and native vendor models not verified. Actual PCB routing, vendor SPICE, distributed FEM/thermal hotspots, clamp SOA and measured calibration remain OPEN. The public runner was used only for a generic solver benchmark.

## Biological boundary
- 2025 14-nucleus study: original 19060 frames at 50 ps and complete authentic time-dependent hyperfine/dipolar tensors remain unavailable. Publisher supplement DOI access failed in this revision. Public MolSpin software source is not native input data. DOI 10.1021/acs.jpcb.5c01187. 2026 perspective DOI 10.1021/acs.biochem.6c00516 rechecked. Prior turtle cross-file source discrepancies not reconciled. No real protein, neural, animal or manufactured instrument observation. Overall biological mechanism NOT CLOSED.

## Reproduction (from this directory)
```
sha256sum -c SHA256SUMS.txt
python r14_adaptive.py 70 60000
python r14_adaptive.py --verify
python r14_coupled.py
python r14_readout.py
(cd r14_ngspice_original && sha256sum -c SHA256SUMS.txt)
python r14_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
Candidate recomputation may change floating bytes; exact verification of the supplied frozen arrays is independent of the approximate solver. R14 preserves solver and verification logs including failed preliminary LaTeX build, corrected in the final compilation. No unsupported biological closure claim.
