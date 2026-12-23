# ACTIVE QNANO R6 — cumulative verification ledger
Date: 2026-12-02 KST. R1–R5 retained, four new theorem sections and one scope audit appended before references. English A4 manuscript, 58 pages.

## New proved mathematical results
- Fabrication-robust resonant single-encounter minimax: exact design and error, including infeasibility and inverse target threshold. Endpoint attainability and fixed phases, ideal bypass, orthogonal loss flags required; otherwise the box yields a conservative guarantee. For a=1,b=10001,l=.99,u=1.01, robust error in [0.0395961193862201657,0.0395961193862201658]. Threshold b/a for 1% in [161602.040397599816,161602.040397599817].
- Exact finite-input-support maximum of a dark-branch logical target projection, normalized cosine envelope and exact inverse time threshold. With a=1,x=100,T=.1, projection in [0.813086298850194796,0.813086298850194797]. Full channel error at least the complement; no claim of equality for full channel, nor compact outgoing pulse or smooth/peak-constrained optimality.
- Correlated repeated finite-ladder pump: exact extreme-pair lower bound, sine-state constructive upper bound, asymptotically optimal joint error order Theta(K^2/N^2). At N=100,K=10, necessary error >=0.0202535131927513050; sine-state joint error <=0.0596762802484931471. Basis shifts assumed exactly implemented and no reset/replenishment; not a complete multi-use minimax value. Initial support starts at K or higher.
- Rank-deficient passive finite-dimensional damping: absence of a dark Hamiltonian eigenvector iff Hurwitz iff a strict Lyapunov certificate exists; uniform robust resolvent and port perturbation bounds. Two-mode rational example P in (I/2,2I), d<=1/100 yields resolvent bound 25/6. No uniform infinite-dimensional radiation estimate inferred.
- Literature screen: Luo et al. (2019), DOI 10.1021/acs.nanolett.9b02443, reported C=12. R4 fixed-linewidth ideal stationary model then gives minimum error 13/49; not a measured gate error or a universal experimental bound. Independent 2025 hole-spin rotation study DOI 10.1038/s41567-025-02988-5 reports maximum pi-pulse fidelity 98.6%; not a worst-case diamond metric. No cross-device parameter merging.

## Executed verification
- R5 archive external SHA-256 and every file in its internal manifest passed before extraction/update. Historical R1–R5 evidence retained; no independent complete reproof or rerun of historical numerical tests claimed.
- verify_r6.py executed twice, output JSON/log byte-identical. Standard-library exact Fraction arithmetic, integer square roots, alternating rational Taylor bounds, Machin pi bounds, rational bisection, matrix identities, positive principal minors and outward decimal rounding. No specialist external solver required; no GitHub upload or execution, no Deepnote. No formal proof assistant or physical FEM/ab-initio verification claimed.
- Three-pass pdfLaTeX build, 58 A4 pages rendered with pdftoppm and all contact sheets inspected. No new overfull boxes; inherited 0.11154 pt overfull hbox remains. Historical status and README retained. No priority claim.

## NOT CLOSED — actual full platform
1. Specific material microstructure and tensor/dispersion/bath/aging parameters remain unsupplied and uncertified. Literature values are independent experimental anchors only.
2. Full-chip Maxwell/electromechanical/thermal geometry, boundaries and radiation/port realization, microscopic-to-mode residuals and source/detector interfaces remain uncertified.
3. Real source/spin/storage/control/routing/detection/initialization, fatigue, fabrication ranges and actual full-cycle work/cooling/reset budgets remain unsupplied.
4. Global hardware-constrained optimum and 100% fidelity/energy efficiency of a complete physical processor remain NOT CLOSED. R6 only establishes stated model results. Synthetic rate pairs, tolerance boxes and ideal control were selected to demonstrate the theorems, not to claim hardware feasibility.
