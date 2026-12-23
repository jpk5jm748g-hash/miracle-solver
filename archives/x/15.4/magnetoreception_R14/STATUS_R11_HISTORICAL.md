# R11 cumulative research ledger — 3 December 2026 KST

## Authority and integrity
- R10 cumulative ZIP SHA-256 `db95b1278b1c87b7d06fcc5abc857e3b1d2a6ff8b080458d68982e81145b3fb6` matched the external manifest. All internal entries passed `sha256sum -c` before modification. The standalone R10 PDF (`ea98f1e37234f6758899fb1420d018e30f1f91d40a346c2cf83bd6cee2d55970`) and blueprint (`33e58eb8972fda320235ffbfbac631759e46bcd16e5b57823abfeb9633ff2c4c`) differed from the recorded external hashes. The verified ZIP was used as authority, with inherited manuscript text, code, plots, observations, frozen Hamiltonians and certificates retained. R10 manifest and ledger preserved as historical files, not current checksums. The manuscript authorship and affiliation are inherited, not independently authenticated.
- R11 compiled twice to 67 A4 pages, 32 bibliography items and the revised coil figure. Rendered the affected ending pages and separate blueprint; no overfull boxes, undefined references or fatal errors in final compile. No prior PDF duplicated in the cumulative archive.

## New mathematical/computational results
- CLOSED (declared model): third-order nuclear support calculation, 208128 real Hermitian coordinates; all 1227168 residual coordinates included, approximately 9.5 million transfer nonzeros per direction per generator. Four LSMR candidates, 220 iterations each, not converged. Exact integer residuals, rational energy norms and original-target Hamiltonian allowances give contrast [-0.26455286201830114, 0.26411794118575094]. Exact endpoints in r11_order3_3.json. Do not interpret midpoint as accurate estimate.
- CLOSED: exact symmetric dissipative metric D, weighted adjoint relation, complete-square sphere proof, minimal radius among positive coercivity metrics E <= D for fixed residuals. Exact rational 32x32 sector inversion and integer quadratic forms; all actually used inverse identities and weighted symmetry checked. Independent exact check reconstructs D from forward and dual rectangular operators for all 40 order-one sectors, including omitted rows; matches every entry. Initial verifier failed only at result JSON indexing, corrected; failure log retained. Final exact rational containment and upward-radius checks PASS.
- CLOSED: original-target full-lifetime enclosures with full D, order three: parallel [0.26939807670612104,0.45679659809751977], transverse [0.26937382997032605,0.4564378832254859], contrast [-0.1874227681271937,0.1870398065193649]. Decimal displays approximate; exact fractions in r11_exact_energy_3.json. Width 0.3744625746465586, reduced 57.72046% versus R10 and about 29.17% versus order-three D0. The interval contains zero. The original full contrast sign and practical detectability remain OPEN.
- CLOSED (design geometry only): independently nested orthogonal Helmholtz pairs, radii and pair spacing 250,280,310 mm, 100 turns per coil, winding-pack tube radius <=5 mm; rigorous clearance lower bound 1177/50000 m =23.54 mm between pairs, from reverse triangle inequality and exact rational sqrt(5) lower bound. Ideal center field gains 359.671,321.134,290.057 uT/A; single-axis 50 uT increments 0.139016,0.155698,0.172380 A. Actual lead routing, frames, finite windings, heating, RF, calibration and field homogeneity not certified. Design not fabricated. R10 readout chain retained.

## Outstanding research obligations
- OPEN: signed infinite-time contrast for frozen full eight-nucleus model. Order 4 would require 1227168 trial and 4679424 residual coordinates; not run, no unsupported convergence extrapolation.
- OPEN: reproduce 2025 fourteen-nucleus dynamic paper, DOI 10.1021/acs.jpcb.5c01187. PMC12183739 and publisher's supplement listing rechecked; Oxford repository lists article only. No verified supporting PDF or full tensor time series obtained. The distinct 2021 Nature data-availability statement describes a 300 GB Oldenburg data set; not downloaded and not a substitute for verified 2025 inputs. No 14-nucleus solver run.
- OPEN: native receptor identity, measured protein and cellular transfer, intervention/rescue behavior and source-data reconciliation. 2026 reviews DOI 10.1152/physrev.00032.2025 and 10.1021/acs.biochem.6c00516 reinforce the empirical distinction. No new biological observations.
- Overall NOT CLOSED.

## Reproduction
Ordinary local Python/NumPy/SciPy and exact integer/rational arithmetic (SymPy 1.14.0 for small rational matrices); no external specialized solver, GitHub Action, upload or Deepnote. No fabricated external execution logs. From archive folder:
```
sha256sum -c SHA256SUMS.txt
python r11_order3.py --degree 3 --verify-frozen
python r11_exact_energy.py --degree 3
python r11_verify.py
python r11_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
Without --verify-frozen, the first command solves new candidates (may vary by numerical library). Frozen candidate hashes in exact-energy JSON. The existing R10 and earlier scripts and results are retained.
