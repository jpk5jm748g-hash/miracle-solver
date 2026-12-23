# R10 cumulative research ledger — 3 December 2026 KST

## Authority and integrity
The R9 ZIP SHA-256 matched its external recorded value (`29d708e840bee95a3cce9811c6deddad3b79a29fab265850acf538d54c763f7d`). All internal R9 manifest entries were verified before editing. Standalone R9 PDF did not match the recorded checksum (actual `f7947cf9ea625bfc201ba98ab5e4c16dcda8de588f77568c35dcbfd8075f3af5`; recorded `051b50b4dc2b1b67fb25bff2b3fddfd53784faa672e08397d1bd74a57d38e16d`, which is the verified internal PDF). The verified ZIP is the cumulative authority. R9 ledger retained. Author/affiliation inherited, not independently verified. R10 compiled twice, 64 A4 pages, 32 references, 12 figures. New section, blueprint, title and bibliography rendered and inspected. No overfull boxes, undefined references, or LaTeX errors reported. Inherited amsmath foreign-command warning remains.

## New completed mathematical and computational obligations
* CLOSED (declared model): weighted coercivity of the full original-rate two-conformation generator, diagonal local dissipative lower bound D0, exact residual energy-ball theorem with shifted midpoint and half-radius product bound. All local orthogonal basis damping modes checked by small integer identities. No claim of positivity of trial operators.
* CLOSED: exhaustive nuclear-support dimension formula; rectangular forward and dual transfer matrices contain all omitted-support residual entries at each executed order, because the auxiliary generator can add at most one nuclear factor. Exact reconstruction of local commutator/anticommutator coefficients and integer overflow safeguards were checked in the final run.
* CLOSED: exact row-sum allowances from the rational local auxiliary Hamiltonians to the frozen R9 exact Hermitian binary64 inputs. Grid 2^-20 for the local terms; grid 2^-20 for trial coefficients. Hamiltonian perturbation yield allowances approximately 2.0146101e-5 and 2.2039946e-5. These certify the specified numerical target, not physical parameter uncertainty.
* CLOSED: deterministic infinite-time, original-reaction-rate probability enclosures at orders 0, 1, 2. Order two parallel [0.20406877687485572, 0.6470024638072346], transverse [0.20409364244604525, 0.6468426783456442], contrast [-0.4429088213611893, 0.44277390147078854] (floats shown, exact endpoints in JSON; outward decimal display in manuscript). Retained dimension 21824; residual dimension 208128. Contrast midpoint about -6.746e-5 is not a point-accuracy or sign certificate. Interval width approximately 0.885683 versus elementary width 2. No stochastic confidence assumption in this enclosure. Order-two LSMR stopped at 250 iterations, not claimed converged. Independent regeneration using frozen coefficient arrays (no candidate solve) yielded exactly identical result fractions and contrast endpoints. Ordinary projected Galerkin calculation was also performed and yielded trivial probability enclosures; preserve failed path and logs. No higher order solved.
* CLOSED (design only): dimensioned four-geometry conceptual test bench, nominal 250 mm radius/spacing and 100 turns/coil, ideal center gain 359.6705 uT/A, current 0.139016 A for 50 uT increment. Orthogonal winding pairs require actual clearance, calibration, ambient cancellation, field uniformity and thermal/RF engineering; not a fabrication-ready layout or measured prototype.

## Remaining obligations and source boundary
The deterministic interval includes zero: full integrated contrast sign OPEN. The R8/R9 time-resolved existence result remains separate from practical detection. The 2025 article (doi:10.1021/acs.jpcb.5c01187; PMC12183739) was rechecked and reports Z=55296 for 14 nuclei and a stochastic Schrodinger propagation method. Complete dynamic tensor traces and processing inputs remain unavailable in this pass; supplement access attempts returned inaccessible/reCAPTCHA pages. The 14-nucleus study is a model with molecular-dynamics-derived inputs, not a direct native in-vivo measurement. No original 14-nucleus computation was executed. Existing data-source discrepancy remains unresolved. No new molecular, neural or animal measurements; causal biological receptor identification OPEN. Overall NOT CLOSED.

## Solver and reproduction
The executed local solver is ordinary sparse NumPy/SciPy linear algebra and exact integer/Fraction verification; no specialized external solver was necessary for these executed orders. No GitHub Actions job, repository write, Deepnote or paid resource was used. A larger-scale solve is not represented as having been executed. Run from the archive directory:

`python r10_minres.py --degree 2 --verify-frozen` (certifies archived trial arrays; compare results and contrast keys with r10_minres_2.json)

`python r10_minres.py --degree 2` (regenerates numerical trial arrays, then certifies; candidate rounding may depend on software versions)

`python r10_galerkin.py --degree 1` (unsuccessful alternative, historical run)

`python r10_blueprint.py` (regenerate vector PDF/SVG; ideal field calculation)

`pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` twice. `sha256sum -c SHA256SUMS.txt` before regenerating files. Software versions and exact fractions in r10_minres_2.json, r10_minres_2_frozen.json. All historical R1–R9 code and results retained; no additional native data fabricated.
