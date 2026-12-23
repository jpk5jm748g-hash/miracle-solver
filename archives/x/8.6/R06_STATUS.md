# R06 validation status — 2026-12-12 KST

**Overall: NOT CLOSED.** R05 geometry retained. This revision adds four proved statements (55 cumulative theorem/lemma/proposition/corollary environments) to the prior 51. The latest paper is 67 A4 pages. The underlying R05 archive passed 55 SHA-256 file checks. The newest standalone source/PDF replaces the preceding standalone source/PDF in the slim archive; prior historical proof content, figures, records, source programs and status files remain included.

## Proved for the explicitly specified model
- Continuum bright mode in the same passive local-Drude torus, at q=1, tau=11–17 fs: R > 3.8365e-6 Gamma0; absorption D > 1.3216e-7 Gamma0; normalized total <484; 7.9268e-9 < beta < 1-2.7307e-10. Exact rational comparisons, not a tight continuum enclosure of the discrete estimate.
- Ideal rotationally invariant finite-angle acceptance: optimum matched accessible port is the normalized projection of the outgoing far field; strict loss for an aperture whose complement contains an open region. This does not model optical back-action.
- Finite-band resolvent and spectral derivative bounds on q in [0.95,1.05]: ||G'|| <2e8 in stated normalization, and explicit interpolation-to-memory error inequality. Actual midpoint continuum residuals and outside-band reduction are not certified.
- Exact two-mode finite-control cycle identity for the explicitly defined on-shell Markov Hamiltonian. No intermediate projection. Conservative long-window continuum certificate eta >1.9157e-17, with g/Gamma0=10000, write/read durations 1e6/Gamma0, storage 1000/Gamma0 and no extra intrinsic loss. This lower bound is not a high-efficiency certificate.

## Computed, not continuum certified
- 18 vector volume-collocation solves (5 resonant grids and 4 additional q values on n=8, each for bright and alternating modes). Curved-cell midpoint quadrature and rectangular/sphere self-term approximations, not conforming singular-integral discretization. Largest grid: 21504 cells. The discrete energy identity and linear residual were checked. Bright absorption still changes with grid; dark absorption is nonmonotone.
- On finest grid: bright R=16.3731123965 Gamma0, absorption=0.000456043710192 Gamma0; dark R=1.2962338356e-32 Gamma0 (Bessel alias evaluation), absorption=1.8326420024e-22 Gamma0. Whole-sphere branching 99.9972147567%; opposed NA=sqrt(3)/2 angular acceptance branching 39.6378963145%. No physical lens solver or lens back-action.
- Finite pulse, no added loss, write/read 1/Gamma0, storage 1000/Gamma0, g/Gamma0=10000: full-sphere cycle 99.7151793255%; opposed cones 15.6677510347%. Added uniform loss sensitivity in r06_cycle.json. These are discrete/on-shell Markov results, not measured or certified continuum performance. Principal-value microscopic coherent shifts not evaluated.
- Candidate emitter: Er3+ in a solid-state host, based on published thin-film lithium-niobate single-ion work; that host and its dipole tensor are not incorporated in the R05 vacuum-profile geometry. No imported emitter noise constants.

## Remaining
Certified continuous residual and tight full-wave Green enclosure; material-specific emitter and host response; full broadband microscopic shifts and useful non-Markovian reduction; realistic electrodes, collector back-action, fabrication tolerance, microscopic local noise; experimental validation. No universal or physical 100% efficiency claimed. Positive absorption excludes unit branching in the fixed passive model.

## Execution and provenance
Internal NumPy/SciPy dense complex linear algebra with rotational reduction, standard-library Fraction exact arithmetic and Matplotlib blueprint. No new GitHub or Deepnote run; no external specialist execution fabricated. R01 external run record retained unchanged. Run r06_certificate.py, r06_wave.py and r06_cycle.py in that order. Rebuild with pdflatex twice or more. All new scalar bounds and diagnostic outputs are contained in JSON.
