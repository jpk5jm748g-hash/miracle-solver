# Direct Hamiltonian Thermal Transport — V197

Han Jae Jun · Chungnam National University · 2026-11-24 (KST)

Authority PDF: `DIRECT_HAMILTONIAN_THERMAL_V197_INTEGRATED_20261124.pdf` (550 pages, A4 portrait). Editable cumulative source: `DIRECT_HAMILTONIAN_THERMAL_V197_CUMULATIVE_SOURCE.tex`. Appendix: `V197_APPENDIX_EXTRACT_20261124.pdf` (3 pages). The preceding 546 body pages are preserved, excluding the updated cover.

The new theorem transfers the *actual circulating current's* orthogonal-force covariance and spectral measure to the same bulk cyclic limit on both original graphs. It gives a summable absolute inverse-moment transfer on N=n^8, r=1/n, S=n^2, and a precise infrared window certificate. The original Drude atom is m_g/(1+I_*), where I_* is the negative second moment of the actual bulk compressed-force measure. Divergence of I_* is **NOT CLOSED**, as are positive finite DC and nonlinear Fourier hydrodynamics. No artificial noise or collision rate is introduced.

Compile the cumulative source using pdflatex three times in the extracted archive directory. Run `python verify_v197.py` (requires NumPy and SciPy). This code checks synthetic operator algebra and time-convolution identities; it is not a simulation of the actual quartic lattice. The new proof explicitly reuses V03, V05, V10, V155 and V156 as inherited inputs. See `PROOF_AUDIT_V197_KO.md`, `STATUS_V197.csv`, `V197_VERIFICATION.json`, `BUILD_NOTES_V197.md` and SHA-256 ledgers for scope and reproduction.
