# Direct Hamiltonian Thermal — V186 Slim Cumulative (2026-11-16 KST)

**Author:** Han Jae Jun — Chungnam National University

**Final PDF:** `DIRECT_HAMILTONIAN_THERMAL_V186_INTEGRATED_20261116.pdf` (A4, 525 pp.)
**Cumulative LaTeX:** `DIRECT_HAMILTONIAN_THERMAL_V186_CUMULATIVE_SOURCE.tex`
**New proof module:** `V186_BOND_POTENTIAL_GAUGE_AND_INFRARED_TRANSFER_ADDITION.tex`
**New PDF appendix:** `V186_APPENDIX_EXTRACT_20261116.pdf` (2 pp.)
**Proof audit:** `PROOF_AUDIT_V186_KO.md`
**Independent verification:** `python verify_v186.py` (18,960 checks).

V186 constructs the **genuine quartic bond-potential flux gauge** `j_left=j+Lb`, shows its exact momentum-Gaussian orthogonality to the original symmetrized physical current, and proves the nonzero, volume- and topology-uniform gap

`9 Omega⁴ T²/(16H_g²) <= ||Lb||²`.

It further proves for each original finite Hamiltonian and every `r>0` the strict spectral-window transfer

`|sqrt(rho_left([-r,r]))-sqrt(rho_sym([-r,r]))| <= r b_*`

and a size-uniform `O(r)` normalized Abel comparison. These prove the two currents have the **same finite-volume Drude atom** and the **same V179 bulk Drude diagonal D_g**, with no stochastic modification or new mixing assumption.

The remaining physics endpoints are unchanged: `D_g=0` NOT CLOSED; strictly positive finite DC NOT CLOSED; nonlinear `N²` Fourier-law replacement NOT CLOSED.

Previous independent files in V185 remain unaltered except the superseded integrated PDF and cumulative LaTeX. The historical V185 proof module, scripts, audits, and figure PDFs remain in the archive. The new source's cover metadata are updated to the correct V186 version (the V185 input source still carried V184 cover metadata). Source body pages 2--523 remain text-identical to the V185 PDF.

Compile in the extracted ZIP root (run 3 times to settle all references):

```sh
pdflatex -interaction=nonstopmode -halt-on-error -jobname=V186_RECOMPILED DIRECT_HAMILTONIAN_THERMAL_V186_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error -jobname=V186_RECOMPILED DIRECT_HAMILTONIAN_THERMAL_V186_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error -jobname=V186_RECOMPILED DIRECT_HAMILTONIAN_THERMAL_V186_CUMULATIVE_SOURCE.tex
```
