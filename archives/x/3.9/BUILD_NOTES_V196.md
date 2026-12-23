# V196 independent build and preservation ledger (KST 2026-11-24)

Build input: V195 slim cumulative ZIP. ZIP CRC validated before extraction. The full V195 cumulative source is retained byte-for-byte except page-one version/date/title metadata and insertion of the new V196 input before `\end{document}`. The new mathematical module is independent and appended after V195.

- 3 completed `pdflatex` passes of `DIRECT_HAMILTONIAN_THERMAL_V196_CUMULATIVE_SOURCE.tex` to `DIRECT_HAMILTONIAN_THERMAL_V196_INTEGRATED_20261124.pdf`.
- Final paper: **547 pages, all A4 portrait**.
- Prior V195 body text preserved **543/543 pages**; cover intentionally updated.
- New V196 full proof: paper pages **545–547**. Separate new appendix 3 pages.
- PNGs rendered and manually inspected for the final three new pages. No detectable clipped equations or overlapping prose. Inherited earlier PDF warnings are not certification of all older figures.
- `verify_v196.py`: 12,256 independent finite tests PASS. Check type, test ranges, and scope are in `V196_VERIFICATION.json`.
- Final packaging and independent ZIP-only recompilation results are stored in `V196_REPRODUCIBILITY.json`; its values are finalized after packaging.
- No claim of original bulk Drude zero, strictly positive finite DC, or nonlinear Fourier hydrodynamics.

## Independent ZIP-only reproduction (final)

- Extracted a self-contained candidate V196 archive into `/mnt/data/_dht_v196_independent_verify/` without copying any additional source files.
- Three standalone `pdflatex` passes completed successfully; final PDF is 547 pages.
- PDF page-text comparison against the original compiled full V196: **547/547 identical**.
- All independently rebuilt pages satisfy A4 portrait: **547/547**.
- Physical graph/Hessian and parity Mori tests were rerun from the extracted ZIP: **12,256 PASS**.
- SHA-256 checked independently against all **346 payload entries** listed by the candidate `MANIFEST_V196.json`.
- This reproducibility report is included in the final archive; all source, prior proof modules and figure dependencies were unchanged between candidate and final packing. The final archive is checked again after the report is inserted.
