# V194 cumulative build and preservation audit

- Date: 2026-11-22 (KST).
- Model: original deterministic pinned quartic 3D Hamiltonian on periodic T³ and reflected Möbius graphs; **3V physical edges**.
- Built full cumulative LaTeX **3 passes** with `pdflatex -interaction=nonstopmode -halt-on-error`.
- Final integrated PDF: **541 A4 portrait pages**. New V194 proof: last **2 pages (540–541)**.
- V193 original mathematical body preservation: **538 of 538 preexisting non-cover pages** precisely identical under independent `fitz` text extraction. Main cover metadata intentionally updated to V194.
- Visual A4 pages 540 and 541 independently rendered and checked; inherited line-width warnings are not V194 theorem overflows.
- Independent tests: `verify_v194.py` reports **4,024 PASS**: bounded skew-operator checks, original physical 3D conditional Gibbs projection, and real Hamiltonian RK4 at short times.
- Mathematical scope: finite-time and resolvent projections; **NOT** original bulk Drude cancellation, positive finite DC, or nonlinear N² Fourier dynamics.
- Slim archive excludes superseded cumulative PDF and source from the previous version while preserving original mathematical addition sources and historical proof/verification files.

## Final independent ZIP-only reproducibility

- Extracted `DIRECT_HAMILTONIAN_THERMAL_V194_SLIM_CUMULATIVE_20261122.zip` to a fresh independent directory without relying on the working master source or generated auxiliary files.
- Recompiled with three clean `pdflatex` passes; expected first-pass pagination 534, stabilized second and third passes at **541 pages**.
- Independent third-pass regenerated PDF **541/541 pages exact extracted-text match**, all pages physically A4 portrait.
- Re-ran `verify_v194.py` **4,024 checks PASS** from inside the ZIP alone.
- Compared all archive members to recorded SHA-256 digest; CRC integrity PASS. **317 prior V193 files byte-identical**.
- The first interrupted independent compilation left a truncated `.aux` file; it was deleted and replaced by a fully successful clean three-pass build. No mathematical or manuscript changes were necessary.
