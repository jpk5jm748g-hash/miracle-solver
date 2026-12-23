# QCRYO R04 cumulative research package

Authority: QCRYO_R04.pdf (44 pages A4 portrait), QCRYO_R04.tex. Prior R01–R03 proofs, scripts, figures and numerical evidence are retained. R03 status retained in STATUS_R03.md; R04 status in STATUS.md.

Use Python 3 with requirements.txt. Execute `bash run_r04.sh` on the supplied R03 inputs. Outputs: `r04_bus.json`, `r04_codebook.npz`, `common_bus_r04.cir`, `r04_receiver.json`, `r04_gate.json`, `r04_system.json`, `r04_photons.json`. The NPZ includes 4096 words, tone frequencies, integration windows, complex demodulated means, and input photon flux. Exact rational bounds are saved as fractions; float results are not interval certificates. For inherited computations consult R03 status and run_r03.sh; for R01/R02 use scripts in authority. Compile current TeX twice with pdflatex.

Use `sha256sum -c SHA256SUMS.txt` before reproducing (regenerated numerical floating files may differ across libraries). The SPICE netlist is a reference connected harmonic circuit, not a fabricated GDS layout. No proprietary process data or experimental results are included. All new calculations were local, no external solver or Deepnote execution claimed.
