# RTSC R34 — Integrated single-paper scientific and formal audit

**Date:** 2026-10-13 (KST)  
**Author:** Mr.K  
**Authority:** R33 single-paper cumulative archive, refreshed to R34 with unchanged project images and new mathematical sharpening  
**Single research article:** `paper.pdf` (187 pages; 37 navigable main sections; ten landscape instrumentation-atlas pages embedded)

## 1. Scope and scientifically meaningful verdict

This was a full **machine-checkable source, reference, figure, layout and PDF-integrity inventory** and a fresh run of the 23 selected available numerical regression scripts. Selected core proof steps were re-derived independently. **It is not an independently verified proof of every statement in the 187-page historical manuscript**, and no finite test converts a reduced-model result into an unconditional physical material theorem.

- **CLOSED within stated hypotheses:** the principal Gaussian–T³–solid-torus–Möbius Fourier spectrum; the R33 exact two-sector flux minimax and reduced-model onset bound; the R34 sharpened one-sided R25–R26 free-energy-to-Kubo-curvature transfer; the ideal-circuit Delta estimator and filament-coil field equations.
- **NOT CLOSED:** a concrete atomically identified ambient-pressure, 300 K stable bulk superconductor, with thermodynamic Meissner order and exactly zero dissipative bulk DC resistivity. The available apparatus image is labeled a concept render, not a fabricated device or experimental observation.

The R29 evidence gate still records: `specimen_atomic_structure=false`, `ambient_pressure_stable_crystal_certified=false`, `300K_bulk_meissner_certified=false`, `zero_DC_resistivity_measured=false`, and `ready_for_material_fabrication=false`. Those are material/evidence obligations, not placeholders to be waived by relabeling model parameters.

## 2. Newly proved and integrated R34 theorem

The R26 theorem bounded the three-point finite secant of the error as if the free-energy discrepancy could have either sign. In fact R25 already establishes the **one-sided** variational enclosure `0 <= F_m(a)-F(a) <= epsilon_m` uniformly in a real interval. Set `Delta(a)=F_m(a)-F(a)`. Then at the three sampled fluxes,

```
-2 epsilon_m <= Delta(a+h)+Delta(a-h)-2 Delta(a) <= 2 epsilon_m.
```

Therefore, if the *same* R26 analytic lemma gives `|F^(4)|, |F_m^(4)| <= M4`, Taylor's theorem gives

`|F_m''(a)-F''(a)| <= 2 epsilon_m/h^2 + M4 h^2/6`.

Optimizing `h^4=12 epsilon_m/M4` yields

`|F_m''-F''| <= 2 sqrt(M4 epsilon_m/3)`.

This is smaller by exactly `1/sqrt(2)` than the R26 optimized certified **upper bound**, with no extra hypothesis. Its complete theorem and proof are inserted directly after the R26 bounds in the article via `src/r34_one_sided_curvature.tex`, not added as a second paper.

For the **same finite eight-oscillator example**, using R25 `epsilon_512 < exp(-245) eV` and R26 `M4,x < 5.23e12`, `M4,y < 8.97e11`, strict new numeric error certificates are

- longitudinal curvature transfer: less than `1.67e-47 eV`;
- finite-wavevector transverse curvature transfer: less than `6.89e-48 eV`.

The optimizing increments are about `3.09e-30` and `4.80e-30` dimensionless flux units, which are **analytical proof parameters**, not literal floating-point differencing experiments. This bounds the *error of truncation transfer*, not the sign of the true physical Kubo curvature.

## 3. Exact remaining forward proof obligations

The R34 sharpened estimate verifies `K_(m,V) - K_V -> 0` at finite volume and under the assumptions already present in R25–R26. For an atomically resolved, positive-temperature ambient-pressure material, no part of this bound supplies either of the strictly stronger targets

```
liminf_(q->0) liminf_(V->infinity)  V^(-1) K_T,V(q,0) > 0
and
lim_(omega->0+) [dissipative bulk resistivity at (T=300 K, p ~ 0.1 MPa)] = 0.
```

A lower bound for the equilibrium pair-density-matrix macroscopic eigenvalue in the same Gibbs system is also required. No atomically specified stable structure, electron–phonon couplings, full conserving electromagnetic solution, and matching experimental data have been provided for the same material. The reduced model's imposed Möbius exchange boundary is a declared physical-design condition, not a structure forced by ordinary copper Helmholtz coils.

## 4. Independent computational checks executed this round

| Tested link | Independent method | Sample coverage | Result |
|---|---|---:|---|
| Fourier spectral bound | Explicit lattice Fourier/eigenmode enumeration | 250 random cases | PASS; scaled error ≤ 2.69e-16 |
| Exact interlaced flux minimax | Independent bounded optimizer with endpoints | 1250 random cases | PASS; optimizer agreement ≤ 3.92e-09 (optimizer tolerance) |
| Reduced susceptibility onset inequality | Direct quadrature, root bracketing | 125 cases | PASS; no positive bound violation |
| Helmholtz ideal field | Independent symbolic Taylor expansion and numerical budget | 1 full derivation | PASS; zero quadratic and `-144/125` quartic coefficient |
| Kelvin Delta estimator | Symbolic expansion of quadratic drift | 1 complete identity | PASS |
| R25 finite Gibbs model | Exact 44-dimensional electron–oscillator test | 1 independent finite matrix | PASS; does not prove infinite-Fock theorem |
| R34 sharpened transfer | Analytic optimization and independent evaluation of constants | 2 field directions | PASS |

The inherited regression code was rerun in a separate sandbox to avoid mutating the final LaTeX source. The first R09 check failed **only because it hard-coded a retired historical heading**; its title-dependent assertion was changed to match the preserved scientific phrase. The renewed **23/23** suite passes; this is not concealed as a first-try pass. `audit/R34_REGRESSION_SUMMARY.json` records every script result.

## 5. Exhaustive format/source inventory

| Item | R34 result |
|---|---:|
| Pages in single article | 187 |
| Embedded apparatus atlas pages | 10 |
| PDF section bookmarks | 37 |
| Unique bibliography entries cited in the article | 227 |
| Article citation-key mentions | 286 |
| DOI links explicitly present | 220 |
| LaTeX source modules | 41 |
| Input modules from main manuscript | 38 |
| Distinct LaTeX labels | 545 |
| Figure assets referenced | 110 |
| Scientific Python sources scanned | 119 |
| Named theorem environments | 80 |
| Named corollaries/propositions/lemmas | 31 |
| Explicit proof environments | 106 |
| Undefined citations/equation references | 0 |
| Duplicate bibliography keys / DOIs / labels | 0 |
| Missing graphics / sources | 0 |
| Python syntax errors | 0 |
| Overfull box warnings / math PDF bookmark warnings | 0 / 0 |
| Empty pages / text outside page bounds / replacement-glyph pages | 0 / 0 / 0 |
| Historical independent research PDFs/ZIPs included | 0 |

There are 111 formally labeled theorems/corollaries/propositions/lemmas and 106 `proof` environments. The remaining five formally stated results are accompanied by in-statement algebraic derivations or direct consequences of preceding theorems, identified in modules R12, R17, R18, and R19. **Counting proof environments is not independent verification of their mathematics.** Detailed per-source file and quantity records, along with all 16 structural predicates, appear in `audit/R34_FULL_STATIC_AUDIT.json`.

### Module-by-module source coverage

| Source | Lines | Formal claims | Proof env. | Citation mentions |
|---|---:|---:|---:|---:|
| `paper.tex` | 828 | 8 | 8 | 81 |
| `r03_extension.tex` | 203 | 5 | 5 | 14 |
| `r04_extension.tex` | 199 | 4 | 4 | 3 |
| `r05_extension.tex` | 252 | 8 | 8 | 5 |
| `r06_extension.tex` | 250 | 5 | 5 | 3 |
| `r07_extension.tex` | 211 | 4 | 4 | 17 |
| `r08_extension.tex` | 190 | 3 | 3 | 5 |
| `r09_extension.tex` | 186 | 4 | 4 | 6 |
| `r10_extension.tex` | 156 | 3 | 3 | 13 |
| `r11_extension.tex` | 185 | 5 | 5 | 6 |
| `r12_extension.tex` | 177 | 5 | 4 | 10 |
| `r13_extension.tex` | 159 | 3 | 3 | 6 |
| `r14_extension.tex` | 156 | 3 | 3 | 7 |
| `r15_extension.tex` | 100 | 2 | 2 | 8 |
| `r16_extension.tex` | 205 | 5 | 5 | 14 |
| `r17_extension.tex` | 208 | 6 | 5 | 9 |
| `r18_extension.tex` | 211 | 2 | 1 | 4 |
| `r19_extension.tex` | 205 | 4 | 2 | 5 |
| `r20_extension.tex` | 204 | 6 | 6 | 5 |
| `r21_extension.tex` | 149 | 2 | 2 | 9 |
| `r22_extension.tex` | 131 | 2 | 2 | 11 |
| `r23_extension.tex` | 157 | 5 | 5 | 5 |
| `r24_extension.tex` | 171 | 4 | 4 | 3 |
| `r25_extension.tex` | 140 | 3 | 3 | 0 |
| `r26_extension.tex` | 133 | 3 | 3 | 4 |
| `r27_extension.tex` | 132 | 2 | 2 | 13 |
| `r28_r29_device_extension.tex` | 71 | 2 | 2 | 16 |
| `r30_atlas_integration.tex` | 9 | 0 | 0 | 0 |
| `r32_transition_theorem.tex` | 36 | 1 | 1 | 4 |
| `r33_sharp_flux_bound.tex` | 55 | 1 | 1 | 0 |
| `r34_one_sided_curvature.tex` | 34 | 1 | 1 | 0 |

## 6. Bibliographic and figure provenance boundary

All 227 citation keys occur in the article body, DOI strings are nonduplicated, and hyperlinked references remain usable. **This does not establish that the published bibliographic metadata of every one of the 227 sources has been verified against the original publishers.** This round sampled external sources, including the 2026 PNAS ambient-pressure 151-K Hg1223 study (DOI `10.1073/pnas.2536178123`), the 2026 JACS high-pressure La–Sc–H prediction (DOI `10.1021/jacs.6c05374`), and the 1991 Zeolites modeling citation (DOI `10.1016/S0144-2449(05)80125-3`). Each was located in a primary journal or independently indexed scholarly source. These checks should not be misrepresented as comprehensive independent authentication of all references.

The user-supplied concept image has SHA-256 `cc6b62d6a47d90bd327c79257d33253baf1ac405b842f7d8bce0da97a4a523ee` unchanged. Its `CONCEPT RENDER — NOT FABRICATED` provenance is retained; nominal visual coil spacing and two depicted coil-supply housings are not experimental evidence and do not override the authoritative one-series-current netlist.

## 7. Formal repairs made to the single paper

1. Removed stage-number prefixes from 26 main section headings without removing underlying equations, results, supporting sources or cited references.
2. Added a compact, linked contents page; there remain 37 main sections in **one scientific article**.
3. Split two overlong mathematical displays (Bessel transform and R25 Gibbs constants) without changing their mathematical definitions; eliminated both historical overfull boxes.
4. Added math-safe PDF bookmark titles, removing the previous hyperref warning cascade.
5. Removed the duplicated manuscript header printed over the embedded landscape apparatus atlas; synchronized its own header style with the main paper.
6. Preserved all ten atlas pages and the identical user supplied concept figure in the PDF and active figure sources.
7. Integrated the newly proved one-sided Gibbs curvature theorem in the logically appropriate R26 section.
8. Repaired the R09 regression checker to track mathematical subject rather than the deleted revision prefix.

## 8. Release decision

**CLOSED:** named R34 analytic sharpening and the directly rechecked restricted model identities; all enumerated static/format-integrity requirements; 23/23 selected numerical regression scripts.  
**NOT CLOSED:** an independent semantic proof audit of every historical theorem, all 227 primary papers' metadata, and the material-resolved unconditional ambient-pressure 300 K bulk superconductor.

A full hardware/chemical demonstration cannot be inferred from a perfect PDF compilation or an ideal-current-source concept visualization. Every result in the integrated article is retained at the strongest **actually derived** level.
