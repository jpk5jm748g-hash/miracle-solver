#!/usr/bin/env python3
"""Apply focused corrections to R51 cumulative source; no unsupported physical claims."""
from pathlib import Path
from shutil import copy2
r=Path(__file__).resolve().parent
master=(r/'UNCERTAINTY_R51_CUMULATIVE.tex').read_text()
# formal proof insertion for exactly three directly-evaluated corollaries
old='''This exact transfer refutes an identification of modular squeezing with primitive canonical squeezing.
\\end{corollary}'''
new='''This exact transfer refutes an identification of modular squeezing with primitive canonical squeezing.
\\end{corollary}
\\begin{proof}
Insert the already established trajectory identities~\\eqref{eq:trajectory}
into the primitive and modular variance sums. At the modular eigenstate
\\(\\Omega\\), use the exact primitive variances of~\\eqref{eq:notgone}.
Taking the stated limit of the elementary hyperbolic functions proves
each assertion.
\\end{proof}'''
assert master.count(old)==1; master=master.replace(old,new)
# Activate legacy references in relevant passages; preserve content aside from citations.
patches={
  '\\section{R2: canonical extension of the full four-structure construction}':'\\section{R2: canonical extension of the full four-structure construction}\nThe standard canonical uncertainty estimates have the classical antecedents of Kennard and Robertson~\\cite{Kennard1927,Robertson1929}; the present argument addresses their unchanged operator domains.',
  'A different strategy would attempt to identify the angular momentum on the compact torus itself with $P$, rather than adjoin a real canonical coordinate.':'A different strategy would attempt to identify the angular momentum on the compact torus itself with $P$, rather than adjoin a real canonical coordinate. The angle--phase subtlety is classical~\\cite{Carruthers1968}.',
  '\\begin{theorem}[Three-dimensional EPR Gaussian sequence and preserved symplectic volume]':'The relational construction is conceptually connected with the original EPR correlations~\\cite{EPR1935}; it does not imply elimination of local canonical uncertainty.\n\\begin{theorem}[Three-dimensional EPR Gaussian sequence and preserved symplectic volume]',
  'Its Gaussian-type spectral heat filter is $F_t=e^{-tH}$.':'Its Gaussian-type spectral heat filter is $F_t=e^{-tH}$. General spectral/heat-semigroup background is standard~\\cite{ReedSimonI,DaviesHeat1989}.',
  '\\section{R15: finite-rate, noisy, Gaussian-diagonal Bell--Zeno protection}':'\\section{R15: finite-rate, noisy, Gaussian-diagonal Bell--Zeno protection}\nFinite-frequency nonprojective measurement effects have a distinct literature~\\cite{Layden2015}; they are not assumed to implement the present Bell projection.',
  'our trace-norm and negativity certificates':'our trace-norm and negativity certificates (with the standard negativity reference~\\cite{VidalWerner2002})'
}
for old,new in patches.items():
 assert master.count(old)==1,(old,master.count(old))
 master=master.replace(old,new,1)
# Correct bibliographic authors from original chapter and fix DLMF titles missing quotation marks
old="""\\bibitem{R38OpticalCavity} ``Interaction between Atomic Ensembles and
Optical Resonators: Classical Description,''"""
new="""\\bibitem{R38OpticalCavity} H. Tanji-Suzuki, I. D. Leroux, M. H. Schleier-Smith,
M. Cetina, A. T. Grier, J. Simon, and V. Vuleti\\'{c},
``Interaction between Atomic Ensembles and Optical Resonators: Classical Description,''"""
assert master.count(old)==1;master=master.replace(old,new)
old='''\\bibitem{R46DLMFIntegral} NIST Digital Library of Mathematical Functions, ``Modified Bessel Functions: Integral Representations, \\href'''
new='''\\bibitem{R46DLMFIntegral} NIST Digital Library of Mathematical Functions, ``Modified Bessel Functions: Integral Representations,'' \\href'''
assert master.count(old)==1;master=master.replace(old,new)
old='''\\bibitem{R46DLMFWronskian} NIST Digital Library of Mathematical Functions, ``Modified Bessel Functions: Wronskians and Cross-Products, \\href'''
new='''\\bibitem{R46DLMFWronskian} NIST Digital Library of Mathematical Functions, ``Modified Bessel Functions: Wronskians and Cross-Products,'' \\href'''
assert master.count(old)==1;master=master.replace(old,new)
# R52 after existing final added section
old='\\input{R51_section.tex}\n'
new='\\input{R51_section.tex}\n\\input{R52_section.tex}\n'
assert master.count(old)==1;master=master.replace(old,new)
master=master.replace('Controlled Measurement Bounds R51','Controlled Measurement Bounds R52')
master=master.replace('13 October 2026 (KST)','13 October 2026 (KST)')
# Add explicit transparent abstract update near end of abstract
original='''The proofs separate mathematical observability from device realization.'''
# after more recent abstract content easier append before end abstract
assert master.count('\\end{abstract}')==1
master=master.replace('\\end{abstract}','''The final R52 audit verifies the symbolic source cross-references and the
R50--R51 gate-to-readout error bookkeeping, correcting an omitted factor
of two in the classical six-bit readout budget. It supplies an exact
counterexample to inferring any unconditional hardware fidelity from
an uncalibrated detector, and states explicit single-device acceptance
conditions without relabeling reduced-model numerical results as a
physical 99\\% certification.
\\end{abstract}''',1)
(r/'UNCERTAINTY_R52_CUMULATIVE.tex').write_text(master)
# R50 selected quantitative correction and two explicit R46 corollary proofs
r50=r/'R50_section.tex';s=r50.read_text()
old='''Gaussian readouts with the not-yet-converged R49 smooth-pickup contrast
$0.20708e$ would require $\\sigma_Q\\lesssim0.03147e$. Neither condition'''
new='''Gaussian readouts with the not-yet-converged R49 smooth-pickup contrast
$0.20708e$ would require $\\sigma_Q\\lesssim0.02975e$, using the
\\emph{unhalved} classical-output trace/diamond norm and the corrected
identity $2[1-(1-p)^6]$. The former value $0.03147e$ used $p=\\epsilon/6$
and failed the factor-two norm conversion. Neither condition'''
assert s.count(old)==1; s=s.replace(old,new)
r50.write_text(s)
p=r/'verify_final.py';s=p.read_text()
old='prep_noise_req=.20707799/(2*norm.isf(remaining/6))'
new='prep_noise_req=.20707799/(2*norm.isf(1-(1-remaining/2)**(1/6)))  # exact 64-outcome unhalved trace/diamond norm'
assert s.count(old)==1;s=s.replace(old,new)
p.write_text(s)
r46=r/'R46_section.tex';s=r46.read_text()
old='''The extra $k=2,4,\\ldots$ slab terms are kept for general finite wavepackets: omitting them without a $z$-reflection hypothesis would be an invalid quantifier step.
\\end{corollary}'''
new='''The extra $k=2,4,\\ldots$ slab terms are kept for general finite wavepackets: omitting them without a $z$-reflection hypothesis would be an invalid quantifier step.
\\end{corollary}
\\begin{proof}
Insert $D=R-a-s-\\xi=17.99a$ and $Z=2a$ in the preceding
proved slab envelope~\\eqref{eq:R46packet}. The displayed numerical
value evaluates the convergent positive bound, not a newly assumed
matrix element.
\\end{proof}'''
assert s.count(old)==1;s=s.replace(old,new)
old='''These comparisons are mathematically model-specific, not a bound for all imaginable physical gate architectures.
\\end{corollary}'''
new='''These comparisons are mathematically model-specific, not a bound for all imaginable physical gate architectures.
\\end{corollary}
\\begin{proof}
Use $a=1\\,\\mu\\mathrm m$, $Z=2a$ and the displayed common
retained-block error in the preceding geodesic time inequality;
multiplication by twelve gives the sequential duration. The ratios
are ordinary arithmetic comparisons of the stated durations.
\\end{proof}'''
assert s.count(old)==1;s=s.replace(old,new)
r46.write_text(s)
print('Created R52 master; fixed R50 readout and three corollary proof omissions; fixed three bibliographic issues.')
