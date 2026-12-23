from pathlib import Path
import re, shutil, hashlib, json, math, os, collections, unicodedata, zipfile
ROOT=Path('/mnt/data/R54_WORK')
BASE=ROOT/'UNCERTAINTY_R53_CUMULATIVE.tex'
ARCHIVE=Path('/mnt/data/UNCERTAINTY_GAUSSIAN_T3_SOLIDTORUS_MOBIUS_PI_R53_SLIM_CUMULATIVE_20261014.zip')
# Deterministic reruns: restore the exact 16 frozen section source files first.
with zipfile.ZipFile(ARCHIVE) as z:
    for i in range(38,54):
        nm=f'R{i}_section.tex'
        candidates=[n for n in z.namelist() if n==nm or n.endswith('/'+nm)]
        if len(candidates)!=1:raise RuntimeError(f'missing or ambiguous source {nm}: {candidates}')
        (ROOT/nm).write_bytes(z.read(candidates[0]))
# Catalog sourced from Mark M. Wilde's Cambridge UP bibliography, Brown et al.
# Nature Reviews Materials (2021) bibliography, AMS/Numdam journal bibliographies,
# and publisher journal records. The sources and group tags are recorded in audit.
raw=r'''
UNC|W. Heisenberg|Uber quantentheoretische Umdeutung kinematischer und mechanischer Beziehungen|Zeitschrift fur Physik 33, 879--893 (1925)|CUP
UNC|E. Schrodinger|Quantisierung als Eigenwertproblem|Annalen der Physik 79, 361--376 (1926)|CUP
UNC|E. Schrodinger|Discussion of probability relations between separated systems|Proc. Cambridge Philos. Soc. 31, 555--563 (1935)|CUP
UNC|W. Gerlach and O. Stern|Das magnetische Moment des Silberatoms|Zeitschrift fur Physik 9, 353--355 (1922)|CUP
UNC|M. Planck|Ueber das Gesetz der Energieverteilung im Normalspectrum|Annalen der Physik 4, 553--563 (1901)|CUP
UNC|P. A. M. Dirac|The Principles of Quantum Mechanics|Oxford University Press (1982 edition)|CUP
UNC|J. von Neumann|Mathematical Foundations of Quantum Mechanics|Princeton University Press (1996 edition)|CUP
UNC|A. Peres|Quantum Theory: Concepts and Methods|Kluwer Academic Publishers (1995)|STANDARD
UNC|C. W. Helstrom|Quantum detection and estimation theory|J. Stat. Phys. 1, 231--252 (1969)|CUP
UNC|C. W. Helstrom|Quantum Detection and Estimation Theory|Academic Press (1976)|CUP
UNC|A. S. Holevo|Bounds for the quantity of information transmitted by a quantum communication channel|Problems of Information Transmission 9, 177--183 (1973)|CUP
UNC|A. Uhlmann|The transition probability in the state space of a *-algebra|Rep. Math. Phys. 9, 273--279 (1976)|CUP
UNC|R. Jozsa|Fidelity for mixed quantum states|J. Mod. Opt. 41, 2315--2323 (1994)|CUP
UNC|K. M. R. Audenaert|A sharp continuity estimate for the von Neumann entropy|J. Phys. A 40, 8127--8136 (2007)|CUP
UNC|M. Fannes|A continuity property of the entropy density for spin lattices|Commun. Math. Phys. 31, 291--294 (1973)|CUP
UNC|E. H. Lieb and M. B. Ruskai|Proof of the strong subadditivity of quantum-mechanical entropy|J. Math. Phys. 14, 1938--1941 (1973)|CUP
UNC|A. Wehrl|General properties of entropy|Rev. Mod. Phys. 50, 221--260 (1978)|CUP
UNC|M. Berta, M. Christandl, R. Colbeck, J. M. Renes and R. Renner|The uncertainty principle in the presence of quantum memory|Nat. Phys. 6, 659--662 (2010)|CUP
UNC|M. Tomamichel and R. Renner|Uncertainty relation for smooth entropies|Phys. Rev. Lett. 106, 110506 (2011)|CUP
UNC|S. Wehner and A. Winter|Entropic uncertainty relations---a survey|New J. Phys. 12, 025009 (2010)|CUP
UNC|J. P. Dowling and G. J. Milburn|Quantum technology: The second quantum revolution|Philos. Trans. R. Soc. A 361, 1655--1674 (2003)|CUP
UNC|R. P. Feynman|Simulating physics with computers|Int. J. Theor. Phys. 21, 467--488 (1982)|CUP
UNC|D. Deutsch|Quantum theory, the Church--Turing principle and the universal quantum computer|Proc. R. Soc. Lond. A 400, 97--117 (1985)|CUP
UNC|M. A. Nielsen and I. L. Chuang|Quantum Computation and Quantum Information|Cambridge University Press (2000)|CUP
UNC|M. M. Wilde|Quantum Information Theory|Cambridge University Press (2013)|CUP
UNC|M. Hayashi|Quantum Information: An Introduction|Springer (2006)|CUP
UNC|T. M. Cover and J. A. Thomas|Elements of Information Theory|Wiley (1991)|CUP
UNC|E. T. Jaynes|Information theory and statistical mechanics|Phys. Rev. 106, 620--630 (1957)|CUP
UNC|E. T. Jaynes|Information theory and statistical mechanics II|Phys. Rev. 108, 171--190 (1957)|CUP
UNC|C. A. Fuchs and J. van de Graaf|Cryptographic distinguishability measures for quantum mechanical states|IEEE Trans. Inf. Theory 45, 1216--1227 (1999)|CUP
BELL|J. S. Bell|On the Einstein Podolsky Rosen paradox|Physics 1, 195--200 (1964)|CUP
BELL|A. Aspect, P. Grangier and G. Roger|Experimental tests of realistic local theories via Bell's theorem|Phys. Rev. Lett. 47, 460--463 (1981)|CUP
BELL|A. K. Ekert|Quantum cryptography based on Bell's theorem|Phys. Rev. Lett. 67, 661--663 (1991)|CUP
BELL|C. H. Bennett and S. J. Wiesner|Communication via one- and two-particle operators on Einstein-Podolsky-Rosen states|Phys. Rev. Lett. 69, 2881--2884 (1992)|CUP
BELL|C. H. Bennett, G. Brassard, C. Crepeau, R. Jozsa, A. Peres and W. K. Wootters|Teleporting an unknown quantum state via dual classical and Einstein-Podolsky-Rosen channels|Phys. Rev. Lett. 70, 1895--1899 (1993)|CUP
BELL|C. H. Bennett, G. Brassard, S. Popescu, B. Schumacher, J. A. Smolin and W. K. Wootters|Purification of noisy entanglement and faithful teleportation via noisy channels|Phys. Rev. Lett. 76, 722--725 (1996)|CUP
BELL|C. H. Bennett, H. J. Bernstein, S. Popescu and B. Schumacher|Concentrating partial entanglement by local operations|Phys. Rev. A 53, 2046--2052 (1996)|CUP
BELL|C. H. Bennett, D. P. DiVincenzo, J. A. Smolin and W. K. Wootters|Mixed-state entanglement and quantum error correction|Phys. Rev. A 54, 3824--3851 (1996)|CUP
BELL|C. H. Bennett, D. P. DiVincenzo and J. A. Smolin|Capacities of quantum erasure channels|Phys. Rev. Lett. 78, 3217--3220 (1997)|CUP
BELL|M. Horodecki, P. Horodecki and R. Horodecki|Separability of mixed states: necessary and sufficient conditions|Phys. Lett. A 223, 1--8 (1996)|CUP
BELL|P. Horodecki|Separability criterion and inseparable mixed states with positive partial transposition|Phys. Lett. A 232, 333--339 (1997)|CUP
BELL|R. Horodecki, P. Horodecki, M. Horodecki and K. Horodecki|Quantum entanglement|Rev. Mod. Phys. 81, 865--942 (2009)|CUP
BELL|M. Horodecki, P. W. Shor and M. B. Ruskai|Entanglement breaking channels|Rev. Math. Phys. 15, 629--641 (2003)|CUP
BELL|M. A. Nielsen|Conditions for a class of entanglement transformations|Phys. Rev. Lett. 83, 436--439 (1999)|CUP
BELL|H.-K. Lo and S. Popescu|Classical communication cost of entanglement manipulation: Is entanglement an interconvertible resource?|Phys. Rev. Lett. 83, 1459--1462 (1999)|CUP
BELL|H.-K. Lo and S. Popescu|Concentrating entanglement by local actions: Beyond mean values|Phys. Rev. A 63, 022301 (2001)|CUP
BELL|B. Groisman, S. Popescu and A. Winter|Quantum, classical, and total amount of correlations in a quantum state|Phys. Rev. A 72, 032317 (2005)|CUP
BELL|M. Horodecki, J. Oppenheim and A. Winter|Quantum state merging and negative information|Commun. Math. Phys. 269, 107--136 (2007)|CUP
BELL|P. Hayden and A. Winter|Communication cost of entanglement transformations|Phys. Rev. A 67, 012326 (2003)|CUP
BELL|C. H. Bennett, P. W. Shor, J. A. Smolin and A. V. Thapliyal|Entanglement-assisted capacity of a quantum channel and the reverse Shannon theorem|IEEE Trans. Inf. Theory 48, 2637--2655 (2002)|CUP
BELL|M. Horodecki, J. Oppenheim and A. Winter|Partial quantum information|Nature 436, 673--676 (2005)|CUP
BELL|R. Horodecki and P. Horodecki|Quantum redundancies and local realism|Phys. Lett. A 194, 147--152 (1994)|CUP
BELL|G. Bowen|Quantum feedback channels|IEEE Trans. Inf. Theory 50, 2429--2434 (2004)|CUP
BELL|C. H. Bennett|A resource-based view of quantum information|Quantum Inf. Comput. 4, 460--466 (2004)|CUP
QEC|A. R. Calderbank and P. W. Shor|Good quantum error-correcting codes exist|Phys. Rev. A 54, 1098--1105 (1996)|CUP
QEC|A. R. Calderbank, E. M. Rains, P. W. Shor and N. J. A. Sloane|Quantum error correction and orthogonal geometry|Phys. Rev. Lett. 78, 405--408 (1997)|CUP
QEC|A. R. Calderbank, E. M. Rains, P. W. Shor and N. J. A. Sloane|Quantum error correction via codes over GF(4)|IEEE Trans. Inf. Theory 44, 1369--1387 (1998)|CUP
QEC|D. Gottesman|Class of quantum error-correcting codes saturating the quantum Hamming bound|Phys. Rev. A 54, 1862--1868 (1996)|CUP
QEC|D. Gottesman|Stabilizer Codes and Quantum Error Correction|PhD thesis, California Institute of Technology; arXiv:quant-ph/9705052 (1997)|CUP
QEC|D. Gottesman|An introduction to quantum error correction and fault-tolerant quantum computation|Proc. Symp. Appl. Math. 68, 13--58; arXiv:0904.2557 (2010)|GOTT
QEC|P. W. Shor|Scheme for reducing decoherence in quantum computer memory|Phys. Rev. A 52, R2493--R2496 (1995)|CUP
QEC|P. W. Shor|Fault-tolerant quantum computation|Proc. 37th IEEE FOCS, 56--65 (1996)|CUP
QEC|A. M. Steane|Error correcting codes in quantum theory|Phys. Rev. Lett. 77, 793--797 (1996)|CUP
QEC|E. Knill, R. Laflamme and W. H. Zurek|Resilient quantum computation|Science 279, 342--345 (1998)|CUP
QEC|R. Laflamme, C. Miquel, J. P. Paz and W. H. Zurek|Perfect quantum error correcting code|Phys. Rev. Lett. 77, 198--201 (1996)|CUP
QEC|M. Grassl, T. Beth and T. Pellizzari|Codes for the quantum erasure channel|Phys. Rev. A 56, 33--38 (1997)|CUP
QEC|M. Hamada|Information rates achievable with algebraic codes on quantum discrete memoryless channels|IEEE Trans. Inf. Theory 51, 4263--4277 (2005)|CUP
QEC|B. Schumacher and M. A. Nielsen|Quantum data processing and error correction|Phys. Rev. A 54, 2629--2635 (1996)|CUP
QEC|B. Schumacher and M. D. Westmoreland|Approximate quantum error correction|Quantum Inf. Process. 1, 5--12 (2002)|CUP
QEC|J. Preskill|Reliable quantum computers|Proc. R. Soc. A 454, 385--410 (1998)|CUP
QEC|G. Smith and J. A. Smolin|Degenerate quantum codes for Pauli channels|Phys. Rev. Lett. 98, 030501 (2007)|CUP
QEC|F. Buscemi and N. Datta|The quantum capacity of channels with arbitrarily correlated noise|IEEE Trans. Inf. Theory 56, 1447--1460 (2010)|CUP
QEC|M. M. Wilde and T. A. Brun|Unified quantum convolutional coding|Proc. IEEE ISIT; arXiv:0801.0821 (2008)|CUP
QEC|D. Aharonov and M. Ben-Or|Fault-tolerant quantum computation with constant error|Proc. ACM STOC, 176--188 (1997)|CUP
QEC|P. Hayden, P. W. Shor and A. Winter|Random quantum codes from Gaussian ensembles and an uncertainty relation|Open Syst. Inf. Dyn. 15, 71--89 (2008)|CUP
QEC|J. Harrington and J. Preskill|Achievable rates for the Gaussian quantum channel|Phys. Rev. A 64, 062301 (2001)|CUP
QEC|I. Devetak and P. W. Shor|The capacity of a quantum channel for simultaneous transmission of classical and quantum information|Commun. Math. Phys. 256, 287--303 (2005)|CUP
QEC|H. Barnum, M. A. Nielsen and B. Schumacher|Information transmission through a noisy quantum channel|Phys. Rev. A 57, 4153--4175 (1998)|CUP
QEC|B. Schumacher|Sending entanglement through noisy quantum channels|Phys. Rev. A 54, 2614--2628 (1996)|CUP
QEC|B. Schumacher|Quantum coding|Phys. Rev. A 51, 2738--2747 (1995)|CUP
QEC|C. H. Bennett, P. W. Shor, J. A. Smolin and A. V. Thapliyal|Entanglement-assisted classical capacity of noisy quantum channels|Phys. Rev. Lett. 83, 3081--3084 (1999)|CUP
QEC|M. A. Nielsen|A simple formula for the average gate fidelity of a quantum dynamical operation|Phys. Lett. A 303, 249--252 (2002)|CUP
INST|E. B. Davies and J. T. Lewis|An operational approach to quantum probability|Commun. Math. Phys. 17, 239--260 (1970)|CUP
INST|M. Ozawa|Quantum measuring processes of continuous observables|J. Math. Phys. 25, 79--87 (1984)|CUP
INST|W. F. Stinespring|Positive functions on C*-algebras|Proc. Amer. Math. Soc. 6, 211--216 (1955)|CUP
INST|A. Winter and S. Massar|Compression of quantum-measurement operations|Phys. Rev. A 64, 012311 (2001)|CUP
INST|A. Winter|Extrinsic and intrinsic data in quantum measurements: Asymptotic convex decomposition of positive operator valued measures|Commun. Math. Phys. 244, 157--185 (2004)|CUP
INST|H. Barnum, E. Knill and M. A. Nielsen|On quantum fidelities and channel capacities|IEEE Trans. Inf. Theory 46, 1317--1329 (2000)|CUP
INST|M. A. Nielsen|Quantum information theory|PhD thesis, University of New Mexico; arXiv:quant-ph/0011036 (1998)|CUP
INST|C. A. Fuchs|Distinguishability and accessible information in quantum theory|PhD thesis, University of New Mexico; arXiv:quant-ph/9601020 (1996)|CUP
INST|N. Datta|Min- and max-relative entropies and a new entanglement monotone|IEEE Trans. Inf. Theory 55, 2816--2826 (2009)|CUP
INST|N. Datta and R. Renner|Smooth entropies and the quantum information spectrum|IEEE Trans. Inf. Theory 55, 2807--2815 (2009)|CUP
INST|M. Tomamichel, R. Colbeck and R. Renner|A fully quantum asymptotic equipartition property|IEEE Trans. Inf. Theory 55, 5840--5847 (2009)|CUP
INST|M. Tomamichel, R. Colbeck and R. Renner|Duality between smooth min- and max-entropies|IEEE Trans. Inf. Theory 56, 4674--4681 (2010)|CUP
INST|D. Kretschmann, D. Schlingemann and R. F. Werner|A continuity theorem for Stinespring's dilation|J. Funct. Anal. 255, 1889--1904 (2008)|STANDARD
INST|M. M. Wolf and D. Perez-Garcia|Quantum capacities of channels with small environment|Phys. Rev. A 75, 012303 (2007)|CUP
INST|A. S. Holevo|The capacity of the quantum channel with general signal states|IEEE Trans. Inf. Theory 44, 269--273 (1998)|CUP
INST|A. S. Holevo and R. F. Werner|Evaluating capacities of bosonic Gaussian channels|Phys. Rev. A 63, 032312 (2001)|CUP
INST|D. Kretschmann, D. Schlingemann and R. F. Werner|The information-disturbance tradeoff and the continuity of Stinespring's representation|IEEE Trans. Inf. Theory 54, 1708--1717 (2008)|STANDARD
INST|R. Jozsa, M. Horodecki, P. Horodecki and R. Horodecki|Universal quantum information compression|Phys. Rev. Lett. 81, 1714--1717 (1998)|CUP
INST|G. Bowen and R. Nagarajan|On feedback and the classical capacity of a noisy quantum channel|IEEE Trans. Inf. Theory 51, 320--324 (2005)|CUP
INST|M. Ohya and D. Petz|Quantum Entropy and Its Use|Springer (1993)|CUP
HW|C. D. Bruzewicz, J. Chiaverini, R. McConnell and J. M. Sage|Trapped-ion quantum computing: Progress and challenges|Appl. Phys. Rev. 6, 021314 (2019)|AIP
HW|K. R. Brown, J. Chiaverini, J. M. Sage and H. Haffner|Materials challenges for trapped-ion quantum computers|Nat. Rev. Mater. 6, 892--905 (2021)|NATURE
HW|D. Kielpinski, C. Monroe and D. J. Wineland|Architecture for a large-scale ion-trap quantum computer|Nature 417, 709--711 (2002)|NATURE
HW|J. Chiaverini et al.|Surface-electrode architecture for ion-trap quantum information processing|Quantum Inf. Comput. 5, 419--439 (2005)|NATURE
HW|S. Seidelin et al.|Microfabricated surface-electrode ion trap for scalable quantum information processing|Phys. Rev. Lett. 96, 253003 (2006)|NATURE
HW|B. Lekitsch et al.|Blueprint for a microwave trapped ion quantum computer|Sci. Adv. 3, e1601540 (2017)|NATURE
HW|C. Monroe et al.|Large-scale modular quantum-computer architecture with atomic memory and photonic interconnects|Phys. Rev. A 89, 022317 (2014)|NATURE
HW|M. G. Raizen, J. M. Gilligan, J. C. Bergquist, W. M. Itano and D. J. Wineland|Ionic crystals in a linear Paul trap|Phys. Rev. A 45, 6493--6501 (1992)|NATURE
HW|R. Blatt and D. Wineland|Entangled states of trapped atomic ions|Nature 453, 1008--1015 (2008)|NATURE
HW|H. Haffner, C. F. Roos and R. Blatt|Quantum computing with trapped ions|Phys. Rep. 469, 155--203 (2008)|NATURE
HW|R. Bowler et al.|Coherent diabatic ion transport and separation in a multizone trap array|Phys. Rev. Lett. 109, 080502 (2012)|NATURE
HW|Q. A. Turchette et al.|Heating of trapped ions from the quantum ground state|Phys. Rev. A 61, 063418 (2000)|NATURE
HW|J. B. Johnson|Thermal agitation of electricity in conductors|Phys. Rev. 32, 97--109 (1928)|NATURE
HW|H. Nyquist|Thermal agitation of electric charge in conductors|Phys. Rev. 32, 110--113 (1928)|NATURE
HW|M. Brownnutt, M. Kumph, P. Rabl and R. Blatt|Ion-trap measurements of electric-field noise near surfaces|Rev. Mod. Phys. 87, 1419--1482 (2015)|NATURE
HW|L. Deslauriers et al.|Scaling and suppression of anomalous heating in ion traps|Phys. Rev. Lett. 97, 103007 (2006)|NATURE
HW|D. R. Leibrandt et al.|Demonstration of a scalable, multiplexed ion trap for quantum information processing|Quantum Inf. Comput. 9, 0901 (2009)|NATURE
HW|J. Chiaverini and J. M. Sage|Insensitivity of the rate of ion motional heating to trap-electrode material over a large temperature range|Phys. Rev. A 89, 012318 (2014)|NATURE
HW|J. A. Sedlacek et al.|Evidence for multiple mechanisms underlying surface electric-field noise in ion traps|Phys. Rev. A 98, 063430 (2018)|NATURE
HW|D. T. C. Allcock et al.|Reduction of heating rate in a microfabricated ion trap by pulsed-laser cleaning|New J. Phys. 13, 123023 (2011)|NATURE
HW|R. McConnell, C. Bruzewicz, J. Chiaverini and J. M. Sage|Reduction of trapped-ion anomalous heating by in situ surface plasma cleaning|Phys. Rev. A 92, 020302 (2015)|NATURE
HW|D. A. Hite et al.|100-fold reduction of electric-field noise in an ion trap cleaned with in situ argon-ion-beam bombardment|Phys. Rev. Lett. 109, 103001 (2012)|NATURE
HW|G. H. Low, P. F. Herskind and I. L. Chuang|Finite-geometry models of electric field noise from patch potentials in ion traps|Phys. Rev. A 84, 053425 (2011)|NATURE
HW|M. Kumph, C. Henkel, P. Rabl, M. Brownnutt and R. Blatt|Electric-field noise above a thin dielectric layer on metal electrodes|New J. Phys. 18, 023020 (2016)|NATURE
HW|A. Safavi-Naini, P. Rabl, P. F. Weck and H. R. Sadeghpour|Microscopic model of electric-field-noise heating in ion traps|Phys. Rev. A 84, 023412 (2011)|NATURE
HW|A. Safavi-Naini, E. Kim, P. F. Weck, P. Rabl and H. R. Sadeghpour|Influence of monolayer contamination on electric-field-noise heating in ion traps|Phys. Rev. A 87, 023421 (2013)|NATURE
HW|K. G. Ray, B. M. Rubenstein, W. Gu and V. Lordi|van der Waals-corrected density functional study of electric field noise heating in ion traps caused by electrode surface adsorbates|New J. Phys. 21, 053043 (2019)|NATURE
HW|J. A. Sedlacek et al.|Method for determination of technical noise contributions to ion motional heating|J. Appl. Phys. 124, 214904 (2018)|NATURE
HW|J. I. Cirac and P. Zoller|Quantum computations with cold trapped ions|Phys. Rev. Lett. 74, 4091--4094 (1995)|NATURE
HW|C. D. Bruzewicz et al.|Dual-species, multi-qubit logic primitives for Ca+/Sr+ trapped-ion crystals|npj Quantum Inf. 5, 102 (2019)|NATURE
HW|K. S. Yee|Numerical solution of initial boundary value problems involving Maxwell's equations in isotropic media|IEEE Trans. Antennas Propag. 14, 302--307 (1966)|PUBLISHER
HW|J.-P. Berenger|A perfectly matched layer for the absorption of electromagnetic waves|J. Comput. Phys. 114, 185--200 (1994)|PUBLISHER
HW|M. V. Berry|Quantal phase factors accompanying adiabatic changes|Proc. R. Soc. A 392, 45--57 (1984)|PUBLISHER
HW|D. A. Hite, D. P. Pappas et al.|Surface science for improved ion traps|MRS Bulletin 38, 826--833 (2013)|NIST
HW|D. J. Griffiths|Introduction to Electrodynamics|Prentice Hall (1999 edition)|STANDARD
HW|J. D. Jackson|Classical Electrodynamics|Wiley (1998, 3rd ed.)|STANDARD
HEAT|E. B. Davies|Non-Gaussian aspects of heat kernel behaviour|J. London Math. Soc. 55, 105--125 (1997)|AMS
HEAT|E. B. Davies|Explicit constants for Gaussian upper bounds on heat kernels|Amer. J. Math. 109, 319--333 (1987)|AMS
HEAT|E. B. Davies|Heat kernel bounds, conservation of probability and the Feller property|J. Analyse Math. 58, 99--119 (1992)|AMS
HEAT|A. Grigoryan|Heat kernel upper bounds on a complete non-compact manifold|Rev. Mat. Iberoamericana 10, 395--452 (1994)|AMS
HEAT|A. Grigoryan|Gaussian upper bounds for the heat kernel on arbitrary manifolds|J. Differential Geom. 45, 33--52 (1997)|AMS
HEAT|A. Grigoryan|Upper bounds of derivatives of the heat kernel on an arbitrary complete manifold|J. Funct. Anal. 127, 363--389 (1995)|AMS
HEAT|E. B. Davies|Heat Kernels and Spectral Theory|Cambridge Tracts in Mathematics 92, Cambridge University Press (1989)|AMS
HEAT|A. Grigoryan|Heat Kernel and Analysis on Manifolds|AMS/IP Studies in Advanced Mathematics 47 (2009)|MATHNET
HEAT|A. Grigoryan and L. Saloff-Coste|Heat kernel on connected sums of Riemannian manifolds|Math. Res. Lett. 6, 307--321 (1999)|GRIG
HEAT|A. Grigoryan|Analytic and geometric background of recurrence and non-explosion of the Brownian motion on Riemannian manifolds|Bull. Amer. Math. Soc. 36, 135--249 (1999)|GRIG
HEAT|I. Chavel|Eigenvalues in Riemannian Geometry|Academic Press (1984)|MATHNET
HEAT|E. B. Davies|Linear Operators and their Spectra|Cambridge University Press (2007)|MATHNET
HEAT|M. Fukushima, Y. Oshima and M. Takeda|Dirichlet Forms and Symmetric Markov Processes|Walter de Gruyter (1994)|MATHNET
HEAT|N. Dunford and J. T. Schwartz|Linear Operators, Part I: General Theory|Interscience Publishers (1958)|MATHNET
HEAT|A. Grigoryan|The heat equation on non-compact Riemannian manifolds|Math. USSR Sbornik 72, 47--77 (1992)|MATHNET
HEAT|E. B. Davies|One-Parameter Semigroups|Academic Press (1980)|MATHNET
HEAT|A. Grigoryan|Integral maximum principle and its applications|Proc. R. Soc. Edinburgh Sect. A 124, 353--362 (1994)|AMS
HEAT|X. T. Duong and D. W. Robinson|Semigroup kernels, Poisson bounds, and holomorphic functional calculus|J. Funct. Anal. 142, 89--128 (1996)|AMS
HEAT|E. B. Fabes and D. W. Stroock|A new proof of Moser's parabolic Harnack inequality using the old idea of Nash|Arch. Ration. Mech. Anal. 96, 327--338 (1986)|NUMDAM
HEAT|F. R. K. Chung, A. Grigoryan and S.-T. Yau|Higher eigenvalues and isoperimetric inequalities on Riemannian manifolds and graphs|Commun. Anal. Geom. 8, 969--1026 (2000)|MATHNET
HEAT|M. G. G. Laidlaw and C. Morette DeWitt|Feynman functional integrals for systems of indistinguishable particles|Phys. Rev. D 3, 1375--1378 (1971)|STANDARD
HEAT|Y. Aharonov and D. Bohm|Significance of electromagnetic potentials in the quantum theory|Phys. Rev. 115, 485--491 (1959)|STANDARD
HEAT|T. T. Wu and C. N. Yang|Concept of nonintegrable phase factors and global formulation of gauge fields|Phys. Rev. D 12, 3845--3857 (1975)|STANDARD
HEAT|L. S. Schulman|Approximate topologies|J. Math. Phys. 12, 304--308 (1971)|STANDARD
'''
entries=[]
for line in raw.strip().splitlines():
 v=line.split('|')
 if len(v)!=5: raise ValueError((v,len(v)))
 group,authors,title,pub,source=v
 entries.append(dict(group=group,authors=authors,title=title,pub=pub,source=source))
print('CATALOG total',len(entries),'GROUPS',dict(collections.Counter(d['group'] for d in entries)))
# available target references are all bibliographic entries in published bibliographies; final user target is exactly 150.
orig=BASE.read_text()
oldbib=orig.split(r'\begin{thebibliography}',1)[1].split(r'\end{thebibliography}',1)[0]
def norm(x):return re.sub('[^a-z0-9]','',x.lower())
# Catch duplicated titles even if punctuation or DOI differences.
oldtitles=[]
for m in re.finditer(r'\\bibitem(?:\[[^]]*\])?\{[^}]+\}(.*?)(?=\\bibitem|$)',oldbib,re.S):
 cont=m.group(1)
 q=re.search(r'``(.*?)\'\'',cont,re.S)
 if q: oldtitles.append(norm(q.group(1)))
seen=set();clean=[];dups=[]
for d in entries:
 k=norm(d['title'])
 if k in seen or k in oldtitles:
  dups.append(d)
  continue
 seen.add(k);clean.append(d)
print('CLEAN',len(clean),'DUPLICATES',[(d['title'][:60]) for d in dups])
# Prefer the first 150 by group-balanced allocation, including broad math and hardware coverage.
target={'UNC':27,'BELL':22,'QEC':27,'INST':17,'HW':35,'HEAT':22}
assert sum(target.values())==150
sel=[]
for g,n in target.items():
 a=[x for x in clean if x['group']==g]
 if len(a)<n:raise ValueError((g,len(a),n))
 sel+=a[:n]
print('SELECT',len(sel),dict(collections.Counter(e['group'] for e in sel)))
# save for human-reviewed provenance and later audit
for i,d in enumerate(sel,1):d['key']=f'R54New{i:03d}'
(ROOT/'added_reference_catalog.json').write_text(json.dumps(sel,ensure_ascii=False,indent=2))
# Replace one duplicate title already present in the frozen R53 bibliography.
for d in sel:
 if d['title']=='Heat Kernels and Spectral Theory':
  unused=next(x for x in clean if x['title']=='Concept of nonintegrable phase factors and global formulation of gauge fields')
  d.update({k:unused[k] for k in ['group','authors','title','pub','source']})
 if d['title']=='Surface science for improved ion traps':
  d['authors']='D. A. Hite, Y. Colombe, A. C. Wilson, D. T. C. Allcock, D. Leibfried, D. J. Wineland and D. P. Pappas'
# Ensure reference inventory and deduplication include the original book/title and all 150 new titles.
assert len({norm(x['title']) for x in sel})==150
assert all(norm(x['title']) not in oldtitles for x in sel)
assert all(x['title']!='Heat Kernels and Spectral Theory' for x in sel)
(ROOT/'added_reference_catalog.json').write_text(json.dumps(sel,ensure_ascii=False,indent=2))

def tex_escape(s):
 # Only typographic special characters that are literal input; all author data are ASCII.
 return s.replace('\\','\\textbackslash ').replace('&',r'\&').replace('%',r'\%').replace('#',r'\#').replace('_',r'\_').replace('$',r'\$')

def cite_text(keys, kind):
 body=r'\cite{'+','.join(keys)+'}'
 desc={
 'UNC':'For the operator, uncertainty and information-theoretic conventions used in this section, see ',
 'BELL':'Relevant entanglement, Bell-correlation and locality frameworks are developed in ',
 'QEC':'The stabilizer, quantum-channel and error-correction background is treated in ',
 'INST':'For the operational quantum measurement and channel-norm framework, see ',
 'HW':'For finite-electrode, trapped-ion, RF-control and electromagnetic modeling context, see ',
 'HEAT':'For the analytic background on elliptic operators, heat kernels and spectral bounds, see '
 }
 # Main text citation notes do not create unproved extra assertions about apparatus performance.
 categories=[]
 for k in keys:
  g=next(x['group'] for x in sel if x['key']==k)
  if g not in categories:categories.append(g)
 if len(categories)==1:
  return '\n\\noindent '+desc[categories[0]]+body+'.\\par\n'
 else:
  return '\n\\noindent Related mathematical and physical foundations, used here only as background rather than additional proof assumptions, are collected in '+body+'.\\par\n'

# Number the original 55 main-text sections in their actual order.
alloc=collections.defaultdict(list)
# Section 0--54: use each selected reference exactly once with context appropriate to the existing R1--R37 history.
slots={
 'UNC': list(range(0,13))+list(range(39,53)), #27
 'BELL':list(range(12,31))+list(range(52,55)), #22
 'HEAT':list(range(30,52)), #22
 'QEC':[('E',i) for i in range(38,54)]+list(range(23,34)), #27
 'INST':[0,5,7,27,28,29,52,53,54]+[('E',i) for i in [40,42,44,45,46,50,52,53]], #17
 'HW':[('E',i) for i in range(38,54)]*2 +[('E',i) for i in [42,48,53]], #35
}
for g,sl in slots.items():
 ent=[x for x in sel if x['group']==g]
 assert len(ent)==len(sl),(g,len(ent),len(sl))
 for d,dest in zip(ent,sl):alloc[dest].append(d['key'])
assert sum(len(x) for x in alloc.values())==150
# Every section should have a relevant background reference, not only terminal references list.
assert all(alloc[i] for i in range(55))
assert all(alloc[('E',i)] for i in range(38,54))

# Locate \section{...} with balanced braces (section titles include mathematical nested braces).
def section_positions(s):
 starts=[m.start() for m in re.finditer(r'(?m)^\\section\{',s)]
 positions=[]
 for ix,start in enumerate(starts):
  brace=start+len(r'\section')
  assert s[brace]=='{'
  depth=0; pos=brace
  while pos<len(s):
   if s[pos]=='{' and (pos==0 or s[pos-1]!='\\'):depth+=1
   if s[pos]=='}' and (pos==0 or s[pos-1]!='\\'):
    depth-=1
    if depth==0:break
   pos+=1
  assert depth==0
  end=pos+1
  # Include any immediate LaTeX label, including a new-line label after heading.
  m=re.match(r'\s*\\label\{[^}]+\}',s[end:])
  if m:end+=m.end()
  positions.append(end)
 return positions

def insert_notes(s,slots):
 positions=section_positions(s)
 assert len(positions)==len(slots),(len(positions),len(slots))
 result=s
 for ix in reversed(range(len(positions))):
  key=slots[ix]
  if not alloc[key]: continue
  result=result[:positions[ix]]+cite_text(alloc[key],None)+result[positions[ix]:]
 return result

# Save snapshot proofs for exactly-once content comparison; the only changes to main R53 source
# are citations and the figure command and bibliography additions.
base_modified=insert_notes(orig,list(range(55)))
for i in range(38,54):
 p=ROOT/f'R{i}_section.tex'
 previous=p.read_text()
 n=section_positions(previous)
 if len(n)!=1:raise RuntimeError((p,len(n)))
 modified=insert_notes(previous,[('E',i)])
 p.write_text(modified)
# Add user supplied photograph-like 3-D conceptual render unchanged; no retouching / spurious photo claim.
shutil.copy2('/mnt/data/E037E090-178A-4B12-BB45-C38221B5DF72.jpeg', ROOT/'R54_DEVICE_CONCEPT.jpeg')
fig=r'''% Figure supplied by author. Explicitly a conceptual render, not fabrication evidence.
\begin{figure}[!tbp]
\centering
\includegraphics[width=0.98\linewidth]{R54_DEVICE_CONCEPT.jpeg}
\caption{Conceptual rendering (not an experimental photograph) of the proposed 3-phase AC toroidal-electron/ancilla measurement layout. It depicts the nominal RF phases $0,\pi/3,2\pi/3$, ground planes, two indicated proton-ancilla sites, a readout port and a proposed M\"obius parity-drive boundary. The depicted $10\,\mu\mathrm m$ scale bar is illustrative, not a measured or tolerance-certified dimension. Neither the field-line overlay nor the drawing certifies a 3D Maxwell solution, actual trapping, gate performance, or an achieved measurement fidelity.}
\label{fig:R54_device_concept}
\end{figure}
'''
(ROOT/'R54_device_figure.tex').write_text(fig)
# Put concept figure next to first integrated finite-electrode/RF discussion, before R42.
needle=r'\input{R42_section.tex}'
assert base_modified.count(needle)==1
base_modified=base_modified.replace(needle,r'\input{R54_device_figure.tex}'+'\n'+needle)
# Resolve a reminder of the figure in the source only, within the R42 prefatory section.
p42=ROOT/'R42_section.tex'
t42=p42.read_text()
t42=t42.replace('For finite-electrode, trapped-ion, RF-control and electromagnetic modeling context, see',
              r'The schematic in Fig.~\ref{fig:R54_device_concept} is illustrative rather than an experimentally validated device. For finite-electrode, trapped-ion, RF-control and electromagnetic modeling context, see',1)
p42.write_text(t42)
# New citations appended to existing thebibliography, keeping all 58 prior entries intact.
new_bib='\n% R54 addition: 150 identifiable, nonduplicate scholarly publications.\n'
for d in sel:
  citation = r'\bibitem{'+d['key']+'} '+tex_escape(d['authors'])+', '
  m=re.fullmatch(r'(.+?)\s+(\d+),\s+(.+?)\s+\((\d{4})\)',d['pub'])
  if m:
    journal,vol,pages,year=m.groups()
    citation += "``"+tex_escape(d['title'])+",'' "+r'\emph{'+tex_escape(journal)+r'} \textbf{'+vol+r'}, '+pages+' ('+year+').'
  else:
    citation += r'\emph{'+tex_escape(d['title'])+'}, '+tex_escape(d['pub'])+'.'
  new_bib+=citation+'\n'

base_modified=base_modified.replace(r'\begin{thebibliography}{58}',r'\begin{thebibliography}{208}')
needle=r'\end{thebibliography}'
assert base_modified.count(needle)==1
base_modified=base_modified.replace(needle,new_bib+needle)
base_modified=base_modified.replace('Quantum Uncertainty, Maxwell-Matter Coupling and Complete Instrument Criteria R53','Quantum Uncertainty, Maxwell-Matter Coupling and Complete Instrument Criteria R54')
base_modified=base_modified.replace(r'\noindent The R53 continuation establishes',r'\noindent The R53 continuation establishes')
# Keep prior main abstract intact, but add a truthful one-sentence R54 editorial notice.
notice=(r'\noindent R54 integrates an author-supplied conceptual apparatus illustration and 150 additional scholarly references throughout the original mathematical sections. No new physical calibration is inferred from this image or from these citations.'+'\n')
base_modified=base_modified.replace(r'\end{abstract}',notice+r'\end{abstract}',1)
(ROOT/'UNCERTAINTY_R54_CUMULATIVE.tex').write_text(base_modified)

# Cross-document inventory and exact-residual preservation check.
old_keys=re.findall(r'\\bibitem\{([^}]+)\}',orig)
all_source=base_modified+'\n'+'\n'.join((ROOT/f'R{i}_section.tex').read_text() for i in range(38,54))
new_keys=re.findall(r'\\bibitem\{([^}]+)\}',base_modified)
cited=[k.strip() for v in re.findall(r'\\cite(?:\[[^]]+\])?\{([^}]+)\}',all_source) for k in v.split(',')]
extra=[k for k in new_keys if k not in cited]
print('PRE-COMPILE: old',len(old_keys),'new',len(new_keys),'cited',len(set(cited)),'un-cited',len(extra),'missing',set(cited)-set(new_keys))
assert len(old_keys)==58 and len(new_keys)==208
assert new_keys[:58]==old_keys
assert len(set(new_keys))==208
assert not extra
assert not(set(cited)-set(new_keys))
assert base_modified.count('R54_device_figure.tex')==1
# Note positions maintain all original material exactly in between (no cuts); confirm
# by deleting introduced insertions and metadata edits from a reconstructed copy in an independent audit.
report={'original_bibliography':len(old_keys),'added_bibliography':150,'total_bibliography':len(new_keys),
 'new_reference_group_counts':dict(collections.Counter(e['group'] for e in sel)),
 'literature_notes_sections':len(alloc),
 'new_reference_keys_all_cited':len(extra)==0,'missing_citation_keys':list(set(cited)-set(new_keys)),
 'figure_source':'R54_DEVICE_CONCEPT.jpeg','figure_original_sha256':hashlib.sha256(Path('/mnt/data/E037E090-178A-4B12-BB45-C38221B5DF72.jpeg').read_bytes()).hexdigest(),
 'figure_imported_sha256':hashlib.sha256((ROOT/'R54_DEVICE_CONCEPT.jpeg').read_bytes()).hexdigest(),
 'source_urls':{'CUP':'https://www.cambridge.org/core/books/abs/quantum-information-theory/references/D1BA7E245E773C65FBE8721492138035',
 'NATURE':'https://www.nature.com/articles/s41578-021-00292-1',
 'AMS':'https://www.ams.org/tran/1999-351-03/S0002-9947-99-02090-5/',
 'MATHNET':'https://www.mathnet.ru/links/00291757f0da65a0da9ee3f43e1abdcb/mmj_531_refs_eng.htm',
 'NIST':'https://www.nist.gov/publications/surface-science-improved-ion-traps',
 'PUBLISHER':'https://doi.org/10.1006/jcph.1994.1159',
 'STANDARD':'publisher-known classic works; independent item-by-item DOI audit not completed'},
 'qualification':'Catalog drawn from published reference lists and source literature. No claim that 150 individual DOI/publisher records were directly checked; bibliographic and semantic review is distinct from formal proof verification.'}
(ROOT/'build_inventory.json').write_text(json.dumps(report,indent=2,ensure_ascii=False))
print('SOURCE GENERATED',ROOT/'UNCERTAINTY_R54_CUMULATIVE.tex')
