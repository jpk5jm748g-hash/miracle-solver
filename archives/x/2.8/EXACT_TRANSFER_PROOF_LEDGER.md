# Exact joint transfer — 26 November 2026 KST

## Proved on the explicit supplied representation
- The logical target has a polynomial-size supplied W and label-controlled local family H_z=(1/m)sum_j E_{j,ell_j(z)}. Quantum register size may grow polynomially, options per slot and support sizes must remain fixed. Rational entry bit lengths are polynomial. No common quantum eigenbasis within a sector is required.
- Code and total classical decoder: inherited from Lemma 1 of the 25 November joint paper; classical assignment testers with efficient proof generation follow the established theorem stated in Ohsaka, ICALP 2025, Theorem 2.6. Constant repetition achieves rejection >=2/3 outside decoding radius 1/32. All tests are enumerated with equal-length seed padding.
- Coherent classical encoder and decoder: exact recovery on arbitrary reference-entangled states. Full-space pullback of the block-diagonal target: exact. The CPTP adjoint is positive and unital.
- Rejection penalty 3/4 dominates the maximum accepted effect 1/2 after averaging even for an incorrect flag. Correct flags cannot reduce energy. This eliminates the previous additive proximity loss. Exact encoded equality and full-space lower bound hold on the same physical Hamiltonian, giving exact affine ground-energy transfer. CLOSED on the supplied class.
- For norm error <=1/64 to R42, both QG residuals are >=3/128, YES <=33/128, NO >=63/128, gap >=15/64. CLOSED on the certified supplied class.
- Locality: <=ceil(log2(d+1))+d*q_*+d*k; polynomial list, rational matrices, number of qubits and reversible descriptions. No Euclidean nearest-neighbor restriction is claimed.
- Noncommuting polynomial-size sectors include the R62 five-local source at inverse-polynomial accuracy. This does not turn its inverse-polynomial gap into a constant gap.

## Remaining exact link
No algorithm has been proved that provides this representation for the amplified R42 filter on every QMA input, or that otherwise provides a uniform fixed-locality constant-normalized-gap reduction. The new transfer theorem requires the supplied representation and does not prove it exists for arbitrary input. Quantum PCP NOT CLOSED. Neither the Gaussian filter's symbolic evaluation nor a prepared-ancilla readout implies the required all-state energy comparison. T^3, twist and solid-torus labels are not independent gap-amplification mechanisms. The October 2026 Bafna--Nguyen--Zhang result is explicitly combinatorial, not the missing energy-gap/alphabet-reduction theorem.

## Finite checks
verify_exact_transfer.py constructs the 256-dimensional physical matrix from six four-local terms, checks 32 classical sectors and 32 wrong flags, 126 exact rational PSD inequalities, two exact centered-square/trace identities, two signed off-diagonal perturbations with norm 1/64, exact coherent recovery, pullback and encoded equality. Exact eigenvalue minima are (7-2sqrt(5))/16 and (11-2sqrt(5))/32. Numerical eigensolver confirms the affine relation. This is a toy repetition-code test, not a full PCP theorem implementation.

## Artifact scope
One addendum, not another numbered clock revision. The 25 November combined PDF is the presentation authority; the underlying 125-member joint ZIP is the source authority. The standalone mounted R62 PDF differs in byte representation from the R62 file within that ZIP, so use the archived member when reproducing. The previous joint archive payloads are retained unchanged; the new combined PDF is generated from the archived R62 and joint PDFs and the new addendum. Full previous historical proofs are not re-proved in this pass.
