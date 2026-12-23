# Exact diamond certification of an actively symmetrized rank-one Bell instrument

Research extension to Sections 71–72 of Quantum_Uncertainty_QST.pdf. This is an analytical extension for review; priority relative to randomized instrument compiling has not been established. It is not a hardware certificate.

## Definitions
Let d=2^m, G=(Z_2)^m, and let {|s>:s in G} be an orthonormal rank-one syndrome basis of the entire logical input and output code. The ideal instrument is I0(rho)=sum_s |s><s|_L tensor P_s rho P_s, P_s=|s><s|. All distances are unhalved diamond norms. Let I be any stationary CPTP classical–quantum instrument on this code. Write q_s=<s| I_s(P_s)|s> and qbar=d^{-1}sum_s q_s.

Define diagonal phase operators D_b|s>=(-1)^(b dot s)|s> and translations X_a|s>=|s xor a>, with phases immaterial to the projectors. Independently choose uniform a,b,c in G. Apply X_a D_b to the input, run I, XOR the reported label with a, undo X_a on the data output, and apply D_c to that output. Discard the random seeds. Denote the resulting implemented averaged channel by J. The ideal instrument is unchanged by this procedure.

## Theorem
With exact randomizers on a rank-one logical input and output,

    ||J-I0||_diamond = 2(1-qbar).

For arbitrary output spaces containing the target vectors, if input phase averaging and syndrome translations are implemented exactly (with the output correction mapping the target syndrome vectors appropriately), the channel J' without output dephasing obeys

    ||J'-I0||_diamond <= 2 sqrt(1-qbar).

The first result additionally holds on an extended output space if independently certified output operations remove all coherence between each correct rank-one target and its complement without disturbing that target. Ordinary stabilizer dephasing does not suffice to remove same-syndrome leakage coherences in a degenerate physical space.

## Proof
The finite character identity d^{-1}sum_b D_b rho D_b^dagger = sum_s P_s rho P_s gives exact input dephasing. Thus, on a reference-extended density operator, J(rho)=sum_s tau_s tensor rho^R_s, where tau_s=J(P_s) and rho^R_s=<s|rho|s> is positive with sum_s Tr rho^R_s=1. The same decomposition holds for J' and I0. Translation averaging makes the success overlap of every tau_s with g_s=|s>_L tensor |s>_D equal to qbar: every original basis input is sampled exactly once in the average. Output phase averaging makes tau_s commute with the rank-one projector G_s=|g_s><g_s| (on the logical output). Hence tau_s=qbar G_s+R_s, with R_s>=0, G_s R_s=0 and Tr R_s=1-qbar. Therefore ||tau_s-G_s||_1=2(1-qbar). The triangle inequality applied to the reference decomposition proves the upper bound for all joint states, and any input P_s attains it. For a difference of CPTP channels the diamond supremum may be taken over joint density states, proving equality. Omitting output dephasing leaves the same success overlap, and the pure-target trace-distance inequality gives ||tau'_s-G_s||_1<=2 sqrt(1-qbar). The same reference argument proves the second bound. A classical instrument which outputs the correct pair with probability qbar and an orthogonal pair otherwise saturates the first identity.

## Statistical consequence
With independently trusted preparations and joint label-and-poststate verification, independent stationary random trials yield a Bernoulli success probability qbar. For target unhalved diamond error D=0.01 and confidence 95%, the exact linear identity needs failure probability <=0.005. With zero observed failures, ceil(log(0.05)/log(1-0.005))=598 trials suffice. The arbitrary-output square-root bound instead needs failure probability <=0.000025 and 119828 zero-failure trials. The original unsymmetrized 64-input sufficient certificate (Theorem 72.2) required 1172212096 zero-failure trials with its Bonferroni procedure. These are alternative sufficient protocols, not measured savings on a real device. Randomizers change the implemented channel; no claim is made that the raw instrument's diamond distance equals that of the randomized instrument. Trusted control and SPAM errors must be independently included by triangle inequalities. The result certifies rank-one full syndrome measurement, not arbitrary degenerate QEC syndromes or unrestricted physical Hilbert-space inputs.

## Relevant prior art
Beale and Wallman, Randomized compiling for subsystem measurements (arXiv:2304.06599, 2023); McLaren et al., Benchmarking Quantum Instruments (arXiv:2502.00179, 2025); Characterizing Quantum Instruments, PRX Quantum 3, 030318 (2022); Measuring error rates of mid-circuit measurements, Nature Communications (2025), DOI:10.1038/s41467-025-60923-x. The claimed extension is a precise rank-one joint-return certificate and its explicit sample-count tradeoff, not the invention of randomized compiling. A theorem-by-theorem priority comparison remains necessary.
