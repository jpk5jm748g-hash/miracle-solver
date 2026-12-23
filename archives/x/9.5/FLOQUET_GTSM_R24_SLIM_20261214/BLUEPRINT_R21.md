# R21 logical gate-level blueprint (pre-experimental; not a fabrication layout)

## Geometry and signal flow
- Even N=2L physical qubits ordered around the unfolded crossed-seam ring. Logical index x corresponds to (r=x mod L, channel=floor(x/L)). Edges x--x+1 mod N are exactly the original crossed-seam nearest-neighbor edges, not additional long-range Hamiltonian terms.
- Two-color the ring edges: even (0,1),(2,3),...; odd (1,2),(3,4),...,(N-1,0). Global channel exchange M swaps pairs (x,x+L), x=0,...,L-1. Implement by routed SWAPs if such couplers are unavailable; no routing time or pulse-level loss is assumed zero.
- Controller: stroboscopic clock T, r symmetric substeps delta=T/r, optional global exchange M at the end of T, readout at integer multiples of T or 2T. Classical readout estimates local X,Z and bond ZZ on repeated preparations. Observed quantities are reference energy per spin and local Pauli trace-distance diagnostics.

## Digital schedule
For Hz=-J sum ZZ-h sum Z and Hx=-g sum X, W(delta)=exp(-i delta Hz/2) exp(-i delta Hx) exp(-i delta Hz/2). Time runs from right to left (the schedule is palindromic). Use R_P(phi)=exp(-i phi P/2).
1. Rz(-h delta) on every qubit.
2. Rzz(-J delta) on every even edge, then every odd edge.
3. Rx(-2g delta) on every qubit.
4. Repeat the odd-edge Rzz, even-edge Rzz, then Rz layers of steps 1-2 in reverse order.
5. Repeat the symmetric step r times, then apply M if the exchange holonomy is desired.

The layer count per unmerged substep is 7; the ideal gate count is N Rx + 2N Rz + 2N Rzz, with L additional SWAP gates per period. All gates are ideal specified unitaries. Actual pulse amplitudes, bandwidth, routing, leakage, temperature and wall-plug efficiency require a platform calibration. This is not a physical implementation of the exact all-site Davies generator, whose Bohr jumps are generally nonlocal. That generator is a theoretical environment model, not a circuit of independent local reset gates.

## Acceptance criteria before physical testing
- Check logical graph and angle signs; verify the two-cycle identity U_F^2=W^(2r) when M is enabled, and bound the ideal digital reference-energy drift by Theorem R21 below.
- Supply a target platform's coupling range, gate time, control errors, bath spectral density and noise correlations before converting the logical schedule to a hardware pulse sequence. Evaluate coherent control cost and dissipative heat separately as in R13-R15. Do not infer 100% efficiency from a conserved reference energy.
