# V14 model-level loaded annular quantum-device specification

Scope: dimensionless 48-site, two-orbital, two-layer finite tight-binding test article from V5–V10. NOT a fabrication-ready Te device or a material fit. This specification fixes the circuit before calculation.

- Sites: (x,y,z), x,y=-2,...,2 excluding (0,0), z=0,1. Two orbitals/site. Hamiltonian and contact allocation are exactly `device_model_v5.py` (on-site 2 sigma_x+3 sigma_z; x/y/z forward hopping Tx, sigma_z/2, -sigma_z/2).
- Four wide-band reservoirs, self-energy -i on every orbital (Gamma=2). Terminal 0: four axial inner sites per layer; 1: outer square; 2: remaining x>0; 3: remaining x<0.
- Gates: fixed V7 allocation in `gate_weights_v7.csv`, indexed by site, connected exclusively to drive 0 or 1. No probe-dependent gate; zero disorder, zero temperature, mu=7081/5000.
- Drive: ideal quasistatic symmetric bipolar square wave, normalized amplitude t=1/100, v0=+t/2,v1=-t/2 in the first half, reversed in the second. The same DC probe potentials v2,v3 are held in both halves by ideal AC bypass/low-pass circuitry; the bypasses have zero DC current. This is a new readout condition, not the V7 independently floating probe at each half-cycle.
- Passive DC load R connects terminals 2 and 3. The averaged currents obey Ibar2=-(v2-v3)/R, Ibar3=+(v2-v3)/R. Mean input power is the average of drive voltage times reservoir current. DC output P=(v2-v3)^2/R. Ideal bypass losses, dynamic switching energy, RF matching, heat transfer and real gate-capacitance energy are outside the model.
- Energy scale example t0=0.1 eV: drive differential 1 mV, voltage unit 0.1 V, current unit e*t0/h, resistance unit h/e^2, power unit t0^2/h (t0 in joules). No actual lattice constant/material or thermal calibration is inferred.
- Validation: exact rational equilibrium Green residual, exact rational injection enclosures by Simpson quadrature, analytic uniform derivative and passive-load bounds; independent floating Gauss–Legendre current integration, load sweep and power balance. No specialist solver is required for these small dense matrices and scalar circuit equations.
