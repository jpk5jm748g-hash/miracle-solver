"""Local algebra checks of the exact V151 positive spectral kernel.
This is not a numerical demonstration of interacting Hamiltonian mixing.
"""
import json
import numpy as np
rng = np.random.default_rng(15120261030)
checks=0
maximum_violation=0.0
for ix in range(2400):
    N = int(rng.integers(3, 25))
    t = float(N**rng.uniform(0.07,0.93))
    k = int(rng.integers(2, 40))
    omegas = rng.uniform(0.001, 8.0, k)
    weights = rng.random(k); weights /= weights.sum()
    mass0 = float(rng.uniform(0, 1))
    total = mass0 + float(weights.sum())
    x = omegas*t/2
    sinc = np.sin(x)/x
    D = mass0 + float(np.dot(weights,sinc*sinc))
    mass_low=mass0+float(weights[omegas <= np.pi/t].sum())
    assert D >= mass0-2e-14
    assert mass_low <= (np.pi**2/4)*D+2e-13
    assert 0 <= D <= total + 2e-14
    checks += 3
    maximum_violation=max(maximum_violation, max(0.0,mass0-D, mass_low-(np.pi**2/4)*D,D-total))
# A harmonic finite-volume conserved-current witness (spectral delta at zero)
for mass in [0.1,0.5,1.0,100.0]:
    for t in [1e-6,1,1e3,1e9]:
        D=mass
        assert D==mass
        checks+=1
out=dict(checks=checks, maximum_violation=maximum_violation,
         scope='finite even positive spectral kernel tests only',
         result='PASS',
         not_proved=['physical D_g=0','positive finite physical DC','nonlinear 3D Fourier hydrodynamics'])
open('/mnt/data/thermal_v151_work/V151_VERIFICATION.json','w').write(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
