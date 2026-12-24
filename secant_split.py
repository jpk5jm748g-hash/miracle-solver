"""batch10_2318 split into one job per field value (same enclosures, same assertions), then combined.
secant_split.py one M a out.json        | secant_split.py combine a.json b.json ..."""
import sys, json
from batch10_2318 import *
if sys.argv[1] == 'one':
    M, a = int(sys.argv[2]), float(sys.argv[3])
    lo, hi, info = enclose(a, M); Flo, Fhi, miss = free_energy(lo, hi)
    info.update(F_interval_eV=[str(Flo), str(Fhi)], missing_weight_beyond_48_upper=float(miss),
                lowest_eigen_enclosure=[str(lo[0]), str(hi[0])], eig48_lo=str(lo[K_LOW - 1]), eig49_lo=str(lo[K_LOW]))
    if a == 0.035: assert float(miss) <= 1.05 * TABLE[M]['missing'], ('missing weight', float(miss))
    json.dump(info, open(sys.argv[4], 'w')); print(json.dumps(info), flush=True)
else:
    R = {}
    for f in sys.argv[2:]:
        i = json.load(open(f)); R[i['M'], i['a']] = [D(x) for x in i['F_interval_eV']]
    for M in TABLE:
        for sec, tv in TABLE[M]['secant'].items():
            a = D(repr(sec)); F0, F1 = R[M, 0.0], R[M, sec]          # a missing field value is an error
            slo, shi = 2 * (F1[0] - F0[1]) / (a * a), 2 * (F1[1] - F0[0]) / (a * a)
            print('CERTIFIED secant', M, sec, [str(slo), str(shi)], flush=True)
            assert float(slo) - 1e-6 <= tv <= float(shi) + 1e-6, ('table secant outside certified interval', tv)
            print('table value', tv, 'inside certified interval', flush=True)
