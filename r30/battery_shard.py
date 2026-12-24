#!/usr/bin/env python3
"""Sec. 14.9.35 (G2), sharded: certify sum l_i >= T on one cell of a K x K grid in (l_1, l_2) for a
serial word of length m. Same exact dual/Farkas certificate as battery_bb.py. A word bound holds when
every one of its K*K shards prints CERTIFIED-SHARD.
usage: battery_shard.py m word_index Tnum Tden K cell seconds"""
import sys, time
from fractions import Fraction as F
from battery_bb import Word, words, LMAX, cos_lower
m, wi, tn, td, K, cell, secs = (int(x) for x in sys.argv[1:7]) + (float(sys.argv[7]),) if False else (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7]))
T = F(tn, td); assert cos_lower(T / 3) > 0 and cos_lower(T / 3) ** 2 > F(1, 3)
word = words(m)[wi]; name = ''.join('ABC'[s] for s in word)
a, b = divmod(cell, K); step = LMAX / K
box0 = [(F(0), LMAX)] * m; box0[0] = (a * step, (a + 1) * step); box0[1] = (b * step, (b + 1) * step)
W = Word(word); stack = [tuple(box0)]; n = 0; t0 = time.time(); ok = True
while stack:
    if time.time() - t0 > secs: ok = None; break
    box = stack.pop(); n += 1
    if sum(x for x, y in box) >= T: continue
    lb = W.lower_bound(box, T)
    if lb is not None and lb >= T: continue
    k = max(range(m), key=lambda j: box[j][1] - box[j][0]); x, y = box[k]
    if y - x < F(1, 10 ** 5): ok = False; break
    mid = (x + y) / 2
    for h in ((x, mid), (mid, y)):
        nb = list(box); nb[k] = h; stack.append(tuple(nb))
tag = 'word %s m=%d T=%s K=%d cell %d/%d' % (name, m, T, K, cell, K * K)
if ok: print('CERTIFIED-SHARD: 14.9 %s: sum l_i >= T on the cell (%d boxes, %.0fs)' % (tag, n, time.time() - t0), flush=True)
elif ok is False: print('UNDECIDED: 14.9 %s: relaxation not tight on a box of width < 1e-5 (not a refutation)' % tag, flush=True)
else: print('UNDECIDED: 14.9 %s: time limit (%d boxes)' % (tag, n), flush=True)
