"""Post-hoc diagnostic of the comparison convention. One global sign triple for all stations, no station tuning."""
import re, itertools
src = open('tpv35/score.py').read(); exec(src[:src.index('sim = {}')])
sim = {c: load(c) for c in cases}; c = cases[-1]; R = {}
def cut(t, v, s, G): return np.stack([np.interp(s+G, t, v[:, k]) for k in range(3)], 1)
for tag in obs:
    E = []; arr = []; ps = []
    W = {}
    for s in sim[c]:
        o = obs[tag][s]; w = filt(o[:, 0], o[:, [2, 4, 6]]); W[s] = (o[:, 0], w); G = np.arange(0, 17.9, .1); x = cut(o[:, 0], w, 0, G); p = (x**2).sum(1)
        t, v = sim[c][s]; y = cut(t, v, 0, G); q = (y**2).sum(1)
        E.append(p[90:171].sum()/p.sum()); arr.append((G*p).sum()/p.sum()); ps.append((G*q).sum()/max(q.sum(), 1e-300))
    print(tag, 'obs energy share 9-17 s: median', np.median(E), 'energy centroid obs', np.median(arr), 'sim', np.median(ps))
    R[tag] = dict(share=float(np.median(E)), obs_centroid=float(np.median(arr)), sim_centroid=float(np.median(ps)), signs={})
    for sg in itertools.product((1, -1), repeat=3):
        sg = np.array(sg); row = []
        for s in sim[c]:
            t, v = sim[c][s]
            if abs(v).max() == 0: continue
            to, w = W[s]; b = best(t, v*sg, cut(to, w, 9, g))
            G = np.arange(0, 15.9, .1); f0 = cut(to, w, 1, G); n = np.linalg.norm(f0); m = []
            for q in np.arange(-1, 1.001, .02):
                m.append(np.linalg.norm(cut(t, v*sg, 1+q, G)-f0)/n)
            y = cut(t, v*sg, 1, G); cc = max((cut(t, v*sg, 1+q, G)*f0).sum()/n/max(np.linalg.norm(cut(t, v*sg, 1+q, G)), 1e-300) for q in np.arange(-1, 1.001, .02))
            comp = [max((cut(t, v*sg, 1+q, G)[:, k]*f0[:, k]).sum()/max(np.linalg.norm(cut(t, v*sg, 1+q, G)[:, k])*np.linalg.norm(f0[:, k]), 1e-300) for q in np.arange(-1, 1.001, .1)) for k in range(3)]
            row.append([b[0], b[1], m[50], min(m), cc]+comp+[np.linalg.norm(y)/n])
        X = np.median(np.array(row), 0); R[tag]['signs'][str(sg.tolist())] = X.tolist()
        print(tag, sg.tolist(), 'win9-17 unit/free %.4f %.4f | full 1-17s no shift %.4f, |shift|<=1s %.4f, corr %.3f, comp corr h/v/n %.3f %.3f %.3f, amp %.3f' % tuple(X))
# strongest stations
for tag in obs:
    L = sorted(((np.abs(filt(obs[tag][s][:, 0], obs[tag][s][:, [2, 4, 6]])).max(0).tolist(), np.abs(sim[c][s][1]).max(0).tolist(), s) for s in sim[c]), key=lambda x: -max(x[0]))[:12]
    for a, b, s in L: print(tag, s, 'obs peak h/v/n', np.round(a, 3), 'sim', np.round(b, 3))
print('CONV_JSON', json.dumps(R))
