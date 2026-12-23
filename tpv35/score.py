"""Scores fixed before the run: window 9-17 s, 0.1 s sampling, 4th-order zero-phase 1 Hz filter,
one common shift per station (start 0.1..9.9 s), unit gain and nonnegative free gain."""
import sys, io, json, glob, re, zipfile, hashlib, base64, urllib.request, pathlib
import numpy as np
from scipy.signal import butter, filtfilt
out = {}; cases = sys.argv[1:]
URL = 'https://strike.scec.org/cvws/download/'
def table(txt):
    r = []
    for l in txt.splitlines():
        try: v = [float(x.replace('D', 'E')) for x in l.split()]
        except ValueError: continue
        if len(v) >= 7: r.append(v[:7])
    return np.array(r)
def filt(t, v):
    fs = (len(t)-1)/(t[-1]-t[0]); b, a = butter(4, 1.0, fs=fs); return filtfilt(b, a, v, axis=0)
sta = [l.split() for l in open('upstream/case_input/test.tpv35/tpv35_station_locations.txt')][1:]
obs = {}
for tag, fn in (('Ma', 'tpv35_parkfield_data_ma_et_al.zip'), ('NGA', 'tpv35_parkfield_data_nga_west_2.zip')):
    d = urllib.request.urlopen(URL+fn, timeout=120).read(); z = zipfile.ZipFile(io.BytesIO(d))
    names = [n for n in z.namelist() if not n.endswith('/')]
    print('OBS', tag, len(d), hashlib.sha256(d).hexdigest(), len(names), names[:3]); obs[tag] = {}
    for s in sta:
        c = [n for n in names if s[0].lower() in pathlib.Path(n).name.lower()]
        if len(c) != 1: print('OBS?', tag, s[0], c); continue
        q = table(z.read(c[0]).decode(errors='replace')); obs[tag][s[0]] = q
    k = next(iter(obs[tag])); print('EX', k, obs[tag][k].shape, obs[tag][k][[0, 1, -1]].tolist())
g = np.arange(81)*0.1
def nint(x): return int(np.floor(abs(x)+0.5)*(1 if x >= 0 else -1))
def load(case):
    r = {}
    seen = {}
    for s in sta:
        f = 'body%sst%sdp000.txt' % tuple(('-%03d' % -k if k < 0 else '%03d' % k) for k in (nint(float(s[2])/100), nint(float(s[3])/100)))
        seen.setdefault(f, []).append(s[0])
    for f, names in seen.items():
        p = pathlib.Path(case, f)
        if not p.exists(): print('NOFILE', case, f, names); continue
        if len(names) > 1: print('SHARED', f, names)
        q = table(p.read_text())
        if q[0, 0] > 0: q = np.vstack([np.zeros((1, 7)), q])
        r[names[0]] = (q[:, 0], filt(q[:, 0], q[:, [2, 4, 6]]))
    return r
def best(t, v, w):
    # all breakpoints of start time s where s+g_i hits a sample; exact segment minimisation
    dt = t[1]-t[0]; bp = np.unique(np.concatenate([np.array([0.1, 9.9]), ((t[None]-g[:, None]).ravel())])); bp = bp[(bp >= 0.1) & (bp <= 9.9)]
    bp = bp[np.r_[True, np.diff(bp) > 1e-9]]
    V = np.stack([np.interp(bp[:, None]+g[None], t, v[:, c]) for c in range(3)], 2).reshape(len(bp), -1)
    W = w.ravel(); n2 = W@W; A = V[:-1]; B = np.diff(V, axis=0)
    e2 = (B*B).sum(1); q = np.clip(-((A-W)*B).sum(1)/np.maximum(e2, 1e-300), 0, 1)
    R = ((A+q[:, None]*B-W)**2).sum(1); i = R.argmin(); unit = np.sqrt(R[i]/n2)
    d0, d1, e0, e1 = A@W, B@W, (A*A).sum(1), (A*B).sum(1)
    with np.errstate(all='ignore'): qs = (d0*e1-d1*e0)/(d1*e1-d0*e2)
    free = 1.0
    for qq in (np.zeros_like(q), np.ones_like(q), np.where(np.isfinite(qs) & (qs > 0) & (qs < 1), qs, 0)):
        D = np.maximum(d0+qq*d1, 0); E = e0+2*qq*e1+qq**2*e2
        free = min(free, np.sqrt(max(0, 1-(D**2/np.maximum(E, 1e-300)).max()/n2)))
    return unit, free, np.sqrt((V*V).sum(1).max()/n2), float(bp[i]+q[i]*(bp[i+1]-bp[i]))
sim = {}
for c in cases:
    sim[c] = load(c); rows = [np.loadtxt(f, ndmin=2) for f in glob.glob(c+'/frt.txt*')]
    F = np.vstack(rows); _, ix = np.unique(np.round(F[:, [0, 2]], 3), axis=0, return_index=True); F = F[ix]
    dx = np.diff(np.unique(np.round(F[:, 0], 3))).max(); xs, zs = F[:, 0], F[:, 2]
    a = dx*dx*np.where((abs(xs-xs.min()) < 1) | (abs(xs-xs.max()) < 1), .5, 1)*np.where((abs(zs-zs.min()) < 1) | (abs(zs) < 1), .5, 1)
    slip = np.hypot(F[:, 4], F[:, 5]); M0 = 30e9*(a*slip).sum(); pk = F[:, 7:11].max(1); print('COLMAX', c, [float(x) for x in abs(F).max(0)])
    out[c] = dict(dx=float(dx), nodes=len(F), area_km2=float(a.sum()/1e6), slipped_km2=float(a[pk >= 1e-3].sum()/1e6), colmax=[float(x) for x in abs(F).max(0)], ruptured_km2=float(a[F[:, 3] < 1e4].sum()/1e6), slip_gt_1cm_km2=float(a[slip > .01].sum()/1e6), max_slip=float(slip.max()), M0=float(M0), Mw=float(2/3*(np.log10(M0)-9.1)), stations=len(sim[c]))
    for tag in obs:
        L = []
        for s, (t, v) in sim[c].items():
            if s not in obs[tag]: continue
            o = obs[tag][s]; w = filt(o[:, 0], o[:, [2, 4, 6]]); w = np.stack([np.interp(9+g, o[:, 0], w[:, k]) for k in range(3)], 1)
            L.append((s,)+best(t, v, w))
        X = np.array([l[1:] for l in L]); out[c][tag] = dict(n=len(L), unit=float(np.median(X[:, 0])), free=float(np.median(X[:, 1])), amp=float(np.median(X[:, 2])), free_min=float(X[:, 1].min()), unit_min=float(X[:, 0].min()), rows=[[l[0]]+[round(float(x), 6) for x in l[1:]] for l in L])
T = np.arange(0, 18.0, 0.1); conv = {}
for i in range(len(cases)):
    for j in range(i+1, len(cases)):
        e = []
        for s in sim[cases[i]]:
            if s in sim[cases[j]]:
                u, v = (np.stack([np.interp(T, sim[c][s][0], sim[c][s][1][:, k]) for k in range(3)], 1) for c in (cases[i], cases[j])); n = np.linalg.norm(v)
                if n == 0 or np.linalg.norm(u) == 0: print('ZERO', cases[i], cases[j], s, np.linalg.norm(u), n); continue
                t0, v0 = sim[cases[i]][s]; sh = [np.linalg.norm(np.stack([np.interp(T[20:-20]+q, t0, v0[:, k]) for k in range(3)], 1)-v[20:-20])/np.linalg.norm(v[20:-20]) for q in np.arange(-2, 2.001, .01)]
                e.append((np.linalg.norm(u-v)/n, min(sh), -2+.01*int(np.argmin(sh))))
        conv[cases[i]+' vs '+cases[j]] = dict(n=len(e), median=float(np.median([x[0] for x in e])), max=float(max(x[0] for x in e)), shifted_median=float(np.median([x[1] for x in e])), shifted_max=float(max(x[1] for x in e)), shift_median=float(np.median([x[2] for x in e])))
out['convergence_0_18s'] = conv
common = [s for s in sim[cases[0]] if all(s in sim[c] and np.abs(sim[c][s][1]).max() > 0 for c in cases)]
for c in cases:
    for tag in obs:
        X = np.array([r[1:4] for r in out[c][tag]['rows'] if r[0] in common]); out[c][tag]['common'] = [len(X)]+[float(x) for x in np.median(X, 0)]
json.dump(out, open('scores.json', 'w'), indent=1); print('RESULT_JSON_BEGIN'); print(json.dumps(out)); print('RESULT_JSON_END')
