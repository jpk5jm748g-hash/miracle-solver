#!/usr/bin/env python3
"""R29 / Sec. 9.4 p. 8888, App. G.14, G.47: translation-invariant clique partitions of the 984
nonedges of Gamma = C4 x C4 x C3 (Cayley graph of T = Z4^2 x Z3 with units +-e1, +-e2, +-e3).
Cost A = 2 sum_K |K| (blocks of size 2 cost 4).  Known: 480 <= min A <= 1152 (batch15_clique.py).

A partition invariant under all translations is a union of translation orbits of blocks.
For a block B with stabilizer S = {s : B+s = B}, its orbit has 48/|S| blocks and covers each
pair {u, u+delta} exactly lambda_B(delta)/|S| times, lambda_B(delta) = #{(b,b') in B^2: b'-b = delta}.
So an invariant partition = a family of orbits whose lambda_B/|S| are 0/1 and sum to 1 on the set
D of the 41 nonzero non-unit differences (exact cover).  Orbit cost = (48/|S|) * 2|B|.

Part 1: type (a) of the record: subgroup E = {(x,y,0): x+y even} plus full orbits of base blocks of
        sizes 6, 2, 2 (exhaustive).  Part 2: type (b) is impossible (parity argument, checked).
Part 3: exact minimum-cost branch and bound over ALL invariant partitions (all orbit types),
        with a wall-clock cap; if it finishes, the minimum over invariant partitions is certified.
Every partition reported is re-verified from scratch (each nonedge exactly once, blocks independent).
Integer/set arithmetic only.
"""
import itertools, sys, time
T0 = time.time(); CAP = float(sys.argv[1]) if len(sys.argv) > 1 else 780.0
SHARD = int(sys.argv[2]) if len(sys.argv) > 2 else 0; NSH = int(sys.argv[3]) if len(sys.argv) > 3 else 1
G = [(a, b, c) for a in range(4) for b in range(4) for c in range(3)]
add = lambda x, y: ((x[0] + y[0]) % 4, (x[1] + y[1]) % 4, (x[2] + y[2]) % 3)
neg = lambda x: ((-x[0]) % 4, (-x[1]) % 4, (-x[2]) % 3)
sub = lambda x, y: add(x, neg(y))
ZERO = (0, 0, 0)
UNITS = {(1, 0, 0), (3, 0, 0), (0, 1, 0), (0, 3, 0), (0, 0, 1), (0, 0, 2)}
D = [g for g in G if g != ZERO and g not in UNITS]; assert len(D) == 41
Dset = set(D)

def verify(blocks):
    idx = {v: i for i, v in enumerate(G)}
    E = {frozenset((idx[x], idx[add(x, u)])) for x in G for u in UNITS}
    NON = {frozenset(p) for p in itertools.combinations(range(48), 2)} - E
    assert len(E) == 144 and len(NON) == 984
    cover = [frozenset((idx[a], idx[b])) for K in blocks for a, b in itertools.combinations(sorted(K), 2)]
    assert len(cover) == len(set(cover)) == 984 and set(cover) == NON
    return sum(2 * len(K) for K in blocks)

def orbit(B):
    return {frozenset(add(b, t) for b in B) for t in G}

def lam(B):
    L = {}
    for b in B:
        for c in B:
            if b != c: d = sub(c, b); L[d] = L.get(d, 0) + 1
    return L

def stab(B):
    Bs = frozenset(B); return [t for t in G if frozenset(add(b, t) for b in B) == Bs]

# ---------------- baseline (batch15_clique.py, R25) ----------------
BASE15 = [((0,0,0),(0,1,1),(2,1,0),(2,2,2),(3,0,2),(3,2,1)), ((0,0,0),(1,2,1),(3,1,2)),
          ((0,0,0),(0,2,0)), ((0,0,0),(2,0,0)), ((0,0,0),(1,1,0),(2,2,0),(3,3,0))]
_bl = set()
for B in BASE15: _bl |= {frozenset(add(b, t) for b in B) for t in G}
A15 = verify(_bl); assert A15 == 1152
print(f'baseline invariant partition of R25 re-verified: A = {A15}')
# ---------------- Part 1 ----------------
E = [g for g in G if g[2] == 0 and (g[0] + g[1]) % 2 == 0]
assert all(sub(x, y) in E for x in E for y in E) and not (set(E) & UNITS)
Ra = [d for d in D if d not in E]; assert len(Ra) == 34
assert all(d != neg(d) for d in Ra)
sols = []
Raset = set(Ra)
def ext(B, used, start):
    if len(B) == 6:
        rest = Raset - used
        pairs = []
        rl = sorted(rest)
        if len(rl) == 4:
            d1 = rl[0]
            if neg(d1) in rest:
                r2 = rest - {d1, neg(d1)}; d2 = min(r2)
                if neg(d2) in r2: sols.append((tuple(B), (d1, d2)))
        return
    for i in range(start, len(Ra)):
        x = Ra[i]
        new = set()
        ok = True
        for b in B:
            for d in (sub(x, b), sub(b, x)):
                if d not in Raset or d in used or d in new: ok = False; break
                new.add(d)
            if not ok: break
        if ok: ext(B + [x], used | new, i + 1)
ext([ZERO], set(), 0)
print(f'Part 1 (type a): {len(sols)} base-block solutions (B1 containing 0, ordered elements), t={time.time()-T0:.1f}s', flush=True)
best = A15
if sols:
    B1, (d1, d2) = sols[0]
    blocks = set()
    for t in G:
        blocks.add(frozenset(add(e, t) for e in E))
    blocks |= orbit(B1) | orbit((ZERO, d1)) | orbit((ZERO, d2))
    A = verify(blocks)
    print(f'  example: B1={B1}, B2={{0,{d1}}}, B3={{0,{d2}}}; {len(blocks)} blocks, A={A}')
    print(f'CERTIFIED: explicit translation-invariant clique partition of the 984 nonedges with A = {A} added capacitors (verified exactly) => min A <= {A}')
    best = A
else:
    print('CERTIFIED (nonexistence): no type-(a) difference family (E + base blocks of sizes 6,2,2) exists')

# ---------------- Part 2 ----------------
Rb = [d for d in D if d != (2, 0, 0)]
invol = [d for d in Rb if d == neg(d)]
print(f'Part 2 (type b): remaining differences contain involutions {invol}; every full-orbit base block has a symmetric '
      f'difference multiset, so an involution occurs an even number of times')
assert invol
print('CERTIFIED (nonexistence): type (b) (subgroup {0,(2,0,0)} plus two full-orbit base blocks of size 5) is impossible')

# ---------------- Part 3: all invariant partitions ----------------
# options: canonical blocks B containing 0, independent, lambda/|S| in {0,1} on D
subgroups = set()
for k in range(1, 4):
    for gens in itertools.combinations([g for g in G if g != ZERO], k):
        H = {ZERO}; frontier = [ZERO]
        while frontier:
            x = frontier.pop()
            for g in gens:
                y = add(x, g)
                if y not in H: H.add(y); frontier.append(y)
        subgroups.add(frozenset(H))
subgroups = [H for H in subgroups if not (H & UNITS)]
options = {}   # canonical frozenset -> (covered items frozenset, cost)
def canon(B):
    return min(tuple(sorted(sub(b, x) for b in B)) for x in B)
def consider(B):
    S = stab(B); L = lam(B)
    if any(d not in Dset for d in L): return
    if any(v != len(S) for v in L.values()): return
    c = canon(B)
    if c in options: return
    options[c] = (frozenset(L), (48 // len(S)) * 2 * len(B))
# trivial-stabilizer blocks: distinct differences
def dfs(B, used, start):
    if len(B) >= 2: consider(B)
    for i in range(start, len(D)):
        x = D[i]; new = []
        ok = True
        for b in B:
            for d in (sub(x, b), sub(b, x)):
                if d not in Dset or d in used or d in new: ok = False; break
                new.append(d)
            if not ok: break
        if ok: dfs(B + [x], used | set(new), i + 1)
dfs([ZERO], frozenset(), 0)
# stabilized blocks: unions of cosets of a nontrivial independent subgroup S
for S in subgroups:
    if len(S) == 1: continue
    cos = []; seen = set()
    for g in G:
        if g in seen: continue
        C = frozenset(add(g, s) for s in S); seen |= C; cos.append(C)
    base = [C for C in cos if ZERO in C][0]
    others = [C for C in cos if C != base]
    def dfs2(B, start):
        consider(sorted(B))
        for i in range(start, len(others)):
            nb = B | others[i]
            if any(sub(x, y) in UNITS for x in nb for y in nb if x != y): continue
            L = lam(nb)
            if any(v > len(nb) for v in L.values()): continue
            dfs2(nb, i + 1)
    dfs2(set(base), 0)
for B in BASE15: assert canon(B) in options, ('baseline block missing from option list', B)
opts = list(options.items())
print(f'Part 3: {len(opts)} orbit types (all stabilizers), {len(subgroups)} independent subgroups, t={time.time()-T0:.1f}s', flush=True)
rate = min(cost / len(cov) for _, (cov, cost) in opts)
print(f'  minimum cost per covered difference over all orbit types = {rate:.4f}')
by_item = {d: [] for d in D}
for c, (cov, cost) in opts:
    for d in cov: by_item[d].append((cost, cov, c))
for d in D: by_item[d].sort(key=lambda o: o[0] / len(o[1]))
UB = [best]; BEST = [None]; nodes = [0]; timed_out = [False]
def lb(uncov):
    tot = 0.0
    for d in uncov:
        m = None
        for o in by_item[d]:          # sorted by ratio: first feasible one is the minimum
            if o[1] <= uncov: m = o[0] / len(o[1]); break
        if m is None: return None     # some item cannot be covered any more
        tot += m
    return tot
def bb(uncov, cost, chosen, depth=0):
    nodes[0] += 1
    if nodes[0] % 2000 == 0 and time.time() - T0 > CAP: timed_out[0] = True
    if timed_out[0]: return
    if not uncov:
        if cost < UB[0]: UB[0] = cost; BEST[0] = list(chosen); print(f'  improved invariant partition: A = {cost}', flush=True)
        return
    b = lb(uncov)
    if b is None or cost + b >= UB[0] - 1e-9: return
    d = min(uncov, key=lambda x: sum(1 for o in by_item[x] if o[1] <= uncov))
    feas = [o for o in by_item[d] if o[1] <= uncov]
    for j, o in enumerate(feas):
        if depth == 0 and j % NSH != SHARD: continue
        bb(uncov - o[1], cost + o[0], chosen + [o[2]], depth + 1)
bb(frozenset(D), 0, [])
if BEST[0] is not None:
    blocks = set()
    for c in BEST[0]: blocks |= orbit(c)
    A = verify(blocks)
    print(f'CERTIFIED: explicit translation-invariant clique partition with A = {A} (verified exactly) => min A <= {A}; base blocks {BEST[0]}')
if timed_out[0]:
    print(f'Part 3 incomplete after {nodes[0]} nodes (cap {CAP}s): no claim about the invariant minimum; best invariant A found = {UB[0]}')
else:
    print(f'CERTIFIED: shard {SHARD}/{NSH} of the exhaustive invariant search is complete ({nodes[0]} nodes): no translation-invariant partition '
          f'in this shard has A < {UB[0]}. If all {NSH} shards print this line with the same bound, min A over invariant partitions = {UB[0]}')
print(f'total time {time.time()-T0:.1f}s')
