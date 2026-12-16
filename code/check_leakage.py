"""Bounded cumulative leakage: random tests of the slope bound.

(1) The one-interface moment bound: for any finite law of pairs (x, rho)
    with x in [0,1] and rho in [1/chi, chi], Z = x rho/(x rho + 1 - x),
    the ratio Cov(X,Z)/(v(1-v)), v = E Z, is at least -kappa(chi).
(2) Random acyclic ordered networks: with chi the ratio of the largest to
    the smallest product of reciprocal markups along complete supported
    paths, the two-factor slope -dlogR/dlogr is at least
    theta_L - sum (Delta_l)_+ - kappa(chi) sum (-Delta_l)_+ .
"""
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from network import Good, Network

mp.mp.dps = 30
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'check_leakage.out')


def kappa(chi):
    s = mp.sqrt(chi)
    return ((s - 1) / (s + 1)) ** 2


def moment_test(rng, trials=200000):
    worst = mp.inf
    for _ in range(trials):
        chi = mp.mpf(rng.choice([1.5, 2, 4, 9, 36, 100]))
        k = rng.choice([2, 3, 4, 5])
        ws = [rng.random() for _ in range(k)]
        tot = sum(ws)
        ws = [w / tot for w in ws]
        xs = [mp.mpf(rng.random()) for _ in range(k)]
        rhos = [chi ** mp.mpf(rng.uniform(-1, 1)) if rng.random() < 0.5 else chi ** rng.choice([-1, 1]) for _ in range(k)]
        zs = [x * rh / (x * rh + 1 - x) for x, rh in zip(xs, rhos)]
        v = sum(w * z for w, z in zip(ws, zs))
        cov = sum(w * x * (z - v) for w, x, z in zip(ws, xs, zs))
        ratio = cov / (v * (1 - v)) / kappa(chi)
        worst = min(worst, ratio)
    return worst


def random_acyclic(rng, L, nper, thetas):
    goods = {}
    order = []
    names = {l: [f'g{l}_{k}' for k in range(nper)] for l in range(2, L + 1)}
    for l in range(2, L + 1):
        order += names[l]
    pos = {n: i for i, n in enumerate(order)}
    for l in range(2, L + 1):
        for nm in names[l]:
            inputs = {}
            for nm2 in order:
                if pos[nm2] > pos[nm] and rng.random() < 0.45:
                    inputs[nm2] = rng.uniform(0.05, 1)
            for f in ('K', 'L'):
                if rng.random() < (0.9 if l == L else 0.35):
                    inputs[f] = rng.uniform(0.05, 1)
            if not inputs:
                inputs[rng.choice(['K', 'L'])] = 1
            mu = rng.choice([1, 1, rng.uniform(1, 1.6), rng.uniform(1, 4)])
            goods[nm] = Good(thetas[l - 1], inputs, mu=mu, A=mu, block=l)
    hh = {nm: rng.uniform(0.05, 1) for nm in names[2]}
    return Network(['K', 'L'], goods, thetas[0], hh)


def reaches_both(net):
    seen, stack = set(), list(net.hh.inputs)
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n in net.goods:
            stack += list(net.goods[n].inputs)
    return 'K' in seen and 'L' in seen


def path_discounts(net):
    out = []

    def dfs(node, prod):
        g = net.goods[node]
        d = prod / g.mu
        for b in g.inputs:
            if b in ('K', 'L'):
                out.append(d)
            else:
                dfs(b, d)
    for b in net.hh.inputs:
        dfs(b, mp.mpf(1))
    return out


def main(seed=20261217):
    rng = random.Random(seed)
    lines = []
    w = moment_test(rng)
    assert w >= -1 - mp.mpf(10) ** -20
    lines.append('(1) Lemma 5: random laws with 2 to 5 atoms, chi in {1.5,2,4,9,36,100}, 200000 draws')
    lines.append(f'    smallest Cov(X,Z)/(v(1-v)) divided by kappa(chi): {mp.nstr(w, 8)} (must be >= -1)')
    worst = mp.inf
    n = 0
    for t in range(60):
        L = rng.choice([2, 2, 3])
        thetas = [rng.choice([0.4, 0.7, 1.0, 1.5, 2.5, 4.0]) * rng.uniform(0.8, 1.25) for _ in range(L)]
        net = random_acyclic(rng, L, rng.choice([2, 3]), thetas)
        if not reaches_both(net):
            continue
        ds = path_discounts(net)
        chi = max(ds) / min(ds)
        k = kappa(chi)
        bound = thetas[-1]
        for l in range(L - 1):
            D = thetas[l + 1] - thetas[l]
            bound -= max(D, 0) + k * max(-D, 0)
        for r in (mp.mpf('0.02'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(3), mp.mpf(50)):
            sl = net.neg_log_slope(r)
            worst = min(worst, sl - bound)
            n += 1
    assert worst > -mp.mpf(10) ** -15
    lines.append('(2) Theorem 3(a): random acyclic ordered networks, 2 or 3 blocks, markups up to 4')
    lines.append(f'    slope evaluations: {n}; smallest slope minus bound: {mp.nstr(worst, 6)} (must be >= 0 up to rounding)')
    text = '\n'.join(lines)
    print(text)
    with open(OUT, 'w', newline='\n') as fh:
        fh.write(text + '\n')


if __name__ == '__main__':
    main()
