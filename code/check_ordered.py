"""Theorem 1 and Proposition 1: random ordered-block networks.

Each random network has L blocks with a common elasticity in each block,
cycles inside blocks, random gross markups in [1, 3] (productivity equal
to the markup, so unit wages give unit prices), and the household in
block 1 together with other block-1 producers.

Two factors.  At several relative wages r we compute
  * the slope -d log R / d log r by a central difference,
  * the right side of the identity of Proposition 1,
        theta_L - sum_l Delta_l c_l ,
    with c_l built from paid flows across interface l and ordinary
    exposures at the first node beyond it,
and check that the two agree, that every c_l lies in [-1, 1], and that the
slope is at least theta_L - Gamma whenever Gamma <= theta_L.

Three factors.  For networks with Gamma < theta_L we check the secant
bound osc(Phi(x) - Phi(y)) >= (theta_L - Gamma) osc(x - y) on random pairs of
log-wage vectors, Phi_f = log Lambda_f - log w_f.
"""
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from network import Good, Network, ordinary_exposure

mp.mp.dps = 30
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'check_ordered.out')


def random_ordered(rng, L, nper, thetas, factors=('K', 'L'), maxmark=3.0):
    goods = {}
    names = {l: [f'g{l}_{k}' for k in range(nper)] for l in range(1, L + 1)}
    blk = {nm: l for l in names for nm in names[l]}
    for l in range(1, L + 1):
        for nm in names[l]:
            inputs = {}
            for l2 in range(l, L + 1):
                for nm2 in names[l2]:
                    if nm2 != nm and rng.random() < 0.4:
                        inputs[nm2] = rng.uniform(0.05, 1)
            for f in factors:
                if (l == L and rng.random() < 0.85) or rng.random() < 0.25:
                    inputs[f] = rng.uniform(0.05, 1)
            # every good reaches a factor: a factor or a later-block input
            if not any(k in factors or blk[k] > l for k in inputs):
                if l < L:
                    inputs[rng.choice(names[l + 1])] = rng.uniform(0.05, 1)
                else:
                    inputs[rng.choice(factors)] = rng.uniform(0.05, 1)
            mu = rng.uniform(1, maxmark) if rng.random() < 0.7 else 1
            goods[nm] = Good(thetas[l - 1], inputs, mu=mu, A=mu, block=l)
    hh_inputs = {nm: rng.uniform(0.05, 1) for nm in names[1]}
    if rng.random() < 0.5:
        hh_inputs[rng.choice(names[2])] = rng.uniform(0.05, 1)
    net = Network(list(factors), goods, thetas[0], hh_inputs)
    return net


def reaches_all_factors(net):
    seen, stack = set(), list(net.hh.inputs)
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n in net.goods:
            stack += list(net.goods[n].inputs)
    return all(f in seen for f in net.factors)


def interface_contrasts(net, r, L):
    """c_l = E_paid[X_{a_l} | K] - E_paid[X_{a_l} | L] for l = 1..L-1."""
    w = {'K': mp.mpf(r), 'L': mp.mpf(1)}
    p, S, SH = net.matrices(w)
    X = ordinary_exposure(net, w, {'K': 1, 'L': 0})
    names = net.names
    idx = {k: i for i, k in enumerate(names)}
    n = len(names)
    M = mp.eye(n)
    rhs = mp.matrix(n, 1)
    for a in names:
        d = 1 / net.goods[a].mu
        for b, s in S[a].items():
            if b in idx:
                M[idx[b], idx[a]] -= d * s
    for b, s in SH.items():
        rhs[idx[b]] += s
    rev = mp.lu_solve(M, rhs)
    pis = {}
    for f in ('K', 'L'):
        M2 = mp.eye(n)
        r2 = mp.matrix(n, 1)
        for a in names:
            d = 1 / net.goods[a].mu
            for b, s in S[a].items():
                if b in idx:
                    M2[idx[a], idx[b]] -= d * s
                elif b == f:
                    r2[idx[a]] += d * s
        pis[f] = mp.lu_solve(M2, r2)

    def pi(b, f):
        if b in ('K', 'L'):
            return mp.mpf(1 if b == f else 0)
        return pis[f][idx[b]]

    def blk(b):
        return 10 ** 9 if b in ('K', 'L') else net.goods[b].block

    lam = {f: sum(SH[b] * pi(b, f) for b in SH) for f in ('K', 'L')}
    cs = []
    for l in range(1, L):
        flow = {}
        for b, s in SH.items():          # the household is in block 1
            if blk(b) > l:
                flow[b] = flow.get(b, 0) + s
        for a in names:
            if blk(a) <= l:
                d = 1 / net.goods[a].mu
                for b, s in S[a].items():
                    if blk(b) > l:
                        flow[b] = flow.get(b, 0) + rev[idx[a]] * d * s
        num = {f: sum(fl * pi(b, f) * X[b] for b, fl in flow.items()) for f in ('K', 'L')}
        cs.append(num['K'] / lam['K'] - num['L'] / lam['L'])
    return cs


def Phi(net, logw):
    w = {f: mp.e ** x for f, x in zip(net.factors, logw)}
    lam = net.payments(w)
    return [mp.log(lam[f]) - x for f, x in zip(net.factors, logw)]


def osc(v):
    return max(v) - min(v)


def main(seed=20261217, trials=120):
    rng = random.Random(seed)
    lines = []
    worst_gap, worst_margin, worst_c, count, count_sub = 0, mp.inf, 0, 0, 0
    for t in range(trials):
        L = rng.choice([2, 3, 4])
        thetas = [rng.choice([0.3, 0.5, 0.8, 1.0, 1.3, 2.0, 3.0]) * rng.uniform(0.8, 1.2) for _ in range(L)]
        if t % 3 == 0:
            thetas[rng.randrange(L)] = 1.0
        if t % 4 == 0:   # push toward the threshold Gamma <= theta_L
            thetas = [thetas[-1] * rng.uniform(0.7, 1.3) for _ in range(L - 1)] + [thetas[-1]]
        net = random_ordered(rng, L, rng.choice([2, 3]), thetas)
        if not reaches_all_factors(net):
            continue
        Gam = sum(abs(thetas[l + 1] - thetas[l]) for l in range(L - 1))
        for r in (mp.mpf('0.01'), mp.mpf('0.3'), mp.mpf(1), mp.mpf(4), mp.mpf(100)):
            sl = net.neg_log_slope(r)
            cs = interface_contrasts(net, r, L)
            ident = thetas[-1] - sum((thetas[l + 1] - thetas[l]) * cs[l] for l in range(L - 1))
            worst_gap = max(worst_gap, abs(sl - ident))
            worst_c = max(worst_c, max(abs(c) for c in cs))
            assert all(abs(c) <= 1 + mp.mpf(10) ** -20 for c in cs)
            if Gam <= thetas[-1]:
                worst_margin = min(worst_margin, sl - (thetas[-1] - Gam))
                count_sub += 1
            count += 1
    assert worst_gap < mp.mpf(10) ** -8
    assert worst_margin > -mp.mpf(10) ** -8
    lines.append('Two factors, random ordered networks with cycles inside blocks and markups in [1,3]')
    lines.append(f'  slope evaluations: {count} (of which {count_sub} with Gamma <= theta_L)')
    lines.append(f'  largest |numerical slope - identity of Proposition 1|: {mp.nstr(worst_gap, 3)}')
    lines.append(f'  largest |c_l|: {mp.nstr(worst_c, 10)} (must be <= 1)')
    lines.append(f'  smallest slope - (theta_L - Gamma) when Gamma <= theta_L: {mp.nstr(worst_margin, 10)} (must be >= 0)')

    worst_ratio, pairs = mp.inf, 0
    for t in range(40):
        L = rng.choice([2, 3])
        last = rng.uniform(0.5, 2.5)
        thetas = [last * rng.uniform(0.75, 1.25) for _ in range(L - 1)] + [last]
        Gam = sum(abs(thetas[l + 1] - thetas[l]) for l in range(L - 1))
        if Gam >= last:
            continue
        net = random_ordered(rng, L, 2, thetas, factors=('K', 'L', 'N'))
        if not reaches_all_factors(net):
            continue
        for _ in range(4):
            x = [mp.mpf(rng.uniform(-3, 3)) for _ in range(3)]
            y = [mp.mpf(rng.uniform(-3, 3)) for _ in range(3)]
            dP = [a - b for a, b in zip(Phi(net, x), Phi(net, y))]
            ratio = osc(dP) / osc([a - b for a, b in zip(x, y)]) / (last - Gam)
            worst_ratio = min(worst_ratio, ratio)
            pairs += 1
    assert worst_ratio >= 1 - mp.mpf(10) ** -15
    lines.append('Three factors, networks with Gamma < theta_L')
    lines.append(f'  random secant pairs: {pairs}')
    lines.append(f'  smallest osc(Phi(x)-Phi(y)) / [(theta_L-Gamma) osc(x-y)]: {mp.nstr(worst_ratio, 10)} (must be >= 1)')
    text = '\n'.join(lines)
    print(text)
    with open(OUT, 'w', newline='\n') as fh:
        fh.write(text + '\n')


if __name__ == '__main__':
    main()
