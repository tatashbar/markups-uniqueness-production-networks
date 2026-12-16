"""Constructions behind the sharpness statements, and the worked examples.

(a) Mirror construction for two blocks with path-discount ratio chi:
    the unit slope equals theta_U - kappa(chi) (theta_D - theta_U).
(b) Spine construction for a prescribed elasticity sequence with
    Gamma > theta_L: the unit slope is negative and equal supplies have
    at least three equilibrium wages.  Bypass discounts are built from
    chains of one-input producers with gross markup 6/5 each.
(c) A third factor added to the mirror network (Proposition 2).
(d) Exact examples (sympy): R(r) = (1+4r^2)/(r(4+r^2)) of Section 6, its
    unmarked counterpart, and the boundary case R(r) = (1+3r^2)/(r(3+r^2)).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
import sympy as sp
from network import Good, Network

mp.mp.dps = 40
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'examples.out')


def kappa(chi):
    s = mp.sqrt(chi)
    return ((s - 1) / (s + 1)) ** 2


def mirror(thetaD, thetaU, chi, odds=None, arm_mark=mp.mpf(6) / 5):
    """Household (elasticity thetaD) buys two upstream goods with weights 1/2.
    Upstream good 1 has unit capital cost share s/(1+s), good 2 the mirror;
    the dominant factor of each is reached through a chain of one-input
    producers with total retention 1/chi (last link adjusts the product)."""
    chi = mp.mpf(chi)
    s = mp.sqrt(chi) if odds is None else mp.mpf(odds)
    goods = {}
    # chains: n links of arm_mark and one remainder link
    n = int(mp.floor(mp.log(chi) / mp.log(arm_mark)))
    rem = chi / arm_mark ** n

    def chain(prefix, factor):
        marks = [arm_mark] * n + ([rem] if rem > 1 else [])
        names = [f'{prefix}{k}' for k in range(len(marks))]
        for k, (nm, m) in enumerate(zip(names, marks)):
            nxt = names[k + 1] if k + 1 < len(names) else factor
            goods[nm] = Good(1, {nxt: 1}, mu=m, A=m, block=2)
        return names[0] if names else factor
    cK = chain('armK', 'K')
    cL = chain('armL', 'L')
    goods['U1'] = Good(thetaU, {cK: s / (1 + s), 'L': 1 / (1 + s)}, block=2)
    goods['U2'] = Good(thetaU, {'K': 1 / (1 + s), cL: s / (1 + s)}, block=2)
    return Network(['K', 'L'], goods, thetaD, {'U1': 1, 'U2': 1})


def spine(thetas, delta, nlinks, link_mark=mp.mpf(6) / 5):
    L = len(thetas)
    goods = {}
    opp = {'K': 'L', 'L': 'K'}
    for f in ('K', 'L'):
        for l in range(L - 1, 0, -1):          # a_l^f in block l+1
            D = thetas[l] - thetas[l - 1]       # Delta_l = theta_{l+1} - theta_l
            target = f if D >= 0 else opp[f]
            prev = target
            for k in range(nlinks, 0, -1):
                nm = f'b{l}{f}_{k}'
                goods[nm] = Good(1, {prev: 1}, mu=link_mark, A=link_mark, block=l + 1)
                prev = nm
            cont = f if l == L - 1 else f'a{l + 1}{f}'
            goods[f'a{l}{f}'] = Good(thetas[l], {cont: delta, prev: 1 - delta}, block=l + 1)
    return Network(['K', 'L'], goods, thetas[0], {'a1K': 1, 'a1L': 1})


def roots_of(net, lo=-40, hi=40, steps=400):
    """Sign changes of log R(r) on a log grid (equal supplies)."""
    xs = [lo + (hi - lo) * k / steps for k in range(steps + 1)]
    vals = [mp.log(net.rel_demand(mp.e ** x)) for x in xs]
    roots = []
    for k in range(steps):
        if vals[k] == 0:
            roots.append(mp.e ** xs[k])
        elif vals[k] * vals[k + 1] < 0:
            f = lambda x: mp.log(net.rel_demand(mp.e ** x))
            roots.append(mp.e ** mp.findroot(f, (xs[k], xs[k + 1]), solver='anderson'))
    return roots, vals[0], vals[-1]


def main():
    out = []
    P = out.append
    P('(a) Theorem 3, sharpness: two-block mirror, unit slope against theta_U - kappa(chi)(theta_D - theta_U)')
    for (tD, tU, chi) in [(5, 1, 9), (mp.mpf(7) / 2, 1, 36), (3, mp.mpf(1) / 2, 20), (2, mp.mpf(3) / 2, 4),
                          (mp.mpf(6) / 5, mp.mpf(1) / 3, 100)]:
        net = mirror(mp.mpf(tD), mp.mpf(tU), chi)
        sl = net.neg_log_slope(1)
        pred = tU - kappa(chi) * (tD - tU)
        assert abs(sl - pred) < mp.mpf(10) ** -10
        P(f'  thetaD={mp.nstr(tD,4)} thetaU={mp.nstr(tU,4)} chi={chi}: slope {mp.nstr(sl,12)}, formula {mp.nstr(pred,12)}')
    net = mirror(mp.mpf(3), mp.mpf(1) / 2, 20)
    rts, a, b = roots_of(net)
    assert len(rts) == 3
    P(f'  thetaD=3, thetaU=1/2, chi=20, equal supplies: equilibrium wages r = {[mp.nstr(x, 10) for x in rts]}')
    P(f'  largest gross markup in this network: {mp.nstr(max(g.mu for g in net.goods.values()), 6)}')

    P('(b) Theorem 2: spine construction for prescribed elasticity sequences, links of gross markup 6/5')
    for thetas, delta, n in [([mp.mpf(1) / 4, mp.mpf(5) / 4, mp.mpf(1) / 4], mp.mpf(1) / 10, 45),
                             ([mp.mpf(3) / 2, mp.mpf(9) / 10, mp.mpf(3) / 2, mp.mpf(9) / 10], mp.mpf(1) / 20, 70)]:
        L = len(thetas)
        Gam = sum(abs(thetas[l + 1] - thetas[l]) for l in range(L - 1))
        tau = (mp.mpf(5) / 6) ** n
        assert delta < (Gam - thetas[-1]) / (8 * Gam) and tau < delta ** L / 2
        bound = thetas[-1] - Gam + Gam * (2 * delta + 4 * tau / delta ** (L - 1))
        net = spine(thetas, delta, n)
        sl = net.neg_log_slope(1)
        rts, a, b = roots_of(net)
        assert sl <= bound < 0 and len(rts) == 3
        P(f'  thetas={[mp.nstr(t,3) for t in thetas]}, Gamma={mp.nstr(Gam,4)}, delta={mp.nstr(delta,3)}, '
          f'{n} links per bypass, tau={mp.nstr(tau,4)}')
        P(f'    unit slope {mp.nstr(sl,10)}, bound of the proof {mp.nstr(bound,10)}')
        P(f'    equal supplies: equilibrium wages r = {[mp.nstr(x, 8) for x in rts]}')
        P(f'    log R at r=e^-40: {mp.nstr(a,5)}, at r=e^40: {mp.nstr(b,5)}')
        P(f'    largest gross markup in the network: {mp.nstr(max(g.mu for g in net.goods.values()),5)}')

    P('(c) Proposition 2: a third factor N bought through a one-input good (mirror of (a), thetaD=3)')
    net3 = mirror(mp.mpf(3), mp.mpf(1) / 2, 20)
    net3.factors.append('N')
    net3.goods['EN'] = Good(1, {'N': 1}, block=2)
    net3.hh = Good(mp.mpf(3), {'U1': 1, 'U2': 1, 'EN': 1})
    net3.names = list(net3.goods.keys())
    net3.topo = net3._topological()
    for rv in rts_ab(mirror(mp.mpf(3), mp.mpf(1) / 2, 20)):
        Rs = [net3.rel_demand(rv, other={'N': wn}) for wn in (mp.mpf('0.1'), mp.mpf(1), mp.mpf(10))]
        assert max(Rs) - min(Rs) < mp.mpf(10) ** -25 and abs(Rs[0] - 1) < mp.mpf(10) ** -20
        def nl(x):
            lam = net3.payments({'K': rv, 'L': mp.mpf(1), 'N': mp.e ** x})
            return mp.log(lam['N'] / (mp.e ** x * lam['L']))
        xs = [mp.mpf(k) / 4 for k in range(-40, 41)]
        vals = [nl(x) for x in xs]
        assert all(vals[k + 1] < vals[k] for k in range(len(xs) - 1))
        wn = mp.e ** mp.findroot(nl, (xs[0], xs[-1]), solver='anderson')
        P(f'  r={mp.nstr(rv,10)}: K/L demand unchanged by w_N; N/L demand strictly decreasing in w_N; '
          f'equal supplies give w_N={mp.nstr(wn,10)}')

    P('(d) exact examples (sympy)')
    r = sp.symbols('r', positive=True)
    for name, R in [('marked, Section 6', (1 + 4 * r**2) / (r * (4 + r**2))),
                    ('boundary case', (1 + 3 * r**2) / (r * (3 + r**2)))]:
        num = sp.factor(sp.numer(sp.together(R - 1)))
        P(f'  {name}: numerator of R(r)-1 = {num}; positive roots {sp.solve(num, r)}')
    R = (1 + 4 * r**2) / (r * (4 + r**2))
    dR = sp.factor(sp.numer(sp.together(sp.diff(R, r))))
    P(f'  numerator of dR/dr: {dR}')
    turning = sorted(sp.solve(dR, r), key=lambda z: float(z))
    for z in turning:
        P(f'    turning wage r = {z} = {sp.N(z, 10)}, supply ratio R = {sp.N(R.subs(r, z), 10)}')
    Ru = (9 + r**2) / (r * (1 + 9 * r**2))
    dRu = sp.factor(sp.numer(sp.together(sp.diff(Ru, r))))
    P(f'  unmarked counterpart R(r) = (9+r^2)/(r(1+9r^2)); numerator of dR/dr: {dRu} (negative for r>0)')
    assert all(c <= 0 for c in sp.Poly(sp.expand(dRu), r).coeffs())
    net = mirror(mp.mpf(7) / 2, mp.mpf(1), 36, odds=9)
    neu = mirror(mp.mpf(7) / 2, mp.mpf(1), 1, odds=9)
    for rv in (mp.mpf(1) / 3, mp.mpf(2), mp.mpf(5)):
        exact = (1 + 4 * rv**2) / (rv * (4 + rv**2))
        exu = (9 + rv**2) / (rv * (1 + 9 * rv**2))
        assert abs(net.rel_demand(rv) - exact) < mp.mpf(10) ** -25
        assert abs(neu.rel_demand(rv) - exu) < mp.mpf(10) ** -25
        P(f'  network R({mp.nstr(rv,3)}) = {mp.nstr(net.rel_demand(rv),15)} (formula {mp.nstr(exact,15)}); '
          f'unmarked {mp.nstr(neu.rel_demand(rv),15)} (formula {mp.nstr(exu,15)})')
    lam = net.payments({'K': mp.mpf(1), 'L': mp.mpf(1)})
    P(f'  factor payments per final dollar at unit wages: K {mp.nstr(lam["K"],10)}, L {mp.nstr(lam["L"],10)}')
    thr = ((1 + mp.sqrt(mp.mpf(2) / 5)) / (1 - mp.sqrt(mp.mpf(2) / 5))) ** 2
    P(f'  largest chi with theta_U >= kappa(chi)(theta_D-theta_U) at theta_D/theta_U = 7/2: {mp.nstr(thr,8)}; '
      f'1.2^16 = {mp.nstr((mp.mpf(6) / 5) ** 16, 8)}, 1.2^17 = {mp.nstr((mp.mpf(6) / 5) ** 17, 8)}')
    k6 = kappa((mp.mpf(5) / 4) ** 6)
    P(f'  kappa((5/4)^6) = {mp.nstr(k6, 12)} = (61/189)^2 = {mp.nstr(mp.mpf(61 ** 2) / 189 ** 2, 12)}; '
      f'1 + 1/kappa = {mp.nstr(1 + 1 / k6, 8)}')
    text = '\n'.join(out)
    print(text)
    with open(OUT, 'w', newline='\n') as fh:
        fh.write(text + '\n')


def rts_ab(net):
    """Equilibrium wages at equal supplies."""
    return roots_of(net)[0]


if __name__ == '__main__':
    main()
