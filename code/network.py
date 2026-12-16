"""Marked CES production networks: prices, cost shares, factor payments.

A network has factors (names), goods (dict name -> Good) and a household
(CES over goods).  Good i has elasticity theta, gross markup mu >= 1,
productivity A and positive input weights over goods and factors.
Its price is p_i = (mu_i / A_i) * CES_i(input prices).  The household
spends one nominal dollar.  Lambda_f is the money paid to factor f per
final dollar; the remainder 1 - sum_f Lambda_f is markup income.

Arithmetic is done with mpmath at the working precision mp.dps, so the
same code serves quick random tests and high-precision examples.
"""
import mpmath as mp


class Good:
    def __init__(self, theta, inputs, mu=1, A=1, block=None):
        self.theta = mp.mpf(theta)
        self.inputs = {k: mp.mpf(v) for k, v in inputs.items()}
        tot = sum(self.inputs.values())
        self.inputs = {k: v / tot for k, v in self.inputs.items()}
        self.mu = mp.mpf(mu)
        self.A = mp.mpf(A)
        self.block = block


def ces_index(theta, weights, prices):
    """Unit-cost CES index with normalized weights; theta = 1 is Cobb-Douglas."""
    if abs(theta - 1) < mp.mpf(10) ** (-30):
        return mp.exp(sum(w * mp.log(prices[k]) for k, w in weights.items()))
    g = 1 - theta
    return sum(w * prices[k] ** g for k, w in weights.items()) ** (1 / g)


def shares(theta, weights, prices):
    if abs(theta - 1) < mp.mpf(10) ** (-30):
        return dict(weights)
    g = 1 - theta
    terms = {k: w * prices[k] ** g for k, w in weights.items()}
    tot = sum(terms.values())
    return {k: t / tot for k, t in terms.items()}


class Network:
    def __init__(self, factors, goods, hh_theta, hh_weights, hh_block=1):
        self.factors = list(factors)
        self.goods = goods
        self.names = list(goods.keys())
        self.hh = Good(hh_theta, hh_weights, block=hh_block)
        self.topo = self._topological()

    def _topological(self):
        """Suppliers-first order if the goods graph is acyclic, else None."""
        state, order = {}, []

        def visit(n):
            if state.get(n) == 1:
                return False
            if state.get(n) == 2:
                return True
            state[n] = 1
            for b in self.goods[n].inputs:
                if b in self.goods and not visit(b):
                    return False
            state[n] = 2
            order.append(n)
            return True
        import sys
        sys.setrecursionlimit(100000)
        for n in self.names:
            if not visit(n):
                return None
        return order

    def prices(self, wages, tol=None, maxit=100000):
        """Fixed point of the cost map, by monotone iteration from below."""
        if tol is None:
            tol = mp.mpf(10) ** (-(mp.mp.dps - 5))
        p = {f: mp.mpf(wages[f]) for f in self.factors}
        if self.topo is not None:
            for n in self.topo:
                g = self.goods[n]
                p[n] = g.mu / g.A * ces_index(g.theta, g.inputs, p)
            return p
        wmin = min(p[f] for f in self.factors)
        for n in self.names:
            p[n] = wmin * mp.mpf('1e-3')
        for _ in range(maxit):
            diff = 0
            for n in self.names:
                g = self.goods[n]
                new = g.mu / g.A * ces_index(g.theta, g.inputs, p)
                diff = max(diff, abs(new - p[n]) / new)
                p[n] = new
            if diff < tol:
                return p
        raise RuntimeError('price iteration did not converge')

    def matrices(self, wages):
        """Return prices, share dicts, household shares."""
        p = self.prices(wages)
        S = {n: shares(self.goods[n].theta, self.goods[n].inputs, p) for n in self.names}
        SH = shares(self.hh.theta, self.hh.inputs, p)
        return p, S, SH

    def payments(self, wages):
        """Money paid to each factor per final dollar (Lambda_f)."""
        p, S, SH = self.matrices(wages)
        if self.topo is not None:
            rev = {k: mp.mpf(0) for k in self.names}
            lam = {f: mp.mpf(SH.get(f, 0)) for f in self.factors}
            for b, s in SH.items():
                if b in rev:
                    rev[b] += s
            for a in reversed(self.topo):
                d = 1 / self.goods[a].mu
                for b, s in S[a].items():
                    if b in rev:
                        rev[b] += rev[a] * d * s
                    else:
                        lam[b] += rev[a] * d * s
            return lam
        n = len(self.names)
        idx = {k: i for i, k in enumerate(self.names)}
        # revenue x (row vector) solves x = sH + x * diag(d) * G
        M = mp.eye(n)
        for a in self.names:
            d = 1 / self.goods[a].mu
            for b, s in S[a].items():
                if b in idx:
                    M[idx[b], idx[a]] -= d * s
        rhs = mp.matrix(n, 1)
        for b, s in SH.items():
            if b in idx:
                rhs[idx[b]] += s
        x = mp.lu_solve(M, rhs)
        lam = {f: mp.mpf(0) for f in self.factors}
        for f in self.factors:
            lam[f] += SH.get(f, 0)
        for a in self.names:
            d = 1 / self.goods[a].mu
            for b, s in S[a].items():
                if b in lam:
                    lam[b] += x[idx[a]] * d * s
        return lam

    def rel_demand(self, r, K='K', L='L', other=None):
        """Two-factor relative physical demand R(r)=Lambda_K/(r Lambda_L), labor wage one."""
        w = {K: mp.mpf(r), L: mp.mpf(1)}
        if other:
            w.update(other)
        lam = self.payments(w)
        return lam[K] / (w[K] * lam[L])

    def neg_log_slope(self, r, h=None, **kw):
        """-d log R / d log r by a central difference in log r."""
        if h is None:
            h = mp.mpf(10) ** (-(mp.mp.dps // 3))
        a = mp.log(self.rel_demand(r * mp.exp(h), **kw))
        b = mp.log(self.rel_demand(r * mp.exp(-h), **kw))
        return -(a - b) / (2 * h)


def ordinary_exposure(net, wages, direction):
    """X_i = d log p_i / d log w along `direction` (dict factor -> e_f)."""
    p, S, SH = net.matrices(wages)
    n = len(net.names)
    idx = {k: i for i, k in enumerate(net.names)}
    M = mp.eye(n)
    rhs = mp.matrix(n, 1)
    for a in net.names:
        for b, s in S[a].items():
            if b in idx:
                M[idx[a], idx[b]] -= s
            else:
                rhs[idx[a]] += s * direction[b]
    X = mp.lu_solve(M, rhs)
    out = {a: X[idx[a]] for a in net.names}
    out.update({f: mp.mpf(direction[f]) for f in net.factors})
    return out
