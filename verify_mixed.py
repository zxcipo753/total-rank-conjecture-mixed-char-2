"""Offline tests for the comparison of derived squares in mixed characteristic.

Inputs are explicit free resolutions over Z_(2)[x_1,...,x_s], multigraded
in the x's. Matrices in each multidegree are over Z_(2). Neither large
characteristic limits nor computer-algebra libraries enter the calculation.
Run with python3 -O -I -W error -B verify_mixed.py.
"""
from fractions import Fraction
from itertools import combinations, product



def need(ok, data):
    if not ok:
        raise ArithmeticError(data)


def ord2(x):
    return (x & -x).bit_length() - 1


def valuation(x):
    need(x != 0, 'valuation of zero')
    return ord2(x.numerator) - ord2(x.denominator)


def smith(columns):
    """Elementary divisors, up to units. All operations are over Z_(2)."""
    a = [dict(c) for c in columns if c]
    vals = []
    while a:
        best = None
        for j, col in enumerate(a):
            for i, z in col.items():
                v = valuation(z)
                if best is None or best[0] > v:
                    best = (v, j, i)
                if not v:
                    break
            if not best[0]:
                break
        v, j, i = best
        need(v >= (vals[-1] if vals else 0), ('non-integral elimination', v))
        vals.append(v)
        pivot = a.pop(j)
        new = []
        for col in a:
            if i in col:
                b = Fraction(col[i], pivot[i])
                for row, u in pivot.items():
                    add(col, row, -b*u)
                need(i not in col, 'pivot row not cleared')
            if col:
                new.append(col)
        a = new
    return vals


def binary_rank(cols):
    basis = {}
    for col in cols:
        w = sum(1 << i for i, z in col.items() if z % 2)
        while w:
            k = w.bit_length()
            if k not in basis:
                basis[k] = w
                break
            w ^= basis[k]
    return len(basis)


def add(col, key, v):
    v += col.get(key, 0)
    if v:
        col[key] = v
    elif key in col:
        del col[key]


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def below(a, b):
    return all(x <= y for x, y in zip(a, b))


# P[g]=(homological degree, variable multidegree, boundary column).
# Each nonzero coefficient implicitly multiplies the unique matching monomial.
def base(e):
    return [(0, (), {}), (1, (), {0: 2**e})]


def staircase(exps):
    for (a, b), (c, d) in zip(exps, exps[1:]):
        need(a > c and b < d, 'bad staircase')
    need(exps[0][1] == exps[-1][0] == 0, 'bad endpoints')
    p = [(0, (0,), {})] + [(1, (b,), {0: 2**a}) for a, b in exps]
    for i, ((a, _), (c, d)) in enumerate(zip(exps, exps[1:])):
        p.append((2, (d,), {i+1: 1, i+2: -2**(a-c)}))
    return p


def suspend_variable(p, e=1):
    q = [(i, a+(0,), col.copy()) for i, a, col in p]
    for g, (i, a, col) in enumerate(p):
        c = {t+len(p): z for t, z in col.items()}
        c[g] = (-1)**i
        q.append((i+1, a+(e,), c))
    return q


def dual(p):
    top = max(i for i, _, _ in p)
    bounds = list(map(max, zip(*(a for _, a, _ in p))))
    q = [(top-i, tuple(x-y for x, y in zip(bounds, a)), {}) for i, a, _ in p]
    for g, (_, _, col) in enumerate(p):
        for t, z in col.items():
            q[t][2][g] = z
    return q


def direct_sum(p, q):
    return p + [(i, a, {g+len(p): z for g, z in c.items()}) for i, a, c in q]


def check_complex(bases, ds):
    for n in range(1, len(ds)):
        need(len(ds[n]) == len(bases[n]), 'column count')
        for col in ds[n]:
            need(all(0 <= i < len(bases[n-1]) for i in col), 'bad target')
            if n >= 2:
                row = {}
                for t, z in col.items():
                    for i, w in ds[n-1][t].items():
                        add(row, i, z*w)
                need(not row, ('nonzero d squared', n, row))


def homology(bases, ds):
    check_complex(bases, ds)
    ranks = [0]
    h = []
    torsion = []
    mod2 = [0]
    for col in ds[1:]+[[]]:
        vals = smith(col)
        ranks.append(len(vals))
        h.append(sum(vals))
        torsion.append(len(vals)-vals.count(0))
        mod2.append(binary_rank(col))
        need(mod2[-1] == vals.count(0), 'independent binary elimination')
    bar = []
    for i, b in enumerate(bases):
        need(len(b) == ranks[i]+ranks[i+1], ('not generically exact', i, len(b), ranks))
        bar.append(len(b)-mod2[i]-mod2[i+1])
        need(bar[-1] == torsion[i]+(torsion[i-1] if i else 0), 'UCT')
    return h, torsion, bar


def linear(p, degree, tensor):
    top = max(i for i, _, _ in p)
    bases = [{} for _ in range((2 if tensor else 1)*top+1)]
    for g, (i, a, _) in enumerate(p):
        if not tensor:
            if below(a, degree):
                bases[i][g] = len(bases[i])
        else:
            for h, (j, b, _) in enumerate(p):
                if below(plus(a, b), degree):
                    bases[i+j][g, h] = len(bases[i+j])
    ds = [[] for _ in bases]
    for n in range(1, len(ds)):
        idx = bases[n-1]
        for gen in bases[n]:
            col = {}
            if tensor:
                g, h = gen
                for t, z in p[g][2].items():
                    add(col, idx[t, h], z)
                for t, z in p[h][2].items():
                    add(col, idx[g, t], (-1)**p[g][0]*z)
            else:
                for t, z in p[gen][2].items():
                    add(col, idx[t], z)
            ds[n].append(col)
    return homology(bases, ds)


def dk_basis(p, n):
    # Jump positions encode monotone surjections [n] -> [i].
    return [(g, jumps) for g, (i, _, _) in enumerate(p)
            for jumps in combinations(range(1, n+1), i)]


def face(p, n, gen, j):
    g, jumps = gen
    vertices = [sum(t <= k for t in jumps) for k in range(n+1) if k != j]
    dest = tuple(k for k in range(1, n) if vertices[k] != vertices[k-1])
    if len(dest) == len(jumps):
        return {(g, dest): 1}
    if vertices[0] == 1:
        return {(t, dest): z for t, z in p[g][2].items()}
    return {}


def squares(p, degree, kind):
    # Quotient by the span of common degeneracies, then take alternating faces.
    bases, faces = [], []
    for n in range(2*max(i for i, _, _ in p)+1):
        singles = dk_basis(p, n)
        idx = {}
        for a in singles:
            for b in singles:
                if kind != 'T' and (a > b or (a == b and kind == 'E')):
                    continue
                if len(set(a[1]).union(b[1])) < n:
                    continue
                if below(plus(p[a[0]][1], p[b[0]][1]), degree):
                    idx[a, b] = len(idx)
        bases.append(idx)
        if n:
            faces.append({g: [face(p, n, g, j) for j in range(n+1)] for g in singles})
    ds = [[] for _ in bases]
    for n in range(1, len(bases)):
        idx, f = bases[n-1], faces[n-1]
        for a, b in bases[n]:
            col = {}
            for j in range(n+1):
                for u, x in f[a][j].items():
                    for v, y in f[b][j].items():
                        sign = (-1)**j
                        pair = (u, v)
                        if kind != 'T' and u > v:
                            pair = (v, u)
                            if kind == 'E':
                                sign = -sign
                        if pair in idx:
                            add(col, idx[pair], sign*x*y)
                        else:
                            need((u == v and kind == 'E') or
                                 len(set(u[1]).union(v[1])) < n-1, 'face dropped')
            ds[n].append(col)
    return homology(bases, ds)


def test(p, name):
    d = max(i for i, _, _ in p)
    bounds = [max(z) for z in zip(*(a for _, a, _ in p))]
    need(len(bounds)+1 == d, 'codimension')
    totals = {q: [0]*(2*d+1) for q in 'SETD'}
    length = 0
    strands = 0
    for degree in product(*(range(2*b+1) for b in bounds)):
        strands += 1
        h = linear(p, degree, False)[0]
        need(not any(h[1:]), 'resolution exactness')
        length += h[0]
        data = {q: squares(p, degree, q) for q in 'SET'}
        need(data['T'] == linear(p, degree, True), 'Eilenberg-Zilber')
        s, ms, bs = data['S']
        e, me, be = data['E']
        t = data['T'][0]
        need(bs[3:] == be[3:], 'mod 2 comparison above degree two')
        need(ms[2:] == me[2:], 'descending torsion equality')
        delta = [0]
        for i in range(len(s)):
            a = s[i]+e[i]-t[i]-delta[i]
            need(0 <= a <= me[i], ('target killed by two', i, a, me))
            if i+1 < len(s):
                need(a <= ms[i+1], 'source killed by two')
            if (i+1) % 2 == 0:
                need(a <= (e[i+1] if i+1 < len(e) else 0), 'even charge')
            delta.append(a)
        need(delta.pop() == 0, 'top boundary')
        for label, vec in zip('SETD', (s, e, t, delta)):
            for i, v in enumerate(vec):
                totals[label][i] += v
    s, e, t, delta = (totals[k] for k in 'SETD')
    chi = sum((-1)**i * (x-y) for i, (x, y) in enumerate(zip(s, e)))
    need(chi == 2**d*length, ('Adams scaling', name, chi, length))
    need(sum(t) >= chi+2*e[0], 'tensor comparison')
    need(sum(t) <= len(p)*length, 'upper bound')
    if name in ('DVR', 'k2', 'k3', 'powers'):
        need(sum(t) == chi, 'Koszul equality')
    if name == 'k2':
        need(delta == [0, 0, 1, 0, 0], 'nonsplit two-parameter control')
        need(sum(t) < sum(s)+sum(e), 'spurious splitting passed')
    if name == 'k3':
        need(delta == [0, 0, 3, 1, 0, 0, 0], 'odd boundary control')
    if name == 'dual':
        need(e[0] == 1 and sum(t) == chi+2, 'correction term')
    print(name, 'd', d, 'strands', strands, 'L', length, 'T', t[:d+1],
          'delta', delta, 'Euler', chi, 'exterior0', e[0])
    return sum(delta[2::2]), sum(delta[1::2])


def adverse():
    # A complex with generic homology must be rejected by the length routine.
    for bases, ds in (([{0: 0}, {0: 0}], [[], [{}]]),
                      ([{0: 0}]*3, [[], [{0: 2}], [{0: 2}]])):
        try:
            homology(bases, ds)
        except ArithmeticError:
            continue
        raise ArithmeticError('defective complex accepted')
    need(smith([{0: 4, 1: 2}, {0: 2, 1: 6}]) == [1, 1], 'Smith control I')
    need(smith([{0: 3, 1: 2}, {0: 1, 1: 6}]) == [0, 4], 'Smith control II')
    # Without the terminal equation, the recurrence need not force v[2] = 0.
    bad_s, bad_e = [0, 0, 1, 0], [0, 0, 0, 1]
    v = [s - e for s, e in zip(bad_s, bad_e)] + [0]
    need(v[3] + v[2] == 0 and v[2] != 0, 'degree-three recurrence control')
    need(v[4] + v[3] != 0, 'omitted degree-four terminal equation')
    # Two-torsion in degree one need not match.
    p = suspend_variable(base(1))
    ss = [squares(p, (u,), 'S')[1] for u in range(3)]
    ee = [squares(p, (u,), 'E')[1] for u in range(3)]
    need(sum(x[1] for x in ss) != sum(x[1] for x in ee), 'degree-one overreach')


def main():
    adverse()
    a = staircase([(2, 0), (1, 1), (0, 2)])
    b = staircase([(4, 0), (2, 1), (1, 3), (0, 4)])
    samples = [
        (base(3), 'DVR'),
        (suspend_variable(base(1)), 'k2'),
        (suspend_variable(base(3), 2), 'powers'),
        (a, 'square'),
        (dual(a), 'dual'),
        (b, 'stairs'),
        (direct_sum(a, dual(a)), 'sum'),
        (suspend_variable(suspend_variable(base(1))), 'k3'),
        (suspend_variable(a), 'square3'),
        (suspend_variable(dual(a)), 'dual3'),
    ]
    counts = [test(p, name) for p, name in samples]
    charge = tuple(map(sum, zip(*counts)))
    need(charge == (30, 5), 'coverage of even and odd images')
    print('boundary totals', charge)
    print('PASS')


if __name__ == '__main__':
    main()
