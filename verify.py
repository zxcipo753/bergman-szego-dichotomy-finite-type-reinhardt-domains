#!/usr/bin/env python3
"""Finite checks for the Bergman and Szegő projection theorems.

Requires Python 3.8 or newer and uses only the standard library.

These check algebra, concrete integrals and finite examples. They do not prove
analytic estimates, asymptotic rates, or assertions over all domains.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import exp, log, log1p, gcd, sqrt, isfinite
from functools import lru_cache


def check(condition, context):
    if not condition:
        raise AssertionError(context)


Y0, Y1 = F(1, 4), F(3, 8)


def exact_scalings():
    # X+2Y=1 gives both extremal points after imposing 4X,4Y>=1.
    for y in (Y0, Y1):
        x = 1-2*y
        check(x+2*y == 1 and min(4*x, 4*y) >= 1, (x, y))
    check(2*pow(F(1, 4), 4)+pow(F(1, 4), 3) < F(1, 2), 'outer rectangle')
    count = 0
    for p in (F(11, 10), F(4, 3), F(3, 2), F(7, 4), F(2), F(3), F(4), F(11)):
        q = p/(p-1)
        gap = abs(F(1, 2)-1/p)/8
        for n in range(3, 10):
            for b in (0, 1):
                # exponent including the Poisson extension and peak norm
                cost = min((n+(p/2-1)*y)/p+(n+(q/2-1)*z)/q
                           for y, z in product((Y0, Y1), repeat=2))
                check(cost-(n-b)-b == -gap, ('Poisson', n, p, b))
            for op, f, g, target in (
                    ('P', 1, 1, -gap),
                    ('C', 0, 1, F(1, 8)-max(F(0), 1/p-F(1, 2))/8),
                    ('C*', 1, 0, F(1, 8)-max(F(0), 1/q-F(1, 2))/8),
                    ('N', 0, 0, F(1, 4))):
                bound = min(n-(n-y)/p-(n-z)/q-f*y/2-g*z/2
                            for y, z in product((Y0, Y1), repeat=2))
                check(bound == target, (op, n, p, bound, target))
            count += 1
    for m in range(2, 81):
        check(2*F(1, m)-1+(m-2)*F(1, m) == 0, ('Levi scaling', m))
    print('PASS  exact box, surface, Sobolev, and Levi exponents (%d p,n pairs)' % count)


def polynomial_pair():
    # Work with polynomials in u,v,b. The base coefficient is at (0,0,0).
    def signed(sign):
        co = {(4,0,0): F(1), (0,4,0): F(1), (1,2,0): F(1),
              (0,0,1): F(1), (0,0,0): -F(1)}
        for i, j in ((1,0),(0,1)):
            for k, c in enumerate((1, 2*sign, 1)):
                co[i,j,k] = F(c,64)
        return {a:b for a,b in co.items() if b}
    plus, minus = signed(1), signed(-1)
    check(plus.keys() == minus.keys(), 'Newton supports')
    check(sum(minus[1,0,k] for k in range(3)) == 0, 'cancellation')
    check(sum(plus[1,0,k] for k in range(3)) > 0, 'noncancellation')
    for b, s in product((F(i,16) for i in range(17)),
                        (F(i,8) for i in range(17))):
        eps = F(1,64)
        # Normal remainder after eliminating the tangential block for b != 1.
        # At b = 1 the mixed column vanishes and the normal entry is positive.
        normal = 1 + eps*s*(4*b - 2)
        if b != 1:
            tangent = eps*(1-b)*(1-b)
            mixed_sq = 4*eps*b*s*tangent
            check(normal - mixed_sq/tangent == 1-2*eps*s > 0, (b,s))
        else:
            check(normal == 1+2*eps*s > 0, (b,s))
        check(1-2*eps*s*(1-b) > 0, (b,s))
    print('PASS  identical signed supports (%d terms), distinct face cancellations' % len(plus))


def primitive_pair_rays(rows):
    # Intersections of lines in three dimensions, all sign chambers.
    normals = set(rows) | {(1,1,1)}
    normals.update(tuple(a-b for a,b in zip(u,v)) for u,v in combinations(rows,2))
    rays = set()
    for (a,b,c),(x,y,z) in combinations(normals,2):
        d = (b*z-c*y, c*x-a*z, a*y-b*x)
        k = gcd(gcd(d[0], d[1]), d[2])
        if k:
            rays.update(tuple(s*j//k for j in d) for s in (-1,1))
    return rays


def finite_geometry():
    rows = [(0,0,0),(8,0,0),(0,8,0),(2,4,0),(0,0,2),
            (1,0,0),(0,1,0),(0,0,1)]
    rays = primitive_pair_rays(rows)
    check((-2,1,0) in rays and (2,-1,0) in rays, 'mixed ray')
    check(sum(a*b for a,b in zip((1,2,17),(2,-1,0))) == 0, 'zero quotient')
    # Exhaust all non-dominated asymmetric mixed rows in the two-variable
    # positive single-mixed model for these pure degrees.
    witnesses = {}
    for m,l in product(range(1,5), repeat=2):
        pairs = [(a,b) for a in range(1,m) for b in range(1,l)
                 if a != b and F(a,m)+F(b,l)<1]
        if pairs:
            witnesses[m,l] = pairs
    check(min(2*max(m,l) for m,l in witnesses)==8, witnesses)
    # Separate finite arithmetic check for positive i, j, k, l up to 8.
    # It tests neither the limiting cone nor the rounding of real normals.
    for i,j,k,l in product(range(1,9), repeat=4):
        if j>=i and l>k:
            check(-k*i+l*j >= l-k, (i,j,k,l))
    print('PASS  %d primitive test rays, first asymmetric single-mixed witness type 8'
          % len(rays))


def tilted_slices():
    # At v=t^Y*constant and w=t, verify a lower bound on the common
    # symmetric inner ball used in (3), without sampling angular phases.
    # For n=3 the u-section has explicit scalar inequality.
    for y in (F(9,32), F(11,32)):
        errors = []
        for j in (64,128,256):
            t = pow(2.0, -j)
            a = 2*t-t*t
            v = 1.5*pow(t, float(y))
            e = (pow(a, 3)/pow(v, 8)+pow(v, 4)/a+6*t*t/a)
            check(0 < e < 1, (j,y,e))
            umax = (1-e)*a/(v*v)
            check(pow(umax, 4)+pow(v, 4)+umax*v*v+6*t*t <= a*(1+1e-13), (y,j))
            errors.append(e)
        check(errors[2]<errors[1]<errors[0], errors)
    print('PASS  inner slice bounds at two distinct strict-interior exponents')


def boundary_and_star():
    # Normal fiber disks. Bound the shell at the two extreme parameters
    # and over a grid between them. The proof uses H<t/4, B<=1 near 0.
    for j in (5, 10, 20, 30):
        t = pow(2.0, -j)
        for i, l in product(range(9), repeat=2):
            H, B = t*i/32, l/8
            c = 1/(1+B)
            R = sqrt(c*c-c*H)
            check(c-1.25*t >= R-1.25*t and c-.75*t < R, (H,B,t))
            check(R > .48, (R,t))
    for x in (F(1,3), F(2,3)):
        check(min(3*x,3*(1-x))>=1, x)
        for r in (F(4,3), F(2), F(4)):
            check(x+2*(1-x)+x*r/2 == 2+(r/2-1)*x, (r,x))
    for p in (F(5,4), F(3,2), F(2), F(4), F(9)):
        q = p/(p-1)
        growth = max((F(1,2)-1/p)*(z-y)
                     for y,z in product((F(1,3),F(2,3)),repeat=2))
        check(growth == abs(F(1,2)-1/q)/3, (p,q))
    print('PASS  disk-shell containment samples and exact type-six star exponents')


def interpolation():
    # Two interpolation steps in (21), including the no-gain endpoint.
    tests = 0
    for n, g, j in product(range(3, 13), (F(1, 8), F(1, 4)), range(1, 13)):
        D = 2*n
        d = g*j/12
        ip0 = F(1, 2)+g/D
        ip = F(1, 2)+d/D
        theta = 1-d/g
        check(0 < ip <= ip0 < 1, 'finite critical exponent')
        check((1-theta)*ip0+theta/2 == ip and theta*g == g-d, (ip, theta))
        # On the conjugate side use the output embedding.
        check(F(1, 2)-(1-ip) == d/D, 'dual Sobolev exponent')
        for s in (0, d/5, d/2, d, 2*d, F(5, 4)):
            if s <= d:
                theta2 = s/d
                out = (1-theta2)*(g-d)+theta2*g
                check(theta2*d == s and 0 <= theta2 <= 1, 'input order')
            else:
                check(s-d >= 0, 'Hilbert input')
                out = (s-d)+g
            check(out == s+g-d >= 0, (n, g, ip, s, out))
            tests += 1
    d = 6*(F(1, 2)+F(1, 96)-F(1, 2))
    check(d == F(1, 16) == F(1, 8)-d, 'canonical solution at p=96/49, s=0')
    print('PASS  %d exact interpolation checks, including p=96/49 and d=g' % tests)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def signed_cone():
    # Enclose the small branch of Section III.7 with rational arithmetic.
    # For the minus sign delta = 2*t^4+t^8+eps*(t+t^2)*delta^2.
    eps = F(1, 64)
    profiles = 0
    for j in range(2, 33):
        t = F(1, pow(2, j))
        u, v, lam = t*t, t, pow(t, -4)
        def equation(delta):
            return 2*pow(t, 4) + pow(t, 8) + eps*(u+v)*pow(delta, 2) - delta
        lo, hi = 2*pow(t, 4), 3*pow(t, 4)
        check(equation(lo) > 0 > equation(hi), 'small-branch bracket')
        check(2*eps*(u+v)*hi < 1, 'uniqueness in bracket')
        for delta in (lo, hi):
            c = lam*eps*pow(delta, 2)
            # Components of the inward log conormal.
            a1 = 2*lam*(4*pow(u, 4)+u*v*v)+2*c*u
            a2 = 2*lam*(4*pow(v, 4)+2*u*v*v)+2*c*v
            a3 = 2*lam*(1-delta)*(1-2*eps*(u+v)*delta)
            check(0 < a1-2 < 10*pow(t, 4) and 0 < a2-12 < pow(t, 4), 'small jets')
            check(a3 > lam and c*(u+v) < pow(t, 5), 'normal and perturbation')
        profiles += 1
    active = ((0, 8), (2, 4))
    ray, exposing = (-2, 1), (1, 2)
    check(null_change(active, 2) is None, 'no unequal-sum line')
    check(dot(active[0], ray) > 0 == dot(active[1], ray), 'ray equations')
    check(dot(exposing, ray) == 0 and min(exposing) >= 1 and sum(ray) != 0,
          'exceptional exposed ray')
    print('PASS  %d rational brackets for the signed profile and its exposed ray' % profiles)


def rref(matrix, variables):
    """Return the reduced matrix and the pivots, ignoring any RHS in pivot search."""
    a = [list(map(F, row)) for row in matrix]
    pivots = []
    for j in range(variables):
        i = len(pivots)
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        c = a[i][j]
        a[i] = [x/c for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                a[k] = [x-a[k][j]*y for x, y in zip(a[k], a[i])]
        pivots.append(j)
    return a, pivots


def null_change(rows, n):
    # Find a vector d with U d=0, e.d=1, or certify inconsistency.
    sys = [row+(0,) for row in rows]+[(1,)*n+(1,)]
    a, pivots = rref(sys, n)
    if any(not any(row[:n]) and row[n] for row in a):
        return None
    d = [F(0)]*n
    for i, col in enumerate(pivots):
        d[col] = a[i][n]
    check(sum(d) == 1 and all(dot(row, d) == 0 for row in rows), 'null change')
    return tuple(d)


def strict_point(ineq, n):
    """Fourier-Motzkin with back substitution for strict A x < b."""
    if n == 0:
        return () if all(b > 0 for a, b in ineq) else None
    pos = [(a, b) for a, b in ineq if a[-1] > 0]
    neg = [(a, b) for a, b in ineq if a[-1] < 0]
    reduced = {(a[:-1], b) for a, b in ineq if not a[-1]}
    for (u, b), (v, c) in product(pos, neg):
        reduced.add((tuple(u[-1]*y-v[-1]*x for x, y in zip(u[:-1], v[:-1])),
                     u[-1]*c-v[-1]*b))
    z = strict_point(reduced, n-1)
    if z is None:
        return None
    def bound(row):
        a, b = row
        return F(b-dot(a[:-1], z), a[-1])
    lo = max(map(bound, neg)) if neg else None
    hi = min(map(bound, pos)) if pos else None
    if lo is None:
        x = hi-1 if hi is not None else F(0)
    else:
        x = lo+1 if hi is None else (lo+hi)/2
    ans = z+(x,)
    check(all(dot(a, ans) < b for a, b in ineq), ('strict solver', ans))
    return ans


def pure(degrees):
    return tuple(tuple(m if i == j else 0 for j in range(len(degrees)))
                 for i, m in enumerate(degrees))


@lru_cache(None)
def cut(rows):
    """Exact test III.6 for the listed tangential rows and one pure ball normal.

    Its normal weight can be set to zero and its normal row retained.
    Tangential weights can be made positive because all row comparisons are strict.
    """
    n = len(rows[0])
    sign = [(a, 0) for a in pure((-1,)*n)]
    for flags in product((False, True), repeat=len(rows)):
        kept = tuple(a for a, ok in zip(rows, flags) if ok)
        if not all(any(a[i] for a in kept) for i in range(n)):
            continue
        d = null_change(kept, n)
        if d is None:
            continue
        system = sign+[(a, 1) if ok else (tuple(-x for x in a), -1)
                       for a, ok in zip(rows, flags)]
        w = strict_point(system, n)
        if w is not None:
            check(tuple(dot(a, w) < 1 for a in rows) == flags, 'cut realization')
            return w, d
    return None


@lru_cache(None)
def vertices(rows):
    """All vertices of the independent fixed-normal moment LP, B X >= 1."""
    n = len(rows[0])
    points = set()
    for active in combinations(rows, n):
        a, piv = rref([row+(1,) for row in active], n)
        if len(piv) != n:
            continue
        x = tuple(row[-1] for row in a)
        if all(dot(row, x) >= 1 for row in rows):
            points.add(x)
    check(points, ('empty pure-power LP', rows))
    return tuple(sorted(points))


def moment_test(rows, costs):
    # Distinct sums on an exposed minimizing face give a direct two-box witness.
    pts = vertices(rows)
    found = False
    for c in costs:
        vals = [dot(c, pt) for pt in pts]
        m = min(vals)
        sums = {sum(pt) for pt, val in zip(pts, vals) if val == m}
        found |= len(sums) > 1
    return found


def cut_checks():
    singles = 0
    for m, h, i, j in product(range(1, 7), range(1, 7), range(1, 5), range(1, 5)):
        rows = pure((m, h))+((i, j),)
        check(bool(cut(rows)) == (i != j and i*h+j*m < m*h), ('single', rows))
        singles += 1
    profiles, pairs = 0, 0
    for m, h in product(range(1, 5), repeat=2):
        pool = [(i, j) for i in range(1, m) for j in range(1, h) if i*h+j*m < m*h]
        for flags in product((0, 1), repeat=len(pool)):
            rows = pure((m, h))+tuple(row for row, ok in zip(pool, flags) if ok)
            found = moment_test(rows, product(range(1, 10), repeat=2))
            check(bool(cut(rows)) == found, ('2D cross-check', rows))
            profiles += 1
            pairs += 81
    three = 0
    for deg in product((2, 3), repeat=3):
        pool = ((1, 1, 0), (0, 1, 1), (1, 0, 1))
        for flags in product((0, 1), repeat=len(pool)):
            rows = pure(deg)+tuple(row for row, ok in zip(pool, flags) if ok)
            found = moment_test(rows, product(range(1, 4), repeat=3))
            check(bool(cut(rows)) == found, ('3D cross-check', rows, found, cut(rows)))
            three += 1
            pairs += 27
    for rows in (pure((4, 4))+((1, 2),),
                 pure((3, 3, 3))+((1, 1, 0), (1, 0, 1))):
        w, d = cut(rows)
        check(sum(d) == 1 and min(d) < 0 < max(d), (w, d))
    print('PASS  %d single-mixed decisions and %d fixed-normal LP costs on %d+%d supports'
          % (singles, pairs, profiles, three))


def compensated_loss():
    # For a fixed tangential character z1^(a-1) z2^(b-1), scaled moment
    # exponent at r is min ((1,1)+r/2*(a-1,b-1)).X. Costs use squared moduli.
    pts = vertices(pure((4, 4))+((1, 2),))
    check({sum(x) for x in pts} == {F(5, 8), F(3, 4)}, pts)
    costs = 0
    for p in [F(101, 100), F(4, 3), F(19, 10), F(2), F(21, 10), F(4), F(101)]:
        q = p/(p-1)
        alpha = abs(F(1, 2)-1/p)/8
        for a, b in product(range(1, 13), repeat=2):
            def m(r):
                return min(x*(1+(a-1)*r/2)+y*(1+(b-1)*r/2) for x, y in pts)
            loss = m(F(2))-m(p)/p-m(q)/q
            check(0 <= loss <= alpha, ('fixed-index loss', p, a, b, loss))
            if (a, b) == (1, 2):
                check(loss == alpha, ('sharp packet', loss))
            costs += 1
        for iota in (0, 1):
            for n in range(3, 9):
                base = n-1-iota
                packet = max(base-(base-y)/q-(base-z)/p-(y+z)/2
                             for y, z in product((Y0, Y1), repeat=2))
                check(packet == alpha, ('packet', n, iota, p))
    print('PASS  %d fixed-index moment losses and sharp volume/surface packet costs' % costs)


def quadrature(bits, r, step):
    # Integrate in log u, log v in C^3. The normal squared radius b=1-F
    # contributes b^(rN/2+1)/(rN/2+1) in volume and b^(rN/2) on coarea.
    # The last component uses Euclidean area via the actual gradient.
    N = pow(2, bits)
    a = N*r/2
    lo, hi = max(0., log(N)/4-2.5), log(N)/2+27
    values = [exp(-lo-(i+.5)*step) for i in range(int((hi-lo)/step)+1)]
    vol = co = area = 0.
    for v in values:
        v2 = v*v
        v4 = v2*v2
        if a*v4 > 65:
            continue
        factor = pow(v, 1+r/2)
        for u in values:
            f = v4+pow(u, 4)+u*v2
            if f < 1 and a*f < 65:
                val = factor*u*exp(a*log1p(-f))
                df_du = 4*pow(u, 3) + v2
                df_dv = 4*pow(v, 3) + 2*u*v
                grad = 2*sqrt(1-f + u*pow(df_du, 2) + v*pow(df_dv, 2))
                vol += val*(1-f)/(a+1)
                co += val
                area += val*grad
    return [log(t*pow(step, 2)) for t in (vol, co, area)]


def numerical_check():
    previous = [0.]*3
    for b in (8, 32, 64, 96):
        def evaluate(step):
            rows = [quadrature(b, r, step) for r in (4, 4/3, 2)]
            return [exp(x/4+3*y/4-z) for x, y, z in zip(*rows)]
        coarse, fine = evaluate(.14), evaluate(.07)
        check(all(isfinite(x) and abs(x-y) < .001 for x, y in zip(fine, coarse)),
              (b, coarse, fine))
        check(all(x > max(1, y) for x, y in zip(fine, previous)), (b, fine))
        if b == 8:
            check(abs(fine[1]-fine[2]) > .00005, 'surface and coarea differ')
        print('PASS  p=4 N=2^%-2d   volume %.7f  coarea %.7f  area %.7f' %
              (b, *fine))
        previous = fine


if __name__ == '__main__':
    exact_scalings()
    interpolation()
    polynomial_pair()
    signed_cone()
    finite_geometry()
    cut_checks()
    compensated_loss()
    tilted_slices()
    boundary_and_star()
    numerical_check()
    print('Finite algebra and quadrature only. The operator estimates are analytic.')

