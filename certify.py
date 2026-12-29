"""Rational enclosures for the two unit pseudo-dimension coefficients.

Python 3.10 or later, standard library only. All endpoints for Taylor
coefficients are integers in units of 2^-224. The paper gives the error
bounds and explains why the two shooting certificates suffice.
"""
from fractions import Fraction as Rat
from math import factorial
import sys

if not __debug__:
    sys.exit("Run with assertions enabled.")

M = 1 << 224
ZERO = (0, 0)
ONE = (M, M)
DEG = 44


def ceil_div(x, d):
    return -((-x) // d)


def outward(a, b=None):
    if b is None:
        b = a
    a, b = Rat(a), Rat(b)
    assert a <= b
    return ((M*a.numerator)//a.denominator, ceil_div(M*b.numerator, b.denominator))


def put(label, low, high, n=24):
    # Endpoints printed as decimals, rounded outwards.
    assert low <= high
    scale = 10**n
    x, y = (scale*low).__floor__(), (scale*high).__ceil__()

    def fmt(z):
        a, b = divmod(abs(z), scale)
        return ('-' if z < 0 else '') + str(a) + '.' + str(b).zfill(n)
    print(label, '[' + fmt(x) + ', ' + fmt(y) + ']', flush=True)


def show(label, v):
    put(label, Rat(v[0], M), Rat(v[1], M))


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def divide(x, d):
    assert d > 0
    return x[0]//d, ceil_div(x[1], d)


def product(x, y, i):
    """Coefficient i of the product, using all four endpoints."""
    lo = hi = 0
    for r in range(i+1):
        a, b = x[r]
        c, d = y[i-r]
        terms = (a*c, a*d, b*c, b*d)
        lo += min(terms)
        hi += max(terms)
    return divide((lo, hi), M)


def propagate(rows, err):
    # Series are in t/h, so evaluation at the next step just sums rows.
    return [(sum(l for l, _ in row)-err, sum(u for _, u in row)+err)
            for row in rows]


def universal(initial):
    # A=P+Q, B=Q-P, U=h+k-1, V=k-h, I=integral of PQ.
    # The normalised independent variable advances by 1/N.
    N = 256
    a0 = outward(2*Rat(initial))
    states = [a0, ZERO, sub(a0, ONE), ZERO, ZERO]
    err = ceil_div(12*M*13**(DEG+1), N**(DEG+1))
    for _ in range(19*N//2):
        for (l, r), limit in zip(states, (11, 11, 2, 2)):
            assert -limit*M <= l <= r <= limit*M
        assert states[2][0]+states[3][0] > 0  # k > 1/2 at step start
        a, b, u, v, integ = rows = [[s] for s in states]
        for i in range(DEG):
            d = N*(i+1)
            av = product(a, v, i)
            au = product(a, u, i)
            pq4 = sub(product(a, a, i), product(b, b, i))
            a.append(divide(v[i], d))
            b.append(divide(add(u[i], ONE if i == 0 else ZERO), d))
            u.append(divide(sub(av, b[i]), d))
            v.append(divide(au, d))
            integ.append(divide(pq4, 4*d))
        states = propagate(rows, err)
    a, b, u, v, j = states
    k = divide(add(ONE, add(u, v)), 2)
    p, q = divide(sub(a, b), 2), divide(add(a, b), 2)
    dk = sub(product([a], [k], 0), q)
    print("trial", initial, "at 19/2")
    for key, x in (("k", k), ("k'", dk), ("P", p), ("integral", j)):
        show(key, x)
    assert p[0] > 0
    return k, dk, p, j


def exp_bounds(x, n=132):
    """Bounds for exp(x), x nonnegative rational; geometric majorant."""
    x = Rat(x)
    assert 0 <= x < n+2
    lo = sum(x**j/factorial(j) for j in range(n+1))
    return lo, lo + x**(n+1)/factorial(n+1)/(1-x/(n+2))


def tour():
    # T is the positive solution of e^T=T+2.  At t=T the old and
    # reflected scores coincide.  Use the nonsingular half t>=T.
    tl = Rat("1.146193220620582585237061028521368252888662046182488426034619")
    th = tl + Rat(1, 10**60)
    assert exp_bounds(tl)[1] < tl+2 and exp_bounds(th)[0] > th+2
    r0 = outward(1/(1+th), 1/(1+tl))
    s0 = outward(((1+tl)/(2+tl))**2, ((1+th)/(2+th))**2)
    # U=1/(1+t), R=1/(1+y), W=p(t)/p(y), S=p(t)^2, L=integral.
    states = [r0, r0, ONE, s0, s0]
    N, length = 128, 28
    err = ceil_div(M*8**(DEG+1), N**(DEG+1))
    for _ in range(length*N):
        u, r, w, s, integ = rows = [[v] for v in states]
        ru = []  # R*W, stored as Taylor coefficients
        rw = []  # (R-1)*W+(U-1)
        for i in range(DEG):
            d = N*(i+1)
            ui = sub(u[i], ONE if i == 0 else ZERO)
            ru.append(product(r, w, i))
            rw.append(add(sub(ru[i], w[i]), ui))
            neg_uu = sub(ZERO, product(u, u, i))
            rrw = product(ru, r, i)
            dw = product(rw, w, i)
            ds2 = sub(product(s, u, i), s[i])
            dl2 = sub(s[i], product(s, r, i))
            u.append(divide(neg_uu, d))
            r.append(divide(rrw, d))
            w.append(divide(dw, d))
            s.append(divide(add(ds2, ds2), d))
            integ.append(divide(add(dl2, dl2), d))
        states = propagate(rows, err)
    # At the cutoff a=T+length>length+1, the tail is at most the
    # integral of 2(1+t)^2 exp(-2t) from length+1 to infinity.
    a = length+1
    tail = (a*a+3*a+Rat(5, 2))/exp_bounds(2*a)[0]
    show("L(T+28)", states[-1])
    put("tail bound", Rat(0), tail)
    l, h = states[-1]
    return Rat(l, M), Rat(h, M) + tail


def certify():
    kl, dkl, pl, jl = universal('0.7323228047901131746573218')
    kh, dkh, ph, jh = universal('0.7323228047901131746573220')
    assert dkl[1] < 0 and kh[0] > M
    for (lo, hi), a, b in (
        (kl, "0.9978", "0.9979"), (kh, "1.0020", "1.0021"),
        (dkl, "-0.0220", "-0.0219"), (dkh, "0.0203", "0.0204"),
        (pl, "6.0e-23", "6.1e-23"), (ph, "6.0e-23", "6.1e-23")
    ):
        assert Rat(a)*M <= lo <= hi <= Rat(b)*M
    j0, j1 = Rat(jl[0], M), Rat(jh[1]+ph[1], M)
    assert Rat("0.6458012854677750154393") < j0 < j1 < Rat("0.6458012854677750154395")
    put("J", j0, j1)
    z0, z1 = tour()
    assert Rat("0.7565679114464702374122") < z0 < z1 < Rat("0.7565679114464702374124")
    put("Z", z0, z1)
    c0, c1 = Rat(26, 81)/z1**3/j1**2, Rat(26, 81)/z0**3/j0**2
    a0, a1 = Rat(8, 9)/j1**2, Rat(8, 9)/j0**2
    put("tour per vertex", c0, c1)
    put("matching per vertex", a0, a1)
    put("matching per matched edge", a0/4, a1/4)
    assert Rat('1.77724281180331264288') < c0 < c1 < Rat('1.77724281180331264289')
    assert Rat('2.13132494161927686053') < a0 < a1 < Rat('2.13132494161927686054')
    print("PASS: both trial boxes, integrals and cubic constants.")


if __name__ == '__main__':
    certify()
