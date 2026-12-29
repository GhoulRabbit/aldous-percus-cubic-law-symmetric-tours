"""Formal check of the row recursion in Section 11, to order three.

Standard library only. All arithmetic on polynomial coefficients is
rational. X and Y stand for independent centred log gamma variables.
L=L_b, C=1/b, Mj is the j-th centred moment, so M2=v_b.
No numerical integration and no floating-point arithmetic are used.
"""
from fractions import Fraction as F
from collections import Counter
import sys

if not __debug__:
    sys.exit("Run with assertions enabled.")

ORDER = 3


class P(dict):
    """Sparse multivariate polynomial. Monomials are sorted tuples of names."""

    def __init__(self, value=0):
        if isinstance(value, str):
            super().__init__({(value,): F(1)})
        elif isinstance(value, dict):
            super().__init__({m: c for m, c in value.items() if c})
        else:
            super().__init__({(): F(value)} if value else {})

    def __add__(self, q):
        d = dict(self)
        for mon, c in P(q).items():
            d[mon] = d.get(mon, 0) + c
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, q):
        return self + (-P(q))

    def __rsub__(self, q):
        return P(q) + (-self)

    def __mul__(self, q):
        q = P(q)
        d = {}
        for a, x in self.items():
            for b, y in q.items():
                mon = tuple(sorted(a+b))
                d[mon] = d.get(mon, 0) + x*y
        return P(d)

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self*F(1, n)

    def exchange(self):
        def change(w):
            return {"X": "Y", "Y": "X"}.get(w, w)
        return P({tuple(sorted(map(change, mon))): a for mon, a in self.items()})

    def average(self, name, weighted=False):
        """The weighted average has moments Mj + j C M(j-1)/2."""
        def moment(j):
            if j < 2:
                return P(1-j)
            return P('M'+str(j))
        out = P()
        for mon, c in self.items():
            n = mon.count(name)
            a = moment(n)
            if weighted and n:
                a += n*C*moment(n-1)/2
            rest = tuple(w for w in mon if w != name)
            out += P({rest: c})*a
        return out

    def __str__(self):
        values = []
        for mon, c in sorted(self.items()):
            factors = [name if j == 1 else name+'^'+str(j)
                       for name, j in Counter(mon).items()]
            values.append(str(c)+('*' if mon else '')+'*'.join(factors))
        return (' + '.join(values) or '0').replace('+ -', '- ')


X, Y, L, C, V = map(P, ('X', 'Y', 'L', 'C', 'M2'))


def mul(a, b):
    return [sum((a[i]*b[n-i] for i in range(n+1)), P()) for n in range(len(a))]


def div(a, b):
    assert b[0] == P(1)
    out = []
    for n, v in enumerate(a):
        out.append(v - sum((b[i]*out[n-i] for i in range(1, n+1)), P()))
    return out


def kernel(c):
    """Return exp(log(1+s*t)/s - L - X - Y), and t."""
    n = len(c)
    t = [a + a.exchange() for a in c]
    a = [P()] + t[1:]
    power = t[:]
    for j in range(2, n+1):
        power = mul(power, t)
        for i in range(j-1, n):
            a[i] += ((-1)**(j-1))*power[i-j+1]/j
    k = [P(1)]
    for i in range(1, n):
        k.append(sum((j*a[j]*k[i-j] for j in range(1, i+1)), P())/i)
    return k, t


def main():
    z = [L/2 + X]
    for j in range(1, ORDER+1):
        # Set the new unknown to zero to determine the residual polynomial.
        p = kernel(z + [P()])[0][j]
        mean = p.average("Y")
        z.append(-mean + mean.average("X")/2)
    k, t = kernel(z)
    assert all(not f.average("Y") for f in k[1:])
    assert k[1] == -X*Y
    d = [q.average("Y") for q in div(k, [P(1)] + t[:-1])]
    assert d[1] == -X - L
    assert d[2] == ((X+L)*(X+L)+V)/2 + V*X
    zs = [q.average("X") for q in d]
    bs = [q.average("X", weighted=True) for q in mul(d, d)]
    assert zs[1] == -L and zs[2] == L*L/2 + V
    assert bs[1] == -2*L-C
    assert bs[2] == 2*L*L+2*L*C+(3+C)*V
    result = div(bs, mul(mul(zs, zs), zs))
    assert result[0] == P(1)
    assert result[1] == L-C
    assert result[2] == L*L/2 - L*C + C*V
    m3 = P('M3')
    assert zs[3] == -L*L*L/6 - L*V - m3/3 - 3*V*V/2
    assert bs[3] == (-4*L*L*L/3 - 6*L*V - 5*m3/3 - 5*V*V
                     - C*(2*L*L+(2*L+4)*V+m3))
    assert result[3] == (L*L*L/6 - C*L*L/2 + (L-1)*C*V - V*V/2
                         - (F(2, 3)+C)*m3)
    print("Expansion of (3 b J^2/2) d kappa, in powers of 1/d")
    print("C = 1/b, L = L_b, M2 = v_b, M3 = centred third log-gamma moment")
    for j, q in enumerate(result):
        print(j, str(q))
    print("PASS: row normalization, message corrections and expansion through order 3.")


if __name__ == "__main__":
    main()
