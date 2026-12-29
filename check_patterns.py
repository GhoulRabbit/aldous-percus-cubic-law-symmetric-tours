"""Deterministic finite score lists for the joint support construction.

Check the score algebra, including the infinite price, on actual order
statistics with integer data. This does not certify the Poisson support
argument or any limit theorem. Repeated auxiliary scores are permitted.
"""
from functools import lru_cache
from itertools import product
from fractions import Fraction
from math import factorial, comb

if not __debug__:
    raise SystemExit("Enable assertions.")


def test(b, prices):
    m = len(prices)
    huge = 10**11
    runs = 0

    def node(distinguished, upper):
        nonlocal runs
        runs += 1
        aj, wj = distinguished
        assert all(z > 0 for z, _ in upper)
        assert all(a+w >= 0 for a,w in zip(aj,wj))
        y, w = [], []
        # Finite prices charge the b-1 original lower scores in both
        # lists. At infinity none of these scores remain.
        for i in range(m+1):
            vals = [z-avec[i] for z,avec in upper] + [huge+j for j in range(b)]
            if i < m:
                vals += [-huge-j+prices[i] for j in range(b-1)]
                y.append(sorted(vals + [prices[i]+wj[i]])[b-1])
            else:
                y.append(sorted(vals)[b-1])
            w.append(-sorted(vals + [-aj[i]])[b-1])
            assert y[-1] + w[-1] >= 0
        return tuple(y),tuple(w)

    zero = (0,)*(m+1)

    @lru_cache(None)
    def shifted(n):
        p = zero,zero
        for _ in range(2*n):
            p = node(p,[])
        for v in p:
            assert v[:m] == tuple(n*a for a in prices)
        assert p[0][-1] >= huge
        return p

    n = 500
    ramp = shifted(n)
    peaks = []
    for i,price in enumerate(prices):
        top = node(ramp,[((2*n+1)*price+j,ramp[0]) for j in range(b)])[0]
        assert top[i] == (n+1)*price
        assert all(top[j] <= top[i]-n for j in range(m+1) if j != i)
        peaks.append(top)
    peaks.append(shifted(1)[0])

    @lru_cache(None)
    def upper_values(values):
        # At infinity use b equal cutoffs. At a finite price one is enough.
        assert all(abs(x) <= 220 for x in values)
        upper = []
        for i in range(m+1):
            v = peaks[i]
            z = v[i]+values[i]
            upper.extend([(z,v)]*(1 if i<m else b))
        a,w = node(ramp,upper)
        assert a == values and min(w[:-1]) >= n
        return a,w

    def simultaneous(avec,wvec):
        assert all(a+w >= 0 for a,w in zip(avec,wvec))
        mark = upper_values(wvec)
        gap = 100
        other = upper_values(tuple(gap-x for x in avec))
        low = upper_values((-100,)*m+(215,))
        pairs = [(gap,other[0])] + [(gap,low[0])]*(b-1)
        got = node(mark,pairs)
        assert got == (avec,wvec)
        return got

    nwords = 0
    for word in product([0,1],repeat=m+2):
        if not any(word) or (word[0] and word[-1]):
            continue
        # Set X=5 on each half and test a joining length of 9 or 11.
        x = 5
        t = 9 if word[0] else 11
        if t < 2*x:
            A,W = simultaneous((90,)*(m+1),tuple(-30 if j else 30 for j in word[1:]))
            take = [t+p < 2*(x-W[i]) for i,p in enumerate(prices)]+[False]
        else:
            A,W = simultaneous(tuple(30 if j else -30 for j in word[1:]),(90,)*(m+1))
            take = [t < 2*(x+a) for a in A]
        assert tuple([t<2*x]+take) == word
        nwords += 1
    assert nwords == 3*2**m-1

    # Boundary A=-W is also permitted by the joint support.
    for weights in product([-20,0,20],repeat=m+1):
        simultaneous(tuple(-w for w in weights),weights)
    return nwords,runs,3**(m+1)


def beta_checks():
    # Integrate z^m (1-z)^m on [0,1] and compare the coefficient in
    # the unit pseudo-dimension retention formula.
    for b in range(1,51):
        m = 2*b-2
        v = sum(Fraction((-1)**i*comb(m,i),m+i+1) for i in range(m+1))
        assert v / factorial(m)**2 == Fraction(1,factorial(4*b-3))
    return 50


if __name__ == "__main__":
    totals = [0,0,0]
    for degree in [1,2,3,4,7]:
        for seq in [(1,),(1,2,5),(2,3,5,7,11), (1,2,3,4,5,6)]:
            totals = [a+b for a,b in zip(totals,test(degree,seq))]
    print("admissible nonzero edge words",totals[0])
    print("order-statistic nodes",totals[1])
    print("boundary targets",totals[2])
    print("exact beta integrals",beta_checks())
    print("PASS. Deterministic score lists and finite identities only.")
