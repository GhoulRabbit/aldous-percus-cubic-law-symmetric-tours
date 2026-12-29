"""Exact formal expansion in inverse degree for the cubic coefficient.

Polynomials in e=1/sqrt(b), t=(U-1)/e, a=1/d. Only e is truncated.
The moments of t and all arithmetic are exact. No numerical evaluation.
"""
from fractions import Fraction as Q
from functools import lru_cache

ORDER = 6

if not __debug__:
    raise SystemExit("Enable assertions.")


def mon(i=0,j=0,l=0,c=1):
    return {(i,j,l): Q(c)} if c and i<=ORDER else {}


def add(*args):
    z = {}
    for p in args:
        for k,c in p.items():
            z[k] = z.get(k,0)+c
    return {k:c for k,c in z.items() if c}


def times(p,q):
    z = {}
    for (i,j,l),c in p.items():
        for (r,s,t),d in q.items():
            if i+r <= ORDER:
                k = (i+r,j+s,l+t)
                z[k] = z.get(k,0)+c*d
    return {k:c for k,c in z.items() if c}


def scale(p,w):
    return {k:w*c for k,c in p.items() if w*c}


def powers(p):
    w = [mon()]
    for j in range(ORDER):
        w.append(times(w[-1],p))
    return w


@lru_cache(None)
def moment(j):
    if not j:
        return mon()
    if j==1:
        return {}
    return scale(add(moment(j-2),times(mon(1),moment(j-1))),j-1)


def mean(p):
    return add(*(times(mon(i,0,l,c),moment(j)) for (i,j,l),c in p.items()))


def layer(p,i):
    return {k:c for k,c in p.items() if k[0]==i}


def row(z,s):
    # (1+a*(z(t)+z(t')))^(1/a-s), averaged over t'
    from math import comb
    p = powers(z)
    w = list(map(mean,p))
    tot = {}
    binom = mon()
    for j in range(ORDER+1):
        term = add(*(scale(times(p[r],w[j-r]),comb(j,r)) for r in range(j+1)))
        tot = add(tot,times(binom,term))
        binom = scale(times(binom,add(mon(),mon(l=1,c=-(j+s)))),Q(1,j+1))
    return tot


def expansion():
    e_t = mon(1,1)
    target = add(mon(),e_t)
    z = {}
    for i in range(1,ORDER+1):
        residual = layer(add(row(z,0),scale(target,-1)),i)
        z = add(z,scale(residual,-1),scale(layer(mean(residual),i),Q(1,2)))
    assert row(z,0) == target
    r = row(z,1)
    inv = add(*powers(scale(e_t,-1)))
    assert times(inv,target)==mon()
    weight = add(mon(),times(add(mon(),mon(2,c=-1)),inv))
    assert mean(weight) == mon(c=2)
    num = scale(mean(times(times(r,r),weight)),Q(1,2))
    m = mean(r)
    den = times(times(m,m),m)
    ratio = times(num,add(*powers(add(mon(),scale(den,-1)))))
    assert times(ratio,den) == num
    assert all(i%2==0 and j==0 for i,j,k in ratio)
    assert layer(ratio,0)==mon()
    assert layer(m,2)==add(mon(2,0,2),mon(2,0,1,-1))
    assert layer(m,4)==add(mon(4,0,1,Q(1,6)),mon(4,0,3,Q(-13,6)),mon(4,0,4,2))
    assert layer(num,2)==scale(layer(m,2),3)
    assert layer(num,4)==add(mon(4,0,1,Q(1,3)),mon(4,0,2,Q(7,2)),
                             mon(4,0,3,Q(-40,3)),mon(4,0,4,Q(19,2)))
    assert not layer(ratio,2)
    correction = times(add(mon(4,0,2),mon(4,0,1,-1)),
                       add(mon(l=2,c=3),mon(l=1,c=-2),mon()))
    assert layer(ratio,4)==scale(correction,Q(1,6))
    assert all(sum(layer(ratio,j).values())==0 for j in range(1,ORDER+1))
    print("Expansion of (3/2) d J^2 b^(1-1/d) kappa in 1/b, a=1/d")
    for i in range(0,ORDER+1,2):
        values=sorted((k,c) for (_,_,k),c in layer(ratio,i).items())
        print(i//2, " + ".join(str(c)+"*a^"+str(k) for k,c in values).replace("+ -","- ") or "0")
    print("PASS. Formal identities through b^-3 and both displayed intermediate expansions.")
    return ratio


if __name__=="__main__":
    expansion()
