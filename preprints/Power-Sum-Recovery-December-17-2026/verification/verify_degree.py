"""Exact checks for paper A, Python 3.9+. No external packages or networking.

The degree check uses modular linear systems, without using the Stirling
expansion to construct the decoder. Rows include the lower-bound witnesses.
"""
from math import gcd, factorial, lcm, prod
from collections import Counter
from itertools import combinations_with_replacement
from fractions import Fraction
import json

def split(n):
    p=2
    while p*p<=n:
        if n%p==0:
            b=0
            while n%p==0:
                n//=p
                b+=1
            yield p,b
        p+=1
    if n>1:
        yield n,1

def val(n,p):
    assert n
    d=0
    while n%p==0:
        d+=1
        n//=p
    return d

def solvable(points,deg,p,M):
    # Choose a pivot of least valuation in the active rectangle.
    # All row and column operations are invertible over Z/p^M Z.
    mod=p**M
    mat=[[pow(z,i,mod) for i in range(deg+1)]+[y%mod] for z,y in points]
    for i in range(min(len(mat),deg+1)):
        choices=((gcd(mat[r][c],mod),r,c) for r in range(i,len(mat))
                 for c in range(i,deg+1))
        g,r,c=min(choices)
        if g==mod:
            return all(not row[-1] for row in mat[i:])
        mat[i],mat[r]=mat[r],mat[i]
        for row in mat:
            row[c],row[i]=row[i],row[c]
        u=pow(mat[i][i]//g,-1,mod)
        mat[i]=[v*u%mod for v in mat[i]]
        if mat[i][-1]%g:
            return False
        # Once this column is cleared below, the pivot equation can
        # always be solved since all its remaining entries are multiples of g.
        for t in range(i+1,len(mat)):
            a=mat[t][i]//g
            if a:
                mat[t]=[(x-a*y)%mod for x,y in zip(mat[t],mat[i])]
    return all(not row[-1] for row in mat[deg+1:])

def sample(u,m,D,B,h):
    T=0
    for j in range(1,m+1):
        A=(D//j)*sum(x**j for x in u)
        if A>=B:
            return None
        T+=A*B**(j-1)
    P=prod(1-B*x for x in u)
    mod=B**m
    K=D*B**h
    Z=(1-pow(P,K,mod*B**(h+1)))%(mod*B**(h+1))
    z,r=divmod(Z,B**(h+1))
    assert not r
    J=sum(Fraction(B**((i-1)*(h+1))*z**i,i) for i in range(1,m+1))
    W=J.numerator*pow(J.denominator,-1,mod)%mod
    g=gcd(m+1,D)
    q=(m+1)//g
    delta=(mod//q)*(D//g)*sum(u) if q>1 and gcd(B,K)%q==0 else 0
    assert (W-T-delta)%mod==0
    return z,W,T

def check(m,D,B,h,tally):
    fac=list(split(B))
    k=(m+h)//(h+1)
    mu=max((r for r in range(1,k+1) if any(
        (r-1)*(h+1)*b+r*val(D,p)+val(factorial(r-1),p)<m*b
        for p,b in fac)),default=0)
    if B<=(mu+1)*D:
        return
    exc=(m+1)//gcd(m+1,D)==2 and B%4==2
    inputs={(1,)*i for i in range(1,k+3)}
    for i in range(1,4):
        inputs.update(combinations_with_replacement(range(1,5),i))
    rows=[pt for u in sorted(inputs) if (pt:=sample(u,m,D,B,h)) is not None]
    for col in ([1] if exc else [1,2]):
        pts=[(row[0],row[col]) for row in rows]
        def feasible(deg):
            return all(solvable(pts,deg,p,b*m) for p,b in fac)
        assert feasible(mu) and not feasible(mu-1),(m,D,B,h,col,mu)
        tally['degree_tests']+=1
    tally['parameter_sets']+=1
    tally['degree_drops']+=int(mu<k)
    if exc and B*m>D*2**(2*m-val(m+1,2)):
        a=val(m+1,2)
        z,w,t=sample((1,),m,D,B,h)
        for r in range(1,2**(m-a)+1):
            y,v,s=sample((2,)*r,m,D,B,h)
            if (z-y)%2**m==0:
                assert (t-s)%2**m==2**(m-1) and (w-v)%2**m==0
                tally['incompatible_pairs']+=1
                break
        else:
            raise ArithmeticError((m,D,B,h))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable exact checks.')
    totals=Counter()
    for m in range(2,10):
        d=lcm(*range(1,m+1))
        for D in sorted({d,2*d,lcm(d,m+1)}):
            base=(m+2)*D
            bases=set(range(base-4,base+12))
            bases.update([2**base.bit_length(),3**base.bit_length(),base*4**m+2,
                          2*3**base.bit_length(),6**(m+1),2**(m+5),D*(m+3)])
            for B in sorted(bases):
                for h in sorted({0,1,(m-1)//2,m-1}):
                    check(m,D,B,h,totals)
    for h in [0,1,2]:
        check(3,6,34,h,totals)
    check(4,12,128,0,totals)
    print(json.dumps(dict(status='PASS',**totals),indent=2))
