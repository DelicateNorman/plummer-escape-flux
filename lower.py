"""Exact positivity and escape-tail checks. Standard library only."""
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path
import json,sys

def need(predicate):
    if not predicate:
        raise ValueError("invalid or inconclusive certificate")

def rf(x,n):
    return prod(x+i for i in range(n))

def row(k,j,d):
    b=k+Q(9,2)
    c=5-d
    N=int(b-c)
    n=j+4+N
    D=Q(rf(5,j),rf(c,j))*Q(rf(b,j),rf(1,j-1))
    coeff=[D*comb(N,i)*Q(rf(-d,i),rf(c+j,i)) for i in range(N+1)]
    masses=[v/(n*comb(n-1,j+i-1)) for i,v in enumerate(coeff)]
    need(sum(masses)==1)
    return coeff,masses,n

def sign(coeff,z):
    u=z.numerator
    v=z.denominator-u
    return sum(t*u**i*v**(len(coeff)-1-i) for i,t in enumerate(coeff))

def tail(j,masses,n,z):
    # Sum integrated beta kernels by exchanging the two finite sums.
    p=z.numerator
    q=z.denominator
    weight=Q(1)
    out=Q(0)
    for i in range(j+len(masses)-1):
        if i>=j:
            weight-=masses[i-j]
        out+=weight*comb(n,i)*p**i*(q-p)**(n-i)
    return out/q**n

def ratio(data):
    need(type(data) is list and len(data)==2)
    need(all(type(x) is int for x in data) and data[1]>0)
    return Q(*data)

def verify(d,verbose=True):
    need(type(d) is dict and set(d)=={'k','j','M','z','roots','target'})
    k,j,M=d['k'],d['j'],d['M']
    need(all(type(x) is int for x in [k,j,M]))
    need(1<=k<M and j>=1)
    z=ratio(d['z'])
    target=ratio(d['target'])
    need(0<z<1<target)
    coeff,masses,n=row(k,j,Q(5,2))
    need(len(coeff)>=4 and coeff[0]>0 and coeff[1]<0 and coeff[2]>0)
    need(all(x<0 for x in coeff[3:]))
    need(type(d['roots']) is list and len(d['roots'])==3)
    prev=Q(0)
    H=[]
    D=n*sum(map(abs,masses))
    for i,bracket in enumerate(d['roots']):
        need(type(bracket) is list and len(bracket)==3)
        a,b,c=bracket
        lo=ratio([a,c])
        hi=ratio([b,c])
        need(prev<lo<hi<1)
        need((-1)**i*sign(coeff,lo)>0 and (-1)**i*sign(coeff,hi)<0)
        mid=tail(j,masses,n,lo)
        err=D*(hi-lo)
        H.append((mid-err,mid+err))
        prev=hi
    bound=1-H[0][0]+H[1][1]-H[2][0]
    need(bound>=1)
    need((M-k)*bound<M*(k+1))
    _,weights,n2=row(k,j,Q(1,2))
    h=tail(j,weights,n2,z)
    gain=Q(M,M+1)-Q(M-k,(M+1)*(k+1))*h
    need(gain>target)
    if verbose:
        print("radial primitive enclosures, decimal display")
        for endpoints in H: print(*(float(v) for v in endpoints))
        print("positive mass upper bound",float(bound))
        print("flux primitive",float(h))
        print("subsequence ratio",float(gain),"strictly above",target)
    return bound,h,gain,H

if __name__=='__main__':
    source=Path(sys.argv[1] if len(sys.argv)>1 else "witness.json")
    verify(json.loads(source.read_text()))
