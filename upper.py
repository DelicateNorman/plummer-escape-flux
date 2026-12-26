"""Rational enclosure of an Abel dual bound via two alternating series."""
from fractions import Fraction as F
from math import comb

def need(ok):
    if not ok:raise ArithmeticError('failed enclosure')

def atan(x):
    def partial(m):
        return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(m))
    need(0<x<1)
    return partial(40),partial(41)

def enclosure():
    # Machin for pi, then atan(3)=pi/2-atan(1/3).
    a,b=atan(F(1,5))
    c,d=atan(F(1,239))
    p=16*a-4*d
    q=16*b-4*c
    e,f=atan(F(1,3))
    L=p/2-f
    U=q/2-e
    s=F(4,25)
    w=F(12,25)
    T=1+s**2
    # Integral of (1-y^2)^3 [w atan(3)-y atan(y/s)].
    def core(angle):
        J=s**(-1)*angle
        result=F()
        for k in range(4):
            J=w**(2*k+1)/(2*k+1)-s**2*J
            A=(w**(2*k+2)*angle-s*J)/(2*k+2)
            result+=(-1)**k*comb(3,k)*(w**(2*k+2)*angle/(2*k+1)-A)
        return result
    values=[core(L),core(U)]
    lower=F(35,256)*(p*T**4+24*min(values))/(s+w*U)
    upper=F(35,256)*(q*T**4+24*max(values))/(s+w*L)
    need(F(12648535,10**7)<lower<upper<F(12648536,10**7))
    print("dual bound in (1.2648535, 1.2648536)")
    return lower,upper

if __name__=='__main__':enclosure()
