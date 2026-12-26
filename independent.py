"""Independent numerical checks using direct hypergeometric series and integrals."""
from math import comb
from pathlib import Path
import json,mpmath as mp
from lower import verify,need

mp.mp.dps=140
d=json.loads(Path('witness.json').read_text())
rho,gamma,actual,roots=verify(d,False)
k=d['k']; j=d['j']
half=mp.mpf(1)/2
B=k+9*half
J=mp.beta(j,B)

def F(x):return mp.mpf(x.numerator)/x.denominator

def integral(z,order):
    # Expand the hypergeometric polynomial in ordinary monomials.
    c=5-order
    N=int(B-c)
    C=mp.rf(5,j)/mp.rf(c,j)/J
    return C*mp.fsum(mp.rf(-N,i)*mp.rf(5+j,i)/mp.rf(c+j,i)/mp.factorial(i)
        *mp.betainc(j+i,5,z,1) for i in range(N+1))
for (u,v),(l,r,h) in zip(roots,d['roots']):
    z=mp.mpf(l+r)/(2*h)
    need(F(u)<integral(z,5*half)<F(v))
z=mp.mpf(d['z'][0])/d['z'][1]
need(abs(integral(z,half)-F(gamma))<mp.mpf('1e-48'))
print('ordinary-power expansion confirms all three primitive brackets and the flux tail')

# Independently project the input profile by the forward pressure and flux kernels.
def ratio(x,a,order):
    c=a-order
    z=x/(1+x)
    return (mp.rf(a,j)/mp.rf(c,j)/J*z**j*(1-z)**a*
            mp.hyp2f1(c-B,a+j,c+j,z))
def profile(x):return x**j/(1+x)**(B+j)/J
for t in [mp.mpf(5),mp.mpf(7)]:
    for a,r in [(5,5*half),(2*k+7,k+5*half),(2*k+7,k+half)]:
        c=a-r
        v=mp.quad(lambda u:u**(c-1)*(1-u)**(r-1)*ratio(t*u,a,r),
                  [0,half,mp.mpf('.9'),1])/mp.beta(c,r)
        need(abs(v-profile(t))<mp.mpf('1e-50'))
    w=mp.quad(lambda u:u**(3*half)*(1-u)*ratio(t*u,5,5*half),
              [0,half,mp.mpf('.9'),1])/mp.beta(5*half,2)
    need(abs(w-ratio(t,5,half))<mp.mpf('1e-50'))
print('eight forward kernel checks within 1e-50')

# The two dual kernels are integrated directly.
s=mp.mpf(4)/25; w=3*s; T=1+s*s
b=1/(s+w*mp.atan(w/s))
D=mp.quad(lambda y:24/mp.pi*(1-y*y)**3*(1-b*(s+y*mp.atan(y/s))),[0,w])
U=(b*T**4+D)*35*mp.pi/256
need(mp.mpf('1.2648535')<U<mp.mpf('1.2648536'))
print('dual from direct quadrature',mp.nstr(U,22))
for e in [mp.mpf('0'),mp.mpf('.55'),mp.mpf('.78'),mp.mpf('.95'),mp.mpf('.9999')]:
    x=mp.sqrt(1-e)
    def integrand(angle):
        y=x*mp.sin(angle)
        return 2/mp.pi*(1-b*(s+y*mp.atan(y/s)))
    A=b*mp.sqrt(T-e)+mp.quad(integrand,[0,mp.pi/2])
    need(abs(A-1)<mp.mpf('1e-80'))
print('unclipped Abel identity at five energies within 1e-80')
