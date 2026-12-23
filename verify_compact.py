#!/usr/bin/env python3
"""Continuous compact uniform ball certificate.
Positive/negative outward interval Riemann sums, exact rational tail and origin.
Decimal.exp correctly rounds to nearest (documented Python Decimal contract).
The precision parameter controls dyadic endpoint accumulation, xi and Decimal exp.
No survey refit or halo-existence implication.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING,ROUND_HALF_EVEN
from functools import lru_cache
from math import isqrt
import argparse
Q=1<<100
DIGITS=60
xi0,xi1=F('8.8857658763'),F('8.8857658764')
def atan_inv(n,bits):
    s=F(0)
    for j in range(bits):
        t=F((-1)**j,(2*j+1)*n**(2*j+1))
        if abs(t)<F(1,2**bits):return min(s,s+t),max(s,s+t)
        s+=t
    raise ArithmeticError('atan bound')
def check_xi(bits):
    a,b=atan_inv(5,bits),atan_inv(239,bits)
    pl,ph=16*a[0]-4*b[1],16*a[1]-4*b[0]
    sl=F(isqrt(2<<(2*bits)),1<<bits); sh=sl+F(1,1<<bits)
    assert xi0<2*pl*sl<=2*ph*sh<xi1
def rounded(q,up=False):
    q=F(q);n=q.numerator*Q
    return -((-n)//q.denominator) if up else n//q.denominator
@lru_cache(None)
def E(x):
    x=F(x);assert x>=0
    if x==0:return F(1),F(1)
    with localcontext() as c:
        c.prec=DIGITS;c.rounding=ROUND_FLOOR
        lo=Decimal(x.numerator)/Decimal(x.denominator)
        c.rounding=ROUND_CEILING
        hi=Decimal(x.numerator)/Decimal(x.denominator)
        c.rounding=ROUND_HALF_EVEN
        a=(-hi).exp().next_minus();b=(-lo).exp().next_plus()
    return F(a),F(b)
def mu(s):
    l=E(xi1/s)[0];h=E(xi0/s)[1];assert 0<l<=h<1
    return l/(1-l),h/(1-h)
def part(l,h):
    a,b=mu(l)[0],mu(h)[1];gl=1-2/l-2/l**2;gh=1-2/h-2/h**2
    p=min(gl*a,gl*b,gh*a,gh*b);q=max(gl*a,gl*b,gh*a,gh*b)
    w=E(l)[0]-E(h)[1],E(l)[1]-E(h)[0];assert w[0]>0
    return min(v*u for v in (p,q)for u in w),max(v*u for v in (p,q)for u in w)
def point(n=1024):
    l=F(1,4);h=F(32);step=F(1,n);a=b=0
    while l<h:
        p,q=part(l,l+step);a+=rounded(p);b+=rounded(q,True);l+=step
    assert l==h
    x=E(4*xi0)[1];lo=F(a,Q)-F(5,2)*x/(xi0*(1-x))
    hi=F(b,Q)+33*E(F(32))[1]/xi0
    return lo,hi
def ratio(t):
    if not t:return F(1),F(1)
    a,b=E(t);assert b<1
    return t*a/(1-a),t*b/(1-b)
def phi(s):
    a,b=E(s);z=1+s-s*s/2;assert z>0
    return a*z,b*z
def pen(e,n=1024):
    assert 0<e<=F(4,5) and 1-F(3,2)*e*e>0
    t=F(0);T=F((100*xi0/e).__floor__(),100);step=F(1,n);a=b=0
    while t<T:
        u=min(T,t+step);m=(u**3-t**3)/3
        q=ratio(t)[1]*phi(e**3*t*t/xi1**2)[1]*m
        p=ratio(u)[0]*phi(e**3*u*u/xi0**2)[0]*m
        a+=rounded(p);b+=rounded(q,True);t=u
    x=E(T)[1];tail=x*(T**3+3*T*T+6*T+6)/(1-x)
    return 4*e**3/xi1**4*F(a,Q),4*e**3/xi0**4*(F(b,Q)+tail)
def set_precision(bits):
    global Q,DIGITS
    assert bits in (512,896,100)
    Q=1<<bits
    DIGITS=max(60,(bits*30103+99999)//100000+10)
    E.cache_clear()
def verify(bits):
    set_precision(bits);check_xi(bits)
    lo,hi=point();assert lo>F('0.00174854') and hi<F('0.00175655')
    results=[]
    for e in (F(1,3),F(3,4),F(4,5)):
        a,b=pen(e);x=E(xi0/e)[1];plus=2*(1+e)*x/(xi0*(1-x));lb=lo-b; ub=hi-a+plus
        results.append((e,lb,ub));print(bits,e,'uniform lower',float(lb),'fixed upper',float(ub),flush=True)
    assert results[0][1]>F(1,650) and results[0][1]>F('0.00159')
    assert results[1][1]>F(1,60000) and results[1][1]>F('0.0000176')
    assert results[2][2]<-F('0.000315')
    # Broken extension of positive-radius rule at 4/5 must fail.
    assert results[2][2]<0
    print(bits,'PASS: uniform ball <=1/3 and <=3/4 positive; 4/5 negative',flush=True)
    return results
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Verification requires assertions enabled')
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify',action='store_true',required=True);p.add_argument('--bits',type=int,choices=(512,896),default=None);a=p.parse_args()
    for b in (512,896) if a.bits is None else (a.bits,):verify(b)
