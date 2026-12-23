#!/usr/bin/env python3
"""Outward interval finite split-ball projected curvature from exact radial reduction.
Python 3 + mpmath 1.3.0 pure-Python iv. Explicit series, tails and quadrature
remainders. Never infer a complete galactic or lensing prediction.
"""
import os
os.environ['MPMATH_NOGMPY']='1'
import argparse
from math import factorial
from fractions import Fraction as F
from functools import lru_cache
from mpmath import iv
def I(x):
    x=F(x);return iv.mpf(x.numerator)/x.denominator
def R(a,b):return iv.mpf([I(a).a,I(b).b])
def sh(x):return (iv.exp(x)-iv.exp(-x))/2
def ch(x):return (iv.exp(x)+iv.exp(-x))/2
def meet(a,b):
    l=max(a.a,b.a);u=min(a.b,b.b);assert l<=u
    return iv.mpf([l,u])
def square_radius(e):return iv.mpf([-e.b,e.b])
def L(q):
    def f(x):return I(1) if x==0 else x/(iv.exp(x)-1)
    assert q.a>=0
    return iv.mpf([f(q.b).a,f(q.a).b])
@lru_cache(None)
def Aval(x):
    x=F(x);assert 0<x<32
    x=I(x);term=x;shi=term
    for j in range(1,65):
        term*=x*x/((2*j)*(2*j+1));shi+=term/(2*j+1)
    nxt=term*x*x/(130*131)/131;rho=x*x/(132*133);assert rho.b<1
    shi+=iv.mpf([0,1])*nxt/(1-rho)
    term=-x;es=term
    for j in range(2,129):
        term*=-x/j;es+=term/j
    nxt=-term*x/(129*129);assert x.b<130 and nxt.b<0
    # E1 = -gamma-log x - alternating sum. Omitted first term is negative.
    e1=-iv.euler-iv.ln(x)-es+iv.mpf([0,1])*(-nxt)
    f=iv.exp(-x)*shi
    B=f+sh(x)*e1
    A=(1+x)*f+(sh(x)-x*ch(x))*e1
    return A,1-x*B
def A_range(l,r):
    l,r=F(l),F(r);assert 0<=l<r
    if not l:return R(0,r),None
    w=I(r-l);a,ad=Aval((l+r)/2);m=I(r+4)
    e=abs(ad).b*w/2+m*w*w/8
    return meet(a+square_radius(e),R(0,r)),ad+square_radius(m*w/2)
def T_tail(x):
    # ∫_x∞ s² K1(s)ds ≤ sqrt(pi/(2x))*(1+1/(2x))*e^-x*(x²+2x+2).
    return iv.sqrt(iv.pi/(2*x))*(1+1/(2*x))*iv.exp(-x)*(x*x+2*x+2)
def A_far(l,r):
    l,r=I(l),I(r);z=l/2
    low=(2-T_tail(z))/r
    high=2/l+16/l**3+iv.pi*r*r/4*iv.sqrt(iv.pi/l)*(1+1/l)*iv.exp(-l/2)
    return iv.mpf([max(I(0),low.a),high.b])
def verify(bits):
    iv.prec=bits;Aval.cache_clear()
    b=I(F(1,3));xi=2*iv.pi*iv.sqrt(2);E=(1+b)*iv.exp(-b)
    C=3*(b*ch(b)-sh(b))/b**3
    def hh(l,r):
        t=R(l,r);s=b*t*t
        P=sum(s**(2*k)*6*(k+1)/factorial(2*k+3) for k in range(8))
        P+=iv.mpf([0,1])*2*b**16*54/factorial(19)
        z=(1-E*P)/(b*b);assert z.a>0
        qq=xi*iv.sqrt(z);return qq*L(qq*t)
    p=iv.mpf(0);ss=iv.mpf(0)
    for i in range(8192):
        p+=8*hh(F(i,8192),F(i+1,8192))/8192
    for i in range(512):
        t0,t1=F(i,512),F(i+1,512)
        a,_=A_range(F(1,3)*t0*t0,F(1,3)*t1*t1)
        ss+=4*b*R(t0,t1)**2*hh(t0,t1)*a/512
    def hs(s,deriv=False):
        m=1-C*(1+s)*iv.exp(-s);assert m.a>0
        M=iv.sqrt(m);q=xi*M/s;h=q*L(q)
        if not deriv:return h
        mp=C*s*iv.exp(-s);mpp=C*(1-s)*iv.exp(-s)
        qp=xi*(mp/(2*M*s)-M/s**2)
        qpp=xi*(mpp/(2*M*s)-mp**2/(4*M**3*s)-mp/(M*s**2)+2*M/s**3)
        eq=iv.exp(q);den=eq-1;assert den.a>0
        hq=2*q/den-q*q*eq/den**2
        hqq=2/den-4*q*eq/den**2-q*q*eq/den**2+2*q*q*eq**2/den**3
        return h,hq*qp,hqq*qp*qp+hq*qpp
    for d in range(10):
        l0=F(2**d,3);w=l0/256
        for i in range(256):
            l=l0+i*w;r=l+w;s=R(l,r);mid=(l+r)/2;sm=I(mid);wm=I(w)
            h,hp,hpp=hs(s,True);hm=hs(sm)
            fpp=4*(hpp/s-2*hp/s**2+2*h/s**3)
            p+=(4*hm/sm+square_radius(abs(fpp).b*wm*wm/24))*wm
            if r<=24 or (l<24 and r<32):
                a,ad=A_range(l,r);am=Aval(mid)[0]
                fpp=2*(hpp*a+2*hp*ad+h*R(-(r+4),r+4))
                ss+=(2*hm*am+square_radius(abs(fpp).b*wm*wm/24))*wm
            else:ss+=2*h*A_far(l,r)*wm
    rt=I(F(1024,3));m=1-C*(1+rt)*iv.exp(-rt);assert m.a>0
    lowtail=xi*iv.sqrt(m)/rt-xi*xi/(2*rt*rt);assert lowtail.a>0 and (2-T_tail(rt/2)).a>0 and (xi/rt).b<1
    p+=iv.mpf([(4*lowtail).a,(4*xi/rt).b])
    slo=2*(2-T_tail(rt/2))*lowtail
    shi=4*xi/rt+32*xi/(3*rt**3)+xi*iv.pi/2*iv.sqrt(iv.pi/rt)*(1+1/rt)*(2*rt+4)*iv.exp(-rt/2)
    ss+=iv.mpf([slo.a,shi.b])
    curv=(ss-p)/2
    print(bits,'Psrc0',str(p),'S0',str(ss),'Sdd',str(curv),flush=True)
    assert p.a>I('21.27838') and p.b<I('21.28538') and ss.a>I('7.58204') and ss.b<I('7.65403') and curv.b<I('-6.80')
    # Opposite projected sign or equality at the requested strict floor cannot pass.
    assert not ((-curv).b<I('-6.80')) and not(I('-6.80').b<I('-6.80'))
    print(bits,'PASS projected curvature < -6.80, split phantom only',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify',action='store_true',required=True);p.add_argument('--bits',type=int,choices=(512,896),default=None);a=p.parse_args()
    if not __debug__: raise RuntimeError('Verification requires assertions enabled')
    for bits in (512,896) if a.bits is None else (a.bits,):verify(bits)
