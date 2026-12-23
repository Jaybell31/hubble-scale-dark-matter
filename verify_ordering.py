#!/usr/bin/env python3
"""Reproduce two static spherical filter-order controls using mpmath.
The physical Newtonian baryon field is not filtered in the final potential.
Outward interval rectangles, positive omitted portions and analytic tails.
"""
import os
os.environ['MPMATH_NOGMPY']='1'
import argparse
from math import factorial
from mpmath import iv

def require(condition, message):
    if not condition:
        raise ValueError(message)

def signs(split_slope, post_curvature, projected_curvature):
    require(split_slope.b < 0 and post_curvature.a > 0,
            'volume-center ordering sign')
    require(projected_curvature.b < iv.mpf('-1.45132'), 'split projected curvature')

def verify(bits):
    iv.prec = bits
    one=iv.mpf(1); b=one/3; alpha=2*iv.pi*iv.sqrt(2)
    h0=(one/2)/(iv.exp(2*iv.pi)-1)
    l=one/4; z=iv.exp(-alpha/l)
    origin=2*(1+alpha/l)*z/(alpha*(1-z)**2)
    J=iv.mpf(0)
    for i in range(384,12288):
        s=iv.mpf([i,i+1])/1536; v=iv.exp(-alpha/s)
        J+=iv.exp(-s)*(1-2/s)*alpha*v/(s*s*(1-v)**2)/1536
    post_lower=((J-origin)/6).a
    require(post_lower>iv.mpf('0.00028679'),'point curvature lower bound')
    mass=iv.mpf(0)
    for i in range(1,1024):
        r=iv.mpf([i,i+1])/3072
        S=sum(r**(2*n)*6*(n+1)/factorial(2*n+3) for n in range(8))
        S+=iv.mpf([0,1])*2*b**16*54/factorial(19)
        y=alpha**2*r/b**3*(1-(1+b)*iv.exp(-b)*S)
        require(y.a>0,'finite-ball inner source positivity')
        mass+=4*y/(iv.exp(iv.sqrt(y))-1)/r/3072
    bc=(b*(iv.exp(b)+iv.exp(-b))-(iv.exp(b)-iv.exp(-b)))/2
    for i in range(192,4608):
        r=iv.mpf([i,i+1])/576
        y=alpha**2*(1-3*bc*(1+r)*iv.exp(-r)/b**3)/r**2
        require(y.a>0,'finite-ball outer source positivity')
        mass+=4*y/(iv.exp(iv.sqrt(y))-1)/r/576
    U=4*(iv.mpf(4)/5*iv.ln(1+11*iv.pi/2)+alpha/11)
    require(mass.a>iv.mpf('15.4322') and U.b<iv.mpf('12.52956'),'finite-ball source and filtered bounds')
    projected_upper=((U-mass.a)/2).b
    signs(-h0,post_lower,projected_upper)
    for args in [(h0,post_lower,projected_upper),
                 (-h0,post_lower,-projected_upper)]:
        try: signs(*args)
        except ValueError: pass
        else: raise RuntimeError('broken control accepted')
    print(f'{bits} bits PASS: split point slope < 0, post curvature > 0.00028679, '
          'split projected curvature < -1.45132; 2 broken controls refused')
    print('Outward post curvature lower:', str(post_lower))
    print('Outward projected source center lower:', str(mass.a))
    print('Outward projected center upper:', str(U.b))
    print('Outward projected curvature upper:', str(projected_upper))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true',required=True)
    parser.parse_args()
    for bits in (512,896): verify(bits)
