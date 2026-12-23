#!/usr/bin/env python3
"""Exact-rational controls for the static scalar response and clock ambiguity.
No data or external packages. The manuscript supplies analytic proofs.
"""
from fractions import Fraction as Q
from math import comb
import argparse

def need(x,msg):
    if not x: raise ValueError(msg)
def moment(m,n):
    v=Q(1)
    for j in range(n): v*=Q(2+j,m+j)
    return v
def coeff(ts,n):
    out=[Q(1)]+[Q(0)]*n
    for t in ts:
        out=[sum(out[j]*(-t)**(i-j) for j in range(i+1)) for i in range(n+1)]
    return out[n]
def verify():
    # normalized simple-resolvent mixture is inconsistent with the target moments
    need(Q(3)-Q(2)**2<0,'single scalar moment contradiction')
    for x in [Q(1,1000),Q(1,4),Q(1),Q(5),Q(1000)]:
        gap=1/(1+2*x)-1/(1+x)**2
        need(gap==x*x/((1+2*x)*(1+x)**2) and gap>0,'Jensen gap')
    # two-stage saturation; three fixed stages match a,b but fail cubic and x=1
    t=(Q(4,3),Q(1,3),Q(1,3))
    need([coeff(t,n) for n in (1,2,3)]==[Q(-2),Q(3),Q(-112,27)],'cubic control')
    need(1/((1+t[0])*(1+t[1])*(1+t[2]))==Q(27,112)!=Q(1,4),'finite triple')
    count=0
    for m in range(3,23):
        for n in range(26):
            need(comb(m+n-1,n)*moment(m,n)==n+1,'Beta cascade coefficient')
            count+=1
    for m in range(2,24):
        for x in [Q(0),Q(1,8),Q(1),Q(3)]:
            lag=Q(m-2,m)+Q(2,m)/(1+x)
            need(lag==1-2*x/(m*(1+x)),'normalized common-clock lag')
    need(1-Q(2,2)*Q(1,2)==Q(1,2) and 1-Q(2,3)*Q(1,2)==Q(2,3),'clock discriminator')
    # Fixed correlated-clock counterexample must not be treated as distinguishable.
    need(all(comb(m+4-1,4)*moment(m,4)==5 for m in range(3,23)),'correlated-clock ambiguity')
    print(f'PASS: single scalar variance, Jensen gap, fixed triple falsifier, {count} exact beta coefficients, 88 lag controls.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify',action='store_true',required=True)
    p.parse_args();verify()
