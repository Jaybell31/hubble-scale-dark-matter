#!/usr/bin/env python3
"""Illustrative numerical profiles for the identical b=1/3 uniform ball.
Requires numpy, scipy, matplotlib (no private or native project inputs).
Run python plot_core_ordering.py --output core_ordering.pdf

Numerical quadrature is not the interval curvature certificate.  The central
projected value is evaluated by the exact A(s) formula, separately audited
against direct projection/analytic center curvature in the manuscript.
"""
import os, argparse
os.environ.setdefault("MPLBACKEND","Agg")
from pathlib import Path
import numpy as np
from math import factorial
from functools import lru_cache
from scipy.integrate import quad
from scipy.special import shichi, exp1, k1, gammainc
from numpy.polynomial.legendre import leggauss

B=1/3
XI=2*np.pi*np.sqrt(2)
E=(1+B)*np.exp(-B)
DE=-np.expm1(np.log1p(B)-B)
C=3*(B*np.cosh(B)-np.sinh(B))/B**3

def mass(s,split):
    """Dimensionless enclosed source mass and derivative, before nonlinearity."""
    s=np.asarray(s,dtype=float)
    if not split:
        u=s<B
        return np.where(u,s**3/B**3,1.),np.where(u,3*s*s/B**3,0.)
    # Avoid subtraction of s cosh(s)-sinh(s) at the origin.
    a=np.minimum(s,B)
    sr=sum(6*(j+1)*a**(2*j)/factorial(2*j+3) for j in range(1,10))
    ss=sum(a**(2*j)/factorial(2*j+1) for j in range(1,10))
    inner=a**3/B**3*(DE-E*sr)
    innp=3*a*a/B**3*(DE-E*ss)
    return np.where(s<=B,inner,1-C*(1+s)*np.exp(-s)),np.where(s<=B,innp,C*s*np.exp(-s))

def muprime(t,split):
    m,mp=mass(t,split)
    q=XI*np.sqrt(m)/t
    mu=m/np.expm1(q)
    return mu*(mp/m-q*(mp/(2*m)-1/t)/(-np.expm1(-q)))

def kernel(r,t,split):
    """Radial convolution acting on d(mu)/dt, dimensionless density."""
    if r==0:
        return np.exp(-t)*(1/t if split else .5)
    a=np.minimum(r,t);d=np.abs(r-t);w=2*a
    if split:
        return np.exp(-d)*(-np.expm1(-w))/(2*r*t)
    # gammainc(2,w)=1-(1+w)exp(-w), evaluated without cancellation.
    return np.exp(-d)*(d*(-np.expm1(-w))+gammainc(2,w))/(4*r*t)

@lru_cache(None)
def nodes(n):
    return leggauss(n)

@lru_cache(None)
def density(r,split,n=64,extent=56.):
    """Gauss-Legendre on subpanels split at the kernel cusp and ball surface.
    Finite source integral extends extent past r. Exponential tails suppressed;
    projected line-of-sight tail treated separately.
    """
    lo=max(0.,r-extent);hi=r+extent
    joins=sorted(set([lo,hi]+[x for x in (B,r) if lo<x<hi]))
    x,w=nodes(n);acc=0.
    for a,b in zip(joins,joins[1:]):
        # Quadratic substitution on first segment removes fractional source powers.
        if a==0:
            u=(x+1)/2;t=b*u*u
            acc+=np.dot(w,b*u*kernel(r,t,split)*muprime(t,split))
        else:
            # Split long intervals; smooth local kernel on each subpanel.
            edges=np.linspace(a,b,max(1,int(np.ceil((b-a)/4)))+1)
            aa,bb=edges[:-1,None],edges[1:,None]
            t=(aa+bb)/2+(bb-aa)/2*x
            acc+=np.sum((bb-aa)/2*w*kernel(r,t,split)*muprime(t,split))
    return float(acc)

def htilde(s):
    if s==0:return 0.
    m,_=mass(s,True);q=XI*np.sqrt(m)/s
    return q*q/np.expm1(q)

def A(s,xcut=32.):
    if s==0:return 0.
    if s<=36.:
        shi,_=shichi(s)
        return (1+s)*np.exp(-s)*shi+(np.sinh(s)-s*np.cosh(s))*exp1(s)
    # Exact angular integral in radial variable x; exponentially small x>xcut
    # deliberately omitted in this numerical illustration. xcut can be enlarged
    # in the convergence test, remaining strictly below the angular endpoint.
    return quad(lambda x:x*x*k1(x)/np.sqrt(s*s-x*x),0,min(xcut,0.99*s),epsabs=1e-15,epsrel=1e-10)[0]

def center_projection(xcut=32.):
    f=lambda s:2*htilde(s)*A(s,xcut)
    x=quad(f,0,B,epsabs=1e-10,epsrel=1e-10)[0]+quad(f,B,36,epsabs=1e-10,epsrel=1e-10)[0]
    return x+quad(lambda u:f(1/u)/u**2,0,1/36,epsabs=1e-10,epsrel=1e-10)[0]

def source_center():
    f=lambda s:4*htilde(s)/s
    return quad(f,0,B,epsabs=1e-11,epsrel=1e-10)[0]+quad(f,B,36,epsabs=1e-11,epsrel=1e-10)[0]+quad(lambda u:f(1/u)/u**2,0,1/36,epsabs=1e-10,epsrel=1e-10)[0]

def projection_delta(x,n=64,Z=64.,extent=56.):
    if x==0:return 0.
    # Subtract profiles before bounding/plotting. Leading far-field split
    # density P(s)=1/(XI*s²)+O(s^-4) gives analytic z>Z difference.
    u=x/Z
    tail=(sum((-1)**k*u**(2*k)/(2*k+1) for k in range(1,7)))/(XI*Z)
    edges=[0.,min(B,Z),.5,1.,2.,4.,8.,16.,32.,Z]
    if x<B:edges.append(np.sqrt(B*B-x*x))
    edges=sorted(set(a for a in edges if 0<=a<=Z))
    g=lambda z:density(float(np.hypot(x,z)),True,n,extent)-density(float(z),True,n,extent)
    # Direct scalar quad on short panels; subtraction removes the 1/z² tail.
    val=sum(quad(g,a,b,epsabs=2e-12,epsrel=1e-9,limit=100)[0]for a,b in zip(edges,edges[1:]))
    return 2*XI*XI*(val+tail)

def main():
    import matplotlib.pyplot as plt
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',default='core_ordering.pdf')
    opt=ap.parse_args()
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    radii=np.linspace(0,4,181)
    post=np.array([density(float(s),False) for s in radii])
    split=np.array([density(float(s),True) for s in radii])
    center=center_projection()
    rr=np.r_[0.,np.linspace(.025,.5,24)]
    SS=np.array([center+projection_delta(float(x)) for x in rr])
    # Independent convergences with wider radial integration / higher order,
    # and wider projected difference tail.  Explicitly numerical tolerances.
    for s in (0.,.1,B,.5,2.,4.):
        for mode in (False,True):
            a=density(float(s),mode,64,56.);b=density(float(s),mode,96,72.)
            assert abs(a-b)<2e-8,(s,mode,a,b)
    cs=center_projection(35.)
    assert abs(cs-center)<1e-8
    p0=source_center()
    sdd=(center-p0)/2
    assert 7.58204<center<7.65403 and 21.27838<p0<21.28538 and sdd < -6.80
    for x in (.1,.3):
        a=projection_delta(x,64,64.,56.);b=projection_delta(x,96,128.,72.)
        assert abs(a-b)<2e-5,(x,a,b)
        print("projection convergence",x,a,b,abs(a-b))
    print("volume centers",post[0],split[0],"projected center",center,"Psrc0",p0,"Sdd",sdd)
    print("small-x illustrative", .025,projection_delta(.025),.1,projection_delta(.1))
    fig,ax=plt.subplots(1,2,figsize=(7.15,3.15),constrained_layout=True)
    ax[0].plot(radii,post,color='#1376A4',lw=2,label='Post-filtered')
    ax[0].plot(radii,split,color='#D35C32',lw=2,label='Split-filtered')
    ax[0].axvline(B,color='.5',lw=.8,ls='--',label='$R_b/\\lambda=1/3$')
    ax[0].set(xlabel='$r/\\lambda$',ylabel=r'$4\pi\lambda^3\rho_{\rm ph}/M_b$',title='(a) Volume density')
    ax[0].legend(loc='upper right',frameon=False,fontsize=7)
    ins=ax[0].inset_axes([.53,.49,.42,.27])
    ins.plot(radii,post,color='#1376A4',lw=1.5)
    ins.set(xlim=(0,.5),ylim=(post[0]-.000005,density(.5,False)+.000004))
    ins.tick_params(labelsize=6,pad=1);ins.text(.04,.91,'Post core (zoom)',transform=ins.transAxes,va='top',fontsize=6.4)
    ax[1].plot(rr,SS,color='#D35C32',lw=2)
    ax[1].scatter([0],[center],s=15,color='#D35C32',zorder=4)
    ax[1].set(xlabel='$R/\\lambda$',ylabel=r'$4\pi G\Sigma_{\rm ph}/a_0$',title='(b) Projected split density')
    ax[1].text(.98,.96,'Split only; no post-projection\nsign claimed',transform=ax[1].transAxes,ha='right',va='top',fontsize=7)
    for a in ax:a.grid(alpha=.15)
    fig.savefig(opt.output,bbox_inches='tight',metadata={'CreationDate':None,'ModDate':None})
if __name__=='__main__':main()
