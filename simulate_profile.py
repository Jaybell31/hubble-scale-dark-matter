#!/usr/bin/env python3
"""Numerical spherical Plummer rotation-curve calculator (Python 3 stdlib).

Isolated, static weak-field prescription, not a survey refit or interval proof.
Output velocities include the *same unsmoothed Newtonian baryon force* in
every column. For split, only the input of the phantom nonlinearity is
presmoothed. CLI provides independent quadrature refinement/tail diagnostics.
"""
import argparse
import csv
import functools
import json
import math
import sys

G=6.67430e-11
MSUN=1.98847e30
KPC=3.0856775814913673e19
C=299792458.0
ALPHA=1/(2*math.pi*math.sqrt(2))
XI=1/ALPHA

def finite_positive(x,name):
    if not math.isfinite(x) or x<=0: raise ValueError(name+" must be finite and positive")
    return x

@functools.lru_cache(maxsize=None)
def gauss(n):
    """Gauss-Legendre nodes/weights by Newton iteration in binary64."""
    result=[]
    for i in range((n+1)//2):
        x=math.cos(math.pi*(i+.75)/(n+.5))
        for iteration in range(40):
            a,b=1.,x
            for k in range(2,n+1): a,b=b,((2*k-1)*x*b-(k-1)*a)/k
            d=n*(a-x*b)/(1-x*x)
            y=x-b/d
            if abs(y-x)<2e-16:
                x=y;break
            x=y
        else: raise ArithmeticError("quadrature node iteration failed")
        a,b=1.,x
        for k in range(2,n+1): a,b=b,((2*k-1)*x*b-(k-1)*a)/k
        d=n*(a-x*b)/(1-x*x)
        w=2/((1-x*x)*d*d)
        if i==n-1-i: result.append((0.,w))
        else: result.extend([(-x,w),(x,w)])
    return sorted(result)

def integrate(f,a,b,n):
    h=(b-a)/2; c=a+h
    return h*math.fsum(w*f(c+h*x) for x,w in gauss(n))

def plummer(s,b):
    return (s/math.hypot(s,b))**3

def phantom(s,m,xi=XI):
    """Enclosed phantom mass / M_b from a radial inward flux."""
    if s==0 or m==0:return 0.
    q=xi*math.sqrt(m)/s
    if q>700:return 0.
    if q==0:raise ArithmeticError("underflow in flux argument")
    return m/math.expm1(q)

def positive_kernel(r,t,yukawa,n=20):
    """Mass response of vector radial convolution; positive integral form."""
    d=abs(r-t); w=2*min(r,t); L=r+t
    # x=u-d, 0<=x<=w. Positive factorization avoids angular cancellation.
    def f(x):
        u=d+x
        right=(w-x)*(L+u)
        if yukawa:
            left=(x/u)*(1+d/u) # (u²-d²)/u²
            return left*right*(1+u)*math.exp(-x)/(16*t*t)
        return x*(u+d)*right*math.exp(-x)/(32*t*t)
    end=min(w,48.)
    # Near coincident radii the Yukawa ratio has a boundary layer x~d.
    # Split geometrically to resolve it even if d is tiny.
    edges=[0.,end]
    if yukawa and 0<d<end:
        x=d
        while x<end:
            edges.append(x);x*=4
    edges=sorted(set(edges+[float(k) for k in range(4, int(end),4)]))
    return math.exp(-d)*math.fsum(integrate(f,a,b,n) for a,b in zip(edges,edges[1:]))

def kernel(r,t,yukawa):
    """Angular vector-convolution kernel, closed exponential moments.

    r,t in lambda units. For a near-degenerate angular interval or potential
    loss of significance use the equivalent positive angular integral.
    """
    if r==0 or t==0:return 0.
    d=abs(r-t); w=2*min(r,t)
    if w<.5:return positive_kernel(r,t,yukawa,12)
    e=math.exp(-w)
    j0=-math.expm1(-w)
    j1=j0-w*e
    j2=2*j1-w*w*e
    rt=r*t
    if yukawa:
        terms=(2*rt*j0,-2*d*j1,-j2)
        den=4*t*t
    else:
        j3=3*j2-w*w*w*e
        terms=(2*rt*d*j0,(2*rt-2*d*d)*j1,-3*d*j2,-j3)
        den=8*t*t
    result=math.fsum(terms)
    if result<=1e-7*math.fsum(abs(x) for x in terms):
        return positive_kernel(r,t,yukawa,12)
    return math.exp(-d)*result/den

def convolve_mass(r,mass,b,yukawa,n,extent):
    if r==0:return 0.
    lo=max(0.,r-extent); hi=r+extent
    edges={lo,hi,r}
    # Source/core and central regularity scales.
    for p in (b,r):
        for factor in (.0625,.25,1.,4.,16.):
            q=p*factor
            if lo<q<hi:edges.add(q)
    for k in range(2,int(extent)+1,2):
        for q in (r-k,r+k):
            if lo<q<hi:edges.add(q)
    edges=sorted(edges)
    f=lambda t:mass(t)*kernel(r,t,yukawa)
    vals=[]
    for a,b1 in zip(edges,edges[1:]):
        if a==0:
            vals.append(integrate(lambda u:2*b1*u*f(b1*u*u),0.,1.,n))
        else:vals.append(integrate(f,a,b1,n))
    return math.fsum(vals)

def profile(mass_msun,plummer_kpc,z=0.,omega_m=.307,h0=67.4,radii_kpc=None,
            n=12,extent=36.,smoothing_scale=1.):
    """Return metadata and rows. smoothing_scale=0 is a no-filter control;
    values other than 1 are sensitivity controls, not the locked hypothesis.
    """
    for x,label in [(mass_msun,"mass"),(plummer_kpc,"Plummer radius"),(h0,"H0")]:finite_positive(x,label)
    if not math.isfinite(z) or z<0:raise ValueError("redshift must be finite and nonnegative")
    if not math.isfinite(omega_m) or not 0<=omega_m<=1:raise ValueError("omega_m outside [0,1]")
    if not math.isfinite(smoothing_scale) or smoothing_scale<0:raise ValueError("invalid smoothing scale")
    if n<8 or extent<16:raise ValueError("insufficient quadrature settings")
    H=h0*1000/(1000*KPC)*math.sqrt(omega_m*(1+z)**3+1-omega_m)
    a0=2*C*H/(3*math.pi)
    gm=G*mass_msun*MSUN
    rm=math.sqrt(gm/a0)
    lam=ALPHA*rm*smoothing_scale
    vmax=(gm*a0)**.25/1000
    if radii_kpc is None:radii_kpc=[plummer_kpc*10**(-2+4*i/39) for i in range(40)]
    if any(not math.isfinite(x) or x<0 for x in radii_kpc):raise ValueError("radii must be finite and nonnegative")
    # Guard against numerically pathological requests, not a physical cutoff.
    if lam and (not 1e-8<=plummer_kpc*KPC/lam<=1e8 or any(r and not 1e-8<=r*KPC/lam<=1e8 for r in radii_kpc)):
        raise ValueError("numerical ratio outside supported range [1e-8,1e8]")
    if lam:
        b=plummer_kpc*KPC/lam;xi=rm/lam
        source=lambda s:plummer(s,b)
        @functools.lru_cache(maxsize=8192)
        def presmoothed(t):
            v=convolve_mass(t,source,b,True,n,extent)
            if not math.isfinite(v) or v<0:raise ArithmeticError("invalid presmoothed mass")
            return v
        mu=lambda t:phantom(t,source(t),xi)
        smu=lambda t:phantom(t,presmoothed(t),xi)
    rows=[]
    for rk in radii_kpc:
        if rk==0:
            rows.append(dict(r_kpc=rk,v_baryon_kms=0.,v_unfiltered_kms=0.,v_post_kms=0.,v_split_kms=0.));continue
        r=rk*KPC
        bm=plummer(r,plummer_kpc*KPC)
        um=phantom(r,bm,rm)
        if lam:
            s=r/lam
            pm=convolve_mass(s,mu,b,False,n,extent)
            sm=convolve_mass(s,smu,b,True,n,extent)
        else:pm=sm=um
        v=lambda m:math.sqrt(gm*(bm+m)/r)/1000
        rows.append(dict(r_kpc=rk,v_baryon_kms=v(0.),v_unfiltered_kms=v(um),v_post_kms=v(pm),v_split_kms=v(sm)))
    return dict(mass_msun=mass_msun,plummer_kpc=plummer_kpc,z=z,omega_m=omega_m,H0_km_s_Mpc=h0,
                a0_m_s2=a0,lambda_kpc=lam/KPC,V_inf_kms=vmax,alpha=ALPHA,smoothing_scale=smoothing_scale,
                quadrature_nodes=n,kernel_extent_lambda=extent,scope="isolated spherical weak-field numerical diagnostic, not interval proof",radial_rows=rows)

def verify():
    def require(statement,label):
        if not statement:raise AssertionError(label)
    # Angular formulas independently reproduced by positive-kernel integration.
    for r,t in ((.01,.015),(.1,.3),(.9,.9),(2.,2.001),(2.,4.),(25.,23.)):
        for y in (True,False):
            a=kernel(r,t,y);b=positive_kernel(r,t,y,40)
            require(abs(a-b)<=1e-9*max(a,b,1e-100),"angular positive identity")
    # Point-mass linear smoothing known exact cumulative F2 and F3.
    # (Vector convolution of Newtonian field, equal to scalar enclosed mass.)
    for r in (.2,1.,3.,10.):
        for y,j in ((True,2),(False,3)):
            v=convolve_mass(r,lambda s:1.,1.,y,20,48.)
            truth=1-math.exp(-r)*sum(r**k/math.factorial(k) for k in range(j))
            require(abs(v-truth)<3e-10,"point cumulative F"+str(j))
    rs=[0.,.5,2.5,10.]
    a=profile(1e11,2.5,radii_kpc=rs,n=12)
    b=profile(1e11,2.5,radii_kpc=rs,n=18,extent=44)
    maxerr=max(abs(x[k]-y[k]) for x,y in zip(a["radial_rows"],b["radial_rows"]) for k in x if k!="r_kpc")
    require(maxerr<2e-5,"Plummer refinement/tail check")
    zero=profile(1e11,2.5,radii_kpc=rs,smoothing_scale=0.)
    for row in zero["radial_rows"]:
        require(row["v_post_kms"]==row["v_split_kms"]==row["v_unfiltered_kms"],"zero smoothing")
        r=row["r_kpc"]*KPC
        v=0 if r==0 else math.sqrt(G*1e11*MSUN*r*r/(r*r+(2.5*KPC)**2)**1.5)/1000
        require(abs(v-row["v_baryon_kms"])<1e-10,"Newtonian Plummer")
    z=profile(1e11,2.5,z=1.,radii_kpc=[0.])
    require(abs((z["lambda_kpc"]/a["lambda_kpc"])**2*z["a0_m_s2"]/a["a0_m_s2"]-1)<1e-12,"redshift scaling")
    for args in (dict(mass_msun=-1.,plummer_kpc=1.),dict(mass_msun=1.,plummer_kpc=0.),dict(mass_msun=1.,plummer_kpc=1.,omega_m=2.)):
        try:profile(**args)
        except ValueError:pass
        else:raise AssertionError("invalid-input guard")
    print("PASS: angular kernel, point F2/F3, Plummer, refinement, no-filter, redshift and invalid-input controls; max refinement difference %.3g km/s"%maxerr)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify',action='store_true');p.add_argument('--mass-msun',type=float);p.add_argument('--plummer-kpc',type=float)
    p.add_argument('--z',type=float,default=0.);p.add_argument('--omega-m',type=float,default=.307);p.add_argument('--h0',type=float,default=67.4)
    p.add_argument('--radii-kpc',help='comma-separated radius list; default 40 log radii from 0.01 to 100 Plummer radii')
    p.add_argument('--format',choices=['csv','json'],default='csv');p.add_argument('--output');p.add_argument('--refine',action='store_true',help='repeat at 18 vs 12 nodes and 44 vs 36 lambda; report max numerical difference')
    p.add_argument('--smoothing-scale',type=float,default=1.,help='1 is locked model; 0 is no-filter control')
    args=p.parse_args()
    if args.verify:verify();return
    if args.mass_msun is None or args.plummer_kpc is None:p.error('--mass-msun and --plummer-kpc required')
    try:
        rs=None if args.radii_kpc is None else [float(x) for x in args.radii_kpc.split(',')]
        kw=dict(mass_msun=args.mass_msun,plummer_kpc=args.plummer_kpc,z=args.z,omega_m=args.omega_m,h0=args.h0,radii_kpc=rs,smoothing_scale=args.smoothing_scale)
        data=profile(**kw)
        if args.refine:
            other=profile(**kw,n=18,extent=44.)
            err=max(abs(x[k]-y[k]) for x,y in zip(data['radial_rows'],other['radial_rows']) for k in x if k!='r_kpc')
            data=other;data['max_refinement_difference_kms']=err
        fh=open(args.output,'w',newline='') if args.output else sys.stdout
        try:
            if args.format=='json':json.dump(data,fh,indent=2,allow_nan=False);fh.write('\n')
            else:
                rows=data.pop('radial_rows')
                print(json.dumps(data,allow_nan=False),file=sys.stderr)
                writer=csv.DictWriter(fh,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
        finally:
            if fh is not sys.stdout:fh.close()
    except (ValueError,OverflowError,ArithmeticError) as e:p.error(str(e))

if __name__=='__main__': main()
