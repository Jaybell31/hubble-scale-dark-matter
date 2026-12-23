#!/usr/bin/env python3
"""Reproduce the four summarized public redshift bins in ordinary binary64.
Composite Simpson quadrature and matched weighted residual scores; this is not
an interval proof, new survey fit, covariance determination or independent data.
Standard library only.
"""
import argparse,json,math
from pathlib import Path
def simpson(f,b,N=20000):
    assert N>0 and N%2==0
    h=b/N
    return h/3*(f(0)+f(b)+4*sum(f(h*i) for i in range(1,N,2))+2*sum(f(h*i) for i in range(2,N,2)))
def verify():
    d=json.loads(Path(__file__).with_name("redshift_diagnostic.json").read_text())
    Om=d["omega_m"];L=1-Om;anchor=math.log10(d["common_anchor"])
    def E(z):return math.sqrt(Om*(1+z)**3+L)
    F=lambda y:1/math.sqrt(Om*y**3+L)
    I0=simpson(F,1)
    models={"Hubble rate":lambda z:E(z),"Future event horizon":lambda z:(1+z)*I0/simpson(F,1+z),"Constant":lambda z:1.}
    for name,shape in models.items():
        residual=[math.log10(a/shape(z)) for z,a,s in d["bins_mean_z_a0_sigma"]]
        var=[(s/(a*math.log(10)))**2 for z,a,s in d["bins_mean_z_a0_sigma"]]
        w=[1/v for v in var];wi=[1/(v+.1**2) for v in var]
        avg=lambda ww:sum(r*q for r,q in zip(residual,ww))/sum(ww)
        free=avg(w);indep=avg(wi);shared=(sum(q*r for q,r in zip(w,residual))+anchor/.1**2)/(sum(w)+1/.1**2)
        chi=lambda q,ww:sum(p*(r-q)**2 for r,p in zip(residual,ww))
        result={"fixed":(chi(anchor,w),10**anchor),"free":(chi(free,w),10**free),"shared":(chi(shared,w)+(shared-anchor)**2/.1**2,10**shared),"independent":(chi(indep,wi),10**indep)}
        for k,(a,b) in result.items():
            aa,bb=d["scores"][name][k]
            if abs(a-aa)>1e-6 or abs(b-bb)>1e-7:raise ValueError((name,k,a,b,aa,bb))
        print(name, {k:round(v[0],6) for k,v in result.items()})
    print("PASS: all 12 descriptive scores, ordinary numerical precision. No new fit.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--verify",action="store_true",required=True);p.parse_args();verify()
