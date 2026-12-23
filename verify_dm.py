#!/usr/bin/env python3
"""A Hubble-Scale Test of Dark Matter: standalone relation checker (Python 3 standard library).

This tests arithmetic and explicit measurement-level hypotheses. It is not a
rotation-curve fit, a halo-existence proof, or a claim that any data pass.
Run --verify for an embedded SYNTHETIC fixture and falsification controls.
Run --help for an independently measured input example.
"""
import argparse
from decimal import Decimal, DecimalException, localcontext
import json
import csv
import sys
from fractions import Fraction as F
from math import isqrt, comb

D = Decimal
# Constants used in the archived galaxy relation calculation (G*M_sun convention).
G_SI = D("6.67430e-11")                 # m^3 kg^-1 s^-2
M_SUN_KG = D("1.98847e30")             # kg
KPC_M = D("3.085677581491367e19")       # m
KM_M = D(1000)
C_SI = D(299792458)                    # m s^-1, exact SI definition


def decimal_arg(text):
    try:
        return D(text)
    except DecimalException as exc:
        raise argparse.ArgumentTypeError(f"invalid decimal value: {text!r}") from exc


def positive(value, name):
    if not value.is_finite() or value <= 0:
        raise ValueError(f"{name} must be finite and strictly positive")
    return value


def tolerance(value):
    if not value.is_finite() or not D(0) <= value < D(1):
        raise ValueError("tolerance must be a finite fraction in [0, 1)")
    return value


def pi_bounds(bits=512):
    def atan_bounds(n):
        partial = F(0)
        for j in range(bits):
            term = F((-1)**j, (2*j+1)*n**(2*j+1))
            if abs(term) < F(1, 2**bits):
                return min(partial, partial+term), max(partial, partial+term)
            partial += term
        raise ArithmeticError("atan bound not reached")
    a,b=atan_bounds(5),atan_bounds(239)
    return 16*a[0]-4*b[1],16*a[1]-4*b[0]


def sqrt_bounds(q, bits=512):
    q=F(q)
    if q < 0:
        raise ValueError("negative sqrt")
    if not q:
        return F(0),F(0)
    # Relative dyadic grid: avoid zero lower endpoint for tiny positive q.
    e=q.numerator.bit_length()-q.denominator.bit_length()
    shift=bits-e//2
    if shift>=0:
        k=isqrt((q.numerator<<(2*shift))//q.denominator)
        step=F(1,1<<shift)
    else:
        k=isqrt(q.numerator//(q.denominator<<(-2*shift)))
        step=F(1<<(-shift))
    lo=k*step
    return lo,lo if lo*lo==q else lo+step


def alpha_bounds(bits=512):
    p0,p1=pi_bounds(bits)
    s0,s1=sqrt_bounds(2,bits)
    return 1/(2*p1*s1),1/(2*p0*s0)


def as_display(x):
    """Nearest decimal for presentation only; never a decision endpoint."""
    x=F(x)
    return D(x.numerator)/D(x.denominator)


def interval_display(lo,hi):
    # Exact rational endpoints are lossless in JSON.
    return [str(lo),str(hi)]


def derived(mass_msun, velocity_km_s):
    mass = F(positive(mass_msun, "baryonic mass")) * F(M_SUN_KG)
    velocity = F(positive(velocity_km_s, "asymptotic circular speed")) * F(KM_M)
    gm = F(G_SI) * mass
    scale=gm / velocity**2 / F(KPC_M)
    lo,hi=alpha_bounds()
    return gm, velocity, (lo*scale,hi*scale), velocity**4 / gm


def check(measured, prediction, tol):
    m=F(measured)
    lower,upper=map(F,prediction) if isinstance(prediction,tuple) else (F(prediction),F(prediction))
    t=F(tolerance(tol))
    if not (m>0 and 0<lower<=upper):
        raise ValueError("measured and predicted quantities must be positive")
    if (1-t)*upper<=m<=(1+t)*lower:
        status="WITHIN_TOLERANCE"
    elif m<(1-t)*lower or m>(1+t)*upper:
        status="OUTSIDE_TOLERANCE"
    else:
        status="INDETERMINATE"
    midpoint=(lower+upper)/2
    residual=(m-midpoint)/midpoint
    return {
        "measured": as_display(m), "predicted": as_display(midpoint),
        "measured_exact_fraction":str(m),
        "prediction_exact_fraction_bounds":interval_display(lower,upper),
        "fractional_residual": as_display(residual),
        "absolute_fractional_residual": as_display(abs(residual)),
        "fractional_residual_exact_bounds":interval_display(m/upper-1,m/lower-1),
        "tolerance_fraction": tol, "tolerance_exact_fraction":str(t),
        "within_tolerance": True if status=="WITHIN_TOLERANCE" else False if status=="OUTSIDE_TOLERANCE" else None,
        "status":status,
        "display_values_rounded":True,
    }


def evaluate(mass_msun, velocity_km_s, length_kpc, tol, a0=None, r_min=None):
    gm, v, length_pred, a0_inferred = derived(mass_msun, velocity_km_s)
    length = positive(length_kpc, "independently inferred filter length")
    tol = tolerance(tol)
    # dimensionless comparison of measured lambda * V_inf^2 / GM_b with alpha
    invariant = F(length) * F(KPC_M) * v**2 / gm
    relation = check(length, length_pred, tol)
    out = {
        "scope": "Conditional arithmetic test of the isolated asymptotic length relation in the companion manuscript",
        "inputs": {"baryonic_mass_msun": mass_msun,
                   "asymptotic_speed_km_s": velocity_km_s,
                   "independently_inferred_length_kpc": length},
        "fixed_alpha": as_display(sum(alpha_bounds())/2),
        "fixed_alpha_exact_fraction_bounds": interval_display(*alpha_bounds()),
        "measured_dimensionless_lambda_v2_over_gm": as_display(invariant),
        "relation_lambda_kpc": relation,
        "a0_inferred_from_mass_and_speed_m_s2": as_display(a0_inferred),
        "resolution": {"minimum_usable_radius_kpc": None,
                       "preferred_maximum_radius_kpc": as_display(sum(length_pred)/4),
                       "status": "NOT_ASSESSED"},
        "notes": [
            "Pass/fail applies only to the supplied tolerance, not statistical significance.",
            "Use independent baryon mass, attained asymptotic speed and resolved length; do not derive the measured length from the tested relation.",
            "No survey refit, inclination/distance/PSF covariance, halo stability, or lensing verdict is computed.",
        ],
    }
    checks = [relation]
    if a0 is not None:
        a0 = positive(a0, "independent acceleration scale")
        # Optional, separate check only if a0 is independently prescribed.
        out["independent_a0_m_s2"] = a0
        out["btfr_v4_m4_s4"] = check(v**4, gm*F(a0), tol)
        al,ah=alpha_bounds()
        sl,sh=sqrt_bounds(gm/F(a0))
        out["filter_length_from_independent_a0_kpc"] = check(
            length, (al*sl/F(KPC_M),ah*sh/F(KPC_M)), tol)
        out["ratio_dependence"]="With x=lambda/(alpha GM/v^2), y=lambda/(alpha sqrt(GM/a0)), z=v^4/(GM a0), x=y sqrt(z); comparisons are algebraically dependent, not independent tests."
        checks += [out["btfr_v4_m4_s4"], out["filter_length_from_independent_a0_kpc"]]
    if r_min is not None:
        r_min = positive(r_min, "minimum usable radius")
        out["resolution"]["minimum_usable_radius_kpc"] = r_min
        out["resolution"]["status"] = ("PREFERRED_SAMPLING_MET"
            if F(r_min) <= length_pred[0]/2 else "PREFERRED_SAMPLING_NOT_MET" if F(r_min)>length_pred[1]/2 else "INDETERMINATE")
        out["notes"].append("Sampling criterion is not a beam deconvolution or a measured core.")
    out["status"] = ("OUTSIDE_TOLERANCE" if any(c["within_tolerance"] is False for c in checks) else "INDETERMINATE" if any(c["within_tolerance"] is None for c in checks) else "WITHIN_TOLERANCE")
    return out


def kernel_fractions(x):
    """Dimensionless 3D exponential kernel F3 enclosed fraction and F4 tide."""
    if not x.is_finite() or x < 0:
        raise ValueError("x=r/lambda must be finite and nonnegative")
    e = (-x).exp()
    if x == 0:
        return D(0),D(0)
    if x <= 1:
        # Positive exponential tail, not subtraction of two nearly equal values.
        # These are display diagnostics, not outward decision bounds.
        def tail(j):
            term = x**j / D(6 if j==3 else 24)
            total=term
            while True:
                j+=1
                term=term*x/D(j)
                new=total+term
                if new==total:
                    return e*total
                total=new
        return tail(3),tail(4)
    f3 = D(1) - e * (D(1)+x+x*x/D(2))
    f4 = D(1) - e * (D(1)+x+x*x/D(2)+x**3/D(6))
    return f3,f4


def response_controls():
    # Exact static coefficient obstruction, positive cascade and clock ambiguity.
    assert F(3)-F(2)**2 < 0
    for x in (F(1,1000), F(1), F(1000)):
        assert 1/(1+2*x)-1/(1+x)**2 == x*x/((1+2*x)*(1+x)**2)>0
    n_checks=0
    for m in range(3,23):
        moment=F(1)
        for n in range(26):
            assert comb(m+n-1,n)*moment==n+1
            moment*=F(2+n,m+n)
            n_checks+=1
    for m in range(2,24):
        for x in (F(0),F(1,8),F(1),F(3)):
            assert F(m-2,m)+F(2,m)/(1+x)==1-2*x/(m*(1+x))
    # Exact completed square and contact coefficient controls.
    for q in (F(0),F(1,1000),F(1),F(9,4),F(9)):
        assert q+q*q/2+q**3/6 == 5*q*q/4+q*((q-F(9,4))**2/6+F(5,32))
    assert F(1,6)*2==F(1,3)  # integral of s^2 exp(-s) / 6
    # Three deterministic stages can match two moments but not the cubic.
    t=(F(4,3),F(1,3),F(1,3))
    assert sum(t)==2 and (sum(t)**2+sum(v*v for v in t))/2==3
    assert 1/((1+t[0])*(1+t[1])*(1+t[2]))==F(27,112)!=F(1,4)
    return {'status':'PASS', 'beta_coefficients':n_checks, 'clock_controls':88}


def compact_curvature_certificate(bits):
    """Exact rational constants in the analytic compact-ball curvature proof.
    The mathematical premises are in the manuscript; this does not integrate a halo.
    """
    def atan_bounds(n):
        partial = F(0)
        for j in range(bits):
            term = F((-1)**j,(2*j+1)*n**(2*j+1))
            if abs(term) < F(1,2**bits):
                return min(partial,partial+term),max(partial,partial+term)
            partial += term
        raise ArithmeticError("arctangent bound not obtained")
    a,b=atan_bounds(5),atan_bounds(239)
    pi_lo,pi_hi=16*a[0]-4*b[1],16*a[1]-4*b[0]
    sq2_lo=F(isqrt(2<<(2*bits)),1<<bits)
    inv_alpha_lo=2*pi_lo*sq2_lo
    inv_alpha_hi=2*pi_hi*(sq2_lo+F(1,2**bits))
    sqrt_lo=F(isqrt((inv_alpha_lo.numerator<<(2*bits))//inv_alpha_lo.denominator),1<<bits)
    # The moment ratio lower uses positive integrals and Cauchy-Schwarz.
    point_ratio_lower=1-2/sqrt_lo-2/inv_alpha_lo
    assert inv_alpha_lo > F("8.88") and inv_alpha_hi < 9 and point_ratio_lower > F(1,10)
    # e < 11/4 by standard exponential series tail, sqrt(e) < 5/3.
    e_upper=F(11,4)
    assert sum(F(1,j) for j in (1,1,2,6,24))+F(1,100)<e_upper
    assert e_upper<F(5,3)**2
    # Integral t^3/(exp(t)-1) dt = 6*zeta(4), bound sum tail by integral.
    assert 6*(1+F(1,16)+F(1,24))<7
    eps=F(1,3)
    floor=F(1,5)/(e_upper**6*F(5,3))-4*(1+eps)*eps**3*7/F("8.88")**4
    assert floor>F(1,25000)
    return {"bits":bits,"point_ratio_strict_lower":"1/10",
            "compact_curvature_floor_exact":str(floor),
            "published_strict_floor":"1/25000",
            "scope":"uniform baryonic ball 0 < R_b <= lambda/3, fixed alpha; rational arithmetic in analytic conditional proof"}

def sharp_flux_controls():
    """Exact algebraic/rational fixtures for the analytic sharp flux proof."""
    from itertools import product
    from math import factorial
    v=tuple(map(F,('0','1/3','1','5/2')))
    for a,b,c in product(v,v,map(F,('-1','-1/3','0','1/3','1'))):
        lhs=4*(a**4+b**4-2*a*a*b*b*c)-(a*a+b*b-2*a*b*c)**2
        rhs=(a-b)**2*(3*(a+b)**2+4*a*b*c)+4*a*a*b*b*(1-c*c)
        assert lhs==rhs>=0
    for q,t in product((F(1,100),F(1,2),F(2)),(F(1,100),F(1,2),F(2),F(5))):
        if t>=q: assert t*t-2*q*t+q*q*(1+t)==(t-q)**2+q*q*t>=0
    for m in range(1,41):
        l=F(1,factorial(2*m))-F(1,factorial(2*m+1))
        u=F(1,factorial(2*m+1))+F(1,3*factorial(2*m-1))-F(1,factorial(2*m))
        assert l==F(2*m,factorial(2*m+1))>=0
        assert u==F(2*m*(2*m-2),3*factorial(2*m+1))>=0
    q=F(1,100);N=16
    elo=sum(q**k/factorial(k) for k in range(1,N+1))
    ehi=elo+q**(N+1)/factorial(N+1)/(1-q/(N+2))
    plo,phi=q/ehi,q/elo
    assert 1-q/2<plo<=phi<1-q/2+q*q/12
    assert 1-phi>q*q/12 # missing linear -g/2 fails
    a=b=F(1);c=F(-1)
    assert (a*a+b*b-2*a*b*c)**2==4*(a**4+b**4-2*a*a*b*b*c)
    assert (a*a+b*b-2*a*b*c)**2>a**4+b**4-2*a*a*b*b*c # constant 1 fails
    return {"sharp_Holder_constant_squared":"2","linear_subtraction":"-g/2","radial_remainder_coefficient":"1/12","controls":"antipodal and omitted linear term refused"}

def compact_extension_controls():
    """Scope and monotonicity controls for the separate full compact proof."""
    emax=F(3,4)
    # phi+s*phi' = exp(-s)*(1+s-5*s*s/2+s**3/2).
    # On [0,4/5], s>=s*s gives lower bound 1-3s*s/2>0.
    assert 1-F(3,2)*F(4,5)**2>0
    assert (emax/F(1,3))**3>F('11.39')
    for s in (F(0),F(1,3),F(3,4),F(4,5)):
        p=1+s-F(5,2)*s*s+s**3/2
        assert p>=1-F(3,2)*s*s>0
    assert F('0.00159')>F(1,650) and F('0.0000176')>F(1,60000)
    # Do not replace the actual numerical integral with these algebraic checks.
    return {"scope":"monotone penalty and range controls; run verify_compact.py --verify for dual-tier interval estimates",
            "certified_radius_test_target":"3/4", "counterexample_radius_test_target":"4/5"}

def horizon_consistency_controls():
    """Exact algebraic controls of conditional background relations."""
    for A in (F(1,1000),F(1,100),F(1),F(2)):
        Or,Om,Ol=F(1,10),F(3,10),F(6,10)
        assert A**4*(Or/A**4+Om/A**3+Ol)==Or+Om*A+Ol*A**4
        assert A**4*(1/A**4)==1 # constant physical-length / scale-factor ratio when lambda ∝ A
    # Constant-fraction vacuum counterexample uses a positive radiation component.
    for f in (F(1,100),F(1,10),F(1,2),F(9,10)):
        # radiation particular solution coefficient: -4/(1+3f)+3(1-f)/(1+3f)=-1
        assert (-4+3*(1-f))/(1+3*f)==-1
        assert (1-f)/(1+3*f)-1==-4*f/(1+3*f)<0
    assert F('1.3896604')*3==F('1.0422453')*4
    return {"fixed_mass_radiation_comoving_filter":"constant (conditional)",
            "constant_fraction_vacuum_radiation_limit":"negative dust coefficient for positive f",
            "archived_anchor_ratio":"3:4"}

def verify():
    # Fixed synthetic fixture, not an observed galaxy or a fitted data point.
    # Rounded reference numbers are embedded independently of this evaluator.
    mass, v = D("1e11"), D(200)
    length = D("1.210094714733144246589714934326")
    a0 = D("1.205577727027022620355331902408e-10")
    tol = D("0.000000000001")
    o = evaluate(mass,v,length,tol,a0,D(".5"))
    assert o["status"] == "WITHIN_TOLERANCE"
    assert abs(o["relation_lambda_kpc"]["predicted"]-length) < D("1e-28")
    assert abs(o["a0_inferred_from_mass_and_speed_m_s2"]-a0) < D("1e-38")
    assert o["resolution"]["status"] == "PREFERRED_SAMPLING_MET"
    # Visible falsifiers, not tuned fits.
    assert evaluate(mass,v,length*D("1.2"),D(".05"))["status"] == "OUTSIDE_TOLERANCE"
    assert not evaluate(mass,v*D("1.1"),length,D(".05"),a0)["btfr_v4_m4_s4"]["within_tolerance"]
    assert evaluate(mass,v,length,tol,None,D("2"))["resolution"]["status"] == "PREFERRED_SAMPLING_NOT_MET"
    f3,f4 = kernel_fractions(D(1))
    assert abs(f3-D("0.080301397071394196011190574596")) < D("1e-29")
    assert abs(f4-D("0.018988156876153809078603279569")) < D("1e-29")
    assert kernel_fractions(D(0)) == (D(0),D(0))
    assert D(0) < f4 < f3 < D(1)
    tiny3,tiny4=kernel_fractions(D("1e-40"))
    assert D(0)<tiny4<tiny3 and abs(tiny3/D("1e-120")-D(1)/6)<D("1e-39")
    assert abs(tiny4/D("1e-160")-D(1)/24)<D("1e-39")
    response=response_controls()
    # Invalid inputs fail closed.
    for mass_bad in (D(0),D(-1),D("NaN"),D("Infinity")):
        try:
            evaluate(mass_bad,v,length,tol)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid mass accepted")
    for tol_bad in (D(-1),D(1),D("NaN")):
        try:
            evaluate(mass,v,length,tol_bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid tolerance accepted")
    # Exact rational boundaries: the former context-60 residual falsely accepted the first.
    assert check(D("1.5000000000000000000000000000000000000000000000000000000000001"),D(1),D(".5"))["within_tolerance"] is False
    assert check(D("1.5"),D(1),D(".5"))["within_tolerance"] is True
    assert check(D(".5"),D(1),D(".5"))["within_tolerance"] is True
    assert check(D(".4999999999999999999999999999999999999999999999999999999999999"),D(1),D(".5"))["within_tolerance"] is False
    assert check(D(1),(F(99,100),F(101,100)),D(0))["status"]=="INDETERMINATE"
    assert check(D(1),(F(99,100),F(101,100)),D(".02"))["status"]=="WITHIN_TOLERANCE"
    assert check(D(1),(F(101,100),F(102,100)),D(0))["status"]=="OUTSIDE_TOLERANCE"
    for q in (F(1,10**1000), F(7,10**1000),F(10**1000,7),F(25,49)):
        lo,hi=sqrt_bounds(q)
        assert 0<lo<=hi and lo*lo<=q<=hi*hi
    certificates=[compact_curvature_certificate(b) for b in (512,896)]
    shell=(9*D(-2).exp()-1)/4
    assert D("0.05450438728237855")<shell<D("0.05450438728237857")
    return {"status": "PASS_SYNTHETIC_AND_ANALYTIC_FIXTURE_CHECKS",
            "sharp_flux_controls":sharp_flux_controls(),"compact_extension_controls":compact_extension_controls(),"horizon_consistency_controls":horizon_consistency_controls(),"response_controls":response,"compact_ball_certificates":certificates,"shell_at_u_v_1":shell,
            "fixture_kind": "SYNTHETIC, not observational data",
            "fixture": o, "kernel_at_x_1": {"F3":f3,"F4":f4},
            "controls": ["shifted length rejected", "shifted velocity rejected",
                         "unresolved sampling flagged", "invalid values refused"],
            "scope": "No survey refit, empirical validation or physical proof."}


def evaluate_csv(path):
    """CSV fields: mass_msun, velocity_km_s, length_kpc, tol_frac;
    optional a0_ms2, r_min_kpc, id. All values are parsed as exact decimals.
    """
    required=('mass_msun','velocity_km_s','length_kpc','tol_frac')
    optional=('a0_ms2','r_min_kpc','id')
    rows=[]
    with open(path,encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        if not reader.fieldnames or len(reader.fieldnames)!=len(set(reader.fieldnames)) or not set(required)<=set(reader.fieldnames) or set(reader.fieldnames)-set(required+optional):
            raise ValueError('CSV required columns: '+', '.join(required)+'; optional '+', '.join(optional))
        for i,row in enumerate(reader,start=2):
            try:
                if None in row: raise ValueError('extra CSV values')
                vals=[D(row[k]) for k in required]
                opt=[D(row[k]) if row.get(k,'') else None for k in optional[:2]]
                out=evaluate(*vals,*opt);out['id']=row.get('id') or str(i-1)
                rows.append(out)
            except (ValueError,DecimalException,TypeError) as exc:
                raise ValueError(f'CSV line {i}: {exc}') from exc
    if not rows: raise ValueError('empty CSV')
    status='OUTSIDE_TOLERANCE' if any(r['status']=='OUTSIDE_TOLERANCE' for r in rows) else 'INDETERMINATE' if any(r['status']=='INDETERMINATE' for r in rows) else 'WITHIN_TOLERANCE'
    return {'status':status,'rows':rows,'scope':'Per-row arithmetic tests; no statistical inference.'}


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Example with SYNTHETIC numbers: python verify_dm.py --mass-msun 1e11 "
               "--velocity-km-s 200 --length-kpc 1.210094714733 --tol-frac .05")
    parser.add_argument("--input", help="CSV batch file; independent measurement columns in API doc")
    parser.add_argument("--verify", action="store_true", help="run synthetic arithmetic fixtures")
    parser.add_argument("--mass-msun", type=decimal_arg, help="independent total baryonic mass in solar masses")
    parser.add_argument("--velocity-km-s", type=decimal_arg, help="independent attained asymptotic circular speed in km/s")
    parser.add_argument("--length-kpc", type=decimal_arg, help="independently inferred filter length in kpc")
    parser.add_argument("--tol-frac", type=decimal_arg, help="explicit fractional tolerance: 0.05 means 5%%")
    parser.add_argument("--a0-ms2", type=decimal_arg, help="optional independent a0 in m/s^2; also tests V^4=GM a0 and lambda=alpha sqrt(GM/a0)")
    parser.add_argument("--r-min-kpc", type=decimal_arg, help="optional minimum usable inner radius in kpc")
    args=parser.parse_args(argv)
    vals=(args.mass_msun,args.velocity_km_s,args.length_kpc,args.tol_frac)
    try:
        with localcontext() as ctx:
            ctx.prec=60
            if args.verify:
                if not __debug__:raise ValueError("run --verify without Python -O")
                if args.input or any(v is not None for v in vals+(args.a0_ms2,args.r_min_kpc)):
                    raise ValueError("--verify cannot be combined with supplied measurement inputs")
                result=verify()
                code=0
            elif args.input:
                if any(v is not None for v in vals+(args.a0_ms2,args.r_min_kpc)):
                    raise ValueError("--input cannot be combined with single measurement flags")
                result=evaluate_csv(args.input)
                code=0 if result["status"]=="WITHIN_TOLERANCE" else 1 if result["status"]=="OUTSIDE_TOLERANCE" else 3
            else:
                if any(v is None for v in vals):
                    raise ValueError("measurement mode requires --mass-msun, --velocity-km-s, --length-kpc and --tol-frac")
                result=evaluate(*vals,args.a0_ms2,args.r_min_kpc)
                code=0 if result["status"]=="WITHIN_TOLERANCE" else 1 if result["status"]=="OUTSIDE_TOLERANCE" else 3
    except (ValueError,DecimalException,OverflowError,OSError,csv.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(result,default=str,indent=2,sort_keys=True))
    return code


if __name__ == "__main__":
    sys.exit(main())
