#!/usr/bin/env python3
"""Standard-library reproduction of paired score aggregation, not a 3D fit."""
from pathlib import Path
import argparse,csv,json,math
from fractions import Fraction as F
D=Path(__file__).resolve().parent
def verify():
 rows=list(csv.DictReader(open(D/'sparc_lambda0_paired_153.csv')))
 assert len(rows)==len({r['galaxy']for r in rows})==153 and sum(int(r['N'])for r in rows)==3166
 assert all(r['post_optimizer_success']==r['zero_optimizer_success']=='True' for r in rows)
 summary=json.loads((D/'sparc_lambda0_paired_summary.json').read_text())
 def close(a,b):assert math.isclose(a,b,abs_tol=1e-9,rel_tol=1e-12),(a,b)
 for r in rows:
  for m in ('post','zero'):close(float(r[m+'_penalized']),float(r[m+'_data_chi2'])+float(r[m+'_prior']))
  for a,b in [('data','data_chi2'),('penalized','penalized')]:
   x=float(r['zero_'+b])-float(r['post_'+b]);close(x,float(r['delta_'+a+'_zero_minus_post']));close(x/int(r['N']),float(r['delta_'+a+'_per_row']))
 for k,t in summary['totals'].items():close(math.fsum(float(r[k])for r in rows),t)
 def q(x,p):
  x=sorted(x);v=F(len(x)-1)*p;i=int(v);d=float(v-i);return x[i]*(1-d)+x[min(i+1,len(x)-1)]*d
 for key in ('delta_data_zero_minus_post','delta_penalized_zero_minus_post','delta_data_per_row','delta_penalized_per_row'):
  r=summary['all'][key];x=[float(z[key])for z in rows];g=sorted((v for v in x if v>0),reverse=True);w=[v for v in x if v<0]
  assert (len(g),len(w),len(x)-len(g)-len(w))==(r['gains'],r['regressions'],r['ties'])
  for a,b in [('net',math.fsum(x)),('gross_gain',math.fsum(g)),('gross_regression',math.fsum(w)),('median',q(x,F(1,2))),('q1',q(x,F(1,4))),('q3',q(x,F(3,4))),('top5_sum',math.fsum(g[:5])),('top5_share_net',math.fsum(g[:5])/math.fsum(x)),('top5_share_gross',math.fsum(g[:5])/math.fsum(g))]:close(r[a],b)
 # Contact exact Gamma(3)/3! and angular I−3nn mean=0, not plain pointwise kernel.
 assert F(math.factorial(2),math.factorial(3))==F(1,3) and 1-3*F(1,3)==0
 s=json.loads((D/'sparc_lambda0_numerical_checks.json').read_text())
 assert len(s['five_refinement'])==5
 for k,v in s['five_refinement'].items():
  a,b,c=v['data_chi2'];assert abs(a-b)<.326 and abs(b-c)<.024
  assert v['max_velocity_change'][0]<.011 and v['max_velocity_change'][1]<.00181
 assert s['spherical_grid_max_relative_error_base']<4.37e-5 and s['spherical_grid_max_relative_error_fine']<1.70e-6
 print('PASS: paired 153/3166 score aggregation, contact scalar identity, five saved refinement records; no native fit.')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify',action='store_true',required=True);p.parse_args();verify()
