#!/usr/bin/env python3
"""Reproduce the selected archived diagnostic examples; no fitting or network.
Requires numpy, matplotlib; image files and CSV/JSON included with attribution.
--verify validates all 20 saved score sums, UGC11455 scan minima, image hashes.
"""
import csv,hashlib,json,math,argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import matplotlib.patheffects as pe
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
P=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--output',type=Path,default=P/'galaxies_good_vs_bad.pdf');args=p.parse_args()
def require(v,s):
 if not v:raise ValueError(s)
metadata=json.loads((P/'good_bad_metrics.json').read_text());images={r['galaxy']:r for r in json.loads((P/'galaxy_image_provenance.json').read_text())}
rows=list(csv.DictReader((P/'good_bad_plot_values.csv').open()))
scans=list(csv.DictReader((P/'good_bad_ugc11455_lambda_scan.csv').open()))
fig=plt.figure(figsize=(7.15,9.1)); gs=fig.add_gridspec(5,2,width_ratios=[1.05,2.45],left=.07,right=.98,top=.89,bottom=.13,wspace=.18,hspace=.39)
for i,m in enumerate(metadata['cases']):
 n=m['name'];rr=[r for r in rows if r['galaxy']==n];data=lambda k:np.array([float(r[k]) for r in rr])
 r,obs,e=data('radius_kpc'),data('observed_kms'),data('sigma_kms');keep=data('included_mask').astype(bool)
 require(keep.sum()==m['N'] and np.min(r[keep])==m['Rmin_kpc'],n+' mask')
 require(np.all(e>0) and np.all(np.diff(r)>0),n+' observational guard')
 for mode in ('profile','fixed'):
  for label in ('filter','nfw'):
   k='saved_'+label+('_fixed' if mode=='fixed' else '')+'_kms'
   chi=math.fsum(((data(k)[keep]-obs[keep])/e[keep])**2)
   require(math.isclose(chi,m['fit_scores'][mode][label]['chi2_data'],rel_tol=1e-11,abs_tol=1e-9),n+' archived score')
 ax=fig.add_subplot(gs[i,0]); pr=images[n];rmin=m['Rmin_kpc'];lp=m['lambda_p_kpc'];photo=not pr.get('fallback',False)
 if photo:
  im=P/pr['filename'];require(hashlib.sha256(im.read_bytes()).hexdigest()==pr['sha256'],n+' image SHA')
  a=plt.imread(im);size=pr['size_pixels'];require(a.shape[:2]==(size,size),n+' pixels')
  # Angular conversion uses nominal catalogue distance; tangent-plane local scale.
  half=pr['pixscale_arcsec']*size/2*m['D_Mpc']*1000*math.pi/(180*3600)
  ax.imshow(a,extent=[-half,half,-half,half],interpolation='nearest')
 else:
  # Explicit fallback: tabulated stellar light, no invented gas density.
  half=max(r[-1],m['R_HI_kpc'])*1.05
  norm=LogNorm(vmin=.05,vmax=1e4);cmap=plt.get_cmap('magma')
  ax.set_facecolor('#d7d7d7')
  radii=np.linspace(r[0],r[-1],200);sb=.5*data('SBdisk_Lsun_pc2')+.7*data('SBbulge_Lsun_pc2')
  for rad,v in reversed(list(zip(radii,np.interp(radii,r,sb)))):
   ax.add_patch(Circle((0,0),rad,color=cmap(norm(max(v,.05))),linewidth=0))
  ax.add_patch(Circle((0,0),r[0],color='#d7d7d7',linewidth=0))
  ax.add_patch(Circle((0,0),m['R_HI_kpc'],fill=False,edgecolor='#29cce0',lw=.8,ls=':'))
 for radius,col,ls in [(lp,'#ffe055','-'),(rmin,'#ffffff','--')]:
  ax.add_patch(Circle((0,0),radius,fill=False,lw=1.1,ls=ls,edgecolor=col,zorder=4,path_effects=[pe.Stroke(linewidth=2,foreground='black'),pe.Normal()]))
 # Physical bar selected from 1,2,5 multiples with readable lengths.
 bars=[.1,.2,.5,1,2,5,10,20,50];bar=max(v for v in bars if v<=.55*half)
 bar_y=-.78 if photo else -.50
 ax.plot([-.86*half,-.86*half+bar],[bar_y*half]*2,color='white',lw=2,solid_capstyle='butt')
 ax.text(-.86*half+bar/2,(bar_y+.04)*half,f'{bar:g} kpc',fontsize=6.1,ha='center',va='bottom',color='white',bbox=dict(facecolor='black',alpha=.6,pad=.8,edgecolor='none'))
 ax.set(xlim=(-half,half),ylim=(-half,half),aspect='equal');ax.set_xticks([]);ax.set_yticks([])
 ax.set_title(f"{n}  |  {m['D_Mpc']:g} Mpc",fontsize=8.6,pad=3,fontweight='bold')
 ax.text(.5,-.045,fr'$\lambda_p$={lp:.3g} / $R_{{\min}}$={rmin:g} kpc',transform=ax.transAxes,ha='center',va='top',fontsize=6.8)
 # For tiny rings show an actual scale-accurate detail, not enlarged markers.
 if max(lp,rmin)<half*.15:
  if photo:
   from mpl_toolkits.axes_grid1.inset_locator import inset_axes
   az=inset_axes(ax,width='40%',height='40%',loc='upper right',borderpad=.3)
   az.imshow(a,extent=[-half,half,-half,half],interpolation='nearest')
   zoom=max(lp,rmin)*1.7
   for radius,col,ls in [(lp,'#ffe055','-'),(rmin,'white','--')]:az.add_patch(Circle((0,0),radius,fill=False,lw=.9,ls=ls,edgecolor=col,path_effects=[pe.Stroke(linewidth=1.7,foreground='black'),pe.Normal()]))
   az.set(xlim=(-zoom,zoom),ylim=(-zoom,zoom),xticks=[],yticks=[]);az.text(.5,.93,'core detail',transform=az.transAxes,ha='center',va='top',color='white',fontsize=5.2,bbox=dict(facecolor='black',alpha=.7,pad=.7,edgecolor='none'))
  else:
   # Actual fallback diagram is deliberately not a sky image.
   from mpl_toolkits.axes_grid1.inset_locator import inset_axes
   az=inset_axes(ax,width='40%',height='40%',loc='upper right',borderpad=.3);zoom=max(lp,rmin)*1.5;az.set_facecolor('#353535')
   for radius,col,ls in [(lp,'#ffe055','-'),(rmin,'white','--')]:az.add_patch(Circle((0,0),radius,fill=False,lw=.9,ls=ls,edgecolor=col,path_effects=[pe.Stroke(linewidth=1.7,foreground='black'),pe.Normal()]))
   az.set(xlim=(-zoom,zoom),ylim=(-zoom,zoom),xticks=[],yticks=[],aspect='equal');az.text(.5,.93,'scale detail',transform=az.transAxes,ha='center',va='top',color='white',fontsize=5.2,bbox=dict(facecolor='black',alpha=.7,pad=.7,edgecolor='none'))
 if not photo:ax.text(.5,.07,'SPARC stellar map\nnot a telescope image',ha='center',va='bottom',fontsize=6.2,color='white',transform=ax.transAxes,bbox=dict(facecolor='black',alpha=.8,pad=1,edgecolor='none'))
 if n=='UGC11455':
  sub=gs[i,1].subgridspec(1,2,width_ratios=[2.5,1],wspace=.55);a=fig.add_subplot(sub[0]);b=fig.add_subplot(sub[1])
  for j,acc in enumerate(('1.0422453e-10','1.3896604e-10')):
   ss=[x for x in scans if x['a0_m_s2']==acc];require(len(ss)==121,'scan grid')
   sx=np.array([float(x['lambda_kpc']) for x in ss]);sy=np.array([float(x['chi2_data']) for x in ss]);mi=[k for k in range(1,120)if sy[k-1]>sy[k]<sy[k+1]];win=int(np.argmin(sy))
   saved=m['fixed_nuisance_lambda_scan_minima'][j];require(len(mi)==2 and win==saved['winner_index'] and math.isclose(sx[win],saved['winner_lambda_kpc'],rel_tol=1e-10),'scan minima')
   b.plot(sx,sy-sy.min(),lw=1,color=('#2b6ca3','#c53e71')[j]);b.plot(sx[mi],sy[mi]-sy.min(),'.',color=('#2b6ca3','#c53e71')[j],ms=3)
  b.set_xscale('log');b.set_ylim(-1,40);b.axvline(rmin,color='#777',ls=':',lw=.75);b.set_title('Length scans',fontsize=7.4);b.set_xlabel(r'$\lambda$ (kpc)',fontsize=6.5);b.set_ylabel(r'$\Delta\chi^2$',fontsize=6.5);b.tick_params(labelsize=5.9);b.grid(alpha=.16)
 else:a=fig.add_subplot(gs[i,1])
 a.errorbar(r[keep],obs[keep],e[keep],fmt='o',ms=2.7,color='#222',ecolor='#666',elinewidth=.65,capsize=1.1,zorder=5)
 if not keep.all():a.errorbar(r[~keep],obs[~keep],e[~keep],fmt='o',ms=2.5,mfc='none',mec='#aaa',ecolor='#aaa',elinewidth=.5)
 a.plot(r,data('nominal_total_baryon_signed_kms'),color='#777',lw=1,ls='--');a.plot(r,data('gas_signed_kms'),color='#348969',lw=.8,ls=':');a.plot(r,data('nominal_disk_kms'),color='#a76428',lw=.8,ls=':');a.plot(r,data('nominal_bulge_kms'),color='#85679d',lw=.8,ls=':')
 a.plot(r,data('saved_filter_kms'),color='#08798e',lw=1.6);a.plot(r,data('saved_nfw_kms'),color='#b43b37',lw=1.3,ls='-.')
 a.set_xlim(0,r[-1]*1.03);a.set_ylim(min(0,min(data('gas_signed_kms'))*1.1),max(np.max(obs+e),np.max(data('saved_filter_kms')),np.max(data('saved_nfw_kms')))*1.13)
 a.set_title(m['category'],loc='left',fontsize=8.7,fontweight='bold');a.set_ylabel('km/s',fontsize=7);a.tick_params(labelsize=7);a.xaxis.set_major_locator(MaxNLocator(4 if n=='UGC11455' else 6));a.yaxis.set_major_locator(MaxNLocator(4));a.grid(alpha=.15)
 c=m['fit_scores']['profile'];a.text(.98,.04,fr'$\chi^2/N$: {c["filter"]["chi2_per_row"]:.2f} / {c["nfw"]["chi2_per_row"]:.2f}  ($N={m["N"]}$)',transform=a.transAxes,fontsize=6.4 if n=='UGC11455' else 7.3,ha='right',va='bottom',bbox=dict(facecolor='white',alpha=.9,pad=1,edgecolor='none'))
 if i==4:a.set_xlabel('Catalog radius (kpc)',fontsize=8)
fig.text(.07,.98,'Where the isolated filter succeeds — and where it fails',fontsize=12.3,fontweight='bold',va='top')
fig.text(.07,.95,'Five illustrative archived SPARC comparisons; data-selected, not prospective predictions.',fontsize=8,va='top')
fig.text(.07,.925,'Sky circles are angular scales at nominal distances, not measured cores or inclined disk contours.',fontsize=7.1,va='top')
handles=[Line2D([],[],color='#222',marker='o',lw=0,label='SPARC'),Line2D([],[],color='#08798e',lw=1.6,label='Post-filter'),Line2D([],[],color='#b43b37',lw=1.3,ls='-.',label='NFW'),Line2D([],[],color='#777',ls='--',label='Nominal baryons'),Line2D([],[],color='#348969',ls=':',label='Gas'),Line2D([],[],color='#a76428',ls=':',label='Disk'),Line2D([],[],color='#85679d',ls=':',label='Bulge'),Line2D([],[],color='#2b6ca3',label='Lower acceleration scan'),Line2D([],[],color='#c53e71',label='Higher acceleration scan')]
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.06,.05),fontsize=6.7,ncol=5,frameon=False)
fig.text(.07,.048,r'Circles: yellow solid $\lambda_p$; white dashed $R_{\min}$. Inset scans offset by each minimum.',fontsize=7)
fig.text(.07,.031,'Four images: Legacy Surveys / D. Lang (Perimeter Institute), CC BY 4.0.',fontsize=7)
fig.text(.07,.016,'UGC 11455: Pan-STARRS1 DR1 / MAST (STScI), CDS HiPS (ODbL database); overlays added.',fontsize=7)
fig.savefig(args.output,metadata={'Title':'Five SPARC success and failure diagnostics','Author':'Jason Abelli','CreationDate':None,'ModDate':None});plt.close(fig)
print('PASS 20 archived scores, 242 scan rows, image hashes and physical scale metadata')
