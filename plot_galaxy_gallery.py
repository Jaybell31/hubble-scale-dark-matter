#!/usr/bin/env python3
"""Re-render the published five-galaxy figure from its small plotted-value table.
No refit, no network. Dependencies: NumPy and Matplotlib. Observations and
photometry are attributed to SPARC (Lelli, McGaugh & Schombert 2016).
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
p=argparse.ArgumentParser();p.add_argument('--data-dir',type=Path,default=Path(__file__).resolve().parent);p.add_argument('--out',type=Path,default=Path('.'));p.add_argument('--verify',action='store_true');args=p.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
dataset=json.loads((args.data_dir/'galaxy_gallery_metrics.json').read_text())
named=dataset['cases'];rows=list(csv.DictReader((args.data_dir/'galaxy_gallery_plot_values.csv').open(newline='')))
assert len(named)==5 and len({x['name']for x in named})==5
fig,axs=plt.subplots(5,2,figsize=(7.0,9.0),gridspec_kw={'width_ratios':[1.7,1]},constrained_layout=False)
fig.subplots_adjust(left=.105,right=.97,top=.900,bottom=.156,wspace=.29,hspace=.39)
norm=LogNorm(vmin=.05,vmax=1e4); cmap=plt.get_cmap('magma').copy();cmap.set_bad('#f2f2f2')
for idx,m in enumerate(named):
 a,ax=axs[idx];name,label=m['name'],m['category'];RHI=float(m['RHI_kpc']);N=int(m['N'])
 r0=[x for x in rows if x['galaxy']==name];assert r0
 arr=lambda k:np.array([float(x[k])for x in r0])
 r,obs,sigma=arr('radius_kpc'),arr('observed_kms'),arr('sigma_kms')
 gas,disk,bulge,bary=arr('gas_signed_kms'),arr('nominal_disk_kms'),arr('nominal_bulge_kms'),arr('nominal_total_baryon_signed_kms')
 model,pred=arr('saved_filter_kms'),arr('saved_nfw_kms')
 sd,sbprof=arr('SBdisk_Lsun_pc2'),arr('SBbulge_Lsun_pc2')
 mask=np.array([int(x['included_mask'])for x in r0],dtype=bool)
 assert np.all(np.isfinite(np.c_[r,obs,sigma,gas,disk,bulge,bary,model,pred,sd,sbprof])) and np.all(np.diff(r)>0) and np.all(sigma>0)
 assert mask.sum()==N
 v2=gas*np.abs(gas)+disk*np.abs(disk)+bulge*np.abs(bulge)
 assert np.allclose(bary,np.sign(v2)*np.sqrt(np.abs(v2)),rtol=1e-12,atol=1e-12)
 chi1=float(np.sum(((model[mask]-obs[mask])/sigma[mask])**2));chi2=float(np.sum(((pred[mask]-obs[mask])/sigma[mask])**2))
 for calc,saved in [(chi1,m['saved_filter_chi']),(chi2,m['saved_nfw_chi']),(chi1/N,m['chi2_per_row_filter']),(chi2/N,m['chi2_per_row_nfw'])]:
  assert np.isclose(calc,saved,rtol=2e-10,atol=1e-9),(name,calc,saved)
 a.errorbar(r[mask],obs[mask],sigma[mask],fmt='o',markersize=2.8,color='#222222',ecolor='#555555',elinewidth=.65,capsize=1.4,zorder=5)
 if not mask.all():a.errorbar(r[~mask],obs[~mask],sigma[~mask],fmt='o',mfc='none',mec='#777777',color='#aaa',markersize=2.8,elinewidth=.6)
 a.plot(r,bary,color='#777777',lw=1.1,ls='--')
 a.plot(r,gas,color='#4e9a80',lw=.85,ls=':');a.plot(r,disk,color='#b4773b',lw=.85,ls=':');a.plot(r,bulge,color='#85679d',lw=.85,ls=':')
 a.plot(r,model,color='#0c7489',lw=1.8);a.plot(r,pred,color='#b13c38',lw=1.45,ls='-.')
 a.set_title(f'{name}  |  {label}',loc='left',fontsize=9.4,fontweight='bold',pad=4)
 a.text(.98,.04,fr'$\chi^2/N$: filter {chi1/N:.2f}  /  NFW {chi2/N:.2f}  ($N={N}$)',transform=a.transAxes,ha='right',va='bottom',fontsize=6.8,bbox=dict(facecolor='white',alpha=.85,edgecolor='none',pad=1.5))
 a.set_xlim(0,r[-1]*1.05);a.set_ylim(min(0,1.1*min(gas.min(),bary.min())),max(np.max(obs+sigma),np.max(model),np.max(pred))*1.12);a.set_ylabel('km/s',fontsize=8)
 a.xaxis.set_major_locator(MaxNLocator(5));a.yaxis.set_major_locator(MaxNLocator(4));a.tick_params(labelsize=7.5);a.grid(alpha=.18)
 if idx==4:a.set_xlabel('Catalog radius (kpc)',fontsize=8)
 # 3.6 micron stellar disk + bulge photometry, not a total gas density map.
 # Radius beyond tabulated photometry and within first sample is unmeasured, shown grey.
 extent=max(r[-1],RHI)*1.06
 ax.set_facecolor('#f2f2f2')
 surf=.5*sd+.7*sbprof
 # Concentric vector rings rather than a raster image; no extrapolation.
 radial=np.linspace(r[0],r[-1],170)
 for rad,val in reversed(list(zip(radial,np.interp(radial,r,surf)))):
  ax.add_patch(Circle((0,0),rad,facecolor=cmap(norm(max(val,.05))) if val>0 else '#f2f2f2',edgecolor='none'))
 ax.add_patch(Circle((0,0),r[0],facecolor='#f2f2f2',edgecolor='none'))
 ax.set_xlim(-extent,extent);ax.set_ylim(-extent,extent);ax.set_aspect('equal')
 if RHI>0:ax.add_patch(Circle((0,0),RHI,fill=False,ls=(0,(3,2)),lw=.9,edgecolor='#35b5c1'))
 ax.set_title(f'Catalog $R_{{HI}}$ = {RHI:.2f} kpc',fontsize=8.2,pad=4)
 ax.xaxis.set_major_locator(MaxNLocator(3));ax.yaxis.set_major_locator(MaxNLocator(3));ax.tick_params(labelsize=6.8);
 if idx==4:ax.set_xlabel('kpc',fontsize=7)
fig.text(.105,.976,'Five SPARC galaxies: rotation curves and stellar structure',fontsize=11.2,fontweight='bold',va='top')
fig.text(.105,.947,'Illustrative cases, not a representative test sample; both curves use saved profiles.',fontsize=7.3,va='top')
handles=[Line2D([],[],color='#222222',marker='o',lw=0,label='SPARC'),Line2D([],[],color='#0c7489',lw=1.8,label='Post-filter'),Line2D([],[],color='#b13c38',lw=1.45,ls='-.',label='NFW'),Line2D([],[],color='#777777',lw=1.1,ls='--',label='Nominal baryons'),Line2D([],[],color='#4e9a80',ls=':',label='Gas'),Line2D([],[],color='#b4773b',ls=':',label='Stars (disk)'),Line2D([],[],color='#85679d',ls=':',label='Bulge')]
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.085,.066),fontsize=6.8,ncol=4,frameon=False)
fig.text(.105,.037,r'Stellar map: nominal $0.5\,I_{disk}+0.7\,I_{bulge}$ ($M_\odot\,pc^{-2}$); dashed cyan $R_{HI}$ is gas extent, not gas density.',fontsize=7)
fig.text(.105,.021,'Grey = no tabulated photometry. Source: Lelli, McGaugh & Schombert (2016), SPARC. No telescope images.',fontsize=7)
# compact separate colorbar above key
cax=fig.add_axes([.76,.108,.17,.009]);cb=fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal');cb.ax.tick_params(labelsize=6,pad=1)
fig.savefig(args.out/'galaxy_gallery.pdf',metadata={'Title':'SPARC archived profile gallery','Author':'Jason Abelli','CreationDate':None,'ModDate':None});plt.close(fig)
print('PASS: five plotted-data chi-square reaggregations, masks and nominal baryon identity; no refit.')
