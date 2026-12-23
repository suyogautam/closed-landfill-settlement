"""Draws Figures 1 to 5 of the paper from the files in data/. Run: python part9_figures.py
Figure 6 is drawn by model/3_model_figure.py, the supplementary figures by part10_supplement_figures.py"""
import warnings; warnings.filterwarnings("ignore")
from pathlib import Path
from site_notes import OPEN
HERE=Path(__file__).resolve().parent; DATA=HERE.parent/'data'; FIG=HERE.parent/'results'/'figures'
import json,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pyproj import Transformer
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.titlesize':9,'axes.titleweight':'bold','axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.linewidth':.7})
B,O,G='#0072B2','#D55E00','#7a7a7a'
r=pd.read_csv(DATA/'part3_national_sites.csv'); r=r[~r.id.isin(OPEN)]; c=r[r.clean]; u=r[r.usable]
def save(f,n): f.savefig(FIG/f'{n}.png',dpi=300); f.savefig(FIG/f'{n}.pdf',dpi=400); plt.close(f)
# ---- 1 map
t=json.load(open(DATA/'us_states.json')); s,tr=t['transform']['scale'],t['transform']['translate']; arcs=[np.cumsum(np.array(a),0)*s+tr for a in t['arcs']]; P=Transformer.from_crs(4326,5070,always_xy=True).transform
f,(a,b)=plt.subplots(1,2,figsize=(7.4,3.1),width_ratios=[2.2,1],layout='constrained'); skip={'02','15','72','78','66','69','60'}
use=set()
def walk(x):
    for k in x:
        if isinstance(k,list): walk(k)
        else: use.add(k if k>=0 else ~k)
for g in t['objects']['states']['geometries']:
    if g['id'] not in skip: walk(g['arcs'])
for k in use: x,y=P(arcs[k][:,0],arcs[k][:,1]); a.plot(np.array(x)/1e6,np.array(y)/1e6,color='#c4c4c4',lw=.4,zorder=1)
bad=r[~r.clean]; x,y=P(bad.lon.values,bad.lat.values); a.plot(x/1e6,y/1e6,'x',ms=3.5,mew=.8,color='#8f8f8f',label=f'No usable radar signal ({len(bad)})',zorder=2)
q=c.sort_values('speed'); x,y=P(q.lon.values,q.lat.values); from matplotlib.colors import LinearSegmentedColormap
cm=LinearSegmentedColormap.from_list('b',['#bcd9ee','#0072B2','#062c48']); m=a.scatter(x/1e6,y/1e6,c=q.speed,s=24,cmap=cm,vmin=0,vmax=40,ec='white',lw=.5,zorder=3,label=f'Measured ({len(q)})'); a.axis('off'); a.set_aspect('equal'); a.set_title('(a) Sites')
cb=f.colorbar(m,ax=a,shrink=.6,pad=.01,extend='max'); cb.ax.set_title('mm/yr',fontsize=7.5,loc='left',fontweight='normal'); a.legend(frameon=False,loc='lower left',fontsize=7.5,bbox_to_anchor=(-.02,-.06))
b.hist(c.speed,np.arange(0,57.5,2.5),color=B,ec='white',lw=.8); md=c.speed.median(); b.axvline(md,color='k',lw=1.2,ls='--'); b.text(md+1.5,b.get_ylim()[1]*.96,f'median {md:.1f}',va='top'); b.set(xlabel='Sinking rate, line of sight (mm/yr)',ylabel='Landfills',title='(b) Rates'); save(f,'Figure_1_map')
# ---- 3 between landfills
f,(a,b)=plt.subplots(1,2,figsize=(7.4,3.1),layout='constrained')
for w,col,l,mk in ((0,O,'Dry','o'),(1,B,'Wet','s')):
    q=u[u.wet==w]; a.errorbar(q.depth,q.speed,yerr=2*q.noise,fmt=mk,ms=4.2,lw=.5,color=col,mec='white',mew=.4,alpha=.9,label=f'{l} ({len(q)})')
a.set(xscale='log',yscale='log',xlabel='Waste thickness (m)',ylabel='Sinking rate, line of sight (mm/yr)',title='(a) Between landfills',ylim=(1,110)); a.set_xticks([3,5,10,20,30],['3','5','10','20','30']); a.set_yticks([1,3,10,30],['1','3','10','30']); a.minorticks_off(); g=np.array([2.4,32]); a.plot(g,.91*g,'--',color='k',lw=1); a.annotate('0.091% of\nthickness per year',(24,22),(2.6,38),fontsize=7.5,va='center',arrowprops=dict(arrowstyle='-',lw=.6)); a.legend(frameon=False,loc='upper left',ncols=2,columnspacing=1,handletextpad=.3)
q=u[u.waste_age>0]; C=1.3*q.speed/1000*q.waste_age*np.log(10)/q.depth; b.hist(C,np.geomspace(.01,.6,22),color=B,ec='white',lw=.8); b.set_xscale('log'); top=b.get_ylim()[1]; b.set_ylim(0,top*1.42)
for y,(lo,hi,l) in zip((1.12,1.27),((.1,.34,'Decomposing waste (Sharma and De, 2007)'),(.02,.07,'Waste fills (Sowers, 1973)'))): b.plot([lo,hi],[top*y]*2,color='k',lw=3,solid_capstyle='butt'); b.text(.0105,top*(y+.045),l,fontsize=7.3)
b.set_xticks([.01,.03,.1,.3],['0.01','0.03','0.1','0.3']); b.minorticks_off(); b.set(xlabel=r"Long-term compression ratio $C_{LT}$",ylabel='Number of landfills',title='(b) Radar against field values'); save(f,'Figure_2_between_landfills')
# ---- 4 inside
S=pd.read_csv(DATA/'part4_inside_landfills.csv'); S=S[~S.id.isin(OPEN)]; H=pd.read_csv(DATA/'part4_halves.csv'); H=H[~H.id.isin(OPEN)]; px=pd.read_csv(DATA/'part4_pixels.csv.gz')
f,(a,b,d)=plt.subplots(1,3,figsize=(7.4,2.8),layout='constrained'); bins=np.linspace(-1,1,21); a.hist(S.r,bins,color=B,ec='white',lw=.6,label='All pixels'); a.hist(S.r_edge,bins,histtype='step',color=O,lw=1.6,label='Same distance\nfrom the edge'); a.axvline(0,color=G,lw=.8); a.set(xlabel='Thickness–rate correlation',ylabel='Number of landfills',title='(a) Inside landfills'); a.legend(frameon=False,fontsize=7,loc='upper left')
q=px[px.speed.notna()&(px.thick>0)&px.id.isin(S.id)].copy(); g=q.groupby('id'); q['t']=q.thick/g.thick.transform('mean'); mv=g.speed.transform('mean'); q['v']=q.speed/mv.where(mv>2); q=q[q.v.notna()]; q['bin']=pd.cut(q.t,[0,.25,.5,.75,1,1.25,1.5,1.75,2]); m=q.groupby(['bin','id'],observed=True)[['t','v']].median().reset_index(); e=m.groupby('bin',observed=True).agg(t=('t','median'),v=('v','median'),lo=('v',lambda k:k.quantile(.25)),hi=('v',lambda k:k.quantile(.75)))
b.fill_between(e.t,e.lo,e.hi,color=B,alpha=.2,lw=0,label='Middle half'); b.plot(e.t,e.v,'o-',color=B,ms=4,label='Median landfill'); b.plot([0,1.95],[0,1.95],'--',color='k',lw=1,label='Proportional'); b.set(xlabel='Thickness / site mean',ylabel='Rate / site mean',title='(b) Scaling',xlim=(0,2),ylim=(0,2.4)); b.legend(frameon=False,fontsize=7,loc='upper left')
l=52; d.errorbar(H.v1,H.v2,yerr=H.dnoise,fmt='o',ms=3.2,lw=.5,color=B,mec='white',mew=.3,alpha=.9); d.plot([0,l],[0,l],'--',color='k',lw=1); d.set(xlim=(0,l),ylim=(0,l),xlabel='First half (mm/yr)',ylabel='Second half (mm/yr)',title='(c) Slowing'); d.text(l*.97,l*.05,'below the line:\nslowing',ha='right',fontsize=7); print('halves beyond axis',((H.v1>l)|(H.v2>l)).sum()); save(f,'Figure_4_inside_landfills')
# ---- 5 validation
T=pd.read_csv(DATA/'part5_other_side.csv'); T=T[T.why2.isna()&~T.id.isin(OPEN)]; L=pd.read_csv(DATA/'part5_laser_check.csv'); L=L[L.id!=53]; W=L.id.isin([1791,802,213,12102])
f,(a,b,d)=plt.subplots(1,3,figsize=(7.6,2.9),layout='constrained'); l=60; a.errorbar(T.speed,T.speed2,xerr=T.noise,yerr=T.noise2,fmt='o',ms=4,lw=.5,color=B,mec='white',mew=.4); a.plot([0,l],[0,l],'--',color='k',lw=1); a.set(xlim=(0,l),ylim=(0,l),xlabel='Rate, first track (mm/yr)',ylabel='Rate, opposite track (mm/yr)',title=f'(a) Two directions, n = {len(T)}'); print('beyond',((T.speed>l)|(T.speed2>l)).sum(),T.speed2.min())
for k,col,mk,lab in ((~W,B,'o','No work found (14)'),(W,O,'s','Work documented (4)')): q=L[k]; b.errorbar(1.3*q.speed,q.lidar,xerr=1.3*q.noise,yerr=q.lidar_noise,fmt=mk,ms=4.5,lw=.6,color=col,mec='white',mew=.4,label=lab); print(lab,len(q))
b.plot([0,85],[0,85],'--',color='k',lw=1); b.axhline(0,color=G,lw=.7); b.set(xlabel='Our rate, vertical (mm/yr)',ylabel='Laser lowering rate (mm/yr)',title='(b) Laser surveys, n = 18',xlim=(0,50),ylim=(-75,125)); b.legend(frameon=False,fontsize=6.8,loc='upper left',handletextpad=.2); 
i=L[L.id==721].iloc[0]; b.annotate('Crescent Acres',(1.3*i.speed,i.lidar),(-9,0),textcoords='offset points',fontsize=7,va='center',ha='right') ; 
K=pd.read_csv(DATA/'part7_second_map.csv'); K=K[~K.id.isin(OPEN)].dropna(subset=['theirs','noise2']); d.errorbar(K.ours,K.theirs,xerr=1.3*K.noise,yerr=K.noise2,fmt='o',ms=4,lw=.5,color=B,mec='white',mew=.4); d.plot([0,60],[0,60],'--',color='k',lw=1); d.axhline(0,color=G,lw=.7); d.set(xlim=(0,60),ylim=(-10,60),xlabel='Our rate, vertical (mm/yr)',ylabel='Other map (mm/yr)',title=f'(c) National map, n = {len(K)}'); print('off',((K.ours>60)|(K.theirs>60)|(K.theirs<-10)).sum())
save(f,'Figure_5_checks')

# ---- 3 examples
import shapely; from shapely.geometry import shape; from shapely.ops import transform
allsites=pd.read_csv(DATA/'part3_national_sites.csv'); pixels=pd.read_csv(DATA/'part4_pixels.csv.gz'); outlines={f['properties']['id']:shape(f['geometry']) for f in json.load(open(DATA/'part3_outlines_final.geojson'))['features']}
def recon(i):
    """Puts the saved pixels of a landfill back on the map. The saved distances to the edge show that the position is exact."""
    r=allsites[allsites.id==i].iloc[0]; q=pixels[pixels.id==i].reset_index(drop=True); best=None
    z0=int((r.lon+180)//6)+1
    for z in (z0,z0-1,z0+1):
        P=transform(Transformer.from_crs(4326,32600+z,always_xy=True).transform,outlines[i]); b=P.bounds
        for ox in range(0,30,5):
            for oy in range(0,30,5):
                x=np.arange(np.floor(b[0]/30)*30+ox-30,b[2]+30,30); y=np.arange(np.ceil(b[3]/30)*30-oy+30,b[1]-30,-30); gx,gy=np.meshgrid(x,y); m=shapely.contains_xy(P,gx,gy)
                if m.sum()!=len(q): continue
                e=np.abs(shapely.distance(P.boundary,shapely.points(gx[m],gy[m]))-q.edge).max()
                if best is None or e<best[0]: best=(e,z,ox,oy,P,gx,gy,m,q)
    return best

f,ax=plt.subplots(2,3,figsize=(7.4,4.7),layout='constrained')
for k,(i,n) in enumerate(((962,'Kingsland, New Jersey'),(50,'Arvin, California'),(144,'Edom Hill, California'))):
    e,z,ox,oy,P,gx,gy,m,q=recon(i); assert e<1e-6; b=P.bounds; c=((b[0]+b[2])/2,(b[1]+b[3])/2); h=max(b[2]-b[0],b[3]-b[1])/2*1.14
    for a,col,cm,lab,l in ((ax[0,k],'thick','YlOrBr','Waste thickness (m)','abc'[k]),(ax[1,k],'speed','Reds','Sinking rate (mm/yr)','def'[k])):
        V=np.full(gx.shape,np.nan); V[m]=q[col]; a.pcolormesh(gx,gy,np.where(m&~np.isfinite(V),1.,np.nan),cmap='Greys',vmin=0,vmax=3.2,shading='nearest',rasterized=True); top=np.nanpercentile(V,98)
        p=a.pcolormesh(gx,gy,V,cmap=cm,vmin=0,vmax=top,shading='nearest',rasterized=True); f.colorbar(p,ax=a,shrink=.8,pad=.02,extend='max',label=lab)
        for g in getattr(P,'geoms',[P]): a.plot(*np.array(g.exterior.coords)[:,:2].T,color='k',lw=.9)
        a.set(xlim=(c[0]-h,c[0]+h),ylim=(c[1]-h,c[1]+h),xticks=[],yticks=[],aspect='equal'); a.set_title(f'({l}) {n}' if col=='thick' else f'({l})',fontweight='bold')
        L=200; x0,y0=c[0]-h*.92,c[1]-h*.9; a.plot([x0,x0+L],[y0,y0],color='k',lw=2.2,solid_capstyle='butt'); a.text(x0+L/2,y0+h*.05,f'{L} m',ha='center',va='bottom',fontsize=7)
    print(n,q[['thick','speed']].corr('spearman').iloc[0,1].round(2),q.speed.isna().sum())
save(f,"Figure_3_examples")
