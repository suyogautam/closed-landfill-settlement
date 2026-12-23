"""Draws the supplementary figures from the files in data/ and model/pix_xy.csv. Run: python part10_supplement_figures.py"""
import warnings; warnings.filterwarnings('ignore')
from pathlib import Path
from site_notes import OPEN
import json,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from shapely.geometry import shape; from shapely.ops import transform; from pyproj import Transformer
HERE=Path(__file__).resolve().parent; DATA=HERE.parent/'data'; FIG=HERE.parent/'results'/'supplementary_figures'; FIG.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.titlesize':9,'axes.titleweight':'bold','axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.linewidth':.7})
B,O,G='#0072B2','#D55E00','#7a7a7a'
def save(f,n): f.savefig(FIG/f'{n}.png',dpi=200); f.savefig(FIG/f'{n}.pdf',dpi=300); plt.close(f)
r=pd.read_csv(DATA/'part3_national_sites.csv'); c=r[r.clean&~r.id.isin(OPEN)]
# ---- S1 false alarms, and signal against noise
F=pd.read_csv(DATA/'part6_false_alarms.csv'); F=F[~F.id.isin(OPEN)]
f,(a,b)=plt.subplots(1,2,figsize=(7,2.9),layout='constrained'); k=np.arange(-2.5,55,5)
a.hist(100*F.called_sinking,k,color=B,ec='white',lw=.8,label=f'Called sinking (mean {100*F.called_sinking.mean():.1f}%)'); a.hist(100*F.called_rising,k,histtype='step',color=O,lw=1.6,label=f'Called rising (mean {100*F.called_rising.mean():.1f}%)')
a.set(xlabel='Share of ordinary places (%)',ylabel='Landfills',title='(a) Ordinary ground'); a.legend(frameon=False,fontsize=7.5)
x=c.speed/c.noise; b.hist(x,np.geomspace(1,80,24),color=B,ec='white',lw=.8); b.set_xscale('log'); b.axvline(2,color='k',ls='--',lw=1); b.text(2.1,b.get_ylim()[1]*.97,'limit',va='top',fontsize=7.5); b.set_xticks([1,2,5,10,20,50],['1','2','5','10','20','50']); b.minorticks_off(); b.set(xlabel='Sinking rate / noise',ylabel='Landfills',title='(b) Landfills'); save(f,'Figure_S1_false_alarms')
# ---- S2 laser maps inside landfills, and the other national map
L=pd.read_csv(DATA/'part6_laser_inside.csv').dropna(subset=['inside']).sort_values('inside').reset_index(drop=True)
f,(a,b)=plt.subplots(1,2,figsize=(7,3.9),width_ratios=[1.15,1],layout='constrained')
a.axvline(0,color=G,lw=.8); a.plot(L.inside,L.index,'o',color=B,ms=5,label='All pixels'); a.plot(L.same_edge,L.index,'D',color=O,ms=4,mfc='white',label='Same distance from the edge'); a.set_yticks(L.index,[str(n).replace(' Landfill','').replace(' SLF','').replace(' LF','').replace(' MSW','') for n in L.name],fontsize=7); a.set(xlabel='Correlation of the laser and radar maps',title='(a) Laser and radar maps',xlim=(-.3,1),ylim=(-.6,len(L)+1.6)); a.legend(fontsize=7,loc='upper left',framealpha=1,edgecolor='none')
T=pd.read_csv(DATA/'part7_second_map.csv'); T=T[~T.id.isin(OPEN)].dropna(subset=['theirs','noise2']); T=T[T.speed>3*T.noise].merge(r[['id','good_share']],on='id'); T['ratio']=T.theirs/T.ours
for w,col,mk,l in (('dry',O,'o','Dry'),('wet',B,'s','Wet')): q=T[T.climate==w]; b.plot(100*q.good_share,q.ratio,mk,color=col,ms=5,mec='white',mew=.5,label=f'{l} ({len(q)})')
b.axhline(1,color='k',ls='--',lw=1); b.set(xlabel='Usable pixels in our data (%)',ylabel='Rate on the other map / our rate',title='(b) Other national map'); b.legend(frameon=False,fontsize=7.5,loc='upper right'); save(f,'Figure_S2_laser_and_other_map'); print('S2',len(L),len(T),T.ratio.min(),T.ratio.max())
# ---- S3 atlas: thickness and sinking rate at every landfill with an inside comparison
P=pd.read_csv(HERE.parent/'model'/'pix_xy.csv'); S=pd.read_csv(DATA/'part4_inside_landfills.csv').set_index('id'); geo={int(g['properties']['id']):shape(g['geometry']) for g in json.load(open(DATA/'part3_outlines_final.geojson'))['features']}; info=r.set_index('id')
ids=sorted(P.id.unique(),key=lambda i:(info.state[i],str(info.loc[i,'name']))); per=24; pages=-(-len(ids)//per); print('S3',len(ids),'landfills on',pages,'pages')
def zone(i,q):
    """UTM zone whose outline holds the pixels"""
    z0=int((info.lon[i]+180)//6)+1; best=None
    for z in (z0,z0-1,z0+1):
        g=transform(Transformer.from_crs(4326,32600+z,always_xy=True).transform,geo[i]); x0,y0,x1,y1=g.bounds; e=abs((x0+x1)/2-(q.x.min()+q.x.max())/2)+abs((y0+y1)/2-(q.y.min()+q.y.max())/2)
        if best is None or e<best[0]: best=(e,g)
    return best[1]
for p in range(pages):
    part=ids[p*per:(p+1)*per]; f,ax=plt.subplots(8,6,figsize=(7,9.4)); f.subplots_adjust(left=.01,right=.99,top=.975,bottom=.02,wspace=.06,hspace=.42)
    for a in ax.flat: a.axis('off')
    for k,i in enumerate(part):
        q=P[P.id==i]; g=zone(i,q); X=((q.x-q.x.min())/30).round().astype(int).to_numpy(); Y=((q.y-q.y.min())/30).round().astype(int).to_numpy(); x0,y0,x1,y1=g.bounds; h=max(x1-x0,y1-y0)/2*1.06; cx,cy=(x0+x1)/2,(y0+y1)/2
        for j,(col,cm) in enumerate((('thick','YlOrBr'),('speed','Reds'))):
            a=ax[k//3,2*(k%3)+j]; V=np.full((Y.max()+1,X.max()+1),np.nan); V[Y,X]=q[col]; M=np.full(V.shape,np.nan); M[Y,X]=np.where(np.isfinite(q[col]),np.nan,1.); ex=(q.x.min()-15,q.x.max()+15,q.y.min()-15,q.y.max()+15); top=max(np.nanpercentile(V,98),.1)
            a.imshow(M,origin='lower',extent=ex,cmap='Greys',vmin=0,vmax=3.2,interpolation='nearest'); a.imshow(V,origin='lower',extent=ex,cmap=cm,vmin=0,vmax=top,interpolation='nearest')
            for o in getattr(g,'geoms',[g]): a.plot(*np.array(o.exterior.coords)[:,:2].T,color='k',lw=.6)
            a.set(xlim=(cx-h,cx+h),ylim=(cy-h,cy+h),aspect='equal'); a.text(.5,-.03,f'0–{top:.0f} '+('m' if j==0 else 'mm/yr'),transform=a.transAxes,ha='center',va='top',fontsize=5.5)
            if j==0: nm=str(info.loc[i,'name']); nm=nm if len(nm)<30 else nm[:28]+'…'; a.text(0,1.03,f'{nm}, {info.state[i]}  (r = {S.r[i]:.2f})'.replace('-','−') if S.r[i]<0 else f'{nm}, {info.state[i]}  (r = {S.r[i]:.2f})',transform=a.transAxes,fontsize=5.6,va='bottom')
    save(f,f'Figure_S3_atlas_page_{p+1}')
