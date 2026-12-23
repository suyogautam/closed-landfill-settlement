"""Recomputes the numbers in the paper from the saved result files, without the seven landfills that still take waste."""
import numpy as np,pandas as pd,warnings;warnings.filterwarnings('ignore')
from scipy.stats import rankdata
R=np.random.default_rng(1);sp=lambda a,b:np.corrcoef(rankdata(a),rankdata(b))[0,1]
def ci(q,f,n=4000):
    b=[f(q.iloc[R.integers(0,len(q),len(q))]) for _ in range(n)];return '%.2f (%.2f to %.2f)'%(f(q),*np.nanpercentile(b,[2.5,97.5]))
n=pd.read_csv('../data/part3_national_sites.csv');IDS=[636, 1167, 53, 653, 1406, 1239, 1537];n=n[~n.id.isin(IDS)];c=n[n.clean];u=c[c.usable]
print('sites',len(n),'usable signal',len(c),'dry/wet',(c.climate=='dry').sum(),(c.climate=='wet').sum(),'states',c.state.nunique(),'sinking',c.sinking.sum(),'rising',c.rising.sum())
print('median rate',ci(c,lambda q:q.speed.median()),'IQR',c.speed.quantile([.25,.75]).round(1).tolist(),'max',c.speed.max(),'noise',c.noise.median())
o=c[c.age>=30];print('30+ yr',len(o),o.sinking.sum(),ci(o,lambda q:q.speed.median()),'age range',c.age.min(),c.age.max())
print('depth-speed',len(u),ci(u,lambda q:sp(q.depth,q.speed)));print('strain %',ci(u,lambda q:q.strain.median()),' maps only',ci(u[u.depth_from=='maps'],lambda q:q.strain.median()))
for k in ('dry','wet'):print(k,ci(u[u.climate==k],lambda q:sp(q.depth,q.speed)))
z=u[u.waste_age>0];C=1.3*z.speed/1000*z.waste_age*np.log(10)/z.depth;print('C_LT',len(z),ci(z.assign(C=C),lambda q:q.C.median()),C.quantile([.1,.9]).round(3).tolist(),'waste age',c.waste_age.median(),z.waste_age.median())
S=pd.read_csv('../data/part4_inside_landfills.csv');S=S[~S.id.isin(IDS)];H=pd.read_csv('../data/part4_halves.csv');H=H[~H.id.isin(IDS)]
for k in ('r','r_core','r_edge','b'):print(k,S[k].notna().sum(),ci(S.dropna(subset=[k]),lambda q:q[k].median()),(S[k]>0).sum())
print('halves',len(H),ci(H,lambda q:q.change.median()),'ground',ci(H,lambda q:q.ground.median()),'slower',(H.change<-2*H.dnoise).sum(),'faster',(H.change>2*H.dnoise).sum())
w=pd.read_csv('../data/part5_other_side.csv');w=w[(~w.id.isin(IDS))&w.why2.isna()];st=w[w.speed>3*w.noise];w['down']=(w.speed+w.speed2)/2/np.cos(np.radians(39));w['side']=(w.speed-w.speed2).abs()/2/np.sin(np.radians(39))
print('two sides',len(w),ci(w,lambda q:sp(q.speed,q.speed2)),'ratio',ci(st,lambda q:(q.speed2/q.speed).median()),'down',w.down.median(),'side',w.side.median())
L=pd.read_csv('../data/part5_laser_check.csv');K=L[L.id!=53];print('laser',len(L),ci(L,lambda q:sp(q.speed,q.lidar)),len(K),ci(K,lambda q:sp(q.speed,q.lidar)),(K.lidar>0).sum(),K.lidar.median(),1.3*K.speed.median())
T=pd.read_csv('../data/part7_second_map.csv');T=T[~T.id.isin(IDS)];q=T.dropna(subset=['theirs','noise2']).copy();s=q[q.speed>3*q.noise]
print('\nPART 7',len(T),len(q),ci(q,lambda k:sp(k.ours,k.theirs)),ci(s,lambda k:(k.theirs/k.ours).median()),q.ours.median(),q.theirs.median(),(q.theirs>0).sum(),(q.theirs>2*q.noise2).sum())
