import pandas as pd,numpy as np
from scipy.stats import spearmanr,rankdata
R=np.random.default_rng(1);X=[636,1167,53,653,1406,1239,1537]
def ci(v,f=np.median,n=4000):
    v=np.asarray(v,float);v=v[np.isfinite(v)];return '%.3f (%.3f to %.3f) n=%d'%(f(v),*np.percentile([f(v[R.integers(0,len(v),len(v))]) for _ in range(n)],[2.5,97.5]),len(v))
F=pd.read_csv('../data/part6_false_alarms.csv');S=pd.read_csv('../data/part6_sites_with_history.csv')
for nm,g in (('115',F),('109',F[~F.id.isin(X)])):
    print(nm,'places',g.places.sum(),'sinking',ci(g.called_sinking,np.mean),'rising',ci(g.called_rising,np.mean),'middle',g.middle.median(),'pooled',(g.called_sinking*g.places).sum()/g.places.sum())
F=F[~F.id.isin(X)].merge(S[['id','name','state','climate','speed','noise','age','sinking','ground_nearby']],on='id')
print(F.groupby('climate')[['called_sinking','called_rising']].mean().round(3))
d=F.called_sinking-F.called_rising;print('sink-rise',ci(d,np.mean))
print('sites with >=20%% false: %d; >=30%%: %d'%((F.called_sinking>=.2).sum(),(F.called_sinking>=.3).sum()))
F['sn']=F.speed/F.noise;print('speed/noise quantiles',F.sn.quantile([.05,.1,.25,.5]).round(1).tolist(),'<3:',(F.sn<3).sum(),'<4:',(F.sn<4).sum(),'<5',(F.sn<5).sum())
o=F[F.age>=30];print('30+',len(o),'false',o.called_sinking.mean(),'sn<3',(o.sn<3).sum(),'<4',(o.sn<4).sum(),'min',o.sn.min())
print(F[(F.sn<4)|(F.called_sinking>=.3)][['id','name','state','speed','noise','sn','called_sinking','called_rising','age']].round(2).to_string())
w=S[~S.id.isin(X)];print('work any',(w.work_years>0).sum(),'radar yrs',w.work_in_radar_years.sum(),'>=3',(w.work_years>=3).sum())
Y=pd.read_csv('../data/part6_history_by_year.csv');print('history sites',Y.id.nunique(),'rule consistent',((Y.share>=.15)&(Y.share>=2*Y.around)==Y.work).all());
for i in (802,213,1791,124,53): print(i,Y[(Y.id==i)&(Y.year>=2014)][['before','year','share','around','work']].query('share>.05').round(2).values.tolist())
L=pd.read_csv('../data/part6_laser_inside.csv');print(L[['id','name','work','spots','inside','same_edge']].round(2).to_string());print('inside',ci(L.inside),'edge',ci(L.same_edge),(L.same_edge>0).sum())
P=pd.read_csv('../data/part6_laser_pixels.csv.gz')
z=[(i,spearmanr(q.radar,q.laser)[0]) for i,q in P.groupby('id')];m=L.set_index('id').inside;print('recomputed max diff',max(abs(v-m[i]) for i,v in z))
