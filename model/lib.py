import numpy as np,pandas as pd,warnings
from scipy.ndimage import gaussian_filter
from scipy.stats import rankdata
warnings.filterwarnings('ignore')
s=pd.read_csv('../data/model_input/sites.csv')
px=pd.read_csv('pix_xy.csv');PAD=12
def sp(a,b):
    a,b=rankdata(a),rankdata(b);return np.corrcoef(a,b)[0,1]
sites=[]
for i,q in px.groupby('id'):
    c=((q.x-q.x.min())/30).round().astype(int).to_numpy()+PAD;r=((q.y.max()-q.y)/30).round().astype(int).to_numpy()+PAD
    sites.append(dict(id=i,r=r,c=c,shape=(r.max()+PAD+1,c.max()+PAD+1),T=q.thick.to_numpy(),v=q.speed.to_numpy(),e=q.edge.to_numpy(),ok=q.speed.notna().to_numpy()))
def est(T,v,e=None,core=False):
    """the draft's estimator"""
    z=(T>2)&(v>.5)
    if core: z&=e>=60
    if z.sum()<30: return np.nan
    a,b=np.log(T[z]),np.log(v[z])
    return np.nan if a.std(ddof=1)<=.15 else np.cov(a,b)[0,1]/a.var(ddof=1)
def grid(S,x): g=np.zeros(S['shape']);g[S['r'],S['c']]=x;return g
def blur(S,x,sig_m): return x if sig_m<=0 else gaussian_filter(grid(S,x),sig_m/30,truncate=4,mode='constant')[S['r'],S['c']]
def field(S,L_m,rng):
    """unit-variance random field with correlation length L (Gaussian, m)"""
    g=rng.standard_normal(S['shape'])
    if L_m>0:
        k=L_m/np.sqrt(2)/30;g=gaussian_filter(g,k,mode='wrap');g/=g.std()
    return g[S['r'],S['c']]
def med(v,n=2000,seed=1):
    v=np.asarray(v,float);v=v[np.isfinite(v)];R=np.random.default_rng(seed);b=np.median(v[R.integers(0,len(v),(n,len(v)))],1);return np.median(v),*np.percentile(b,[2.5,97.5])
