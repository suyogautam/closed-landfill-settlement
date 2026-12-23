from lib import *
import pickle
R=np.random.default_rng(7);N=1000
u=s[s.usable&s.C_LT.notna()];H=u.depth.to_numpy();t=u.waste_age.to_numpy();vo=u.speed.to_numpy();lH=np.log(H);lt=np.log(t);noise=u.noise.to_numpy()
sC=np.log(u.C_LT).std();cHC=np.corrcoef(np.log(u.C_LT),lH)[0,1];sH=np.sqrt(-cHC*sC*lH.std());sCt=np.sqrt(sC**2-sH**2)
print('sC obs %.2f, corr %.2f -> thickness error sd ln %.2f, true sC %.2f, reliability %.2f'%(sC,cHC,sH,sCt,1-sH**2/lH.var()))
k0=np.log(.104/np.log(10)/1.3*1000)
def ols(x,y): return np.linalg.lstsq(np.c_[np.ones(len(y)),x],y,rcond=None)[0][1:]
def between(sc,sh):
    rel=1-sh**2/lH.var();lT=lH.mean()+rel*(lH-lH.mean())+np.sqrt(max(0,rel)*sh**2)*R.standard_normal(len(H))  # true given observed (regression calibration)
    lv=k0+lT-lt+sc*R.standard_normal(len(H));v=np.exp(lv)+noise*R.standard_normal(len(H));g=v>.3
    b,p=ols(np.c_[lH[g],lt[g]],np.log(v[g]));return sp(H,v),b,-p
obs=(sp(H,vo),*(lambda q:(q[0],-q[1]))(ols(np.c_[lH,lt],np.log(vo.clip(.3)))));print('observed rho,b,p (OLS)',np.round(obs,2))
B={}
for nm,a in dict(C=(sC,0),full=(sCt,sH)).items():
    x=np.array([between(*a) for _ in range(5000)]);B[nm]=x;print(nm,'rho,b,p med',np.median(x,0).round(2),'95%',np.percentile(x,[2.5,97.5],0).round(2).tolist(),'P(rho<=obs) %.3f'%(x[:,0]<=obs[0]).mean(),'P(p<=obs) %.3f'%(x[:,2]<=obs[2]).mean())
# inside
def inside(blur_m,te,sw,L=60,LT=60,c=0,m=1.,rng=R):
    out=[]
    for S in sites:
        o=S['ok'];T=np.nan_to_num(np.clip(S['T'],0,None))+0.;v=(T+c)**m
        if sw>0: v=v*np.exp(sw*field(S,L,rng))
        v=blur(S,v,blur_m);k=np.nanmedian(S['v'])/max(np.median(v[o]),1e-3);v=k*v
        To=T+te*field(S,LT,rng) if te>0 else T
        core=o&(S['e']>=60);out.append((sp(To[o],v[o]) if np.ptp(v[o])>0 else np.nan,est(To[o],v[o]),sp(To[core],v[core]) if core.sum()>=30 else np.nan,est(To[o],v[o],S['e'][o],True)))
    return np.array(out)
def summ(x): return np.nanmedian(x[:,0]),np.nanmedian(x[:,1]),np.nanmedian(x[:,2]),np.nanmedian(x[:,3]),(x[:,0]>0).mean(),*np.nanpercentile(x[:,0],[25,75])
data=np.array([(sp(S['T'][S['ok']],S['v'][S['ok']]),est(S['T'][S['ok']],S['v'][S['ok']]),*(lambda k:(sp(S['T'][k],S['v'][k]) if k.sum()>=30 else np.nan,))(S['ok']&(S['e']>=60)),est(S['T'][S['ok']],S['v'][S['ok']],S['e'][S['ok']],True)) for S in sites])
print('cols: r,b,rcore,bcore,frac>0,q25,q75');print('DATA',np.round(summ(data),2))
for nm,a in {'C only':(0,0,0),'+blur36':(36,0,0),'+blur+te2':(36,2,0),**{f'+blur+te2+sw{w}':(36,2,w) for w in (.4,.6,.8,1.)},'blur50 te2 .7':(50,2,.7)}.items():
    x=np.mean([summ(inside(*a)) for _ in range(20)],0);print(nm,np.round(x,2))
for c,m in ((2,1),(3,1),(0,1.166),(2,1.166),(3,1.166),(4,1.166)):
    print('c,m',c,m,np.round(np.mean([summ(inside(36,2,.7,c=c,m=m)) for _ in range(10)],0),2))
pickle.dump((B,obs,data,(sC,sH,sCt)),open('B.pkl','wb'))
# creep v decay
a=s[(s.speed>3*s.noise)&s.v1.notna()&s.v2.notna()&s.dnoise.notna()].copy();st=(a.opened.where(a.opened<a.closed)+a.closed+1)/2;a['t1']=a.m1-st;a['t2']=a.m2-st;a=a[a.t1>1]
vm=(a.v1+a.v2)/2;w=1/(a.dnoise**2+(.15*a.speed)**2);y=a.v1-a.v2;XA=vm*np.log(a.t2/a.t1);XB=vm*(a.m2-a.m1)
fit=lambda X,g=slice(None):((w*X*y)[g].sum()/(w*X*X)[g].sum())
def ci(X,g): 
    ix=np.flatnonzero(g);return fit(X,g),*np.percentile([ (lambda j:(w*X*y).to_numpy()[j].sum()/(w*X*X).to_numpy()[j].sum())(R.choice(ix,len(ix))) for _ in range(3000)],[2.5,97.5])
al=np.ones(len(a),bool);tm=((a.t1+a.t2)/2).to_numpy();print('n',len(a),'p',np.round(ci(XA,al),2),'k/yr',np.round(ci(XB,al),4),'half-life',np.log(2)/ci(XB,al)[0])
q=np.quantile(tm,[1/3,2/3])
for g in (tm<q[0],(tm>=q[0])&(tm<q[1]),tm>=q[1]): print('age med %.0f'%np.median(tm[g]),'p',np.round(ci(XA,g),2),'k',np.round(ci(XB,g),4))
pA,kB=fit(XA),fit(XB);D=(w*(y-kB*XB)**2-w*(y-pA*XA)**2).to_numpy();print('chi2 creep %.1f decay %.1f'%((w*(y-pA*XA)**2).sum(),(w*(y-kB*XB)**2).sum()),'diff CI',np.percentile([D[R.integers(0,len(D),len(D))].sum() for _ in range(3000)],[2.5,97.5]))
z=a[(a.opened<a.closed)];T0=z.m1/2+z.m2/2-z.closed-.5;T1=z.m1/2+z.m2/2-z.opened;tb=(T0+T1)/2;i1=np.log(T1/T0)/(T1-T0);print('long filling: mean(1/t)*tbar',(i1*tb).describe()[['25%','50%','75%']].round(3).tolist(),'eff p',(tb/(T0*T1)/i1).describe()[['25%','50%','75%']].round(2).tolist())
