from lib import *
f=lambda t:'%.2f (%.2f-%.2f)'%t
O=[S['ok'] for S in sites]
print('data b',f(med([est(S['T'][o],S['v'][o]) for S,o in zip(sites,O)])),' core',f(med([est(S['T'][o],S['v'][o],S['e'][o],True) for S,o in zip(sites,O)])))
print('A/B blur of rate, true b=1 | b, b core, r')
for sg in (0,15,30,45,60,90,120):
    b=[];bc=[];r=[]
    for S,o in zip(sites,O):
        T=np.clip(S['T'],0,None);v=blur(S,T,sg)*np.nanmedian(S['v'])/np.median(T[o])
        b.append(est(S['T'][o],v[o]));bc.append(est(S['T'][o],v[o],S['e'][o],True));r.append(sp(S['T'][o],v[o]))
    print(sg,f(med(b)),f(med(bc)),'%.2f'%np.median(r))
print('load spreading: sigma = f*H_median, stress^m m=.166')
for fr in (.5,1.,2.):
    b=[]
    for S,o in zip(sites,O):
        T=np.clip(S['T'],0,None);v=blur(S,T,fr*np.median(T[o]))*np.nanmedian(S['v'])/np.median(T[o]);b.append(est(S['T'][o],v[o]))
    print(fr,f(med(b)))
print('self weight H^1.166',f(med([est(S['T'][o],(np.clip(S['T'],0,None)**1.166)[o]) for S,o in zip(sites,O)])))
print('missed thickness c: b on T+c | core')
for c in (0,1,2,3,4,5,6,8):
    print(c,f(med([est(S['T'][o]+c,S['v'][o]) if 0 else (lambda z:np.cov(np.log(S['T'][o][z]+c),np.log(S['v'][o][z]))[0,1]/np.log(S['T'][o][z]+c).var(ddof=1) if z.sum()>=30 else np.nan)((S['T'][o]>2)&(S['v'][o]>.5)) for S,o in zip(sites,O)])))
print('speed offset v0: b on v+v0')
for c in (0,-.5,-1,-2,-3):
    print(c,f(med([est(S['T'][o],S['v'][o]+c) for S,o in zip(sites,O)])))
print('SIMEX: add thickness error sd (m), corr length')
R=np.random.default_rng(3)
for L in (0,60,120):
  for sd in (0,1,2,3,4):
    m=[np.median([x for x in [est((S['T']+sd*field(S,L,R))[o],S['v'][o]) for S,o in zip(sites,O)] if x==x]) for _ in range(20)]
    print(L,sd,'%.3f'%np.mean(m))
b=np.array([est(S['T'][o],S['v'][o]) for S,o in zip(sites,O)]);sdl=np.array([np.log(S['T'][o][S['T'][o]>2]).std() for S,o in zip(sites,O)]);H=np.array([np.median(S['T'][o]) for S,o in zip(sites,O)]);k=np.isfinite(b)
print('b vs relief sd lnT',sp(b[k],sdl[k]),' b vs median H',sp(b[k],H[k]),'b by H tercile',[round(np.median(x),2) for x in np.array_split(b[k][np.argsort(H[k])],3)],'by sdlnT tercile',[round(np.median(x),2) for x in np.array_split(b[k][np.argsort(sdl[k])],3)])
# residual spatial correlation & size
lag={}
sds=[]
for S,o in zip(sites,O):
    z=o&(S['T']>2)&(S['v']>.5)
    if z.sum()<30: continue
    a,bv=np.log(S['T'][z]),np.log(S['v'][z]);p=np.polyfit(a,bv,1);e=bv-np.polyval(p,a);sds.append(e.std());e=(e-e.mean())/e.std()
    r,c=S['r'][z],S['c'][z];d=np.hypot(r[:,None]-r,c[:,None]-c);pr=e[:,None]*e
    for l in (1,2,3,4,6,8): lag.setdefault(l,[]).append(pr[np.abs(d-l)<.01].mean() if (np.abs(d-l)<.01).any() else np.nan)
print('resid sd ln',np.median(sds),{30*l:round(np.nanmedian(v),2) for l,v in lag.items()})
