"""Recalculates every number in the paper from the files in data/. Run: python part8_final_numbers.py (a few minutes)"""
import warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
from scipy.optimize import minimize
from site_notes import OPEN, WORK
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent; DATA = HERE.parent / "data"; lines = []
def say(*a): t = " ".join(map(str, a)); print(t); lines.append(t)

# ---- the tests of part 3, unchanged
rng = np.random.default_rng(1)
rho = lambda q, c="depth": spearmanr(q[c], q.speed)[0]

def spreadout(q, f, n=2000, by=None):
    """95% range of f from redrawing the sites (or whole states) at random."""
    out = []; parts = [g for _, g in q.groupby(by)] if by else None
    for _ in range(n):
        z = pd.concat([parts[i] for i in rng.integers(0, len(parts), len(parts))]) if by else q.iloc[rng.integers(0, len(q), len(q))]
        with warnings.catch_warnings(): warnings.simplefilter("ignore"); out.append(f(z))
    return np.nanpercentile(np.array(out, float), [2.5, 97.5], axis=0)

def law(q, years, both=True, start=None):
    """speed = A * depth^b / years^p, times W in wet places. Uses the noise of each site, and one odd site can't dominate. Returns b, p, W."""
    x, t, w, v, e = (q[c].to_numpy(float) for c in ("depth", years, "wet", "speed", "noise")); lx, lt = np.log(x / 10), np.log(t / 30)
    def cost(a):
        with np.errstate(all="ignore"):
            m = np.exp(np.clip(a[0] + a[1] * lx - a[2] * lt + (a[4] * w if both else 0), -20, 20)); s2 = e**2 + (np.exp(np.clip(a[3], -5, 3)) * m)**2
            c = .5 * np.sum(np.log(s2)) + 2.5 * np.sum(np.log1p((v - m)**2 / (4 * s2)))
        return c if np.isfinite(c) else 1e12
    a0 = start if start is not None else np.array([np.log(max(np.median(v), 1)), .8, .3, -.7, 0.][:5 if both else 4]); best = None
    for _ in range(3 if start is None else 1):
        o = minimize(cost, a0, method="Nelder-Mead", options=dict(maxiter=3000, xatol=1e-3, fatol=1e-3)); a0 = o.x
        if best is None or o.fun < best.fun: best = o
    return best.x

def law_range(q, years, n=400):
    both = q.wet.nunique() > 1; a = law(q, years, both); out = []
    for _ in range(n):
        z = q.iloc[rng.integers(0, len(q), len(q))]; out.append(law(z, years, both, a)) if (z.wet.nunique() > 1) == both else None
    lo, hi = np.percentile(out, [2.5, 97.5], axis=0); return a, lo, hi

def alone(q, others):
    """Depth against speed after removing the effect of the other columns (all as ranks)."""
    R = lambda c: rankdata(q[c]).astype(float); A = np.column_stack([np.ones(len(q))] + [R(c) for c in others]); a, b = R("depth"), R("speed")
    a, b = (v - A @ np.linalg.lstsq(A, v, rcond=None)[0] for v in (a, b)); return np.corrcoef(a, b)[0, 1]

THIRD = ["acres", "age", "aridity"]
def tests(q, title):
    say(f"\n===== {title} =====")
    r = rho(q); lo, hi = spreadout(q, rho)
    say(f"1. Depth against speed: rank correlation {r:+.2f} (95% range {lo:+.2f} to {hi:+.2f}, {len(q)} sites)")
    k = q.dropna(subset=THIRD); r2 = alone(k, THIRD); lo2, hi2 = spreadout(k, lambda z: alone(z, THIRD))
    say(f"     after removing size, age and climate: {r2:+.2f} ({lo2:+.2f} to {hi2:+.2f})"); ans = {"depth": lo > 0 and lo2 > 0}
    for years, label in (("waste_age", "average waste age"), ("age", "years since closure")):
        z = q[q[years] > 0]; a, l, h = law_range(z, years)
        say(f"2. Speed = depth^b / age^p, age = {label} ({len(z)} sites)")
        say(f"     b = {a[1]:.2f} ({l[1]:.2f} to {h[1]:.2f}); 1 means twice the depth sinks twice as fast")
        say(f"     p = {a[2]:.2f} ({l[2]:.2f} to {h[2]:.2f}); 1 is the classic rule, 0 means no fading")
        ans[years] = h[2] < 1; ans[years + "_fades"] = l[2] > 0; ans["step"] = ans.get("step", True) and l[1] > 0 and l[1] <= 1 <= h[1]
        if len(a) == 5 and years == "waste_age": wet = (np.exp(a[4]), np.exp(l[4]), np.exp(h[4]))
        elif years == "waste_age": wet = None
    z = q[q.depth_from == "maps"]; m = z.strain.median(); lo, hi = spreadout(z, lambda k: k.strain.median())
    say(f"3. Sinking per year as a share of depth: middle value {m:.3f}% (95% range {lo:.3f}% to {hi:.3f}%, {len(z)} sites where the older map shows less waste)")
    say(f"     within a factor of two of the 0.1% rule: {((z.strain > .05) & (z.strain < .2)).mean():.0%} of these sites"); ans["rule"] = ans["depth"] and ans["step"] and lo > .05 and hi < .2
    if wet: say(f"4. Wet sites sink {wet[0]:.2f} times as fast as dry sites of the same depth and age (95% range {wet[1]:.2f} to {wet[2]:.2f})")
    return ans

# ---- the numbers
res=pd.read_csv(DATA/'part3_national_sites.csv'); res=res[~res.id.isin(OPEN)].copy(); C=res[res.clean]; use=res[res.usable].copy()
say('studied',len(res),'good',len(C),'dry',(C.wet==0).sum(),'wet',(C.wet==1).sum(),'states',C.state.nunique(),'sinking',C.sinking.sum(),'rising',C.rising.sum(),'unusable',(~res.clean).sum())
say('median',C.speed.median(),'IQR',C.speed.quantile([.25,.75]).round(1).tolist(),'10-90',C.speed.quantile([.1,.9]).round(1).tolist(),'max',C.speed.max(),'noise median',C.noise.median(),'years',C.years.median(),'age range',C.age.min(),C.age.max(),C.age.median())
say('not clearly sinking',C[~C.sinking][['id','name','state','speed','noise']].values.tolist())
o=C[C.age>=30]; say('closed>=30yr',len(o),o.sinking.sum(),o.speed.median(),spreadout(o,lambda q:q.speed.median()))
say('median CI',spreadout(C,lambda q:q.speed.median()))
say('depth range',use.depth.min(),use.depth.max(),use.depth.median(),'acres',C.acres.min(),C.acres.median(),C.acres.max(),'outline acres sum',C.outline_acres.sum())
tests(use,'NEW')
al=pd.read_csv(DATA/'part3_new_and_pilot.csv'); al=al[~al.id.isin(OPEN)]; tests(al,'NEW AND PILOT')
for lab,q in (('dry',use[use.wet==0]),('wet',use[use.wet==1]),('sure outlines',use[~use.less_sure]),('maps depth',use[use.depth_from=='maps']),('strong',use[use.good_share>=.6]),('unsure too',C[C.depth>0]),('no work',use[~use.id.isin(WORK)]),('open sites kept',pd.read_csv(DATA/'part3_national_sites.csv').query('usable and id!=53'))):
    lo,hi=spreadout(q,rho,1000); say('check',lab,len(q),round(rho(q),2),lo.round(2),hi.round(2))
lo,hi=spreadout(use,rho,1000,by='state'); say('states',lo,hi)
for c in ('tons_per_acre','tons_traced'):
    f=lambda q:rho(q,c); lo,hi=spreadout(C,f,1000); say(c,round(f(C),2),lo.round(2),hi.round(2))
# part 4
S=pd.read_csv(DATA/'part4_inside_landfills.csv'); S=S[~S.id.isin(OPEN)]; H=pd.read_csv(DATA/'part4_halves.csv'); H=H[~H.id.isin(OPEN)].copy()
g=np.random.default_rng(1)
def mid(v,f=np.median,n=4000):
    v=np.asarray(v,float); v=v[np.isfinite(v)]; b=[f(v[g.integers(0,len(v),len(v))]) for _ in range(n)]; return round(float(f(v)),3),np.percentile(b,[2.5,97.5]).round(3).tolist()
say('inside',len(S),'pos',(S.r>0).sum(),mid(S.r),'core',mid(S.r_core),S.r_core.notna().sum(),'edge',mid(S.r_edge),(S.r_edge>0).sum(),S.r_edge.notna().sum(),'b',mid(S.b),S.b.notna().sum(),'strong',(S.r>.5).mean())
for c in ('dry','wet'): say(c,mid(S[S.climate==c].r),(S.climate==c).sum())
H['change']=H.v2-H.v1; st=H[H.speed>3*H.noise].copy(); st['pct']=100*st.change/st.v1.where(st.v1>1)
say('halves',len(H),mid(H.change),'slower',(H.change<0).mean(),'ground',mid(H.ground),'clearly slower',(H.change<-2*H.dnoise).sum(),'faster',(H.change>2*H.dnoise).sum(),'pct',mid(st.pct.dropna()),st.pct.notna().sum(),'apart',(st.m2-st.m1).median())
st['from_close']=st.closed+.5; st['from_waste']=(st.opened.where(st.opened<st.closed)+st.closed+1)/2
for c in ('from_waste','from_close'):
    q=st.dropna(subset=[c]); q=q[(q.m1-q[c]>1)]; x=(q.v1+q.v2)/2*np.log((q.m2-q[c])/(q.m1-q[c])); w=1/(q.dnoise**2+(.15*q.speed)**2); xy,xx=(w*x*(q.v1-q.v2)).to_numpy(),(w*x*x).to_numpy(); say('p',c,mid(np.arange(len(q)),lambda j:xy[j.astype(int)].sum()/xx[j.astype(int)].sum()),len(q))
# part 5
O=pd.read_csv(DATA/'part5_other_side.csv'); O=O[~O.id.isin(OPEN)]; tried=len(O); O=O[O.why2.isna()].copy(); f=lambda q:spearmanr(q.speed,q.speed2)[0]; lo,hi=spreadout(O,f); say('other side',len(O),'tried',tried,round(f(O),3),lo,hi)
q=O[O.speed>3*O.noise]; say('ratio',mid(q.speed2/q.speed),'both sinking',((O.speed>2*O.noise)&(O.speed2>2*O.noise2)).sum()); k=np.radians(39); say('down',((O.speed+O.speed2)/2/np.cos(k)).median(),'side',((O.speed-O.speed2).abs()/2/np.sin(k)).median(),'pearson',np.corrcoef(O.speed,O.speed2)[0,1])
L=pd.read_csv(DATA/'part5_laser_check.csv'); L18=L[L.id!=53]; r2=lambda q:spearmanr(q.speed,q.lidar)[0]
for lab,z in (('19',L),('18 without Azusa',L18),('no documented work',L[~L.id.isin([53,1791,802,213,12102])]),('no work seen or documented',L[~L.id.isin(OPEN+WORK)])):
    lo,hi=spreadout(z,r2,4000); say('lidar',lab,len(z),round(r2(z),2),lo.round(2),hi.round(2),'lower',(z.lidar>0).sum(),'med',round(z.lidar.median(),1),round((1.3*z.speed).median(),1))
# compression ratio C = v t ln10 / H, mean waste age, vertical = 1.3 LOS
u=use[use.waste_age>0].copy(); u['C']=1.3*u.speed/1000*u.waste_age*np.log(10)/u.depth; say('C',len(u),mid(u.C),'IQR',u.C.quantile([.25,.75]).round(3).tolist(),'10-90',u.C.quantile([.1,.9]).round(3).tolist(),'in .02-.34',((u.C>=.02)&(u.C<=.34)).mean(),((u.C>=.03)&(u.C<=.34)).mean(),((u.C>=.014)&(u.C<=.34)).mean())

Q=C[~C.id.isin(WORK)]; say('WORK',C.id.isin(WORK).sum(),'no work',len(Q),Q.sinking.sum(),round(Q.speed.median(),2),spreadout(Q,lambda q:q.speed.median()),'work median',round(C[C.id.isin(WORK)].speed.median(),2))
q=S[~S.id.isin(WORK)]; say('inside no work',len(q),mid(q.r),(q.r>0).sum(),mid(q.r_edge),mid(q.b)); q=H[~H.id.isin(WORK)]; say('halves no work',len(q),mid(q.change)); q=st[~st.id.isin(WORK)]; say('pct no work',mid(q.pct.dropna())); q=q.dropna(subset=['from_waste']); q=q[(q.m1-q.from_waste>1)]; x=(q.v1+q.v2)/2*np.log((q.m2-q.from_waste)/(q.m1-q.from_waste)); w=1/(q.dnoise**2+(.15*q.speed)**2); xy,xx=(w*x*(q.v1-q.v2)).to_numpy(),(w*x*x).to_numpy(); say('p no work',mid(np.arange(len(q)),lambda j:xy[j.astype(int)].sum()/xx[j.astype(int)].sum()),len(q))
B=pd.read_csv(DATA/'part6_laser_inside.csv'); B['work']=B.id.isin(WORK)
for lab,z in (('all',B),('no work',B[~B.work])): say('laser inside',lab,z.inside.notna().sum(),(z.inside>0).sum(),mid(z.inside),'edge',mid(z.same_edge),(z.same_edge>0).sum())
F=pd.read_csv(DATA/'part6_false_alarms.csv'); F=F[~F.id.isin(OPEN)]; say('false',len(F),F.places.sum(),mid(F.called_sinking,np.mean),mid(F.called_rising,np.mean),'ground',mid(F.middle))
M=pd.read_csv(DATA/'part7_second_map.csv'); tot=M[~M.id.isin(OPEN)]; M=tot.dropna(subset=['theirs','noise2']); f=lambda q:spearmanr(q.ours,q.theirs)[0]; lo,hi=spreadout(M,f,4000); s3=M[M.speed>3*M.noise]; say('second map',len(M),'of',len(tot),round(f(M),2),lo,hi,'ratio',mid(s3.theirs/s3.ours),'med',M.ours.median(),M.theirs.median(),'sinking',(M.theirs>0).sum(),'clear',(M.theirs>2*M.noise2).sum())
um=u[u.depth_from=='maps']; say('C maps only',len(um),mid(um.C))

u=use; say('waste age median',round(u[u.waste_age>0].waste_age.median(),1),'thick spread 16-84',np.exp(np.log(u.depth).std()),'C spread',np.exp(np.log((1.3*u.speed/1000*u.waste_age*np.log(10)/u.depth)[(u.waste_age>0)&(u.speed>0)]).std()))

# Landfills without surface work, by the photos and by the Landsat rule
s=pd.read_csv(DATA/'part6_sites_with_history.csv'); s=s[~s.id.isin(OPEN)]
for lab,z in (('no work by the Landsat rule',s[~s.work_in_radar_years]),('no work by either method',s[~s.work_in_radar_years&~s.id.isin(WORK)])):
    k=z[z.usable&z.depth.notna()]; lo,hi=spreadout(k,rho,4000); say(lab,len(z),'sinking',z.sinking.sum(),'median',round(z.speed.median(),1),'thickness link',round(rho(k),2),lo.round(2),hi.round(2),len(k))
# ---- signal against noise, and the eight sites measured in early trials (Table S3 of the supplement)
_a=pd.read_csv(DATA/'part3_national_sites.csv'); _a=_a[_a.clean&~_a.id.isin([int(k) for k in OPEN])]; _k=_a.speed/_a.noise; _o=_a.age>=30
say('rate / noise: median',round(_k.median(),1),'closed 30+ years: above 3 times',int((_k[_o]>3).sum()),'above 4 times',int((_k[_o]>4).sum()),'of',int(_o.sum()))
_t=pd.read_csv(DATA/'part0a_early_trial_circles.csv'); _d=_t[_t.outcome!='in the sample']; say('with the 4 dropped trial sites',int((_k>2).sum()+(_d.trial_rate>2*_d.trial_noise).sum()),'of',len(_a)+len(_d),'clearly sinking')
(HERE.parent/'results'/'all_numbers.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
