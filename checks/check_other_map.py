exec(open('check_main_numbers.py').read().split("n=pd.read_csv('")[0]);import pandas as pd
IDS=[636,1167,53,653,1406,1239,1537];T=pd.read_csv('../data/part7_second_map.csv');T=T[~T.id.isin(IDS)];q=T.dropna(subset=['theirs','noise2']).merge(pd.read_csv('../data/part3_national_sites.csv')[['id','outline_acres','good_share','frame','lat','lon','depth','usable','waste_age']],on='id');q=q[q.speed>3*q.noise].copy();q['ratio']=q.theirs/q.ours
for k in ('ours','outline_acres','share2','closed','good_share','lat','lon','noise2'):
    print(k,'rho with ratio %.2f'%sp(q[k],q.ratio),'terciles',[ (round(q.loc[i,k].median(),1),round(q.loc[i,'ratio'].median(),2)) for i in np.array_split(q.sort_values(k).index,3)])
print(q.groupby('climate').ratio.agg(['size','median']));print('climate CI',ci(q[q.climate=='wet'],lambda k:k.ratio.median()),ci(q[q.climate=='dry'],lambda k:k.ratio.median()))
print(q.groupby('state').ratio.agg(['size','median']).sort_values('size').tail(8))
# difference constant or proportional? robust line
from scipy.stats import theilslopes
print('theil theirs~ours',theilslopes(q.theirs,q.ours),'diff med',(q.ours-q.theirs).median())
q0=q[q.usable];print('their depth corr',ci(q0,lambda k:sp(k.depth,k.theirs)),'ours same sites',ci(q0,lambda k:sp(k.depth,k.ours)),len(q0))
z=q0[q0.waste_age>0];print('C_LT theirs',(z.theirs/1000*z.waste_age*np.log(10)/z.depth).median(),'ours same',(z.ours/1000*z.waste_age*np.log(10)/z.depth).median())
print(q.sort_values('ratio')[['name','state','ours','theirs','noise2','share2','outline_acres','ratio']].round(2).to_string())
o=q[q.closed<=1996];print('30yr closed subset',len(o),(o.theirs>0).sum(),(o.theirs>2*o.noise2).sum(),o.theirs.median())
# unmeasured
L=pd.read_csv('../data/part5_laser_check.csv');m=L.merge(T[['id','theirs','ours']],on='id').dropna(subset=['theirs']);print('laser v both',len(m),m[['name','lidar','ours','theirs']].round(1).to_string())
print('usable share against ratio',ci(q,lambda k:sp(k.good_share,k.ratio)));print('outline area against ratio',ci(q,lambda k:sp(k.outline_acres,k.ratio)))
