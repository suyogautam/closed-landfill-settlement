from lib import *
import sys;sys.argv=['x']
src=open('model.py').read().split("pickle.dump")[0].split("for nm,a in {'C only'")[0]
exec(src)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':8,'font.family':'sans-serif','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
n=300
I0=[inside(0,0,0) for _ in range(1)];I1=[inside(36,2,0) for _ in range(n)];I2=[inside(36,2,.7) for _ in range(n)]
m=lambda I:np.array([np.nanmedian(x[:,0]) for x in I])
print('step2 inside',summ(np.vstack(I1)));full=np.vstack(I2)
ss=np.array([summ(x) for x in I2]);print('FULL med',np.median(ss,0).round(2),'\n 2.5',np.percentile(ss,2.5,0).round(2),'\n97.5',np.percentile(ss,97.5,0).round(2));print('corr sites pos',(ss[:,4]*len(sites)).mean())
blue,org,gr='#0072B2','#D55E00','#555555'
F,(a,b,c)=plt.subplots(1,3,figsize=(7.4,2.75),layout='constrained')
q=lambda x:np.percentile(x,[2.5,50,97.5])
def cross(x,y,col,lab,mk,f=True):
    x,y=q(x),q(y);a.errorbar(x[1],y[1],xerr=[[x[1]-x[0]],[x[2]-x[1]]],yerr=[[y[1]-y[0]],[y[2]-y[1]]],fmt=mk,color=col,ms=5.5,lw=1.1,capsize=2,label=lab,mfc=col if f else 'w')
cross(np.ones(3),B['C'][:,0],org,r'Random $C_{\mathrm{LT}}$ only','s')
cross(m(I2),B['full'][:,0],blue,'Full model','o')
a.errorbar(.65,.28,xerr=[[.07],[.08]],yerr=[[.22],[.20]],fmt='D',color='k',ms=5,lw=1.1,capsize=2,mfc='w',label='Measured')
a.set(xlim=(.45,1.04),ylim=(0,.92),xlabel='Correlation inside landfills (median)',ylabel='Correlation between landfills',title='(a)');a.legend(frameon=False,loc='upper left',fontsize=7)
sg=np.arange(0,121,10);res=[]
for x in sg:
    bb=[]
    for S in sites:
        o=S['ok'];T=np.nan_to_num(np.clip(S['T'],0,None));bb.append(est(S['T'][o],(blur(S,T,x)*np.nanmedian(S['v'])/max(np.median(T[o]),1e-3))[o]))
    res.append(np.nanmedian(bb))
b.axhspan(.67,.82,color='0.87',lw=0);b.axhline(.75,color='k',lw=1);b.text(1,.76,'Measured',va='bottom',fontsize=7)
b.axvspan(110,190,color=blue,alpha=.15,lw=0);b.text(150,1.075,'Radar\nwindow',ha='center',va='top',fontsize=7,color=blue)
b.plot(sg*np.sqrt(12),res,color=org,lw=1.6);b.text(255,.70,'True $b$ = 1,\nblur only',color=org,fontsize=7,ha='left',va='center') if 0 else b.annotate('True $b$ = 1,\nblur only',(215,np.interp(215,sg*np.sqrt(12),res)),(238,.93),fontsize=7,color=org)
b.set(xlim=(0,400),ylim=(.5,1.08),xlabel='Averaging width (m)',ylabel='Apparent exponent $b$',title='(b)')
print('blur curve',dict(zip((sg*np.sqrt(12)).round(),np.round(res,3))),'at110',np.interp(110,sg*3.464,res),'at125',np.interp(125,sg*3.464,res),'190',np.interp(190,sg*3.464,res))
bins=np.linspace(-1,1,21);c.hist(data[:,0],bins,color='0.75',label='Measured');h,_=np.histogram(full[:,0],bins);c.stairs(h/n,bins,color=blue,lw=1.6,label='Full model')
c.set(xlabel='Correlation at each landfill',ylabel='Landfills',title='(c)',xlim=(-1,1.02));c.legend(frameon=False,loc='upper left',fontsize=7)
from matplotlib.ticker import MaxNLocator
c.yaxis.set_major_locator(MaxNLocator(integer=True,nbins=5));c.set_xticks([-1,-.5,0,.5,1])
F.savefig('../results/figures/Figure_6_model.pdf');F.savefig('../results/figures/Figure_6_model.png',dpi=200)
