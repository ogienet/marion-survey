"""raw sums (no correction), pointing and sky around each dip"""
from curves import *
sys.modules['__main__'].Cv=Cv
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from see import flat
def go(i,extra=(),W=None):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); X=list(l.tt)+list(extra); fig,ax=plt.subplots(5,len(X),figsize=(6.2*len(X),13),squeeze=False); W=W or max(1.2,2.5*l.dur)
    for a,x in zip(ax.T,X):
        c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; o=load(l.e,c); roll(o); q=R[c]['PLD']; w=np.abs(q.t-x)<W; h=(q.t[w]-x)*24; g=q.good[w]
        y=q.y[w]; p=np.polyfit(h,y,1); a[0].plot(h,(y-np.median(y))*1e6,'k.-',lw=.5,ms=4); a[0].set_title(f'{i} {l.e} C{c} {x:.2f}: raw sum (ppm)',fontsize=9)
        for s,col in ((o.s,'tab:blue'),(o.b,'tab:orange')): v=s[q.idx][w]; a[1].plot(h,v-np.median(v),'.-',c=col,lw=.5,ms=4)
        a[1].set_title('pointing along (blue) / across the roll arc, px',fontsize=9)
        f=flat(q)[w]; a[2].plot(h[g],f[g]*1e6,'k.',ms=5); a[2].plot(h[~g],f[~g]*1e6,'rx',ms=5); a[2].set_ylim(-1.3*np.percentile(-f[g],99.5)*1e6-20,1.4*np.percentile(f[g],98)*1e6+40); a[2].set_title('own PLD curve',fontsize=9)
        for n,k in enumerate(('EVE','SFF')):
            r=R[c][k]; ww=np.abs(r.t-x)<W; a[2].plot((r.t[ww]-x)*24,np.clip(flat(r)[ww],-2e-3,2e-3)*1e6,'.',c=('tab:blue','tab:red')[n],ms=2.5,alpha=.6)
        allt=np.where(np.isfinite(o.t),o.t,-1); ww=np.abs(allt-x)<W; b=o.bkg[ww]; a[3].plot((allt[ww]-x)*24,b-np.nanmedian(b),'.-',c='k',lw=.5,ms=3); fb=np.nanmedian(np.where(o.val,o.fb,np.nan)[ww].reshape(ww.sum(),-1),1); a[3].plot((allt[ww]-x)*24,fb-np.nanmedian(fb),'.-',c='tab:purple',lw=.5,ms=3); a[3].set_title('faint pixels (black), pipeline sky (purple), e/s/px',fontsize=9)
        Q=o.q[ww]; a[4].plot((allt[ww]-x)*24,(Q&THR>0)*1.,'b|',ms=12); a[4].plot((allt[ww]-x)*24,(Q&ROLLB>0)*.8,'g|',ms=12); a[4].plot((allt[ww]-x)*24,((Q&BAD&~THR)>0)*.6,'r|',ms=12); a[4].plot((allt[ww]-x)*24,((Q&(1024|2048|128|8192))>0)*.4,'m|',ms=12); a[4].set_ylim(.2,1.2); a[4].set_title('flags: thruster 1.0 blue, rolling band .8, bad .6 red, cosmic/other .4',fontsize=9)
        for b in a: b.axvspan(-l.dur*12,l.dur*12,color='orange',alpha=.15); b.set_xlim(-W*24,W*24); b.tick_params(labelsize=7)
    plt.tight_layout(); plt.savefig(f'{B}plots/raw_{i}.png',dpi=52); plt.close()
if __name__=='__main__':
    for a in sys.argv[1:]: v=a.split(':'); go(int(v[0]),[float(x) for x in v[1].split(',')] if len(v)>1 else ())
