"""list B: the depth of every dip in many versions of my own curve: aperture radius, trend step, strength of the pixel-share or roll correction.  usage: robust.py no ..."""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
def ver_pld(o,e,ch,r,dt,l1,l2,ts,c=0):
    ap=aperture(o,*ch['cen'],r); g=o.g0; t=o.t[g]; y=np.nansum(o.g[g]*ap,axis=(1,2)); med=np.median(y); y=y/med-1; A1,A2=pld.regress(o,ap,g,5,16); S=spline_basis(t,dt); q=Camp(); q.c=c; q.t=t; q.y=y; q.A=np.hstack([S,A1,A2]); q.pen=np.r_[np.zeros(S.shape[1]),np.full(A1.shape[1],l1),np.full(A2.shape[1],l2)]; q.good,q.sg,_=pld.clip(y,q.A,q.pen,DN.get(int(e),4.5)); return regood(q,ts)
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,c=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; ts=TIMES[no]; tc=[b[2] for b in R['dips']]; cut=CB.get(no,[]); ch=CH[str(e)][str(c)]; o=load_tpf(e,c); roll_pos(o); sat=len(satcols(o))>0; print(f"#{no} {e} length {H} h")
    def show_(lab,l):
        z,s,ok=strength(l,ts); v=[]
        for t in tc: i=int(round((t-l.tc[0])/l.step)); v.append((-l.N[i]/l.D[i],z[i]) if np.isfinite(z[i]) else (np.nan,np.nan))
        return ' | '.join(f"{a*1e6:.0f}({b:.1f})" if np.isfinite(b) else '-' for a,b in v)
    for lab,vs in (('pixel shares, radius',[(r,1.0,.01,.1) for r in ((102.1,102.6,103.2,104.0) if sat else (1.45,1.7,2.1,2.6,3.2,4.0))]),('trend step',[(None,d,.01,.1) for d in (.6,1.,1.5,2.5)]),('correction strength',[(None,1.0,a,b) for a,b in ((1e-2,1e-1),(1e-1,1.),(1.,10.),(10.,100.))])):
        s=[]
        for r,dt,l1,l2 in vs:
            r_=r or (2.1 if not sat else 102.6)
            if aperture(o,*ch['cen'],r_).sum()<4: continue
            q=ver_pld(o,e,ch,r_,dt,l1,l2,ts); s.append(f"{r if r else (dt if lab=='trend step' else l1)}: {show_('',pld.pset([q],H/24,cut or None)[0])}")
        print('   '+lab+'  '+' ; '.join(s),flush=True)
    s=[]
    for r in ((102.1,102.6,103.2) if sat else (1.7,2.1,2.6,3.2)):
        for dt,win,deg in ((1.,3.,5),(1.5,8.,4)): q=regood(own_campaign(e,c,ch,r=r,dt=dt,win=win,deg=deg,o=o),ts); s.append(f"r{r} win{win:.0f}: {show_('',lcset([q],H/24,cut or None)[0])}")
    print('   roll model  '+' ; '.join(s),flush=True)
