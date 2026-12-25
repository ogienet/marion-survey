# are the transits locked to the 6-hour thruster cycle? time from each transit to the last thruster firing flagged by the pipeline, and pointing at mid-transit
import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K,post,numpy as np
from collections import OrderedDict
def roll(e,c,P,T0,du):
    a,h0,h1=K.pdc(e,c); t=a['TIME'].astype('f8'); q=a['SAP_QUALITY'].astype('i8'); g=np.isfinite(t)&(t>0); th=t[g&((q&(1<<20))!=0)]; x=a['POS_CORR1'].astype('f8'); y=a['POS_CORR2'].astype('f8'); n=np.arange(np.ceil((t[g].min()-T0)/P),np.floor((t[g].max()-T0)/P)+1); tc=T0+n*P; out=[]
    for z in tc:
        l=th[th<=z]; u=th[th>z]; i=np.where(g)[0][np.argmin(np.abs(t[g]-z))]
        if abs(t[i]-z)>0.03: out.append((np.nan,)*3); continue
        out.append(((z-l[-1])*24 if len(l) else np.nan,(u[0]-z)*24 if len(u) else np.nan,int(q[i]&(1<<20)!=0)))
    return tc,np.array(out),len(th),np.median(np.diff(th))*24,(x,y,t,g)
if __name__=='__main__':
    I,s=post.load('real'); 
    for a in sys.argv[1:]:
        e=int(a.split(':')[0]); r=s[(s.epic==e)&(s.kind=='multi')&(s.S>6.5)].sort_values('it')
        for w in r.itertuples():
            for c in str(w.camps).split('/'):
                tc,o,n,md,_=roll(e,int(c),w.P,w.T0,w.dur); f=o[:,0]; ph=2*np.pi*f/5.884; ph=ph[np.isfinite(ph)]; R=np.hypot(np.cos(ph).sum(),np.sin(ph).sum())/max(len(ph),1); print(f"{e} C{c} P={w.P:.4f} = {w.P/0.245167:.3f} rolls; {n} firings, spacing {md:.2f} h; hours since last firing at each transit: "+' '.join(f'{v:.1f}' for v in f)+f"; concentration {R:.2f} (random would give about {0.89/np.sqrt(max(len(ph),1)):.2f})",flush=True)
