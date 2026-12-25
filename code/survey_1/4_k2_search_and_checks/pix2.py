import sys,os,pickle; sys.path.insert(0,'/home/claude/marion/k2/code'); import pix,post,phot,locdiff,k2lc as K,numpy as np
def run(e,it=None,save=True):
    x=pix.q[pix.q.epic==e].sort_values('it'); y=(x[x.it==it] if it is not None else x[x.kind=='multi']).iloc[0]; eph=[(y.P,y.T0,y.dur)]+[(p.P,p.T0,p.dur) for p in x[(x.it!=y.it)&(x.S>7)&(x.kind=='multi')].itertuples()]; R=[]
    for c in str(y.camps).split('/'):
        b=K.get(K.u_tp(e,int(c)))
        if b is None: print(e,c,'no pixel file'); continue
        d=phot.parse(b); a,dd=pix.sky(e,c); o=locdiff.residuals(d,a,dd,eph)
        if o is None: print(e,c,'no star in stamp'); continue
        v=locdiff.analyse(o,eph,hdr=d['h1']); print(f"{e} C{c} P={y.P:.4f} EV {y.S:.1f} ({y.depth*1e6:.0f} ppm) | "+locdiff.text(v),flush=True); R.append((c,v))
    return eph,R
if __name__=='__main__':
    for a in sys.argv[1:]: run(int(a.split(':')[0]),int(a.split(':')[1]) if ':' in a else None)
