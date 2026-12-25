import sys,os,pickle; sys.path.insert(0,'/home/claude/marion/k2/code'); import pix,npld,numpy as np
def run(e,it=None,neigh=()):
    x=pix.q[pix.q.epic==e].sort_values('it'); y=(x[x.it==it] if it is not None else x[x.kind=='multi']).iloc[0]; eph=[(y.P,y.T0,y.dur)]+[(p.P,p.T0,p.dur) for p in x[(x.it!=y.it)&(x.S>7)&(x.kind=='multi')].itertuples()]; R=[]
    for c in str(y.camps).split('/'):
        a,dd=pix.sky(e,c); r=npld.prepare(e,int(c),a,dd)
        if r is None: print(e,c,'pixels or EVEREST file missing'); continue
        v=npld.test(r,eph,neigh); print(f"{e} C{c} P={y.P:.4f} EV S/N {y.S:.1f} ({y.depth*1e6:.0f} ppm) | "+npld.text(v),flush=True); R.append((c,v)); pickle.dump(v,open(pix.post.O+f'pix/n_{e}_{c}_{y.P:.3f}.pkl','wb'))
    return y,R
if __name__=='__main__':
    for a in sys.argv[1:]: run(int(a.split(':')[0]),int(a.split(':')[1]) if ':' in a else None)
