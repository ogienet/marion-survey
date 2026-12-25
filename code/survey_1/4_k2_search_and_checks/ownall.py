# independent light curve from the raw pixels for every good unlisted signal (whole aperture only), saved for later use
import sys,os,pickle,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import cand,loc,post,pandas as pd,numpy as np
os.makedirs(post.O+'own',exist_ok=True); smin=float(sys.argv[1]) if len(sys.argv)>1 else 7.; nmax=int(sys.argv[2]) if len(sys.argv)>2 else 60
s,I,q=cand.table('real',smin); x=q[q.pass1&(q.known=='')].sort_values('sc',ascending=False); stars=list(dict.fromkeys(x.epic))[:nmax]; print(len(stars),'stars',flush=True)
for e in stars:
    y=q[(q.epic==e)&(q.kind=='multi')&(q.S>6)].sort_values('it'); m=x[x.epic==e].iloc[0]; ephs=[(m.P,m.T0,m.dur)]+[(p.P,p.T0,p.dur) for p in y.itertuples() if p.it!=m.it and p.sc>6.3]
    for c in str(m.camps).split('/'):
        f=post.O+f'own/{e}_{c}.pkl'
        if os.path.exists(f): continue
        t0=time.time()
        try: o=loc.check(e,int(c),s.loc[e],ephs,halves=False,verbose=False)
        except Exception as z: print(e,c,type(z).__name__,z,flush=True); continue
        if o is None: print(e,c,'no star in stamp',flush=True); continue
        o['ephs']=ephs; a=o['reg']['all']; r=[]
        for k in range(len(ephs)): v=loc.measure(o['t'],o['z'],o['used'],[ephs[k]]); r.append(None if v is None else (ephs[k][0],v[0],v[1],v[3]))
        o['sig']=r; pickle.dump(o,open(f,'wb')); print(f"{e} C{c} Kp{s.Kp[e]:.1f} noise {a['noise']*1e6:.0f} (EV {m.sig*1e6:.0f}) | "+' ; '.join(f"P {v[0]:.4f} own {v[1]*1e6:.0f}+-{v[2]*1e6:.0f} = {v[1]/v[2]:.1f}" for v in r if v)+f" | EV S {m.S:.1f} depth {m.depth*1e6:.0f} | {time.time()-t0:.0f} s",flush=True)
print('OWNDONE',flush=True)
