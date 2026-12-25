# is the same clock (1:1, 2:1, 1:2) on any other K2 star? (a) all red dwarfs of the survey in the same campaigns, folded at the candidate's own ephemeris; (b) every published K2 list with periods
import sys,numpy as np,pandas as pd,pickle; sys.path.insert(0,'/home/claude/marion/k2/code'); sys.path.insert(0,'/home/claude/marion/k2/pkg'); import top; from tpfvet import tmpl; EXP=0.0204335981
def fold_all(P,T0,du,camps,own,facs=(1.,0.5,2.)):
    """S/N of a dip at the candidate's times in every other star of the campaigns"""
    D=top.data(); out=[]; import run_k2 as R
    for d in D.f:
        c=int(d['camp'])
        if c not in camps: continue
        m=len(d['tref']); x=2*np.arange(m)/(m-1.)-1
        for i,e in enumerate(d['epic']):
            q=d['tc'][i]; t=d['tref']+q[0]+q[1]*x+q[2]*x*x+q[3]*x**3; r,w=R.Data.dec(d['fE'][i],d['sE'][i],d['cE'][i],d['bE'][i])
            if (w>0).sum()<300: r,w=R.Data.dec(d['fS'][i],d['sS'][i],d['cS'][i],d['bS'][i])
            s1=1/np.sqrt(np.maximum(w,1e-12)); r=np.clip(r,-1e9,4*s1); row=[int(e),c]
            for f in facs:
                Q=P*f; k=tmpl((t-T0+Q/2)%Q-Q/2,du); g=(k>0)&(w>0); D_=(k[g]**2*w[g]).sum(); row+=[(-(k[g]*r[g]*w[g]).sum()/np.sqrt(D_)) if D_>0 else 0.,(-(k[g]*r[g]*w[g]).sum()/D_) if D_>0 else 0.]
            out.append(row)
    return pd.DataFrame(out,columns=['epic','camp','S1','d1','Sh','dh','S2','d2'])
if __name__=='__main__':
    S=pd.read_parquet('/home/claude/marion/k2/data/sample_k2.parquet').set_index('epic'); L=[l.split() for l in open('/home/claude/marion/k2/data/groups.txt') if l.strip()]
    for a in sys.argv[1:]:
        e=int(a)
        for s in top.signals(e,[float(l[2]) for l in L if int(l[1])==e]):
            o=fold_all(s['P'],s['T0'],s['dur'],s['camps'],e); n=o.epic.nunique(); g=o.groupby('epic').agg(S1=('S1',lambda v:np.sqrt(np.sum(np.sign(v)*v**2)) if np.sum(np.sign(v)*v**2)>0 else 0),Sh=('Sh','max'),S2=('S2','max')); me=g.loc[e]; sd=1.4826*np.median(np.abs(o.S1-np.median(o.S1))); z=g.drop(e); sep=lambda q:np.hypot((S.ra[q]-S.ra[e])*np.cos(np.radians(S.dec[e])),S.dec[q]-S.dec[e])*3600
            print(f"{e} P {s['P']:.5f} campaigns {s['camps']}: {n} red dwarfs folded; this star {me.S1:.1f}; width of the others {sd:.2f}; others above 5: "+(' ; '.join(f"{q} S {v.S1:.1f} at {sep(q):.0f} arcsec" for q,v in z[z.S1>5].sort_values('S1',ascending=False).head(8).iterrows()) or 'none'),flush=True)
            near=z.assign(sep=[sep(q) for q in z.index]).sort_values('sep').head(3); print('    nearest survey stars: '+'; '.join(f"{q} {v.sep:.0f} arcsec S {v.S1:.1f}" for q,v in near.iterrows()),flush=True)
