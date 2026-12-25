"""depth and strength of every listed clock as a function of the box length (three curves); T0 free by +-0.03 d is NOT used here, only the listed clock; noise = same measurement at shifted clocks"""
import run_sig as rs, pld, pickle
from run_sig import *
from spec1 import star,tmax
out={}; HH=(0.2,0.3,0.4,0.6,0.8,1.0,1.3,1.7,2.2,2.8,3.6,4.6,6.0)
for r in LIST.itertuples():
    if len(sys.argv)>1 and str(r.no) not in sys.argv[1:]: continue
    e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0=r.period_d,r.t0_bkjd; oth=CUT[int(r.no)]; st=star(e,cs[0]); tm=tmax(P,st); Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; s=f"#{r.no} {e} P {P} listed {r.dur_h} h; G {st['G']:.1f} M_G {st['MG']:.1f} R {st['R']:.2f} M {st['M']:.2f} longest transit {tm:.1f} h"; res={}
    for nm,f in (('PLD',lambda h:pld.pset(Q,h/24,oth or None)),('roll',lambda h:lcset(own,h/24,oth or None)),('K2SFF',lambda h:lcset(S,h/24,oth or None))):
        v=[]
        for h in HH:
            if h/24>0.3*P: continue
            L=f(h); N=nullscan(L,P,T0,h/24); d0=N['d0'][np.isfinite(N['d0'])]; 
            if len(d0)<4: continue
            er=float(np.std(d0)); v.append((h,N['claim'][0],er,N['claim'][0]/er,N['claim'][2]))
        res[nm]=v; s+=f"\n   {nm:5s} "+' '.join(f"{a[0]}h:{f0(a[1])}({a[3]:.1f})" for a in v)
    out[int(r.no)]=dict(res=res,st=st,tm=tm); print(s,flush=True)
old=pickle.load(open(B+'out/lenscan.pkl','rb')) if os.path.exists(B+'out/lenscan.pkl') else {}; old.update(out); pickle.dump(old,open(B+'out/lenscan.pkl','wb'))
