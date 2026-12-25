"""half-phase test repeated with realistic dip lengths (the listed length can be far too short): depth half a period away, in units of the scatter at the other phases of the same period, in the three curves"""
import run_sig as rs, pld, pickle
from run_sig import *
EXc={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+"out/extra.json")).items()}; st=pickle.load(open(B+'out/stars.pkl','rb')); out={}
no_=[601, 602, 603, 605, 606, 607, 609, 610, 614, 615, 616, 617, 618, 619, 620, 621, 622, 623, 624, 625, 626, 627, 628, 629, 630, 631, 632, 634, 635, 636, 637, 638, 640, 641, 642]
for no in no_:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; j=[x.no for x in rows].index(no); oth=others(sigs,j,EXc.get(e,[])); t=pickle.load(open(f'{B}out/t{no}.pkl','rb')); P0,T0=sigs[j][:2]; zb,P,sh,_=t['pbest']; cs=camps(r); ch=CH[str(e)]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    P=P0; res={}; tm=st[no]['tmax']; Ls=sorted(set([round(r.dur_h,1)]+[round(tm*f,1) for f in (0.6,1.0,1.3)])); s=f'#{no} P {P0}:'; best={}
    for nm,f in (('PLD',lambda h:pld.pset(Q,h/24,oth or None)),('roll',lambda h:lcset(own,h/24,oth or None)),('K2SFF',lambda h:lcset(S,h/24,oth or None))):
        q=[]
        for h in Ls:
            L=f(h); w=max(h/24,0.05); ph=np.arange(1.3*w,P-1.3*w,max(w/4,0.01)); ph=ph[np.abs(ph-P/2)>1.3*w]
            if len(ph)<6: continue
            al=clock_fast(L,P,T0+ph)[0]; al=al[np.isfinite(al)]; er=np.std(al); m=np.mean(al); a=clock_fast(L,P,T0)[0][0]; hh=clock_fast(L,P,T0+P/2)[0][0]; q.append((h,a,hh,er,a/er,hh/er))
        res[nm]=q; b=max(q,key=lambda x:x[5]) if q else (0,)*6; best[nm]=b[5]; s+=f" {nm} "+' '.join(f"{x[0]}h:{f0(x[2])}({x[5]:.1f}s; clock {f0(x[1])} {x[4]:.1f}s)" for x in q)+' |'
    out[no]=res; n3=sum(v>=3 for v in best.values()); flag='  <<<<' if n3>=2 else ('  <' if n3==1 else ''); print((s if n3 else f"#{no}: strongest half-phase dip at any length: "+' '.join(f'{k} {v:.1f}s' for k,v in best.items()))+flag,flush=True)
pickle.dump(out,open(B+'out/half2.pkl','wb'))
