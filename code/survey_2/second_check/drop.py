"""significance without the 1, 2 and 3 most helpful dips (own and K2SFF); and K2SFF at shorter durations"""
import sys, run_sig as rs
from run_sig import *
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
for no in [int(x) for x in sys.argv[1:]]:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e and x.no!=no]+EX.get(e,[]); s=f'#{no} '
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    for lab,qs in (('own',own),('sff',S)):
        L=lcset(qs,dur,oth) if oth else lcset(qs,dur); a=stats(L,P,T0,dur,300); ev=dips(L,P,T0+a['off'],a['rand_std']); x=np.array([v[3] for v in ev]); g=np.array([v[4] for v in ev]); o=np.argsort(-x/g**2); s+=f' {lab}: all {a["zcal"]:.1f}s;'+' '.join(' drop%d %.0f+-%.0f (%.1fs)'%(n,*(np.array(wmean(np.delete(x,o[:n]),np.delete(g,o[:n])))*1e6),np.divide(*wmean(np.delete(x,o[:n]),np.delete(g,o[:n])))) for n in (1,2,3) if n<len(x))
        t=[]
        for f in (0.5,0.75,1.0):
            L=lcset(qs,dur*f,oth) if oth else lcset(qs,dur*f); b=stats(L,P,T0,dur*f,0); t.append(f'{dur*f*24:.1f}h {f0(b["depth"])}+-{f0(b["err"])}({b["sig"]:.1f}s)')
        s+=' | dur '+' '.join(t)+' ||'
    print(s,flush=True)
