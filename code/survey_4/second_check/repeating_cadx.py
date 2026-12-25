"""single exposures inside and next to the dips (ppm), three curves; and a rank test: is the sum carried by one or two exposures?"""
from vl import *
for no in [int(x) for x in sys.argv[1:]]:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); S=Star(e); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; print(f"#{no} {e} dur {dur*24:.1f} h, scatter of one exposure {[round(S.prep('PLD',c,R['cut'],sigs).sg*1e6) for c in S.cs]}")
    al={n:[] for n in NAMES}
    for (c,k,t,a,b,f) in R['PLD']['ev']:
        O={n:S.prep(n,c,R['cut'],sigs) for n in NAMES}; q=O['PLD'].q; w=np.where(np.abs(q.t-t)<max(dur*1.1,.09))[0]; s=[]
        for i in w:
            v=[]
            for n in NAMES:
                o=O[n]
                if o is None: v.append('-'); continue
                j=np.argmin(np.abs(o.q.t-q.t[i])); v.append(f"{o.clean[j]*1e6:.0f}"+('' if o.g[j] else 'x') if abs(o.q.t[j]-q.t[i])<.005 else '-')
            s.append(f"{(q.t[i]-t)*24:+.1f}h{'*' if abs(q.t[i]-t)<=dur/2 else ''}: "+'/'.join(v))
        print(f"  C{c} {t:.2f}: "+' '.join(s))
        for n in NAMES:
            o=O[n]
            if o is None: continue
            m=(np.abs(o.q.t-t)<=dur/2)&o.g; al[n]+=list(o.clean[m]/o.sg)
    for n in NAMES:
        x=np.sort(np.array(al[n])); 
        if len(x)<3: continue
        print(f"  {n}: {len(x)} exposures inside dips, {int((x<0).sum())} below zero, mean {x.mean():.2f} sigma, median {np.median(x):.2f}, without the two lowest {x[2:].mean():.2f}; sign test p {__import__('scipy.stats').stats.binomtest(int((x<0).sum()),len(x),.5,alternative='greater').pvalue:.1e}; rank test against the rest p {__import__('scipy.stats').stats.mannwhitneyu(x,np.concatenate([ (S.prep(n,c,R['cut'],sigs).clean/S.prep(n,c,R['cut'],sigs).sg)[S.prep(n,c,R['cut'],sigs).g&~in_dips(S.prep(n,c,R['cut'],sigs).q.t,sigs+list(R['cut']),.04)] for c in S.cs]),alternative='less').pvalue:.1e}")
