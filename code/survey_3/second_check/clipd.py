"""list D: groups of points that the blind clipping threw out (a deep dip could hide there): time, number, mean level in my curve and in K2SFF"""
from twod import *
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,cl=EP[no]
    for c in sorted(set(cl)):
        q=[q for q in pickle.load(open(f'{B}out/Q_{e}.pkl','rb')) if q.c==c][0]; r=clean(q,[(t,.2) for t in TIMES[no]]); S=sff_campaign(e,c,CH[str(e)][str(c)]); rs_=clean(S,[(t,.2) for t in TIMES[no]]); i=np.where(~q.good)[0]; g=np.split(i,np.where(np.diff(i)>3)[0]+1) if len(i) else []; s=[]
        for a in g:
            if len(a)<3: continue
            m=(S.t>q.t[a[0]]-.01)&(S.t<q.t[a[-1]]+.01); s.append(f"{q.t[a].mean():.2f}(n{len(a)}, {np.median(r[a])*1e6:.0f}, K2SFF {np.median(rs_[m])*1e6 if m.any() else np.nan:.0f})")
        sg=1.4826*np.median(np.abs(r[q.good]-np.median(r[q.good]))); print(f"#{no} C{c}: point scatter {sg*1e6:.0f} ppm, thrown out {len(i)}; groups of 3 or more: "+'; '.join(s),flush=True)
