"""final numbers per line with every other listed clock and every strong unlisted clock of the same star cut out: simple aperture curve and K2SFF (the best-weight curve is in pl2_*.pkl)"""
import run_sig as rs
from run_sig import *
from place2 import EX
import pickle
for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]+EX.get(e,[]); res={}
        for lab,qs in (('own',own),('sff',S)):
            L=lcset(qs,dur,oth) if oth else lcset(qs,dur); a=stats(L,P,T0,dur,0); Tb=T0+a['off']; g=grp(dips(L,P,Tb,max(1.0,a['err']/a['ferr']))); h=clock_fast(L,P,Tb+P/2); res[lab]={k:a[k] for k in a if k!='N'}; res[lab].update(oe=g['oe'],npos=g['npos'],n=g['n'],half=float(h[0][0]),camp=g['camp'])
        G=gaia_px(own[0].o,e,EPOCH[cs[0]]); nb=G[(G.sep>0)&(G.sep<25)].sort_values('sep'); res['nb']=[(round(float(a),1),round(float(b-G.phot_g_mean_mag[0]),1)) for a,b in zip(nb.sep,nb.phot_g_mean_mag)]; res['ruwe']=float(G.ruwe[0]) if np.isfinite(G.ruwe[0]) else None; res['G']=float(G.phot_g_mean_mag[0])
        pickle.dump(res,open(f"{B}out/col{r.no}.pkl",'wb')); print(r.no,e,'own %.0f+-%.0f (%.1f) sff %.0f+-%.0f (%.1f)'%(res['own']['depth']*1e6,res['own']['err']*1e6,res['own']['sig'],res['sff']['depth']*1e6,res['sff']['err']*1e6,res['sff']['sig']),'ruwe',res['ruwe'],'nb',res['nb'][:8],flush=True)
