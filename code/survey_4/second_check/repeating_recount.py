"""repair of fap.py / avg.py: the strength of the LISTED clock must be taken at the listed start time (small shifts of +-0.04 d allowed), not at any start time of the same period.  Recount from the saved noise maxima."""
from vl import *
import glob, re
from avg import mean_ses
def zlisted(S,R,nm,sigs,dur):
    e=S.e; skip=sigs+extra(e)
    L=mean_ses(S,dur,R['cut'],sigs,skip) if nm=='MEAN' else [S.ses(nm,c,dur,R['cut'],sigs,skip,.01) for c in S.cs]
    if any(l is None for l in L): return np.nan
    pg,tg=grid(R['P'],R['T'],L,.04); d,er,k=clocks(packl(L,.4),pg,tg); return float(np.nanmax(d/er))
if __name__=='__main__':
    F={}
    for f in glob.glob(B+'out/fap*_*.pkl'): no,nm=re.match(r'.*fap(\d+)_(\w+)\.pkl',f).groups(); F[(int(no),nm)]=pickle.load(open(f,'rb'))
    for f in glob.glob(B+'out/favg*.pkl'): no=int(re.match(r'.*favg(\d+)\.pkl',f).group(1)); F[(no,'MEAN')]=pickle.load(open(f,'rb'))[:2]
    OUT={}; by={}
    for (no,nm) in F: by.setdefault(no,[]).append(nm)
    for no in sorted(by):
        r=[x for x in LIST.itertuples() if x.no==no][0]; S=Star(int(r.epic)); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(int(r.epic))]; s=f'#{no}'
        for nm in [n for n in NAMES+('MEAN',) if n in by[no]]:
            old,mx=F[(no,nm)]; z=zlisted(S,R,nm,sigs,R['dur']); mx=np.asarray(mx); OUT[(no,nm)]=(z,float(mx.mean()),float(mx.std()),float(mx.max()),int((mx>=z).sum()),len(mx)); s+=f" | {nm}: listed clock z {z:.1f}"+(f" (WRONG before: {old:.1f})" if abs(old-z)>.45 else '')+f", noise maxima {mx.mean():.1f}+-{mx.std():.1f}, highest {mx.max():.1f}, {int((mx>=z).sum())}/{len(mx)} as strong"
        print(s,flush=True)
    pickle.dump(OUT,open(B+'out/recount.pkl','wb'))
