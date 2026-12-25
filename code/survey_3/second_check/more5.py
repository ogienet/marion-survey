"""the five extra lines: (1) how the result depends on which clocks are cut out, (2) same clock on other stars of the campaign, (3) blind search with the trusted clocks cut out, all three curves"""
import run_sig as rs, pld, pickle
from run_sig import *
from blind import refine
from tests import lsearch
OLD='/home/claude/skeptic/k2o/out/'; K2E='/home/claude/skeptic/k2e/out/'
names={643:'643',644:'644',646:'646',642:'642',900:'4.656 d',647:'647',625:'625',645:'645'}
def curves(e,c): return pickle.load(open(f'{B}out/Q_{e}.pkl','rb')),[own_campaign(e,c,CH[str(e)][str(c)])],[sff_campaign(e,c,CH[str(e)][str(c)])]
SETS={643:[('nothing cut',[]),('642 and 4.656 d cut',CUT[643][:2]),('all four cut',CUT[643])],644:[('nothing cut',[]),('642 and 4.656 d cut',CUT[644][:2]),('also 646 cut',CUT[644])],646:[('nothing cut',[]),('642 and 4.656 d cut',CUT[646][:2]),('also 644 cut',CUT[646])],645:[('nothing cut',[]),('625 cut',CUT[645][:1]),('625 and 647 cut',CUT[645])],647:[('nothing cut',[]),('625 cut',CUT[647])]}
if 'cut' in sys.argv[1:]:
    for no in (643,644,646,645,647):
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); c=camps(r)[0]; Q,O,S=curves(e,c); P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24
        for lab,ct in SETS[no]:
            s=f'#{no} {lab}:'
            for nm,L in (('PLD',pld.pset(Q,dur,ct or None)),('roll',lcset(O,dur,ct or None)),('K2SFF',lcset(S,dur,ct or None))): N=nullscan(L,P,T0,dur); er=float(np.nanstd(N['d0'])); ev=clock(L,P,T0)[2]; s+=f" {nm} {f0(N['claim'][0])}+-{f0(er)} ({N['claim'][0]/er:.1f}s, {sum(x[3]>0 for x in ev)}/{len(ev)}, deepest other {f0(np.nanmax(N['dr'][N['zr']>-50]))});"
            print(s,flush=True)
if 'share' in sys.argv[1:]:
    C3=[(206437226,K2E),(205903300,OLD),(206135682,OLD)]; C17=[(212744475,K2E),(212436994,OLD),(212529064,OLD),(212489509,OLD)]
    for no in (643,644,646,645,647):
        r=[x for x in LIST.itertuples() if x.no==no][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; s=[]; c=camps(r)[0]
        for k,d in (C3 if c==3 else C17):
            Q=[q for q in pickle.load(open(f'{d}Q_{k}.pkl','rb')) if q.c==c]; L=pld.pset(Q,dur); N=nullscan(L,P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]; er=float(1.4826*np.median(np.abs(d0-np.median(d0)))); s.append(f"{k}: {f0(N['claim'][0])}+-{f0(er)} ({N['claim'][0]/er:+.1f}s)")
        print(f"#{no} P={P} on other stars of campaign {c}: "+' | '.join(s),flush=True)
if 'blind' in sys.argv[1:]:
    for no in (643,644,646,645,647):
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); c=camps(r)[0]; Q,O,S=curves(e,c); ct=CUT[no]; b=None; anti=0
        for dh in (0.6,1.2,2.2,3.8,6.5):
            L=pld.pset(Q,dh/24,ct)
            for lo,hi,nm in (((0.2,1.0,8),(1.0,34.,3)) if dh<1.5 else ((1.0,34.,3),)):
                a=lsearch(L,dh/24,lo,hi,nmin=nm); anti=max(anti,a['anti'])
                if b is None or a['z']>b['z']: b=dict(a,dh=dh)
        z,P,T0,dh,d,n=refine(Q,b['P'],b['T'],b['dh']/24,ct); F=lcset(S,dh/24,ct); q=clock_fast(F,P,T0); ph=((T0-r.t0_bkjd+r.period_d/2)%r.period_d-r.period_d/2)*24; print(f"#{no}: strongest clock with the trusted ones cut out: P {P:.5f} T0 {T0:.3f} {dh} h {f0(d)} ppm z {z:.1f} (n {n}), K2SFF z {float(q[0][0]/q[1][0]):.1f}; strongest brightening {anti:.1f}; ratio to the line {P/r.period_d:.4f}, epoch {ph:+.1f} h from it",flush=True)
