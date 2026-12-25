"""last checks: 107 (dip half way?), 118 (without cadences next to thruster firings), 125/137/101 (place of every single dip), 115 (without its one wild dip)"""
import run_sig as rs
from run_sig import *
import place2, io, contextlib
from place2 import evfun,mean_loss,cinv
def get(no,nn=60):
    e=int(LIST[LIST.no==no].epic.iloc[0])
    with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,nos=[no],keep=False,nn=nn)
    r=LIST[LIST.no==no].iloc[0]; return e,r,ret[no]
def single(L,t,off=np.arange(-0.03,0.0301,0.005)):
    for o in L:
        if o.tc[0]<t<o.tc[-1]:
            i=np.round((t+off-o.tc[0])/o.step).astype(int); d=-o.N[i]/np.maximum(o.D[i],1e-9); j=int(np.argmin(np.abs(off))); return d[j],o.seff/np.sqrt(max(o.D[i][j],1e-9)),o.D[i][j]/o.full,float(np.nanmax(d))
    return None
if 'a' in sys.argv[1:]:
    e,r,(out,W,L0)=get(107); P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; L=lcset(W,dur); S=lcset([sff_campaign(e,c,CH[str(e)][str(c)]) for c in (111,112)],dur)
    for lab,X in (('own',L),('K2SFF',S)):
        z=np.concatenate([(-o.N/np.sqrt(np.maximum(o.D,1e-9))/o.seff)[(o.D>0.6*o.full)] for o in X]); tt=np.concatenate([o.tc[(o.D>0.6*o.full)] for o in X])
        print('#107',lab,'claimed and half-way times:',' '.join(f"{T0+k*P/2:.2f}{'' if k%2==0 else '(half)'}:"+('no data' if single(X,T0+k*P/2) is None else '%.0f+-%.0f cover %.2f'%tuple(np.array(single(X,T0+k*P/2)[:3])*[1e6,1e6,1])) for k in range(-1,6)))
        o_=np.argsort(-z); seen=[]; 
        for i in o_:
            if all(abs(tt[i]-s[0])>0.12 for s in seen): seen.append((tt[i],z[i]))
            if len(seen)>=9: break
        print('     strongest single dips (time:z):',' '.join(f'{a:.2f}:{b:.1f}' for a,b in seen),'| strongest single brightenings z',np.sort(-z)[::-1][:1])
if 'b' in sys.argv[1:]:
    e,r,(out,W,L0)=get(118); P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; ch=CH[str(e)]['102']; F=sff_campaign(e,102,ch)
    o=load_tpf(e,102); des=np.sort(o.t[((o.q&32)>0)&np.isfinite(o.t)]); thr=np.sort(o.t[((o.q&1048576)>0)&np.isfinite(o.t)]); k,tk=events(P,T0,o.t[np.isfinite(o.t)][0],o.t[np.isfinite(o.t)][-1]); near=[thr[np.argmin(np.abs(thr-x))]-x for x in tk]; dd=[(x-des[np.argmin(np.abs(des-x))])/THRP for x in tk]; print('#118 dip minus nearest wheel desaturation, in thruster cycles:',' '.join('%.1f'%x for x in dd)); print('     nearest thruster firing minus dip centre, h:',' '.join('%.1f'%(x*24) for x in near))
    for pad in (0,1.1,2.1,3.1):
        for lab,qs in (('own',W),('K2SFF',[F])):
            Q=[]
            for q in qs:
                g=q.good.copy(); 
                if pad: g&=np.min(np.abs(q.t[:,None]-thr[None,:]),1)>pad*CAD
                Q.append(mk(q.t,q.y,q.A,g,dur,f'c{q.c}'))
            for x in Q: x.full=x.full
            s=nullscan(Q,P,T0,dur); d0=s['d0'][np.isfinite(s['d0'])]; ev=clock(Q,P,T0+s['claimr'][2])[2]
            print(f"     {lab}, cadences within {pad} of a firing left out: {f0(s['claimr'][0])}+-{f0(np.std(d0))} ({s['claimr'][0]/np.std(d0):.1f}s) n {len(ev)} positive {sum(x[3]>0 for x in ev)} deepest other {f0(np.nanmax(s['dr'][s['zr']>-50]))}")
if 'c' in sys.argv[1:]:
    for no in (125,137,101):
        e,r,(out,W,L0)=get(no); P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24
        for p in out['per']:
            q=p['q']; Mi=q.Mi; T=p['T']; TS=np.array([T[0],T[1]*Mi[0,0]+T[2]*Mi[1,0],T[1]*Mi[0,1]+T[2]*Mi[1,1]]); R=[]
            for t in p['tk']:
                I,n,Dt=mean_loss(p['ev'],[t],p['l'].full)
                if I is None: continue
                Ci=p['Ci']*(Dt/p['Dt']); H=TS@Ci@TS.T; cov=np.linalg.inv(H); x=cov@(TS@Ci@I[p['use']]); a0=(TS[0]@Ci@I[p['use']])/H[0,0]; a=max(a0,1e-9); R.append((t,a0,1/np.sqrt(H[0,0]),x[1]/a,x[2]/a,np.sqrt(cov[1,1])/a,np.sqrt(cov[2,2])/a))
            if no==101:
                R=np.array(R); print('#101 C%d single dips: '%p['c']+' '.join('%.0f'%(x*1e6) for x in R[:,1])); continue
            print(f"#{no} single dips (time depth E N arcsec): "+' | '.join(f"{t:.1f} {a*1e6:.0f}+-{ea*1e6:.0f} E{E:+.1f}+-{eE:.1f} N{N:+.1f}+-{eN:.1f}" for t,a,ea,E,N,eE,eN in R))
if 'd' in sys.argv[1:]:
    e,r,(out,W,L0)=get(115); P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e and x.no!=115]
    for lab,ex in (('all dips',[]),('without the dip at 3096.1',[(1000.,3096.1,0.10)])):
        L=lcset(W,dur,oth+ex); s=stats(L,P,T0,dur,300); g=grp(dips(L,P,T0+s['off'],s['rand_std'])); print(f"#115 {lab}: {f0(s['depth'])}+-{f0(s['err'])} ({s['sig']:.1f}s) deepest other {f0(s['deepest_other'])} chi2 {g['chi2']:.0f}/{g['n']-1} pos {g['npos']}/{g['n']}")
