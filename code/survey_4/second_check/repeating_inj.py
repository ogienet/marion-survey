"""does my own chain swallow dips?  put known dips into the raw pixels at a wrong clock (same period and length as the listed line, another start), run pixel photometry + PLD and roll correction again, measure the depth"""
from vl import *
import vl, pld, run_sig, lib, json
from lib import load_tpf, roll_pos, tmpl
class C_: pass
def pack(q): o=Curve(); o.c=q.c; o.t=q.t; o.y=q.y; o.A=q.A.astype(float); o.pen=getattr(q,'pen',np.zeros(q.A.shape[1])); o.good=q.good; o.sg=q.sg; o.med=q.med; return o
def run(no,fr,k=8.):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); P,dur=R['P'],R['dur']; T=R['T']+fr*P; d=k*R['PLD']['err']; ch=json.load(open(f'{B}out/choice_{e}.json'))[str(e)]; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; CV={}
    for c in camps(r):
        o=load_tpf(e,c); roll_pos(o); t=np.where(np.isfinite(o.t),o.t,-1e9); s=np.zeros(len(t)); kk,tk=events(P,T,np.nanmin(o.t),np.nanmax(o.t))
        for a in tk: s+=tmpl(t,a,dur)
        o.f=o.f*(1-d*s)[:,None,None]; o.g=o.g*(1-d*s)[:,None,None]
        q=pld.campaign(e,c,sigs,dur,ch[str(c)],o=o); w=run_sig.own_campaign(e,c,ch[str(c)],o=o); CV[c]=dict(PLD=pack(q),ROLL=pack(w))
    S=Star(e,CV); cut=list(sigs)+extra(e); inj=[(P,T,dur)]; out=[]
    for nm in ('PLD','ROLL'):
        L=[S.ses(nm,c,dur,cut,inj,cut+inj,.005) for c in S.cs]; dd,er,n=clocks(packl(L),[P],[T]); out.append((nm,float(dd[0]),float(er[0]*R[nm]['infl']),int(n[0])))
    # the same clock without injected dips
    S0=Star(e); base=[]
    for nm in ('PLD','ROLL'): L=[S0.ses(nm,c,dur,cut,inj,cut+inj,.005) for c in S0.cs]; dd,er,n=clocks(packl(L),[P],[T]); base.append(float(dd[0]))
    print(f"#{no} {e} injected {d*1e6:.0f} ppm at start +{fr:.2f} P: "+' ; '.join(f"{a[0]} found {a[1]*1e6:.0f}+-{a[2]*1e6:.0f} (n {a[3]}), without injection {b*1e6:.0f} -> recovered {(a[1]-b)/d*100:.0f} %" for a,b in zip(out,base)),flush=True); return [(a[1]-b)/d for a,b in zip(out,base)]
if __name__=='__main__':
    A=[]
    for no,fr in ((974,.31),(978,.27),(960,.4),(962,.62),(969,.37),(964,.55),(954,.28),(975,.35),(967,.41),(976,.3),(956,.45),(968,.4),(970,.4),(959,.45)):
        try: A.append(run(no,fr))
        except Exception as ex:
            import traceback; traceback.print_exc()
    A=np.array(A); print('mean share recovered PLD %.3f +- %.3f, ROLL %.3f +- %.3f'%(A[:,0].mean(),A[:,0].std(),A[:,1].mean(),A[:,1].std()))
