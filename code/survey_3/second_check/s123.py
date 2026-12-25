"""line 123 (fast spinner): many trend/spin models, best pixel weights each time; the model with the least scatter per dip away from the claim is the one that counts"""
import run_sig as rs
from run_sig import *
import lib, place2, io, contextlib
e=210754434; r=LIST[LIST.no==123].iloc[0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; base=dict(CH[str(e)]['4']); rows=[]
F=None
for hw in (4.0,6.0,9.0):
    lib.design.__defaults__=(None,None,5.0,4,(),hw)
    for dt,pr,win,deg in ((0.2,[],3.0,5),(0.25,[],3.0,5),(0.3,[],3.0,5),(0.3,[0.759],3.0,5),(0.4,[0.759],3.0,5),(0.5,[0.759],3.0,5),(0.75,[0.759],3.0,5),(0.5,[0.759],5.0,4),(0.5,[0.759],8.0,5),(0.4,[0.759],2.0,4)):
        if not pr and hw!=9.0: continue
        CH[str(e)]['4']=dict(base,dt=dt,prots=pr,win=win,deg=deg)
        try:
            with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,nos=[123],keep=False,nn=40)
        except Exception as ex: print('failed',dt,pr,win,deg,hw,ex); continue
        out,W,_=ret[123]; p=out['per'][0]; sc=p['scat']/np.sqrt(p['l'].full); q=W[0]; L=lcset(W,dur); m=(L[0].D>0.6*L[0].full)&~in_dips(L[0].tc,[(P,T0,dur)],0.03); d=-(L[0].N/np.maximum(L[0].D,1e-9))[m]; sd=1.4826*np.median(np.abs(d-np.median(d))); s=stats(L,P,T0,dur,400); g=grp(dips(L,P,T0+s['off'],s['rand_std']))
        rows.append((sd,dt,bool(pr),win,deg,hw,s['depth'],s['err'],s['sig'],s['zcalr'],s['rankd'],s['n_other'],s['rand_ge'],g['npos'],g['n'],g['oe'],float(np.median(L[0].D/L[0].full)))); print("scatter per dip %.0f ppm: dt %.2f spin %d roll window %.0f d deg %d spin window %.0f d | depth %.0f+-%.0f (%.1fs, zcal %.1f) deeper clocks %d/%d, random %d/400, positive %d/%d odd-even %.1f kept share of a dip %.2f"%((sd*1e6,)+rows[-1][1:6]+(rows[-1][6]*1e6,rows[-1][7]*1e6)+rows[-1][8:]),flush=True)
rows.sort(); b=rows[0]; print('best (blind):',b[1:6],'depth %.0f+-%.0f %.1fs zcal %.1f'%(b[6]*1e6,b[7]*1e6,b[8],b[9]))
