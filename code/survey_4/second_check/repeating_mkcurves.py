"""light curves of one star in four versions, all settings chosen blind to the claims (smallest scatter of single-event depths outside the claimed dips):
 PLD (pixel shares), ROLL (own aperture + roll position polynomials), K2SFF (quietest of 8 apertures), EVEREST.  Every version keeps its design matrix so that a dip is always fitted jointly with trend and correction."""
import sys, time, json, pickle, os
import choose as ch_
from choose import *
import run_sig as rs, pld
from run_sig import own_campaign, mk, robust_fit, spline_basis, harm, Camp, lcset, DN
import astropy.io.fits as fits
from astropy.timeseries import LombScargle
class Curve: pass
def pack(q,**k):
    o=Curve(); o.c=q.c; o.t=q.t; o.y=q.y; o.A=q.A.astype(np.float64); o.pen=getattr(q,'pen',np.zeros(q.A.shape[1])); o.good=q.good; o.sg=q.sg; o.med=q.med
    for a,b in k.items(): setattr(o,a,b)
    return o
def scat1(t,y,A,g,dur,sigs):
    L=mk(t,y,A,g,dur,'x'); m=(L.D>0.6*L.full)&~in_dips(L.tc,sigs,.05); d=-(L.N/np.maximum(L.D,1e-9))[m]
    return 1.4826*np.median(np.abs(d-np.median(d))) if m.sum()>50 else 9e9
def ext_curve(t,y,c,e,dur,sigs,prots,dts):
    med=np.median(y); y=y/med-1; best=None
    for dt in dts:
        A=np.hstack([spline_basis(t,dt)]+harm(t,prots)); g,sg,r=robust_fit(y,A,dn=DN.get(int(e),4.5)); s=scat1(t,y,A,g,dur,sigs)
        if best is None or s<best[0]: best=(s,A,g,sg,dt)
    q=Camp(); q.c=c; q.t=t; q.y=y; q.med=med; q.A,q.good,q.sg,q.dt=best[1:]; q.scat=best[0]; return q
def main(e):
    T0_=time.time(); e=int(e); rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; dur=float(np.median([s[2] for s in sigs])); C=json.load(open(f'{B}out/choice_{e}.json'))[str(e)]; OUT={}
    dts=(0.5,0.75,1.0,1.5) if dur<4.5/24 else (1.0,1.5,2.0,3.0)
    if dur>8/24: dts=(1.5,2.0,3.0)
    for c in cs:
        h=C[str(c)]; o=load_tpf(e,c); roll_pos(o); R={}
        q=pld.campaign(e,c,sigs,dur,h,o=o); R['PLD']=pack(q,r=q.r,dt=q.dt,scat=q.scat)
        w=own_campaign(e,c,h,o=o); R['ROLL']=pack(w,r=h['r'],dt=h['dt'],scat=h['scat'])
        # K2SFF
        f=fits.open(f'{B}data/sff/{e}-c{c:02d}.fits'); al=[]
        for x in (1,4,6,8,13,15,16,18):
            try:
                d=f[x].data; g=(d['MOVING']==0)&np.isfinite(d['FCOR'])&np.isfinite(d['T']); t=np.array(d['T'][g],float); y=np.array(d['FCOR'][g],float)
                if not np.median(y)>0: continue
                k=ext_curve(t,y,c,e,dur,sigs,h['prots'],(dts[1],)); al.append((k.scat,x,t,y))
            except Exception as ex: pass
        al.sort(key=lambda a:a[0]); k=ext_curve(al[0][2],al[0][3],c,e,dur,sigs,h['prots'],dts); R['K2SFF']=pack(k,ext=al[0][1],dt=k.dt,scat=k.scat)
        if al[0][1]!=1:
            b=[a for a in al if a[1]==1]
            if b: k=ext_curve(b[0][2],b[0][3],c,e,dur,sigs,h['prots'],dts); R['K2SFFbest']=pack(k,ext=1,dt=k.dt,scat=k.scat)
        # EVEREST
        fn=f'{B}data/eve/{e}-c{c:02d}.fits'
        if os.path.exists(fn):
            d=fits.open(fn)[1].data; t=np.array(d['TIME'],float); y=np.array(d['FLUX'],float); q0=np.array(d['QUALITY'],int); k=np.isfinite(t)&np.isfinite(y)&((q0&(BAD&((1<<21)-1)))==0)&(y!=0)
            k=ext_curve(t[k],y[k],c,e,dur,sigs,h['prots'],dts); R['EVEREST']=pack(k,dt=k.dt,scat=k.scat)
        thr=np.sort(o.t[((o.q&(1048576|524288))>0)&np.isfinite(o.t)]); des=np.sort(o.t[((o.q&32)>0)&np.isfinite(o.t)])
        R['meta']=dict(thr=thr,des=des,t_all=o.t,q_all=o.q,ok=o.ok,s=o.s[o.g0],tg=o.t[o.g0],kp=o.p['KEPMAG'],ch=o.p['CHANNEL'],shape=o.img.shape)
        # rotation / fast variability
        t=w.t; M=design(t,8.0,w.s,w.b,5.0,4); gd,sg,r=robust_fit(w.y,M,up=8,dn=20); f_=np.arange(1/20.,12,0.003); p=LombScargle(t[gd],r[gd]).power(f_); pk=[]; pp=p.copy()
        for _ in range(3): j=pp.argmax(); pk.append((round(1/f_[j],3),round(float(pp[j]),2))); pp[np.abs(f_-f_[j])<.08]=0
        R['meta']['ls']=pk; R['meta']['rms8']=float(np.std(r[gd]))
        OUT[c]=R
        print(e,c,f"{t[0]:.2f}-{t[-1]:.2f} n{len(t)}",'scatter of single dips (ppm):',' '.join(f"{n}:{R[n].scat*1e6:.0f}(dt{R[n].dt}{',r%.4g'%R[n].r if hasattr(R[n],'r') else ',ext%d'%R[n].ext if hasattr(R[n],'ext') else ''})" for n in R if n!='meta'),'rms after 8 d trend %.0f'%(R['meta']['rms8']*1e6),'LS',pk,'%.0fs'%(time.time()-T0_),flush=True)
    pickle.dump(OUT,open(f'{B}out/CV_{e}.pkl','wb'))
if __name__=='__main__':
    H=json.load(open(B+'out/have.json')) if os.path.exists(B+'out/have.json') else {}
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        try:
            H[str(e)]=camps([r for r in LIST.itertuples() if r.epic==e][0]); json.dump(H,open(B+'out/have.json','w')); main(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
