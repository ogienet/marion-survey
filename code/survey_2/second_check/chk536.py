"""536: a star 3.2 mag brighter 23.7 arcsec away, just off the pixels: does the light vanish from the listed star or from the bright star's wings?  520: is the 4 arcsec offset real?"""
import run_sig as rs, prf2
from run_sig import *
from place2 import evfun,mean_loss,cinv,EX
np.set_printoptions(linewidth=220,suppress=True,precision=1)
def setup(no):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; return r,e,cs,ch,r.period_d,r.t0_bkjd,r.dur_h/24
if '536' in sys.argv[1:]:
    r,e,cs,ch,P,T0,dur=setup(536)
    for c in cs:
        q=own_campaign(e,c,ch[str(c)]); o=q.o; l=mk(q.t,q.y,q.A,q.good,dur,'x'); ev=evfun(q,l,dur); k,tk=events(P,T0,l.tc[0],l.tc[-1]); I,n,D=mean_loss(ev,tk,l.full); G=gaia_px(o,e,EPOCH[c]); b=int(G.phot_g_mean_mag.idxmin()); yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]
        S=np.where(o.val,o.img,0); x0,y0=ch[str(c)]['cen']; rr=np.hypot(xx-x0,yy-y0); far=o.val&(rr>2.6)
        # bright star's wings: power law in distance from the bright star, fitted to the pixels away from the listed star
        db=np.hypot(xx-G.px[b],yy-G.py[b]); X=np.c_[np.ones(far.sum()),np.log(db[far])]; m=S[far]>5; k_,*_=np.linalg.lstsq(X[m],np.log(S[far][m]),rcond=None); W=np.exp(k_[0]+k_[1]*np.log(db)); W=np.where(o.val,W,0); Tt=np.where(rr<3.2,np.clip(S-W,0,None),0)
        NU=[]; rng=np.random.default_rng(3)
        while len(NU)<400:
            P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1); kk,t1=events(P1,T1,l.tc[0],l.tc[-1]); t1=t1[~in_dips(t1,[(P,T0,dur)],dur/2+.03)]; J,n1,D1=mean_loss(ev,t1,l.full)
            if J is not None: NU.append(J*np.sqrt(D1/D))
        NU=np.array(NU); use=(o.val&(rr<5)).ravel(); C=NU[:,use].T@NU[:,use]/len(NU); d=np.diag(C); C=.9*C+np.diag(.1*d+.02*np.median(d)); Ci=np.linalg.inv(C); H=np.array([Tt.ravel()[use],W.ravel()[use]]); M=H@Ci@H.T; f=lambda I: np.linalg.solve(M,H@Ci@I[use]); x=f(I); eN=np.array([f(z) for z in NU]).std(0); one=lambda h,I:(h@Ci@I[use])/(h@Ci@h); a,b_=one(H[0],I),one(H[1],I); ea,eb=np.std([one(H[0],z) for z in NU]),np.std([one(H[1],z) for z in NU]); chi=lambda h:(h@Ci@I[use])**2/(h@Ci@h)
        print(f"#536 C{c}: bright star at pixel {G.px[b]:.1f},{G.py[b]:.1f} (G {G.phot_g_mean_mag[b]:.2f}), listed at {G.px[0]:.1f},{G.py[0]:.1f}; wings ~ distance^{k_[1]:.1f}; alone: listed {f0(a)}+-{f0(ea)} (chi2 gain {chi(H[0]):.0f}), wings {f0(b_)}+-{f0(eb)} (gain {chi(H[1]):.0f}); both free: listed {f0(x[0])}+-{f0(eN[0])}, bright star's wings {f0(x[1])}+-{f0(eN[1])}")
        print('star image / 100:'); print(np.round(S/100,1)); print('light lost (e/s):'); print(np.where(o.val,I.reshape(S.shape),np.nan)); print('its noise:'); print(NU.std(0).reshape(S.shape))
if '520' in sys.argv[1:]:
    import io,contextlib
    r,e,cs,ch,P,T0,dur=setup(520); c0=dict(ch['1']); o=load_tpf(e,1); roll_pos(o); w=o.wcs.wcs; M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600; d=M@o.v[0]; d=d/np.hypot(*d); print(f"#520 roll direction on the sky E{d[0]:+.2f} N{d[1]:+.2f}, roll spread {np.diff(np.percentile(o.s[o.g0],[1,99]))[0]:.2f} px; Gaia rows {len(pd.read_csv(B+'data/gaia/%d.csv'%e))}")
    for lab,kw,rad in (('as before',{},4.2),('3 px',{},3.0),('5.5 px',{},5.5),('trend 0.5 d',dict(dt=.5),4.2),('trend 1.5 d',dict(dt=1.5),4.2),('stiffer roll',dict(win=8.,deg=4),4.2),('softer roll',dict(win=2.,deg=5),4.2)):
        ch['1'].clear(); ch['1'].update(c0); ch['1'].update(kw); f=io.StringIO()
        with contextlib.redirect_stdout(f): prf2.go(520,rad=rad,nn=300)
        print(lab,'|',' | '.join(x.strip()[:260] for x in f.getvalue().splitlines()),flush=True)
