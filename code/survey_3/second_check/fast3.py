"""712, 714, 717: stars with a fast brightness wave near the listed clock. (1) folded light, slow trend only; (2) the wave fitted with few harmonics at its own period, amplitudes drifting; what is left at the listed clock and at other phases;
(3) 714: the three thirds of the listed period side by side"""
import run_sig as rs, pld
from run_sig import *
def slow(e,c,rad,dt=4.0):
    o=load_tpf(e,c); roll_pos(o); g=o.g0; ch=CH[str(e)][str(c)]; ap=aperture(o,*ch['cen'],rad); y=np.nansum(o.g[g]*ap,axis=(1,2)); y=y/np.median(y)-1; t=o.t[g]; return t,y,o.s[g],o.b[g]
def fold(t,r,P,T0,nb=20):
    ph=((t-T0)/P+0.5)%1-0.5; b=np.floor((ph+0.5)*nb).astype(int); return [(float((k+.5)/nb-.5),float(np.median(r[b==k])*1e6),float(1.25*np.std(r[b==k])/np.sqrt(max(1,(b==k).sum()))*1e6)) for k in range(nb)]
for no,Pw,rad in ((712,0.76372,4.0),(714,0.21189,1.7),(717,0.50585,1.7)):
    r0=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r0.epic); c=camps(r0)[0]; P,T0,dur=r0.period_d,r0.t0_bkjd,r0.dur_h/24
    t,y,s,b=slow(e,c,rad); A=design(t,4.0,s,b,5.0,4); g,sg,res=robust_fit(y,A,up=6,dn=20); ts,ys,_,_=sff(e,c); ys=ys/np.median(ys)-1; As=spline_basis(ts,4.0); gs,_,rs_=robust_fit(ys,As,up=6,dn=20)
    print(f'#{no} {e}: folded at the listed {P} d (ppm, 20 phase bins, dip at 0): own | K2SFF'); f=fold(t[g],res[g],P,T0); f2=fold(ts[gs],rs_[gs],P,T0); print('   phase '+' '.join(f'{a[0]:+.2f}' for a in f)); print('   own   '+' '.join(f'{a[1]:.0f}' for a in f)+f' (+-{np.median([a[2] for a in f]):.0f})'); print('   K2SFF '+' '.join(f'{a[1]:.0f}' for a in f2)+f' (+-{np.median([a[2] for a in f2]):.0f})')
    for nh in (2,3,4,6):
        for win in (10.,5.):
            M=[A]; H=hats(t,win)
            for h in range(1,nh+1): a=2*np.pi*h*(t-t[0])/Pw; M+=[H*np.cos(a)[:,None],H*np.sin(a)[:,None]]
            X=np.hstack(M); g2,sg2,_=robust_fit(y,X,up=5,dn=20); L=[mk(t,y,X,g2,dur,f'c{c}')]; N=nullscan(L,P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]; Hs=hats(ts,win); M=[As]
            for h in range(1,nh+1): a=2*np.pi*h*(ts-ts[0])/Pw; M+=[Hs*np.cos(a)[:,None],Hs*np.sin(a)[:,None]]
            Xs=np.hstack(M); g3,_,_=robust_fit(ys,Xs,up=5,dn=20); L3=[mk(ts,ys,Xs,g3,dur,f'c{c}')]; N3=nullscan(L3,P,T0,dur); d3=N3['d0'][np.isfinite(N3['d0'])]
            print(f"   wave with {nh} harmonics drifting over {win:.0f} d: point scatter {sg2*1e6:.0f}; listed clock own {f0(N['claim'][0])}+-{f0(np.std(d0))} ({N['claim'][0]/np.std(d0):.1f}s, deepest other {f0(np.nanmax(d0))}); K2SFF {f0(N3['claim'][0])}+-{f0(np.std(d3))} ({N3['claim'][0]/np.std(d3):.1f}s, deepest other {f0(np.nanmax(d3))})",flush=True)
    if no==714:
        for k in range(3):
            for nm,(tt,rr) in (('own',(t[g],res[g])),('K2SFF',(ts[gs],rs_[gs]))): f=fold(tt,rr,P,T0+k*P/3,30); print(f'   third {k} {nm}: '+' '.join(f'{a[1]:.0f}' for a in f[10:20]))
