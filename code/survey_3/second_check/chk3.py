"""538: same clock on the other stars of campaign 10; 520: light lost by half of the campaign, depth against aperture; 549/507: which clock describes the dips; 519: odd and even dips in the three curves with one common template"""
import run_sig as rs, prf2, pld, pickle, io, contextlib
from run_sig import *
def get(no):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; j=[x.no for x in rows].index(no); return r,e,camps(r),CH[str(e)],sigs,j
EXc={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
if '538' in sys.argv[1:]:
    for no in (538,519,523,537,517):
        r,e,cs,ch,sigs,j=get(no); P,T0,dur=sigs[j]; s=[]
        for k in (201390048,229005363,228726674,201303943,201108378,228831028):
            Q=pickle.load(open(f'{B}out/Q_{k}.pkl','rb')); rows=list(LIST[LIST.epic==k].itertuples()); ot=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows if k!=e]; L=pld.pset(Q,dur,ot or None); N=nullscan(L,P,T0,dur); er=float(np.nanstd(N['d0'])); s.append(f"{k}{'*' if k==e else ''}: {f0(N['claim'][0])}+-{f0(er)} ({N['claim'][0]/er:+.1f}s)")
        print(f"#{no} P={P} on the six stars of campaign 10 (* = its own): "+' | '.join(s),flush=True)
if '520' in sys.argv[1:]:
    r,e,cs,ch,sigs,j=get(520); P,T0,dur=sigs[j]; q=own_campaign(e,1,ch['1']); o=q.o; cx,cy=ch['1']['cen']; print('#520 depth by aperture radius (px), same cadences and model:')
    for dx,lab in ((0,'centred'),(-1.0,'1 px to the west/left'),(1.0,'1 px to the right')):
        t=[]
        for rad in (1.0,1.5,2.1,2.6,3.2,4.0):
            ap=aperture(o,cx+dx,cy,rad)
            if ap.sum()<1: continue
            y=np.nansum(o.g[q.g]*ap,axis=(1,2)); y=y/np.median(y)-1; g,sg,_=robust_fit(y,q.A,dn=6.); L=[mk(q.t,y,q.A,g,dur,'x')]; N=nullscan(L,P,T0,dur); t.append(f"r{rad}: {f0(N['claim'][0])}+-{f0(np.nanstd(N['d0']))}")
        print('  ',lab,' '.join(t))
    G=gaia_px(o,e,EPOCH[1]); w=o.wcs.wcs; M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600; print('   pixel +x points to E%+.1f N%+.1f arcsec, +y to E%+.1f N%+.1f'%(M[0,0],M[1,0],M[0,1],M[1,1]),'star at',round(G.px[0],2),round(G.py[0],2))
    from place2 import evfun,mean_loss
    l=mk(q.t,q.y,q.A,q.good,dur,'x'); ev=evfun(q,l,dur); k,tk=events(P,T0,l.tc[0],l.tc[-1]); np.set_printoptions(linewidth=200,suppress=True,precision=1); y0,x0=int(round(G.py[0])),int(round(G.px[0])); sl=(slice(y0-3,y0+4),slice(x0-3,x0+4)); NU=[]; rng=np.random.default_rng(3)
    while len(NU)<300:
        P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1); kk,t1=events(P1,T1,l.tc[0],l.tc[-1]); J,n1,D1=mean_loss(ev,t1[~in_dips(t1,[(P,T0,dur)],dur/2+.03)],l.full); NU.append(J)
    sd=np.std(NU,0).reshape(o.img.shape)
    for lab,tt in (('all',tk),('first half',tk[:len(tk)//2]),('second half',tk[len(tk)//2:]),('even',tk[k%2==0]),('odd',tk[k%2==1])):
        I,n,D=mean_loss(ev,tt,l.full); I=I.reshape(o.img.shape); 
        if lab=='all': print('star image /100'); print((o.img[sl]/100).round(1)); print('light lost, all dips (e/s)'); print(I[sl]); print('noise'); print(sd[sl])
        else:
            yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; m=np.hypot(xx-G.px[0],yy-G.py[0])<2.2; print(f"   {lab}: light lost {I[m].sum():.1f} e/s, centre dx {(I*(xx-G.px[0]))[m].sum()/I[m].sum():+.2f} dy {(I*(yy-G.py[0]))[m].sum()/I[m].sum():+.2f} px (the star's own light: {(o.img*(xx-G.px[0]))[m].sum()/o.img[m].sum():+.2f} {(o.img*(yy-G.py[0]))[m].sum()/o.img[m].sum():+.2f})")
if '549' in sys.argv[1:]:
    e=246112708; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,12,CH[str(e)]['12'])]; S=[sff_campaign(e,12,CH[str(e)]['12'])]; dur=2.6/24
    for nm,L in (('PLD',pld.pset(Q,dur)),('roll',lcset(own,dur)),('K2SFF',lcset(S,dur))):
        N=nullscan(L,21.355,2908.8+5,dur); infl=max(1.,float(np.nanstd(N['d0']))/N['claim'][1]); best={}
        for lab,P0,T00 in (('10.68 d',10.68,2908.81),('21.36 d, first set',21.36,2908.81),('21.36 d, second set',21.36,2919.48)):
            b=(-9,)
            for P in P0*(1+np.linspace(-.004,.004,161)): 
                off=np.arange(-.06,.0601,.005); d,u,n=clock_fast(L,P,T00+off); z=np.nan_to_num(d/u,nan=-9)/infl; i=int(np.argmax(z)); b=max(b,(float(z[i]),float(P),float(T00+off[i]),float(d[i]),float(u[i]*infl),int(n[i])))
            best[lab]=b
        a,b,c=best['10.68 d'],best['21.36 d, first set'],best['21.36 d, second set']; ev=clock(L,a[1],a[2])[2]
        print(f"#549/507 {nm}: P {a[1]:.4f} T0 {a[2]:.3f}: {f0(a[3])}+-{f0(a[4])} ({a[0]:.1f}s, n {a[5]}) | only first set P {b[1]:.4f} T0 {b[2]:.3f}: {f0(b[3])}+-{f0(b[4])} ({b[0]:.1f}s, n {b[5]}) | second set P {c[1]:.4f} T0 {c[2]:.3f}: {f0(c[3])}+-{f0(c[4])} ({c[0]:.1f}s, n {c[5]}) | chi2: one clock explains {a[0]**2:.0f}, 21.36 d alone {b[0]**2:.0f}, two free sets {b[0]**2+c[0]**2:.0f} | single dips at 10.68 d: "+' '.join(f"{t:.2f}:{f0(d)}+-{f0(u*infl)}" for _,k,t,d,u,_ in ev),flush=True)
if '519' in sys.argv[1:]:
    r,e,cs,ch,sigs,j=get(519); P,T0,dur=sigs[j]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); c0=dict(ch['102'],prots=[1.5435]); own=[own_campaign(e,102,c0)]; S=[sff_campaign(e,102,c0)]
    for nm,mkf in (('PLD',lambda d:pld.pset(Q,d)),('roll',lambda d:lcset(own,d)),('K2SFF',lambda d:lcset(S,d))):
        for dh in (0.6,0.9,1.2):
            L=mkf(dh/24); N=nullscan(L,P,T0,dh/24); infl=max(1.,float(np.nanstd(N['d0']))/N['claim'][1]); a=clock_fast(L,2*P,T0); b=clock_fast(L,2*P,T0+P); ea,eb=a[1][0]*infl,b[1][0]*infl; h=clock_fast(L,P,T0+P/2); print(f"#519 {nm} {dh} h: set A {f0(a[0][0])}+-{f0(ea)}, set B {f0(b[0][0])}+-{f0(eb)}, difference {abs(a[0][0]-b[0][0])/np.hypot(ea,eb):.1f}s; half way {f0(h[0][0])}+-{f0(h[1][0]*infl)}",flush=True)
