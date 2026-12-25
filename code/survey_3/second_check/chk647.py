import run_sig as rs, pld, pickle, prf2, io, contextlib
from run_sig import *
from spec1 import star,tmax
e=212881943; c=17; o=load_tpf(e,c); G=gaia_px(o,e,EPOCH[c]); print(G[G.sep<20][['sep','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','parallax','parallax_error','pmra','pmdec','ruwe']].head(4).round(2).to_string())
if 'len' in sys.argv[1:]:
    k=int(G[(G.sep>4)&(G.sep<6)].index[0]); MG=float(G.phot_g_mean_mag[k]+5*np.log10(G.parallax[0]/100)); R=float(np.interp(MG,[8.2,8.8,9.3,9.8,10.2,11.1,11.9,13.5],[.59,.50,.45,.42,.36,.30,.26,.196])); M=float(np.interp(MG,[8.2,8.8,9.3,9.8,10.2,11.1,11.9,13.5],[.59,.50,.44,.40,.37,.27,.22,.162])); P,T0=6.8518,3349.16; aR=4.2083*(M*P**2)**(1/3)/R; kr=np.sqrt(0.0222); tm=P*24/np.pi*np.arcsin((1+kr)/aR); print('neighbour M_G %.2f R %.2f M %.2f: longest transit there %.2f h (with the body its 2.2%% dip would need); on the listed star %.2f h'%(MG,R,M,tm,tmax(P,star(e,c))))
    Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,CH[str(e)][str(c)])]; S=[sff_campaign(e,c,CH[str(e)][str(c)])]; cut=CUT[647]
    def tr(t,a,T,f): x=np.abs(t[:,None]+(np.arange(9)-4)/9*EXPO-a); fl=f*T/2; ed=T/2; return np.where(x<=fl,1.,np.where(x>=ed,0.,(ed-x)/max(ed-fl,1e-6))).mean(1)
    for nm,L in (('PLD',pld.pset(Q,2.8/24,cut)),('roll',lcset(own,2.8/24,cut)),('K2SFF',lcset(S,2.8/24,cut))):
        N=nullscan(L,P,T0,2.8/24); infl=max(1.,float(np.nanstd(N['d0']))/N['claim'][1]); best={}
        for T in (1.0,1.5,1.8,2.1,2.4,2.8,3.2,3.6,4.0,4.5,5.2,6.0):
            b=0
            for P1 in P*(1+np.linspace(-1,1,9)*6e-4):
                for f in (1.,.85,.7,.4,0.):
                    for dt in np.arange(-.05,.051,.01):
                        n=d=0.
                        for l in L:
                            k_,tk=events(P1,3376.567+(T0+4*P-3376.567)+dt-4*P1,l.tc[0],l.tc[-1]); X=np.zeros(len(l.t))
                            for a in tk:
                                i0,i1=np.searchsorted(l.t,[a-T/48-EXPO,a+T/48+EXPO])
                                if i1>i0: X[i0:i1]+=tr(l.t[i0:i1],a,T/24,f)
                            q=l.Q.T@X; n+=-(X@l.r)/l.seff**2; d+=(X@X-q@q)/l.seff**2
                        if n>0: b=max(b,n*n/d/infl**2)
            best[T]=b
        print(nm,f'(noise factor {infl:.2f}):',' '.join(f'{T}h:{v:.1f}' for T,v in best.items()),'| up to %.1f h: %.1f, best of all %.1f'%(tm,max(v for T,v in best.items() if T<=tm+.05),max(best.values())),flush=True)
if 'place' in sys.argv[1:]:
    ch=prf2.CH[str(e)][str(c)]; o0=dict(ch)
    for lab,kw,rad in (('3 px',{},3.0),('5.5 px',{},5.5),('trend 1.0 d',dict(dt=1.),4.2),('trend 1.5 d',dict(dt=1.5),4.2),('stiffer roll',dict(win=8.,deg=4),4.2),('softer roll',dict(win=2.,deg=5),4.2)):
        ch.clear(); ch.update(o0); ch.update(kw); f=io.StringIO()
        with contextlib.redirect_stdout(f): prf2.go(647,rad=rad,nn=300,save=False)
        t=[l for l in f.getvalue().splitlines() if '5.0"' in l]; print('647',lab,'|',t[0].strip()[:330],flush=True)
