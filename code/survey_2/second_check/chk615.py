import run_sig as rs, pld, pickle
from run_sig import *
from spec1 import star,tmax
e=212004162; o=load_tpf(e,5); G=gaia_px(o,e,EPOCH[5]); print(G[['sep','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','parallax','parallax_error','pmra','pmdec','ruwe']].head(3).round(2).to_string())
MG=float(G.phot_g_mean_mag[1]+5*np.log10(G.parallax[0]/100)); R=float(np.interp(MG,[8.2,8.8,9.3,9.8,10.2,11.1],[.59,.50,.45,.42,.36,.30])); M=R; P,T0=7.88584,2307.317; aR=4.2083*(M*P**2)**(1/3)/R; k=0.07; tm=P*24/np.pi*np.arcsin((1+k)/aR); print('companion M_G %.2f R %.2f: longest transit there %.2f h (with a planet of 7%% of its radius)'%(MG,R,tm))
Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,CH[str(e)][str(c)]) for c in (5,18)]; S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in (5,18)]
def tr(t,a,T,f): x=np.abs(t[:,None]+(np.arange(9)-4)/9*EXPO-a); fl=f*T/2; ed=T/2; return np.where(x<=fl,1.,np.where(x>=ed,0.,(ed-x)/max(ed-fl,1e-6))).mean(1)
for nm,L in (('PLD',pld.pset(Q,2.2/24)),('roll',lcset(own,2.2/24)),('K2SFF',lcset(S,2.2/24))):
    N=nullscan(L,P,T0,2.2/24); infl=max(1.,float(np.nanstd(N['d0']))/N['claim'][1]); s=nm+f' (noise factor {infl:.2f}):'; best={}
    for T in (1.5,1.8,2.1,2.3,2.6,2.9,3.2,3.5,3.9):
        b=0
        for P1 in P*(1+np.linspace(-1,1,9)*2e-5):
            for f in (1.,.85,.7,.4):
                for dt in np.arange(-.03,.031,.005):
                    n=d=0.
                    for l in L:
                        k_,tk=events(P1,T0+dt,l.tc[0],l.tc[-1]); X=np.zeros(len(l.t))
                        for a in tk:
                            i0,i1=np.searchsorted(l.t,[a-T/48-EXPO,a+T/48+EXPO])
                            if i1>i0: X[i0:i1]+=tr(l.t[i0:i1],a,T/24,f)
                        q=l.Q.T@X; n+=-(X@l.r)/l.seff**2; d+=(X@X-q@q)/l.seff**2
                    if n>0: b=max(b,n*n/d/infl**2)
        best[T]=b
    print(s,' '.join(f'{T}h:{v:.1f}' for T,v in best.items()),'| best up to %.1f h: %.1f against %.1f'%(tm,max(v for T,v in best.items() if T<=tm+0.05),max(best.values())),flush=True)
