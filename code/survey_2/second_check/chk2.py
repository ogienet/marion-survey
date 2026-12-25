import run_sig as rs, prf2, pld, pickle
from run_sig import *
from astropy.timeseries import LombScargle
from tests import shape
from spec1 import star,tmax
import io,contextlib
def get(no):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; j=[x.no for x in rows].index(no); return r,e,camps(r),CH[str(e)],sigs,j
EXc={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+"out/extra.json")).items()}
def raw(e,c,ch,r=None):
    """aperture light with only a slow trend (6 d) and the roll model, for waves"""
    q=own_campaign(e,c,dict(ch[str(c)],prots=[]),dt=6.0,win=5.0,deg=4,r=r); return q
if 'wave' in sys.argv[1:]:
    for no in [r.no for r in LIST.itertuples() if r.period_d<8 and r.no not in (604, 608, 611, 612, 613, 633, 639)]:
        r,e,cs,ch,sigs,j=get(no); P,T0,dur=sigs[j]; s=f"#{no} P={P}:"
        for c in cs:
            q=raw(e,c,ch); m=q.good&~in_dips(q.t,sigs+EXc.get(e,[]),0.02); A=q.A[m]; M=A.T@A; M[np.diag_indices_from(M)]+=1e-9*np.trace(M)/len(M); y=q.y-q.A@np.linalg.solve(M,A.T@q.y[m]); t=q.t[m]; y=y[m]; T=t[-1]-t[0]
            for lab,P1 in (('P',P),('P/2',P/2),('2P',2*P)):
                if P1>8: continue
                f0_=1/P1; f=np.arange(max(0.12,f0_-6/T),f0_+6/T,0.02/T); ls=LombScargle(t,y); a=np.array([np.hypot(*ls.model_parameters(x)[1:3]) for x in f]); k=int(np.argmax(np.where(np.abs(f-f0_)<1.0/T,a,0))); a0=np.hypot(*ls.model_parameters(f0_)[1:3]); th=ls.model_parameters(f0_); bg=np.median(a[np.abs(f-f0_)>2/T]); r2=y-ls.model(t,f[k]); sf=np.sqrt(6)/np.pi/T*np.std(r2)/np.sqrt(len(t))*np.sqrt(8)/max(a[k],1e-9)
                cosd=np.hypot(*th[1:3]); val=ls.model(np.array([T0]),f0_)[0]-ls.offset(); s+=f" c{c} {lab}: amplitude {f0(a0)} at the clock (background {f0(bg)}), nearest peak {f0(a[k])} at {1/f[k]:.4f}+-{sf/f[k]**2*1.0:.4f} d, light at dip centre {f0(val)};"
        print(s,flush=True)
if 'shape' in sys.argv[1:]:
    for no in [601, 602, 603, 605, 606, 607, 609, 610, 614, 615, 616, 617, 618, 619, 620, 621, 622, 623, 624, 625, 626, 627, 628, 629, 630, 631, 632, 634, 635, 636, 637, 638, 640, 641, 642]:
        r,e,cs,ch,sigs,j=get(no); P,T0,dur=sigs[j]; oth=others(sigs,j,EXc.get(e,[])); st=star(e,cs[0]); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); tm=tmax(P,st); print(f"#{no}: longest transit {tm:.1f} h (+0.5 h exposure)")
        for nm,L in (('PLD',pld.pset(Q,dur,oth or None)),('roll',lcset(own,dur,oth or None)),('K2SFF',lcset(S,dur,oth or None))):
            N=nullscan(L,P,T0,dur); infl=max(1.,float(np.nanstd(N['d0']))/N['claim'][1]); D={}
            for T in (0.5,0.75,1.0,1.4,1.9,2.4,3.0,3.8,4.8,6.0,7.5,9.5):
                if T/24>0.45*P: continue
                b=(0,)
                for f in (1.,.7,.4,0.):
                    for dt in (-.01,0,.01):
                        n=d=0.
                        for o in L:
                            k,tk=events(P,T0+dt,o.tc[0],o.tc[-1]); Sx=np.zeros(len(o.t))
                            for a in tk:
                                i0,i1=np.searchsorted(o.t,[a-T/48-EXPO,a+T/48+EXPO])
                                if i1>i0:
                                    x=np.abs(o.t[i0:i1][:,None]+(np.arange(7)-3)/7*EXPO-a); fl=f*T/48; ed=T/48; Sx[i0:i1]+=np.where(x<=fl,1.,np.where(x>=ed,0.,(ed-x)/max(ed-fl,1e-6))).mean(1)
                            q=o.Q.T@Sx; n+=-(Sx@o.r)/o.seff**2; d+=(Sx@Sx-q@q)/o.seff**2
                        if n>0: b=max(b,(n*n/d/infl**2,f,n/d))
                D[T]=b
            ok={T:v for T,v in D.items() if v[0]>0}; best=max(ok,key=lambda T:ok[T][0]); fit=[T for T in ok if T<=tm*1.05+0.5]; bf=max(fit,key=lambda T:ok[T][0]); print(f"   {nm:5s} calibrated chi2 gain by total length (h): "+' '.join(f"{T}:{ok[T][0]:.1f}" for T in ok)+f" | best {best} h flat {ok[best][1]} depth {f0(ok[best][2])}; best a transit allows {bf} h; difference {ok[best][0]-ok[bf][0]:.1f}",flush=True)
if 'half540' in sys.argv[1:]:
    for no in (540,):
        r,e,cs,ch,sigs,j=get(no); P,T0,dur=sigs[j]; oth=others(sigs,j)
        import types
        for radii in ((2.6,),(3.2,),(4.0,),(5.0,)):
            src=open(B+'code/pld.py').read(); src=src.split("if __name__=='__main__':")[0].replace('for r in (1.7,2.1,2.6,3.2):',f'for r in {radii}:').replace("if r==2.1 or best is None","if best is None"); m=types.ModuleType('p2'); exec(src,m.__dict__); Q=[m.campaign(e,c,sigs,dur,ch[str(c)]) for c in cs]; L=m.pset(Q,dur,oth); a=stats(L,P,T0,dur,0); h=clock_fast(L,P,T0+P/2+np.arange(-.02,.021,.01)); q=clock_fast(L,P/2,T0); al=[clock_fast(L,P,T0+x*P)[0][0] for x in np.arange(.08,.93,.03) if abs(x-.5)>.04]; print(f"#540 aperture {radii}: scatter {[round(x.scat*1e6) for x in Q]} depth {f0(a['depth0'])}+-{f0(a['err'])}; half way {' '.join(f0(x) for x in h[0])} (offsets -0.02..0.02 d); rms of other phases {f0(np.std(al))}, highest {f0(max(al))}, half way {h[0][2]/np.std(al):.1f} sigma",flush=True)
