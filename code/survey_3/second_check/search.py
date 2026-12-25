"""look-elsewhere test: full search over period (1-30 d) and phase in own data and K2SFF at the claimed duration.
Compare the claimed clock with (i) the strongest periodic BRIGHTENING (sign flipped: pure noise) and (ii) the strongest other dip clock once the claimed dips are cut out."""
import run_sig as rs
from run_sig import *
import numba as nb, pickle
@nb.njit(fastmath=True,cache=True)
def scan(Ps,starts,ends,t0s,step,N,D,minD,pstep,nmin):
    nP=len(Ps); zmax=np.zeros(nP); zmin=np.zeros(nP); ph1=np.zeros(nP); ph2=np.zeros(nP); T0=t0s[0]
    for ip in range(nP):
        P=Ps[ip]; nph=int(P/pstep)
        for j in range(nph):
            T=T0+j*pstep; sn=0.; sd=0.; n=0
            for c in range(len(starts)):
                a=t0s[c]; m=ends[c]-starts[c]; k=np.ceil((a-T)/P); x=(T+k*P-a)/step; dx=P/step
                while x<m-0.5:
                    i=starts[c]+int(x+0.5)
                    if D[i]>minD[c]: sn+=N[i]; sd+=D[i]; n+=1
                    x+=dx
            if n>=nmin and sd>0:
                z=-sn/np.sqrt(sd)
                if z>zmax[ip]: zmax[ip]=z; ph1[ip]=T
                if -z>zmin[ip]: zmin[ip]=-z; ph2[ip]=T
    return zmax,zmin,ph1,ph2
def pack(L):
    st=[];en=[];t0=[];N=[];D=[];md=[];p=0
    for o in L:
        n=len(o.tc); st.append(p); en.append(p+n); p+=n; t0.append(o.tc[0]); N.append(o.N/o.seff**2); D.append(o.D/o.seff**2); md.append(0.4*o.full/o.seff**2)
    return np.array(st),np.array(en),np.array(t0),np.concatenate(N),np.concatenate(D),np.array(md)
def full(L,dur,P0=None,lo=1.0,hi=30.0,nmin=3):
    T=L[-1].tc[-1]-L[0].tc[0]; multi=len(L)>1
    # frequency step so that the phase drift over the whole baseline stays below dur/2 per step
    df=(dur/2)/T; dlnP=None; f=np.arange(1/hi,1/lo,0)[:0] if False else None
    # step in P: dP = P*(dur/2)/T
    r=(dur/2)/T; n=int(np.log(hi/lo)/r); Ps=lo*np.exp(np.arange(n)*r)
    hi2=min(hi,(L[0].tc[-1]-L[0].tc[0])/ (1.6 if multi else 2.6)); Ps=Ps[Ps<hi2]
    a=pack(L); return Ps,scan(Ps,a[0],a[1],a[2],L[0].step,a[3],a[4],a[5],max(0.01,dur/5),nmin)
def run(e):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; done={}
    good=[j for j in range(len(rows))]
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; out={}
        nm=max(3,min(3,1)); 
        for lab,qs in (('own',own),('sff',S)):
            L=lcset(qs,dur); d,er,n=clock_fast(L,P,T0+np.arange(-0.03,0.0301,0.005)); zc=float(np.nanmax(d/er))
            zcamp=[]
            for o in L: d1,e1,n1=clock_fast([o],P,T0+np.arange(-0.01,0.0101,0.005)); zcamp.append(float(np.nanmax(d1/e1)))
            M=lcset(qs,dur,sigs)   # all claimed dips on this star cut out
            Ps,(zd,za,p1,p2)=full(M,dur); j=np.argmax(zd); k=np.argmax(za); 
            srt=np.sort(za)[::-1]
            out[lab]=dict(z=zc,zc=zcamp,zdip=float(zd[j]),Pdip=float(Ps[j]),Tdip=float(p1[j]),zanti=float(za[k]),Panti=float(Ps[k]),nP=len(Ps))
        done[r.no]=out; o,s=out['own'],out['sff']
        print(f"#{r.no} {e} P={P}: OWN claimed z {o['z']:.1f} (per campaign {' '.join('%.1f'%x for x in o['zc'])}); strongest brightening clock z {o['zanti']:.1f} (P {o['Panti']:.3f}); strongest other dip clock z {o['zdip']:.1f} (P {o['Pdip']:.4f} T0 {o['Tdip']:.3f}); {o['nP']} periods | SFF claimed z {s['z']:.1f} ({' '.join('%.1f'%x for x in s['zc'])}); brightening {s['zanti']:.1f} (P {s['Panti']:.3f}); other dip {s['zdip']:.1f} (P {s['Pdip']:.4f} T0 {s['Tdip']:.3f})",flush=True)
        pickle.dump(out,open(f"{B}out/search{r.no:02d}.pkl",'wb'))
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
    for e in want:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
