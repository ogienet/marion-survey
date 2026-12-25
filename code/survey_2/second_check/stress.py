"""stress tests per line: (a) K2SFF aperture chosen blind (lowest scatter) and depth in all K2SFF apertures; (b) own depth for other apertures and trend/roll settings;
(c) aliases P/2,P/3,2P,3P,3P/2,2P/3; best nearby period; (d) roll twins: same roll phase +-k thruster cycles; (e) sine fit; (f) dip duration scan"""
import run_sig as rs
from run_sig import *
import pickle
def zz(L,P,T0): d,e,n=clock_fast(L,P,T0); return float(d[0]),float(e[0]),int(n[0])
def quickerr(L,P,T0,dur):
    N=nullscan(L,P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]; return float(np.std(d0)),N
def run(e):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; med=float(np.median([s[2] for s in sigs]))
    T=[]
    objs={c:(lambda o:(roll_pos(o),o)[1])(load_tpf(e,c)) for c in cs}
    # (a) SFF apertures, blind choice
    best={}; allsf={}
    for c in cs:
        res=[]
        for ext in range(1,22):
            try: t,y,arc,raw=sff(e,c,ext)
            except Exception: continue
            if len(t)<500 or not np.isfinite(np.median(y)) or np.median(raw)<=0: continue
            q=Camp(); q.c=c; q.t=t; q.med=np.median(y); q.y=y/q.med-1; q.ext=ext
            q.A=np.hstack([spline_basis(t,0.75)]+harm(t,ch[str(c)]['prots'])); q.good,q.sg,_=robust_fit(q.y,q.A); L=mk(t,q.y,q.A,q.good,med,'x'); m=(L.D>0.6*L.full)&~in_dips(L.tc,sigs,0.05); d=-(L.N/np.maximum(L.D,1e-9))[m]
            res.append((1.4826*np.median(np.abs(d-np.median(d))),ext,q))
        res.sort(key=lambda a:a[0]); best[c]=res[0][2]; allsf[c]={a[1]:a[2] for a in res}; T.append(f"   SFF c{c}: blind best ext {res[0][1]} scat {res[0][0]*1e6:.0f}; BESTAPER scat {[a[0] for a in res if a[1]==1][0]*1e6:.0f}")
    own0=[own_campaign(e,c,ch[str(c)],o=objs[c]) for c in cs]
    var=[]
    for lab,kw in (('r1.3',dict(r=1.3)),('r1.7',dict(r=1.7)),('r2.1',dict(r=2.1)),('r2.6',dict(r=2.6)),('r3.2',dict(r=3.2)),('dt0.5',dict(dt=0.5)),('dt1.0',dict(dt=1.0)),('dt2.0',dict(dt=2.0)),('win5d4',dict(win=5.0,deg=4)),('win8d3',dict(win=8.0,deg=3))):
        try: var.append((lab,[own_campaign(e,c,ch[str(c)],o=objs[c],**kw) for c in cs]))
        except Exception as ex: pass
    # sine: slow trend only
    slow=[own_campaign(e,c,dict(ch[str(c)],prots=[]),dt=8.0,win=5.0,deg=4,o=objs[c]) for c in cs]
    out={}
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; R={}; oth=[s for j,s in enumerate(sigs) if j!=i]; print(f"#{r.no} {e} P={P}"); 
        if i==0: print('\n'.join(T))
        L=lcset(own0,dur); N=nullscan(L,P,T0,dur); Tb=T0+N['claimr'][2]; d0=N['claimr'][0]; er=float(np.nanstd(N['d0']))
        B2=lcset([best[c] for c in cs],dur); s=stats(B2,P,T0,dur,400); R['sffb']={k:s[k] for k in s if k!='N'}
        print(f"   SFF blind-best aperture: d {f0(s['depth'])}+-{f0(s['err'])} sig {s['sig']:.1f} (off {s['off']:+.3f}) deepest other {f0(s['deepest_other'])} rank {s['rankd']}/{s['n_other']} zcal {s['zcal']:.1f}")
        # per-SFF aperture depth
        ex=sorted(set.intersection(*[set(allsf[c]) for c in cs])); dd=[]
        for x in ex: LL=lcset([allsf[c][x] for c in cs],dur); dd.append((x,zz(LL,P,Tb)[0]))
        print('   SFF apertures (ext:ppm): '+' '.join(f'{x}:{f0(d)}' for x,d in dd)); R['sffall']=dd
        # own variants
        t=[]; R['var']=[]
        for lab,qs in var:
            LL=lcset(qs,dur); a=zz(LL,P,Tb)[0]; s2,_=quickerr(LL,P,T0,dur); t.append(f'{lab}:{f0(a)}+-{f0(s2)}'); R['var'].append((lab,a,s2))
        print('   own variants: '+' '.join(t))
        # aliases
        t=[]
        for lab,P1,sh in (('P/2',P/2,0),('P/2 other half',P,P/2),('2P even',2*P,0),('2P odd',2*P,P),('P/3 (1/3)',P,P/3),('P/3 (2/3)',P,2*P/3),('2P/3',2*P/3,0),('3P/2',1.5*P,0)):
            if P1<0.4: continue
            a=zz(L,P1,Tb+sh); f=a[0]/(a[1]*N['claimr'][0]/N['claimr'][1]/(d0/er)) if d0 else np.nan; t.append(f'{lab}:{f0(a[0])}({f:.1f}s)')
        print('   aliases: '+' '.join(t))
        # nearby period scan at fixed first-half epoch: cycles between campaigns
        span=max(q.t[-1] for q in own0)-min(q.t[0] for q in own0); dP=0.25*dur/(span/P); Ps=np.arange(P*0.97,P*1.03,dP); z=[]
        off=np.arange(-0.03,0.0301,0.01)
        if len(Ps)<9000:
            for p in Ps: a,b,_=clock_fast(L,p,Tb+off); z.append(np.nanmax(a/b))
            z=np.array(z); j=np.argmax(z); cl=np.abs(Ps-P)<3*dP; z2=np.where(np.abs(Ps-P)<4*dP,-9,z); j2=np.argmax(z2); print(f"   period scan +-3% (T0 fixed +-0.03): claimed z {z[cl].max():.1f}; best P {Ps[j]:.5f} z {z[j]:.1f}; next best elsewhere P {Ps[j2]:.5f} z {z2[j2]:.1f}")
            R['pscan']=(float(z[cl].max()),float(Ps[j]),float(z[j]),float(Ps[j2]),float(z2[j2]))
        # roll twins
        tw=[zz(L,P,Tb+k*THRP)[0] for k in (-4,-3,-2,-1,1,2,3,4) if abs(k*THRP)<P-dur]; print('   roll twins (+-1..4 thruster cycles): '+' '.join(f0(x) for x in tw)+f' | err {f0(er)}'); R['twins']=tw
        # duration scan
        t=[]
        for f in (0.5,0.75,1.0,1.35,1.8,2.5):
            LL=lcset(own0,dur*f); a,b,_=zz(LL,P,Tb); t.append(f'{dur*f*24:.1f}h:{f0(a)}(z{a/b:.1f})')
        print('   duration: '+' '.join(t))
        # sine: amplitude of a cosine with minimum at the dip (dips masked), at P and P/2, P*2
        t=[]
        for lab,P1 in (('P',P),('P/2',P/2),('2P',2*P)):
            X=[];Y=[]
            for q in slow:
                g=q.good&~in_dips(q.t,sigs,0.02); nT=spline_basis(q.t,8.0).shape[1]; M=q.A[g]; ph=2*np.pi*(q.t[g]-Tb)/P1; AA=np.c_[M,np.cos(ph),np.sin(ph)]; G_=AA.T@AA; G_[np.diag_indices_from(G_)]+=1e-9*np.trace(G_)/len(G_); k=np.linalg.solve(G_,AA.T@q.y[g]); X.append((k[-2],k[-1]))
            t.append(f"{lab}: "+' '.join(f'cos{f0(a)} sin{f0(b)}' for a,b in X))
        print('   sine (ppm, per campaign; -cos = trough at dip): '+' | '.join(t),flush=True)
        out[int(r.no)]=R; pickle.dump(R,open(f"{B}out/stress{r.no:02d}.pkl",'wb'))
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
    for e in want:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
