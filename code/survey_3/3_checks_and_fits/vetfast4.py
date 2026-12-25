# the vetting queue with the fast code; one row per tested signal in out/vet_auto.csv; light curves stored in the same form as before (out/vp)
import sys,os,pickle,time,csv,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2t/code'); sys.path.insert(0,'/home/claude/marion/k2t/pkg'); import vetall as VA,fast as F,vetpix as V,nb,kopp; from tpfvet import pixmodel; from scipy.optimize import least_squares; W=V.W; OUT=W+'out/vet_auto4.csv'; PROT={210754620:.6334}
def starfit(o):
    im=o['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; m=np.where(np.isfinite(im)&o['core'],im,0); cx,cy=(m*xx).sum()/m.sum(),(m*yy).sum()/m.sum(); rr=np.hypot(xx-cx,yy-cy); b=np.isfinite(im)&(rr<2.3); return least_squares(lambda p:((pixmodel(p,yy,xx)-im)[b]/np.sqrt(np.abs(im[b])+.02*np.nanmax(im[b])+1)),[np.nansum(im[b]),cx,cy,.6],bounds=([0,cx-1.5,cy-1.5,.3],[np.inf,cx+1.5,cy+1.5,1.6])).x
def star(e,Q,extra=()):
    T,R=VA.signals(e,Q); T=T+[dict(P=p[0],T0=p[1],dur=p[2],depth=p[3],score=p[5] if len(p)>5 else 0,camps=list(p[4]),S=0) for p in extra]; R=[r for r in R if all(abs(r['P']/s['P']-1)>2e-3 for s in T)]; sig=T+R; x=VA.S.loc[e]; camps=sorted({c for s in T for c in s['camps']}); eph=[(s['P'],s['T0'],s['dur']) for s in sig]; t0=time.time(); os_=[]
    for c in camps:
        try: o=F.campaign(e,c,x,eph,len(T),PROT.get(e))
        except Exception as z: print(e,c,type(z).__name__,z,flush=True); continue
        if o is None: print(e,c,'star not in the stamp',flush=True); continue
        o['star']=starfit(o); o['light']={}; pickle.dump(o,open(V.O+f'{e}_{c}.pkl','wb')); os_.append(o)
    if not os_: return
    n=nb.get(e,float(x.ra),float(x.dec))[1]
    for k,s in enumerate(T):
        j=F.joint(os_,k,s['camps'])
        if j is None: continue
        a=j['all']; b=j.get('small',dict(d=np.nan,S=np.nan)); d=a['d']; tx,can=nb.summary(e,x,max(d,s['depth'] if s['depth']==s['depth'] else 0),n) if n is not None else ('',None); pos=j.get('pos'); g=[v for v in j['ev'] if v[4]>0]; npos=sum(v[2]>0 for v in g)
        row=dict(epic=e,P=round(s['P'],5),T0=round(s['T0'],4),dur_h=round(s['dur']*24,2),camps='/'.join(map(str,s['camps'])),score=s['score'],ev_depth=round(s['depth']*1e6) if s['depth']==s['depth'] else '',own=round(d*1e6),own_e=round(a['e']*1e6),own_S=round(a['S'],1),fake_max=round(a['fmax'],1),small=round(b['d']*1e6) if b['d']==b['d'] else '',small_S=round(b['S'],1) if b['S']==b['S'] else '',per=' ; '.join(f"C{c} {q*1e6:.0f}+-{w*1e6:.0f}" for c,q,w in a['per']),dips=f'{npos}/{len(g)}',oe=round(float(j['oe']),1),half=round(float(j['half']),1),Rp=round(float(np.sqrt(max(d,0))*x.R/.0091577),2),insol=round(float(kopp.insol(s['P'],x.R,x.M,x.Teff)[0]),2),E=f"{pos['p'][0]:+.2f}+-{np.sqrt(pos['C'][0,0]):.2f}" if pos else '',N=f"{pos['p'][1]:+.2f}+-{np.sqrt(pos['C'][1,1]):.2f}" if pos else '',chi2=round(pos['chi'],1) if pos else '',fake=round(pos['fa'],3) if pos else '',ruwe=round(float(x.ruwe),2),Kp=round(float(x.Kp),2),R=round(float(x.R),3),dist=round(float(x.dist),1),neigh='?' if can is None else '; '.join(f'{c.sep:.1f}as dG{c.dG:+.1f}' for c in can.itertuples()) or 'none')
        new=not os.path.exists(OUT)
        with open(OUT,'a',newline='') as f: w_=csv.DictWriter(f,fieldnames=list(row)); w_.writeheader() if new else None; w_.writerow(row)
        print(f"{e} P {row['P']} C{row['camps']} sc {row['score']} | own {row['own']}+-{row['own_e']} = {row['own_S']} (fakes {row['fake_max']}), small {row['small']} ({row['small_S']}), EV {row['ev_depth']} | {row['per']} | dips {row['dips']} o/e {row['oe']} half {row['half']} | E {row['E']} N {row['N']} chi2 {row['chi2']} fake {row['fake']} | Rp {row['Rp']} S {row['insol']} RUWE {row['ruwe']} Kp {row['Kp']} | nb {row['neigh'][:90]} | {time.time()-t0:.0f} s",flush=True)
if __name__=='__main__':
    Q=VA.load(W+'out/all_u.pkl'); done=set(pd.read_csv(OUT).epic) if os.path.exists(OUT) else set()
    for a in sys.argv[1:]:
        for e in a.split(','):
            if int(e) in done: continue
            try: star(int(e),Q)
            except Exception as z: print(e,type(z).__name__,z,flush=True)
    print('VFDONE',flush=True)
