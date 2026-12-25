# full vetting of a queue of stars: own photometry (two apertures), honest errors and centroid from whole fake transits, neighbours, odd/even, secondary; one row per signal in out/vet_auto.csv
import sys,os,pickle,time,csv,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2t/code'); sys.path.insert(0,'/home/claude/marion/k2t/pkg'); import vetpix as V,blk,nb,loc,kopp; from tpfvet import tmpl; EXP=0.0204335981; W=V.W; OUT=W+'out/vet_auto.csv'
S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); M=pd.read_csv(W+'out/unlisted_matched.csv'); M=M[M['public as'].isna()]
def load(fn):
    r=[]
    with open(fn,'rb') as f:
        try:
            while True:
                o=pickle.load(f)
                for q in (o if isinstance(o,list) else [o]):
                    for s in q.get('sig',[]): r.append(dict(epic=q['epic'],**s))
        except EOFError: pass
    return pd.DataFrame(r)
def signals(e,Q):
    """signals to test (unlisted ones of the PC run) and further strong ones that are only masked"""
    m=M[M.epic==e]; q=Q[(Q.epic==e)&(Q.get('alone')!=1)&(Q.kind=='multi')] if 'alone' in Q else Q[(Q.epic==e)&(Q.kind=='multi')]; T=[];R=[]
    for u in m.itertuples():
        z=q[np.abs(q.P/u.period_d-1)<2e-3].sort_values('S',ascending=False); camps=[int(c) for c in str(u.campaigns).split('/')]
        if len(z): z=z.iloc[0]; T.append(dict(P=float(z.P),T0=float(z.T0),dur=float(z.dur),depth=float(z.depth),score=u.score,camps=camps,S=float(z.S)))
        else: T.append(dict(P=u.period_d,T0=u.t0_bkjd,dur=max(u.dur_h/24,.015),depth=np.nan,score=u.score,camps=camps,S=np.nan))
    for z in q[q.S>7.5].itertuples():
        if all(abs(z.P/t['P']-1)>2e-3 for t in T+R): R.append(dict(P=z.P,T0=z.T0,dur=z.dur,depth=z.depth,score=z.sc,camps=[int(c) for c in str(z.camps).split('/')],S=z.S))
    return T,R
def star(e,Q,verbose=True):
    T,R=signals(e,Q); sig=T+R; x=S.loc[e]; camps=sorted({c for s in T for c in s['camps']}); eph=[(s['P'],s['T0'],s['dur']) for s in sig]; rows=[]; t0=time.time(); have=[]
    for c in camps:
        f=V.O+f'{e}_{c}.pkl'; o=pickle.load(open(f,'rb')) if os.path.exists(f) else None
        if o is not None and (len(o['ephs'])!=len(eph) or any(abs(a[0]/b[0]-1)>1e-4 for a,b in zip(o['ephs'],eph))): o=None
        if o is None:
            try: o=V.own(e,c,x,eph,(),('all','small'))
            except Exception as z: print(e,c,type(z).__name__,z,flush=True); continue
            if o is None: print(e,c,'star not in the stamp',flush=True); continue
            pickle.dump(o,open(f,'wb'))
        have.append((c,o))
    if not have: return
    n=nb.get(e,float(x.ra),float(x.dec))[1]
    for k,s in enumerate(T):
        A=B=C_=D_=0; per=[]; od=[0,0,0,0]; sec=[0,0]
        for c,o in have:
            if c not in s['camps']: continue
            r=V.meas(o,k); a=r.get('all'); b=r.get('small')
            if a is None: continue
            w=1/a['e']**2; A+=w*a['depth'];B+=w; per.append(f"C{c} {a['depth']*1e6:.0f}+-{a['e']*1e6:.0f}")
            if b is not None: w=1/b['e']**2; C_+=w*b['depth'];D_+=w
            for cy,dd,ee in a['ev']: j=0 if cy%2 else 2; od[j]+=dd/ee**2; od[j+1]+=1/ee**2
            z=o['z']['all']; q=tmpl((o['t']-s['T0'])%s['P']-s['P']/2,s['dur']); g=(q>0)&np.isfinite(z)&o['used']['all']; sec[0]+=-(q[g]*z[g]).sum()/a['noise']**2; sec[1]+=(q[g]**2).sum()/a['noise']**2
        if B==0: continue
        d,ed=A/B,1/np.sqrt(B); ds,es=(C_/D_,1/np.sqrt(D_)) if D_ else (np.nan,np.nan); oe=abs(od[0]/od[1]-od[2]/od[3])/np.sqrt(1/od[1]+1/od[3]) if od[1]*od[3]>0 else np.nan; ss=sec[0]/np.sqrt(sec[1]) if sec[1]>0 else np.nan; rp=np.sqrt(max(d,0))*x.R/.0091577; tx,can=nb.summary(e,x,max(d,s['depth'] if s['depth']==s['depth'] else 0),n) if n is not None else ('neighbours unknown',None); Sx=kopp.insol(s['P'],x.R,x.M,x.Teff)[0]
        row=dict(epic=e,P=round(s['P'],5),T0=round(s['T0'],4),dur_h=round(s['dur']*24,2),camps='/'.join(map(str,s['camps'])),score=s['score'],ev_depth=round(s['depth']*1e6) if s['depth']==s['depth'] else '',own=round(d*1e6),own_e=round(ed*1e6),own_S=round(d/ed,1),small=round(ds*1e6) if ds==ds else '',small_S=round(ds/es,1) if ds==ds else '',per=' ; '.join(per),oe=round(oe,1),sec=round(ss,1),Rp=round(rp,2),insol=round(Sx,2),ruwe=round(float(x.ruwe),2),Kp=round(float(x.Kp),2),R=round(float(x.R),3),dist=round(float(x.dist),1),neigh='' if can is None else '; '.join(f'{c.sep:.1f}as dG{c.dG:+.1f}' for c in can.itertuples()) or 'none',blk_S='',E='',N='',chi2='',fake='')
        if d/ed>=4:
            ok=[]
            for c,o in have:
                if c not in s['camps']: continue
                try: blk.build(e,c,x,eph); ok.append(c)
                except Exception as z: print(e,c,'block test',type(z).__name__,z,flush=True)
            if ok:
                try: b=blk.combine(e,k,ok,verbose=False); row.update(blk_S=round(b['d']/b['ed'],1),E=f"{b['p'][0]:+.2f}+-{np.sqrt(b['C'][0,0]):.2f}",N=f"{b['p'][1]:+.2f}+-{np.sqrt(b['C'][1,1]):.2f}",chi2=round(b['chi'],1),fake=round(float(b['fa']),3))
                except Exception as z: print(e,'combine',type(z).__name__,z,flush=True)
        rows.append(row); new=not os.path.exists(OUT)
        with open(OUT,'a',newline='') as f: w_=csv.DictWriter(f,fieldnames=list(row)); w_.writeheader() if new else None; w_.writerow(row)
        print(f"{e} P {s['P']:.5f} C{row['camps']} score {s['score']} | own {row['own']}+-{row['own_e']} = {row['own_S']} (blocks {row['blk_S']}), small {row['small']} ({row['small_S']}), EVEREST {row['ev_depth']} | {row['per']} | odd/even {row['oe']} half-phase {row['sec']} | E {row['E']} N {row['N']} chi2 {row['chi2']} fake {row['fake']} | Rp {row['Rp']} S {row['insol']} RUWE {row['ruwe']} Kp {row['Kp']} | nb {row['neigh']} | {time.time()-t0:.0f} s",flush=True)
if __name__=='__main__':
    Q=load(W+'out/all.pkl'); done=set(pd.read_csv(OUT).epic) if os.path.exists(OUT) else set()
    for a in sys.argv[1:]:
        for e in a.split(','):
            if int(e) in done: continue
            try: star(int(e),Q)
            except Exception as z: print(e,type(z).__name__,z,flush=True)
    print('VADONE',flush=True)
