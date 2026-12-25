# checks a growing list of signals (vq/list.csv: set,tid,P,T0,durh) in the raw pixels, then its neighbours in Gaia DR4 and ZTF. start one or more; each takes the next free signal
import sys,os,pickle,time,math,csv,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
H='/home/claude/marion/'; sys.path[:0]=[H+'pc',H+'code',H+'known']; os.chdir(H+'pc'); import mvet as V, gaia4 as G4, gaia_eb as GE
SETS={}
def star(st,t):
    if st not in SETS:
        if st=='a': S=pd.read_parquet('all40.parquet'); P=pd.read_parquet('plan_all.parquet')
        elif st=='m': S=pd.read_parquet('batchm.parquet'); P=pd.read_parquet('plan_m.parquet')
        elif st=='n': S=pd.read_parquet('batchn.parquet'); P=pd.read_parquet('plan_n.parquet')
        elif st in ('d1','d2','e1','f1'): S=pd.read_parquet(f'batch{st}.parquet'); P=pd.read_parquet(f'plan_{st}.parquet')
        else: S=pd.read_parquet('batchb.parquet'); P=pd.concat([pd.read_parquet(f'plan_b{k}.parquet') for k in (1,2,3)])
        SETS[st]=(S.set_index('tid',drop=False),P)
    S,P=SETS[st]; return S.loc[t],P[P.tid==t]
def job(st,t,P,T0,dh,maxsec=24):
    L=[]; s,pl=star(st,t); f=f'deep/{t}_{P:.3f}.pkl'
    if len(pl)>maxsec:          # the sectors with the best chance: spread over the years
        pl=pl.sort_values('s'); pl=pl.iloc[np.unique(np.linspace(0,len(pl)-1,maxsec).astype(int))]
    if os.path.exists(f): r=pickle.load(open(f,'rb'))
    else:
        r=V.check(s,pl,P,T0,dh/24,nthr=10,maxsec=maxsec)
        if r is None: return [f'{t} {P:.4f} no Gaia answer']
        pickle.dump(r,open(f,'wb'))
    o,tb,R=r; L.append(V.line(o))
    try:
        e=GE.gaia_eb(ra=float(s.ra),dec=float(s.dec),pmra=float(np.nan_to_num(s.pmra)),pmdec=float(np.nan_to_num(s.pmdec)),period=P,radius=45,epoch=2016.)
        for x in e.itertuples(): L.append(f'   Gaia eclipsing binary {x.sep_arcsec} arcsec G {x.phot_g_mean_mag:.1f} P {x.period_d:.5f} ratio {x.ratio}')
    except Exception as z: L.append('   Gaia binary list: '+repr(z)[:80])
    sig=o.get('dall',0)/max(o.get('eall',1),1e-9)
    if sig>5.5 and o.get('simg',0)>2.8 and o.get('rdchi',99)<10 and o.get('nbet',0)<3:
        try:
            for x in G4.rivals(tb.rename(columns=dict(need='need_depth')),P,T0,dh/24,eP=3e-6*P,nmax=5,dmax=10):
                d=x[5]; L.append(f'   rival {x[1]} arcsec T {x[2]} needs {x[3]:.3f} dchi {x[4]}: '+('no Gaia light curve' if d is None else f"Gaia {d['n']} points, {d['nin']} in the dip {d['dip']:.3f}+-{d['edip']:.3f}, sd {d['sd']:.3f}, low {d['low']}, deep ones {d['nlow']} at phases {d['lowph']}"))
        except Exception as z: L.append('   Gaia light curves: '+repr(z)[:100])
        if float(s.dec)>-29:
            import ztfq as Q; q=tb[(tb.need>0)&(tb.need<1)&(tb.dchi<10)&(tb.sep>1.2)].sort_values('dchi').head(4)
            for x in q.itertuples():
                try: L.append(Q.dip(x.ra+(x.pmra if x.pmra==x.pmra else 0)/3.6e6*3/max(math.cos(math.radians(x.dec)),.05),x.dec+(x.pmdec if x.pmdec==x.pmdec else 0)/3.6e6*3,P,T0,dh,x.need,f'{x.sep:.1f} arcsec T {x.T:.1f}'))
                except Exception as z: L.append('   ZTF: '+repr(z)[:100])
    return L
if __name__=='__main__':
    idle=0
    while idle<int(sys.argv[1]) if len(sys.argv)>1 else 1:
        got=False
        for r in csv.DictReader(open('vq/list.csv')):
            k=f"vq/{r['tid']}_{float(r['P']):.3f}"
            if os.path.exists(k+'.lock') or os.path.exists(k+'.txt'): continue
            try: os.close(os.open(k+'.lock',os.O_CREAT|os.O_EXCL))
            except FileExistsError: continue
            got=True; t0=time.time()
            try: L=job(r['set'],int(r['tid']),float(r['P']),float(r['T0']),float(r['durh']))
            except Exception as e: L=[f"{r['tid']} {r['P']} failed {e!r}"[:300]]
            L[0]+=f' | {time.time()-t0:.0f} s'; open(k+'.txt','w').write('\n'.join(L)+'\n'); os.remove(k+'.lock'); print('\n'.join(L),flush=True); break
        if not got: idle+=1; time.sleep(20)
        else: idle=0
