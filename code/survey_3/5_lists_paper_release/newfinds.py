# rows for the finds of the second and third searches, with the same columns and the same evidence checks as marion.csv
import pandas as pd,numpy as np,json,os,glob,csv,sys
H='/home/claude/marion/final/'; sys.path.insert(0,H); from hz import zone
def ksig(csvs):
    L=[pd.read_csv(f) for f in csvs if os.path.exists(f)]; return pd.concat(L,ignore_index=True) if L else None
EXTRA={(246402240,3.04):('STANDS',7.2,'noticed by the second checker itself')}
class _V:
    pass
def k2rows(base,verd,skip=()):
    """every K2 signal of a round that the separate checker lets stand; own fit, light share, five checks"""
    W=f'/home/claude/marion/{base}/'; S=pd.read_parquet(W+'data/sample_k2.parquet').drop_duplicates('epic').set_index('epic'); D=pd.read_csv(W+'out/vet_auto2.csv').drop_duplicates(['epic','P'],keep='last'); SH=json.load(open(W+'data/share.json')) if os.path.exists(W+'data/share.json') else {}; V=ksig(verd); out=[]
    for r in D.itertuples():
        e=int(r.epic); v=V[(V.epic==e)&((V.period_d/r.P-1).abs()<2e-3)] if V is not None else None; v=v.iloc[-1] if v is not None and len(v) else None
        if v is None and (e,round(r.P,2)) in EXTRA: v=_V(); v.verdict,v.sigma_own,v.reason=EXTRA[(e,round(r.P,2))]
        fs={}
        for src in ('own','everest'):
            for f in glob.glob(W+f'out/top/{e}_*_{src}_fit.json'):
                j=json.load(open(f))
                if abs(j['P'][0]/r.P-1)<2e-3: fs[src]=j
        if 'own' not in fs:
            out.append(dict(tel='K2',star=f'EPIC {e}',id=e,P=r.P,own=r.own_S,ver=(v.verdict if v is not None else ''),ind=(float(v.sigma_own) if v is not None else np.nan),nofit=True)); continue
        o=fs['own']; x=S.loc[e]; info=json.load(open(W+f'out/top/{e}_info.json')); sm=next((q for q in info['summary'] if abs(q['P']/r.P-1)<2e-3),None); T=info['star']['T']; sh=SH.get(str(e)); fac=float(np.mean([q['all'] for q in sh.values()]))**-.5 if sh else 1.; fac=fac if fac>1.008 else 1.
        dips=pd.read_csv(W+f'out/top/{e}_dips.csv'); d=dips[(np.abs(dips.P/r.P-1)<1e-3)&(dips.n_pts>0)]; a=(float(x.M)*(o['P'][0]/365.25)**2)**(1/3); sun=float(x.R)**2*(T/5772)**4/a**2; pm=lambda q:(q[2]-q[1])/2; ev=sm['depth_ev']/sm['err_ev'] if sm else np.nan
        two='/' in str(r.camps) and not str(r.camps).startswith('111'); st=v is not None and v.verdict=='STANDS'; own=float(r.own_S); ind=float(v.sigma_own) if v is not None else np.nan
        sc=sum((ev>=8.25,own>=6.95,two or (own>=9.95 and ev>=9.95),st,st and ind>=6.95)); g='strong' if sc==5 else 'fair' if sc==4 else 'thin'
        out.append(dict(tel='K2',star=f'EPIC {e}',id=e,ra=float(x.ra),dec=float(x.dec),ly=float(x.dist)*3.26156,mag=float(x.Kp),Rs=round(float(x.R),4),Ms=round(float(x.M),4),Teff=T,P=round(o['P'][0],6),eP=pm(o['P']),T0=round(o['T0_bjd'][0],4),eT0=pm(o['T0_bjd']),dur=round(o['T14_h'][0],2),depth=round(o['k'][0]**2*1e6*fac**2),Rp=o['Rp'][0]*fac,up=(o['Rp'][2]-o['Rp'][0])*fac,lo=(o['Rp'][0]-o['Rp'][1])*fac,Rp_fit=o['Rp'][0],Rp_ev=(fs['everest']['Rp'][0]*fac if 'everest' in fs else np.nan),b=o['b'][0],graz=o['graz'],sun=sun,dips=int((d.own_ppm>0).sum()),ndip=len(d),own=own,second=round(float(ev),1),ind=ind,ver=(v.verdict if v is not None else ''),why=(str(v.reason)[:140] if v is not None else ''),strength=g,score=sc,camps=str(r.camps),sc=r.score,oe=r.oe,half=r.half,fake=r.fake,E=r.E,N=r.N,ruwe=r.ruwe,neigh=str(r.neigh)[:80],share=round(1/fac**2,3),hz=zone(sun,T),nofit=False))
    return pd.DataFrame([q for q in out if (q['id'],round(q['P'],3)) not in skip])
# TESS: tic, fit [P,eP,T0,eT0,b,T14 h,Rp,+,-], search depth, S, dips, own ppm, err, sigma, best sigma in another team's light, checker's depth, sigma, verdict
def tessrows(L,al):
    out=[]
    for q in L:
        t=q['tic']; s=al.loc[t]; r=[1.]+[q[k]/q['depth'] for k in ('own_ppm','ind_ppm') if q.get(k)]; m=float(np.mean(r)); e=float(np.std(r,ddof=1)/np.sqrt(len(r))/m/2) if len(r)>1 else 0.; Rp=q['Rp']*np.sqrt(m); up=Rp*np.hypot(q['up']/q['Rp'],e); lo=Rp*np.hypot(q['lo']/q['Rp'],e); R,M,T=float(s.R),float(s.M),float(s.teff); a=(M*(q['P']/365.25)**2)**(1/3); sun=R**2*(T/5772)**4/a**2; oth=q.get('other',np.nan); st=q['ver']=='STANDS'
        sc=sum((q['S']>=7.75 and q['n']>=9,q['own']>=6.95,oth==oth and oth>=4.95,st,st and q['ind']>=6.95)); g='strong' if sc==5 else 'fair' if sc==4 else 'thin'
        out.append(dict(tel='TESS',star=f'TIC {t}',id=t,ra=float(s.ra),dec=float(s.dec),ly=3261.56/float(s.plx),mag=float(s['T']),Rs=round(R,4),Ms=round(M,4),Teff=T,P=q['P'],eP=q['eP'],T0=q['T0']+2457000,eT0=q['eT0'],dur=q['dur'],depth=q['depth']*m,Rp=Rp,up=up,lo=lo,Rp_fit=q['Rp'],b=q['b'],sun=sun,dips=q['n'],own=q['own'],second=oth,ind=q['ind'],ver=q['ver'],strength=g,score=sc,sc=q['S'],hz=zone(sun,T),nofit=False,ratios=[round(v,2) for v in r]))
    return pd.DataFrame(out)
TESS=[dict(tic=340257259,P=.4332609,eP=5.6e-7,T0=2452.4502,eT0=.0013,b=.50,dur=.65,Rp=1.561,up=.137,lo=.127,depth=1352,S=10.3,n=1509,own_ppm=1440,own=10.5,other=7.5,ind_ppm=1527,ind=12.8,ver='STANDS'),
 dict(tic=178447739,P=2.2022133,eP=3.7e-6,T0=3114.7990,eT0=.0018,b=.25,dur=1.00,Rp=2.556,up=.186,lo=.175,depth=10315,S=13.3,n=68,own_ppm=9735,own=17.0,other=7.1,ind_ppm=9134,ind=16.7,ver='STANDS'),
 dict(tic=230112016,P=.3993126,eP=6.3e-7,T0=2754.6339,eT0=.0009,b=.62,dur=.53,Rp=1.589,up=.138,lo=.131,depth=1935,S=8.9,n=1730,own_ppm=2354,own=8.1,ind_ppm=2514,ind=12.6,ver='STANDS'),
 dict(tic=47673683,P=2.4435568,eP=3.5e-6,T0=2994.1741,eT0=.0007,b=.88,dur=.69,Rp=3.765,up=1.294,lo=.469,depth=20480,S=14.6,n=111,own_ppm=21353,own=16.0,ind_ppm=18245,ind=22.9,ver='STANDS'),
 dict(tic=149216550,P=4.2434099,eP=7.4e-6,T0=2613.8481,eT0=.0015,b=.22,dur=1.04,Rp=1.942,up=.130,lo=.127,depth=10230,S=9.9,n=204,own_ppm=9263,own=8.1,ind_ppm=9398,ind=13.4,ver='STANDS'),
 dict(tic=362217726,P=6.0062774,eP=2.3e-5,T0=2699.6506,eT0=.0018,b=.50,dur=1.59,Rp=2.929,up=.207,lo=.203,depth=5894,S=10.3,n=90,own_ppm=7021,own=12.8,other=3.3,ind_ppm=6183,ind=14.1,ver='STANDS'),
 dict(tic=336543173,P=5.9462580,eP=2.3e-5,T0=2825.1038,eT0=.0024,b=.58,dur=1.48,Rp=3.180,up=.272,lo=.259,depth=7162,S=9.4,n=32,own_ppm=6546,own=9.4,other=3.0,ind_ppm=5705,ind=11.0,ver='STANDS'),
 dict(tic=68765545,P=3.5373786,eP=1.15e-5,T0=3042.9993,eT0=.0013,b=.43,dur=1.42,Rp=3.564,up=.214,lo=.208,depth=7800,S=13.6,n=36,own_ppm=7688,own=15.7,other=8.9,ind_ppm=8548,ind=17.1,ver='STANDS'),
 dict(tic=198280477,P=8.1186888,eP=4.2e-5,T0=2738.3720,eT0=.0023,b=.77,dur=1.42,Rp=2.919,up=.282,lo=.277,depth=4603,S=7.45,n=96,own_ppm=5236,own=7.8,other=3.6,ind_ppm=4456,ind=9.0,ver='STANDS'),
 dict(tic=59653852,P=3.4244471,eP=1.4e-5,T0=2303.8409,eT0=.0024,b=.38,dur=1.32,Rp=2.159,up=.178,lo=.172,depth=3292,S=8.2,n=45,own_ppm=3546,own=9.3,other=5.7,ind_ppm=3215,ind=9.6,ver='FALLS'),
 dict(tic=91641193,P=1.9609069,eP=4.3e-6,T0=3381.2039,eT0=.0020,b=.81,dur=.78,Rp=1.758,up=.235,lo=.242,depth=1806,S=7.6,n=61,own_ppm=1652,own=7.0,ind_ppm=1150,ind=5.3,ver='DOUBTFUL')]
def tess():
    al=pd.concat([pd.read_parquet(f'/home/claude/marion/pc/batch{k}.parquet') for k in ('c1','d1','d2')]).drop_duplicates('tid').set_index('tid'); return tessrows(TESS,al)
if __name__=='__main__':
    pd.set_option('display.width',260); C=['star','ly','mag','Rs','P','Rp','up','lo','sun','hz','dips','own','second','ind','ver','strength']; T=tess(); print(T[C+['ratios']].round(2).to_string())
    for b,v in (('k2b',['/home/claude/skeptic/k2n/verdicts.csv']),('k2c',['/home/claude/skeptic/k2m/verdicts.csv'])):
        try: K=k2rows(b,v); print(K[[c for c in C+['Rp_ev','camps','sc','oe','half','E','N','ruwe','share','neigh'] if c in K]].round(2).to_string())
        except Exception as z: print(b,type(z).__name__,z)
