# every group signal against all published K2 periods: (1) same star (EPIC, or another EPIC number within 6 arcsec), (2) same clock on any other star
import sys,numpy as np,pandas as pd; W='/home/claude/marion/k2/'
RAT=(('1:1',1.),('1:2',.5),('2:1',2.),('1:3',1/3.),('3:1',3.),('2:3',2/3.),('3:2',1.5))
def load():
    A=pd.read_parquet(W+'out/k2_lit.parquet'); I=pd.read_parquet('/home/claude/marion/known/epic_info.parquet'); I=I[I.epic>2e8].drop_duplicates('epic').set_index('epic'); A['ra']=I.ra.reindex(A.epic).values; A['dec']=I.dec.reindex(A.epic).values
    k=pd.read_parquet(W+'data/k2pandc.parquet'); m=pd.read_csv('/home/claude/marion/known/master.csv',low_memory=False); m=m[m.name.astype(str).str.contains('EPIC|K2-|^2[0-5]\\d{7}')]; m['epic']=pd.to_numeric(m.name.astype(str).str.extract(r'(2[0-5]\d{7})')[0],errors='coerce'); m['T0']=m.epoch_bjd-2454833
    B=pd.DataFrame(dict(epic=m.epic.fillna(0).astype('int64'),P=m.period_d,T0=m['T0'],depth=m.depth_ppm,disp=m.disposition.astype(str),src=m.source.astype(str)+': '+m.reference.astype(str).str[:40],kind=m.kind,ra=m.ra,dec=m.dec)); x=pd.read_csv(W+'data/extra_known.csv'); print('extra_known columns',x.columns.tolist())
    pc=next((c for c in x.columns if c.lower() in('p','period','period_d')),None); ec=next(c for c in x.columns if 'epic' in c.lower() or c.lower()=='star'); sc=next((c for c in x.columns if 'src' in c.lower() or 'source' in c.lower() or 'ref' in c.lower()),None); E=pd.DataFrame(dict(epic=pd.to_numeric(x[ec],errors='coerce').fillna(0).astype('int64'),P=x[pc] if pc else np.nan,T0=np.nan,depth=np.nan,disp='',src='recent list: '+(x[sc].astype(str) if sc else ''),kind='candidate')); E['ra']=I.ra.reindex(E.epic).values; E['dec']=I.dec.reindex(E.epic).values
    return pd.concat([A,B,E],ignore_index=True),I
def match(A,ra,dec,e,P,T0,camps_t=None,tol=1e-3):
    sep=np.hypot((A.ra-ra)*np.cos(np.radians(dec)),A.dec-dec)*3600; same=(A.epic==e)|(sep<6); s=A[same].copy(); s['ratio']=[next((n for n,f in RAT if abs(p/(P*f)-1)<5*tol),'') if p>0 else '?' for p in s.P]
    o=A[~same&(A.P>0)].copy(); o['sep']=sep[~same&(A.P>0)]; hit=[]
    for n,f in RAT[:3]:
        z=o[np.abs(o.P/(P*f)-1)<tol].copy(); 
        if not len(z): continue
        Q=np.minimum(z.P,P); ph=((z['T0']-T0+Q/2)%Q-Q/2); z['ratio']=n; z['dT']=ph; hit.append(z)
    return s,(pd.concat(hit).sort_values('sep') if hit else o.head(0))
if __name__=='__main__':
    pd.set_option('display.width',250); pd.set_option('display.max_colwidth',70); A,I=load(); print(len(A),'published periods'); S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); G=pd.read_pickle(W+'out/grp_sig.pkl'); L=[l.split() for l in open(W+'data/groups.txt') if l.strip()]; want=sys.argv[1] if len(sys.argv)>1 else 'ABC'
    for g,e,P in (l[:3] for l in L):
        if g not in want: continue
        e=int(e);P=float(P); q=G[(G.epic==e)&(np.abs(G.P/P-1)<2e-3)].sort_values(['alone','S'],na_position='first'); T0=q.T0.iloc[0] if len(q) else np.nan; P=q.P.iloc[0] if len(q) else P; s,o=match(A,S.ra[e],S.dec[e],e,P,T0); lim=0.15; near=o[(o.sep<3600*1.5)|((np.abs(o.dT)<0.06)&(o.sep<3600*12))]
        print(f"## {g} {e} P {P:.5f} T0 {T0:.3f}"); print('   same star: '+('; '.join(f"{r.src[:52]} P {r.P:.5f} {r.disp[:14]} {('= '+r.ratio) if r.ratio else ''}" for r in s.drop_duplicates(['src','P']).itertuples()) or 'nothing')); print(f"   same clock within 0.1%: {len(o)} other stars in the lists; "+('; '.join(f"{r.epic} {r.ratio} P {r.P:.5f} {r.src[:30]} {r.disp[:8]} {r.sep/60:.0f}' dT {r.dT:+.2f} d" for r in near.head(6).itertuples()) or 'none near or in phase'))
