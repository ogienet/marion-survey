# neighbour table: every Gaia DR4 star within 25 arcsec, share of its light in the K2 aperture, eclipse depth it would need, its DR4 light curve folded at our clock
import sys,os,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2t/code'); import nb,vetpix as V,loc,g4k,top
from tpfvet import pixmodel
def table(e,sig,rad=25.):
    S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic'); x=S.loc[e]; r=nb.get(e,float(x.ra),float(x.dec))[1]; dt=2016.5-r.ref_epoch; ra=r.ra+r.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(r.dec)); de=r.dec+r.pmdec.fillna(0)*dt/3.6e6; a0,d0=loc.sky(x,5); a0=x.ra+np.nan_to_num(x.pmra)*(2016.5-x.ref_epoch)/3.6e6/np.cos(np.radians(x.dec)); d0=x.dec+np.nan_to_num(x.pmdec)*(2016.5-x.ref_epoch)/3.6e6
    r['dx']=(ra-a0)*np.cos(np.radians(d0))*3600; r['dy']=(de-d0)*3600; r['sep']=np.hypot(r.dx,r.dy); r['dG']=r.phot_g_mean_mag-x.G; o=r[(r.source_id!=x.source_id)&(r.sep<rad)].sort_values('sep'); out=[]
    cs=sorted({c for s in sig for c in s['camps']}); ap={}
    for c in cs:   # share of a star's light that falls in the aperture (Gaussian core of the fitted width; K2 images also have faint wings, 2 to 3 percent, not included)
        q=pickle.load(open(V.O+f'{e}_{c}.pkl','rb')); ap[c]=q
    for n in o.itertuples():
        fr=[]
        for c in cs:
            q=ap[c]; st=q['star']; ny,nx=q['shape']; yy,xx=np.mgrid[0:ny,0:nx]; f0=pixmodel([1,st[1],st[2],st[3]],yy,xx)[q['core']].sum(); A=None
            f=V.O.replace('/vp/','/cen/')+f'{e}_{c}.pkl'; A=q.get('A')
            if A is None and os.path.exists(f): A=pickle.load(open(f,'rb'))['A']
            if A is not None: d=np.linalg.solve(A,[n.dx,n.dy]); f1=pixmodel([1,st[1]+d[0],st[2]+d[1],max(st[3],.6)],yy,xx)[q['core']].sum(); fr.append(f1/f0)
        share=max(fr) if fr else np.nan; lc=g4k.epoch(n.source_id)
        for s in sig:
            need=s['depth']*10**(.4*n.dG); need2=need/max(share,1e-6); f=g4k.fold(lc,s['P'],s['T0']+2454833-2457000,s['dur'],min(need,1.)) if lc is not None else None
            out.append(dict(epic=e,P=round(s['P'],4),neighbour=str(n.source_id),sep=round(n.sep,1),G=round(n.phot_g_mean_mag,2),dG=round(n.dG,2),ruwe=round(n.ruwe,2),need_all_light=round(need,4),share_in_aperture=round(share,4),need_real=round(need2,3),dr4_points=f['n'] if f else 0,dr4_scatter=round(f['sd'],4) if f else np.nan,in_dip=f['nin'] if f else 0,low_points=f['nlow'] if f else np.nan))
    return pd.DataFrame(out)
if __name__=='__main__':
    pd.set_option('display.width',260); pd.set_option('display.max_columns',40); L=[l.split() for l in open(V.W+'data/groups.txt') if l.strip()]
    for a in sys.argv[1:]:
        e=int(a); sig=top.signals(e,[float(l[2]) for l in L if int(l[1])==e]); T=table(e,sig); print(e,'no Gaia star within 25 arcsec' if not len(T) else '\n'+T.to_string(index=False),flush=True); T.to_csv(V.W+f'out/top/{e}_neighbours.csv',index=False)
