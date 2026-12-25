# share of the star's light in each aperture (all Gaia stars within 20 arcsec counted): sizes are divided by the square root of it
import sys,os,pickle,json,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2e/code'); import vetpix as V,nb; from tpfvet import pixmodel; S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic')
def share(e):
    x=S.loc[e]; n=nb.get(e,float(x.ra),float(x.dec))[1].copy(); dt=2016.5-n.ref_epoch; ra=n.ra+n.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(n.dec)); de=n.dec+n.pmdec.fillna(0)*dt/3.6e6; a0=x.ra+np.nan_to_num(x.pmra)*(2016.5-x.ref_epoch)/3.6e6/np.cos(np.radians(x.dec)); d0=x.dec+np.nan_to_num(x.pmdec)*(2016.5-x.ref_epoch)/3.6e6; n['dx']=(ra-a0)*np.cos(np.radians(d0))*3600; n['dy']=(de-d0)*3600; n=n[(n.source_id!=x.source_id)&(np.hypot(n.dx,n.dy)<20)&~((np.hypot(n.dx,n.dy)<.45)&((n.phot_g_mean_mag-x.G).abs()<.2))]; out={}
    for f in sorted(q for q in os.listdir(V.O) if q.startswith(f'{e}_')):
        o=pickle.load(open(V.O+f,'rb')); 
        if 'A' not in o: continue
        st=o['star']; ny,nx=o['shape']; yy,xx=np.mgrid[0:ny,0:nx]; w=max(st[3],.6); A=np.linalg.inv(o['A']); tm=pixmodel([1,st[1],st[2],w],yy,xx); r={}
        # the fitted peak may be the blend of two very close stars; good enough for shares
        for nm in('all','small'):
            m=o['mask'][nm]; t=tm[m].sum(); c=sum(10**(-.4*(q.phot_g_mean_mag-x.G))*pixmodel([1,st[1]+(A@[q.dx,q.dy])[0],st[2]+(A@[q.dx,q.dy])[1],w],yy,xx)[m].sum() for q in n.itertuples()); r[nm]=round(float(t/(t+c)),3)
        out[f.split('_')[1][:-4]]=r
    return out
if __name__=='__main__':
    D=pd.read_csv(V.W+'out/vet_auto2.csv'); R={}
    for e in dict.fromkeys(D.epic):
        try: R[str(e)]=share(int(e))
        except Exception as z: print(e,type(z).__name__,z)
    json.dump(R,open(V.W+'data/share.json','w')); print({k:v for k,v in R.items() if any(q['all']<.985 for q in v.values())})
