# position of the star relative to the light centre of the aperture (neighbours pull the light centre towards themselves): corrected centroid test, and the same test for each neighbour
import sys,os,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import fast as F,vetpix as V,nb
from tpfvet import pixmodel; S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic')
def run(e,k,camps=None,verbose=True):
    x=S.loc[e]; n=nb.get(e,float(x.ra),float(x.dec))[1]; dt=2016.5-n.ref_epoch; ra=n.ra+n.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(n.dec)); de=n.dec+n.pmdec.fillna(0)*dt/3.6e6; a0=x.ra+np.nan_to_num(x.pmra)*(2016.5-x.ref_epoch)/3.6e6/np.cos(np.radians(x.dec)); d0=x.dec+np.nan_to_num(x.pmdec)*(2016.5-x.ref_epoch)/3.6e6; n['dx']=(ra-a0)*np.cos(np.radians(d0))*3600; n['dy']=(de-d0)*3600; n['sep']=np.hypot(n.dx,n.dy); q=n[(n.source_id!=x.source_id)&(n.sep<16)].copy(); q['f']=10**(-.4*(q.phot_g_mean_mag-x.G))
    fs=sorted(f for f in os.listdir(V.O) if f.startswith(f'{e}_')); os_=[pickle.load(open(V.O+f,'rb')) for f in fs]; os_=[o for o in os_ if 'res' in o and (camps is None or o['camp'] in camps)]; j=F.joint(os_,k,[o['camp'] for o in os_]); po=j['pos']; P=os_[0]['ephs'][k][0]
    # share of each star's light in the centroid aperture (radius 2.05 pixels round the measured centre)
    o=os_[0]; st=o['star']; ny,nx=o['shape']; yy,xx=np.mgrid[0:ny,0:nx]; cc=(np.hypot(xx-st[1],yy-st[2])<2.05)&np.isfinite(o['im']); f0=pixmodel([1,st[1],st[2],st[3]],yy,xx)[cc].sum(); Ai=np.linalg.inv(o['A']); L=[]
    for r in q.itertuples(): d=Ai@[r.dx,r.dy]; m=pixmodel([1,st[1]+d[0],st[2]+d[1],st[3]],yy,xx)*cc; s=m.sum()/f0; c=((m*(xx-st[1])).sum()/max(m.sum(),1e-9),(m*(yy-st[2])).sum()/max(m.sum(),1e-9)); L.append((r.source_id,r.sep,r.phot_g_mean_mag-x.G,r.f*s,o['A']@np.array(c)))
    tot=1+sum(l[3] for l in L); lc=sum((l[3]*l[4] for l in L),np.zeros(2))/tot; W_=np.linalg.inv(po['C']); chi=lambda p:float((po['p']-p)@W_@(po['p']-p)); c0=chi(-lc); out=dict(chi_centre=po['chi'],chi_star=c0,p_star=-lc,nb=[(l[1],l[2],l[3]/tot,chi(l[4]-lc)) for l in L if l[3]>1e-3],share=1/tot)
    if verbose: print(f"{e} P {P:.4f}: dimming at E {po['p'][0]:+.2f} N {po['p'][1]:+.2f} from the light centre; the star is at E {-lc[0]:+.2f} N {-lc[1]:+.2f} and gives {100/tot:.0f}% of the light: chi2 {po['chi']:.1f} -> {c0:.1f}"+''.join(f" | neighbour {a:.1f} as dG {b:+.1f}, {f*100:.1f}% of the light, chi2 {c:.0f}, would need {j['all']['d']/f*100:.1f}% eclipse" for a,b,f,c in out['nb']),flush=True)
    return out
if __name__=='__main__':
    for a in sys.argv[1:]: e,k=(a.split(':')+['0'])[:2]; run(int(e),int(k))
