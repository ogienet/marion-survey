# run the pixel test for chosen candidates: pix.py epic[:it] ...  -> prints centroid offsets and per-neighbour fits, saves arrays
import sys,os,pickle; sys.path.insert(0,'/home/claude/marion/k2/code'); import post,phot,tpfvet,k2lc as K,pandas as pd,numpy as np
s=pd.read_parquet(post.W+'sample_k2.parquet').set_index('epic'); I,q=post.load('real'); os.makedirs(post.O+'pix',exist_ok=True)
def sky(e,c):
    ep={0:2014.3,1:2014.5,2:2014.7,3:2014.95,4:2015.2,5:2015.4,6:2015.6,7:2015.85,8:2016.1,102:2016.6,111:2016.8,112:2016.85,12:2017.1,13:2017.3,14:2017.5,15:2017.75,16:2018.05,17:2018.25,18:2018.45,19:2018.7}[int(c)]; x=s.loc[e]; dt=ep-x.ref_epoch; return x.ra+np.nan_to_num(x.pmra)*dt/3.6e6/np.cos(np.radians(x.dec)),x.dec+np.nan_to_num(x.pmdec)*dt/3.6e6
def run(e,it=None,eph=None,neigh=()):
    x=q[(q.epic==e)].sort_values('it'); 
    if eph is None: y=x[x.it==it] if it is not None else x[x.kind=='multi']; y=y.iloc[0]; eph=[(y.P,y.T0,y.dur)]; camps=y.camps; eph+=[(p.P,p.T0,p.dur) for p in x[(x.it!=y.it)&(x.S>7)&(x.kind=='multi')].itertuples()]
    else: camps=x.camps.iloc[0] if len(x) else ''
    out=[]
    for c in str(camps).split('/'):
        b=K.get(K.u_tp(e,int(c)))
        if b is None: out.append((c,None)); continue
        d=phot.parse(b); a,dd=sky(e,c); v=tpfvet.vet(d,a,dd,eph,neigh); out.append((c,v))
    return eph,out
if __name__=='__main__':
    for a in sys.argv[1:]:
        e=int(a.split(':')[0]); it=int(a.split(':')[1]) if ':' in a else None; eph,o=run(e,it)
        for c,v in o:
            if v is None: print(e,c,'no pixel file or no star'); continue
            print(f"{e} C{c} P={eph[0][0]:.4f} | S/N at star {v['snr_star']:.1f}; best position off by {v['off']:.2f}+-{v['eoff']:.2f} arcsec; chi2 star {v['chi_star']:.1f} free {v['chi_free']:.1f} null {v['chi_null']:.1f} ({v['npx']} px) | depth ppm "+' '.join(f"{k} {d*1e6:.0f}+-{s_*1e6:.0f}" for k,(d,s_,_) in v['ap'].items())+' | centroid says source at '+', '.join(f"{a:+.1f}+-{b:.1f}" for a,b in v['src'])+' arcsec from the light centre',flush=True)
            pickle.dump({k:w for k,w in v.items() if not k.startswith('res_')},open(post.O+f'pix/{e}_{c}_{eph[0][0]:.3f}.pkl','wb'))
