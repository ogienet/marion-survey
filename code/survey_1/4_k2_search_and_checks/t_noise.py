import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import numpy as np,pandas as pd,k2lc as K,phot,fetch,k2pipe as G,concurrent.futures as cf
d=pd.read_parquet('/home/claude/marion/k2/data/k2targets.parquet'); d=d[(d.k2_kepmagflag=='gri')&(d.k2_kepmag-d.k2_jmag>2.9)&(d.k2_kepmag.between(14,18.6))&(d.k2_kmag>0)]; d=d[d.k2_campaign_str.isin(['3','5','6','8','12','15','17'])]
d=pd.concat([d[(d.k2_kepmag.between(a,a+0.5))].sample(6,random_state=3) for a in np.arange(14,18.5,0.5)])
def one(q):
    e,c,kp,ra,de=q; b=K.get(K.u_tp(e,c)); x=fetch.ev(e,c); y=fetch.sf(e,c); return q,b,x,y
def sg(cad,f,ok):
    i=cad-cad.min(); n=i.max()+1; F=np.zeros(n);O=np.zeros(n,bool);F[i]=np.where(ok,f,0);O[i]=ok; m=np.median(F[O]); rc,r,w,info=G.clean(F/m-1 if m>10 else F,O,0.6); 
    if rc: return np.nan,np.nan
    g=w>0; k=np.convolve(np.where(g,r,0),np.ones(4),'same')/4; gg=np.convolve(g.astype(float),np.ones(4),'same')>3.5; return info[0]*1e6,1.4826*np.median(np.abs(k[gg]))*1e6
with cf.ThreadPoolExecutor(4) as ex:
    for q,b,x,y in ex.map(one,[(int(a),int(b),c,r,s) for a,b,c,r,s in zip(d.epic_number,d.k2_campaign_str,d.k2_kepmag,d.ra,d.dec)]):
        o=[]
        o.append(sg(x[0],x[2],x[3]) if x is not None else (np.nan,np.nan)); o.append(sg(y[0],y[2],y[3]) if y is not None else (np.nan,np.nan)); s=''
        if b is not None:
            r=phot.lightcurve(phot.parse(b),q[3],q[4])
            if r is not None:
                for a in('opt','best','big'):
                    yc,_=phot.decor(r,r['lc'][a][0]); z=sg(r['cad'],yc+1,np.isfinite(yc)); o.append(z)
                s=f"npix {r['npix']} off {r['cx']-r['px']:.1f},{r['cy']-r['py']:.1f} phot {r['lc']['opt'][1]*1e6:.0f}/{r['lc']['best'][1]*1e6:.0f}"
        print(q[0],q[1],f'Kp {q[2]:.2f}','| 30min/2h ppm: EV %.0f/%.0f SF %.0f/%.0f'%(o[0]+o[1]),' '.join('%s %.0f/%.0f'%((a,)+z) for a,z in zip(('opt','best','big'),o[2:])),s,flush=True)
