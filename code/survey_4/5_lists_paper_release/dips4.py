"""Every single dip of the candidates of Data Release 4: light around the predicted time, straight line of the star taken out, and the fitted transit."""
import sys,pickle,json,numpy as np,pandas as pd; sys.path[:0]=['/home/claude/marion/sib']; import duofit as DF
H='/home/claude/marion/'; O=pickle.load(open(H+'sib/fits4.pkl','rb')); BK=2454833.; A=pd.concat([pd.read_csv(H+'final/marion_r4.csv'),pd.read_csv(H+'final/marion_g_r4.csv'),pd.read_csv(H+'final/set_aside_r4.csv').query("key=='211711685c'").assign(name='outer planet of EPIC 211711685')],ignore_index=True)   # the outer planet of Marion-133 has no number: Kovacs (2020) had seen a dip of it
FITS={'Marion-4 c':'211904757','Marion-133 b':'211711685','Marion-G74 b':'212621588','Marion-G75 b':'211407372','Marion-G76 c':'211970147','Marion-G77 b':'211514919','outer planet of EPIC 211711685':'211711685L'}
OTHER={211904757:[(26.67138,3268.6791,1.51)],211711685:[(15.4625,2310.87,3.6)],211970147:[(9.91675,2316.57,3.0)]}
def dips(nm):
    r=A[A.name==nm].iloc[0]; o=O[FITS[nm]]; d=pd.read_csv(H+f'sib/lc4/{int(r.id)}.csv'); t=d.time_bjd.values-BK; T=o['T14_h'][0]
    tc=[x[0] for x in o['tc']]
    if nm=='Marion-G77 b': tc=[tc[0],tc[0]+r.P,tc[1]]      # the middle one lies in a jump of the telescope and was left out of the fit
    out=[]
    oth=list(OTHER.get(int(r.id),[]))
    if nm=='Marion-133 b': oth+=[(1e5,2312.9862,9.41),(1e5,3294.2982,9.41)]
    if nm=='outer planet of EPIC 211711685': oth+=[(49.84319,3270.7716,5.92)]
    if nm=='Marion-4 c': pass
    k,b=o['k'][0],o['b'][0]; u=DF.ld(r.Teff); xm=np.linspace(-2.6*T,2.6*T,301); m=DF.model(xm/24,np.array([k]),np.array([b]),np.array([T/24]),np.array([0.]),u)[0]*1e6
    for c0 in tc:
        x=(t-c0)*24; w=np.abs(x)<max(2.6*T,6.); mk=np.zeros(len(t),bool)
        for P,T0,h in oth: mk|=np.abs((t-T0+P/2)%P-P/2)*24<h*.6+.3
        q={}
        for v in ('flux','flux_everest','flux_k2sff'):
            y=(d[v].values-1)*1e6; g=w&np.isfinite(y)&~mk; off=g&(np.abs(x)>.58*T+.25)
            if off.sum()<6: continue
            p=np.polyfit(x[off],y[off],1); z=y-np.polyval(p,x); s=1.4826*np.median(np.abs(z[off]-np.median(z[off]))); g&=~(off&(np.abs(z)>4*s)); f=np.interp(x,xm,m); i=g&(np.abs(x)<.5*T+.3); W=1/s**2; A_=(z[i]*f[i]).sum()/(f[i]**2).sum(); eA=s/np.sqrt((f[i]**2).sum()); q[v]=(x[g],z[g],s,A_,eA,int((g&(np.abs(x)<.5*T)).sum()))
        out.append(dict(name=nm,t=c0+BK,camp=int(d.campaign.values[np.argmin(np.abs(t-c0))]),T=T,q=q,xm=xm,m=m,depth=-m.min()))
    return out
if __name__=='__main__':
    D={n:dips(n) for n in FITS}; pickle.dump(D,open(H+'final/dips_r4.pkl','wb')); rows=[]
    for n,L in D.items():
        for z in L:
            r=dict(name=n,campaign=z['camp'],mid_transit_bjd=round(z['t'],4))
            for v,s in (('flux','own'),('flux_everest','everest'),('flux_k2sff','k2sff')):
                if v in z['q']: a=z['q'][v]; k2=O[FITS[n]]['depth_ppm']; r[f'depth_{s}_ppm']=round(a[3]*k2); r[f'depth_{s}_err_ppm']=round(a[4]*k2); r[f'points_{s}']=a[5]
            rows.append(r)
    R=pd.DataFrame(rows); print(R.to_string()); R.to_csv(H+'paper4/data/single_dips_long.csv',index=False)
