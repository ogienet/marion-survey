"""Is the year right? For every candidate with three or more dips: the light at the extra dates that a half to a sixth of the year (and other fractions that keep two of the dips) would add."""
import numpy as np,pandas as pd,sys,json; H='/home/claude/marion/'; BK=2454833.
A=pd.concat([pd.read_csv(H+'final/marion_r4.csv'),pd.read_csv(H+'final/marion_g_r4.csv')],ignore_index=True)
OTH={211904757:[(26.67138,3268.6791,1.51)],211711685:[(15.4625,2310.87,3.6),(1e5,2312.9867,9.41),(1e5,3294.2981,9.41)],211970147:[(9.91675,2316.57,3.0)],248604454:[(9.768789,3120.1098,2.56)],206344313:[(2.45779,2179.1507,1.78),(5.2327,2145.9102,2.6)],211407372:[],211514919:[]}
def dep(t,y,s,tc,h,mk):
    x=np.abs(t-tc)*24; i=(x<h*.42)&np.isfinite(y)&~mk; o=(x>h*.55+.3)&(x<h*.55+9)&np.isfinite(y)&~mk
    if i.sum()<max(2,h/.49*.35) or o.sum()<8: return None
    p=np.polyfit(t[o]-tc,y[o],1); r=y[o]-np.polyval(p,t[o]-tc); k=np.abs(r)<4*s; p=np.polyfit(t[o][k]-tc,y[o][k],1); return -(y[i]-np.polyval(p,t[i]-tc)).mean(),s/np.sqrt(i.sum())
R=[]
for _,r in A.iterrows():
    e=int(r.id)
    if r.ndip<3: continue
    d=pd.read_csv(H+f'sib/lc4/{e}.csv'); t=d.time_bjd.values-BK; mk=np.zeros(len(t),bool)
    for P,T0,h in OTH[e]: mk|=np.abs((t-T0+P/2)%P-P/2)*24<h*.62+.3
    T0=r['T0']-BK
    for fr in (2,3,4,5,6):
        P=r.P/fr; out={}
        for v,c in (('own','flux'),('everest','flux_everest')):
            y=(d[c].values-1)*1e6; g=np.isfinite(y); S=[]
            for n in range(int(np.floor((t.min()-T0)/P)),int(np.ceil((t.max()-T0)/P))+1):
                if n%fr==0: continue
                camp=d.campaign.values[np.argmin(np.abs(t-(T0+n*P)))]; s=1.4826*np.nanmedian(np.abs(y[(d.campaign==camp)&~mk]-np.nanmedian(y[(d.campaign==camp)&~mk]))); q=dep(t,y,s,T0+n*P,r.dur,mk)
                if q: S.append((n,)+q)
            if not S: out[v]=(0,np.nan,np.nan); continue
            S=np.array(S); w=1/S[:,2]**2; out[v]=(len(S),(S[:,1]*w).sum()/w.sum(),1/np.sqrt(w.sum()))
        f=[]
        for v,c in (('own','flux'),):
            y=(d[c].values-1)*1e6
            for n in range(int(np.floor((t.min()-T0)/r.P)),int(np.ceil((t.max()-T0)/r.P))+1):
                camp=d.campaign.values[np.argmin(np.abs(t-(T0+n*r.P)))]; s=1.4826*np.nanmedian(np.abs(y[(d.campaign==camp)&~mk]-np.nanmedian(y[(d.campaign==camp)&~mk]))); q=dep(t,y,s,T0+n*r.P,r.dur,mk)
                if q: f.append(q)
        f=np.array(f); full=(f[:,0]/f[:,1]**2).sum()/(1/f[:,1]**2).sum(); n_,x,ex=out['own']; m_,z,ez=out['everest']
        # red noise: scatter of the same measure at random dates
        R.append(dict(name=r['name'],star=r.star,year_d=round(r.P,4),fraction_of_year=f'1/{fr}',extra_dates_seen=n_,depth_of_the_dips_ppm=round(full),depth_at_extra_dates_ppm=round(x) if x==x else np.nan,err_ppm=round(ex) if ex==ex else np.nan,full_dip_excluded_sigma=round((full-x)/ex,1) if x==x else np.nan,depth_at_extra_dates_everest_ppm=round(z) if z==z else np.nan,err_everest_ppm=round(ez) if ez==ez else np.nan))
R=pd.DataFrame(R); R.to_csv(H+'paper4/data/dates_in_between.csv',index=False); print(R.drop(columns=['star']).to_string())
