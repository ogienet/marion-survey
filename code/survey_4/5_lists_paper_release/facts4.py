# numbers for the paper of Data Release 4: next transits, years that remain, checks of each dip
import sys,json,pickle,datetime as dt,numpy as np,pandas as pd; H='/home/claude/marion/'; sys.path[:0]=[H+'final',H+'sib']; import dips as X
from astropy.time import Time; BK=2454833.; P4=H+'paper4/'
M=pd.read_csv(H+'final/marion_r4.csv'); G=pd.read_csv(H+'final/marion_g_r4.csv'); A=pd.concat([M,G],ignore_index=True); FIT=json.load(open(H+'sib/fits4.json')); Q={}
j0=Time(dt.datetime(2027,1,1),scale='utc').tdb.jd; q=[]
def nxt(nm,star,P,eP,T0,eT0,ra,dec,k,note=''):
    n0=int(np.ceil((j0-T0)/P)); return [(nm,star,note,X.rnd(X.geo(T0+n*P,ra,dec)).strftime('%Y-%m-%d %H:%M'),round(T0+n*P,4),max(1,round(1440*np.hypot(eT0,n*eP)))) for n in range(n0,n0+k)]
for _,r in A.iterrows():
    k=5 if r.P<20 else 4
    q+=nxt(r['name'],r.star,r.P,r.eP,r['T0'],r.eT0,r.ra,r.dec,k,{'Marion-G74 b':'for a year of 53.34 days; other years are possible','Marion-G76 c':'every other date fails if the year is twice as long'}.get(r['name'],''))
Z=pd.read_csv(H+'final/set_aside_r4.csv').set_index('key'); OTH={'211711685c':'outer planet of EPIC 211711685','212157852b':'planet of EPIC 212157852','212563850c':'planet of EPIC 212563850','211351097b':'planet of EPIC 211351097'}
for k,note in (('211711685c','outer planet of Marion-133, for a year of 196.26 days; no number, others saw a dip first'),('212157852b','no number, other teams followed the star'),('212563850c','for a year of 85.15 days, others are possible; no number, others listed a second planet'),('211351097b','for a year of 53.02 days, others are possible; no number, others saw both dips')):
    r=Z.loc[k]; q+=nxt(OTH[k],r.star,r.P,r.eP,r['T0'],r.eT0,r.ra,r.dec,3,note)
N=pd.DataFrame(q,columns=['name','star','note','mid_transit_utc_at_earth','mid_transit_bjd_tdb','uncertainty_min']); N.to_csv(P4+'data/next_transits_2027.csv',index=False); print(N.groupby(['name','star']).first().to_string())
# years that remain for planets seen once in each of two campaigns
Y=[]
for nm,ft,e in (('Marion-G74 b','212621588',212621588),('','211711685L',211711685),('','212563850',212563850),('','211351097',211351097)):
    r=A[A.name==nm].iloc[0] if nm else None; x=pd.read_csv(H+'final/set_aside_r4.csv') if not nm else None; r=r if nm else x[(x.id==e)&(x.two==True)].iloc[0]
    LT=json.load(open(H+'sib/tessyears.json'))[{'212621588':'178943458','211711685L':'46378204','212563850':'178973368','211351097':'437030979'}[ft]]; w0={n:w*np.exp(-LT.get(str(n),0.)) for n,P,w,b in FIT[ft]['years']}; k0=sum(w0.values()); lab=nm or OTH[{211711685:'211711685c',212563850:'212563850c',211351097:'211351097b'}[e]]
    for n,P,w,b in FIT[ft]['years']:
        a=(r.Ms*(P/365.25)**2)**(1/3); s=r.Rs**2*(r.Teff/5772)**4/a**2; e_=FIT[ft]['gap'][1]/n; t2=BK+FIT[ft]['tc'][1][0]; f=nxt(nm,r.star,P,e_,t2,FIT[ft]['tc'][1][1],r.ra,r.dec,1)[0]
        Y.append((lab,r.star,n,round(P,4),round(e_,5),round(100*w,1),round(100*w0[n]/k0,1),round(b,2),round(s,2),f[3],f[5]))
Y=pd.DataFrame(Y,columns=['name','star','whole_number','year_d','year_err_d','weight_percent','weight_percent_without_tess','impact_parameter','light_earth','first_transit_after_2027_01_01_utc','uncertainty_min']); Y.to_csv(P4+'data/years_that_remain.csv',index=False); print(Y.to_string())
g=Y[Y.name=='Marion-G74 b']; c=[(100.,1.1)]; print('light range',g.light_earth.min(),g.light_earth.max(), 'weight of years with light',{s:round(g[g.light_earth.between(*b)].weight_percent.sum(),1) for s,b in dict(inside=(.25,.93),wide=(.23,1.5),cold=(0,.23)).items()})
A['ndays']=(j0-A['T0'])/A.P
json.dump({'n':len(A)},open(P4+'facts.json','w'))
