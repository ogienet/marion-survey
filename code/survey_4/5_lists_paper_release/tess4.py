"""TESS at the predicted transits of the candidates with long years: depth of its light at every predicted date, against the mean depth of the K2 dips"""
import sys,numpy as np,pandas as pd; H='/home/claude/marion/'; sys.path[:0]=[H+'sib']; import tesslong as TL
r=pd.concat([pd.read_csv(H+'final/marion_r4.csv'),pd.read_csv(H+'final/marion_g_r4.csv')]).set_index('name'); F=pd.read_csv(H+'release/marion-survey-data-release-4/tables/folded_transits.csv')   # the dips as K2 saw them
TIC={'Marion-4 c':175264879,'Marion-133 b':46378204,'Marion-G74 b':178943458,'Marion-G75 b':366399453,'Marion-G76 c':175262071,'Marion-G77 b':21339163}; O=[]
def look(nm,tic,P,T0,dur,exp,D,note=''):
    H_=dur/24*.92; o=TL.scan(D,H_); a=T0-2457000.
    for k,(c,d,s) in o.items():
        t=D[k][0]
        for m in range(int(np.ceil((t[0]-a)/P)),int(np.floor((t[-1]-a)/P))+1):
            q=TL.dep(*D[k],a+m*P,H_)
            O.append((nm,k[1],k[0],round(a+m*P+2457000,3),'' if q is None else round(q[0]*1e6),round(s*1e6),round(exp),note if q is not None else 'no usable light at that time'))
for nm,tic in TIC.items():
    D=TL.load(tic); x=r.loc[nm]; g=F[(F.name==nm)&(F.hours_from_mid_transit.abs()<.4*x.dur)]; w=1/g.error_percent**2; e=-1e4*float((w*g.light_change_percent).sum()/w.sum()); print(nm,tic,'sectors',sorted({k[1] for k in D}),'expected',round(e)); look(nm,tic,x.P,x['T0'],x.dur,e,D)
    if nm=='Marion-4 c': look('Marion-4 b',tic,26.67138,2458101.6791,1.51,860,D)
    if nm=='Marion-G76 c': look('Marion-G76 c',tic,2*x.P,x['T0']+x.P,x.dur,e,D,'a date that only the shorter year of 68.69 days has')
t=pd.DataFrame(O,columns=['name','sector','light_curve','predicted_transit_bjd','depth_ppm','err_ppm','expected_ppm','note']); t.to_csv(H+'paper4/data/tess_at_predicted_transits.csv',index=False); print(t.to_string())
