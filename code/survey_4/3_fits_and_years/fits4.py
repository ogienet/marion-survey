import sys,json,pickle; sys.path.insert(0,'/home/claude/marion/sib'); from duofit import fit
LL={k:{int(n):v for n,v in d.items()} for k,d in json.load(open('/home/claude/marion/sib/tessyears.json')).items()}; O={}
def go(nm,*a,**k): o,S=fit(*a,**k); O[nm]=o; pickle.dump(O,open('/home/claude/marion/sib/fits4.pkl','wb')); json.dump(O,open('/home/claude/marion/sib/fits4.json','w'),indent=0); print()
if sys.argv[1]=='duo':
    go('212621588',212621588,[(6,2411.290),(17,3371.3825)],.3777,.3661,3549.9,eR=.03,years=range(1,19),T14=2.9,LL=LL['178943458'])
    go('211711685L',211711685,[(5,2312.97),(16,3294.31)],.9162,.9417,5491.9,eR=.04,years=[1,2,3,4,5,8,9,10,11],T14=8.4,LL=LL['46378204'],paths=('sib/vp_all/',))
    go('211351097',211351097,[(5,2328.83),(18,3442.29)],1.0992,1.0594,5928.6,eR=.04,years=range(1,22),T14=6.0,LL=LL['437030979'])
    go('212563850',212563850,[(6,2459.24),(17,3395.84)],.6085,.5948,4305.2,eR=.03,years=range(1,13),T14=4.8,LL=LL['178973368'])

if sys.argv[1]=='known':
    try: O.update(pickle.load(open('/home/claude/marion/sib/fits4.pkl','rb')))
    except Exception: pass
    go('211904757',211904757,[(5,2318.30),(16,3301.97),(18,3453.29)],.3411,.3239,3554.,eR=.03,P=75.6658,cyc=[-13,0,2],T14=3.7)
    go('211407372',211407372,[(5,2322.63),(5,2365.21),(18,3429.71)],.4590,.4560,3706.,eR=.03,P=42.58,cyc=[-1,0,25],T14=2.7)
    go('211711685',211711685,[(5,2323.765),(5,2373.61),(16,3270.767),(16,3320.61),(18,3420.296)],.9162,.9417,5491.9,eR=.04,P=49.8432,cyc=[-19,-18,0,1,3],T14=6.1,paths=('sib/vp_all/',))
    go('211514919',211514919,[(16,3288.10),(18,3439.10)],1.0865,1.0499,5906.4,eR=.04,P=50.3326,cyc=[0,3],T14=6.2)   # the dip at 3338.43 lies in a jump of the telescope and is left out
    go('212157852',212157852,[(5,2319.67),(16,3330.93),(18,3422.86)],.9422,.9638,5584.4,eR=.04,P=91.9306,cyc=[-11,0,1],T14=7.,src='bright')
    go('211828663',211828663,[(5,2351.287),(16,3305.334),(18,3435.43)],.5865,.5767,3695.,eR=.03,P=43.3660,cyc=[-22,0,3],T14=2.5)
if sys.argv[1]=='k2102':
    O.update(pickle.load(open('/home/claude/marion/sib/fits4.pkl','rb'))); import pandas as pd; x=pd.read_parquet('/home/claude/marion/k2d/data/sample_k2.parquet').drop_duplicates('epic').set_index('epic').loc[211970147]; print('star',x.R,x.M,x.Teff,x.dist,x.Kp)
    d=[(5,2346.922),(16,3308.549),(18,3445.924)]
    go('211970147',211970147,d,float(x.R),float(x.M),float(x.Teff),eR=.04,P=68.6874,cyc=[-14,0,2],T14=2.1)
    go('211970147x2',211970147,d,float(x.R),float(x.M),float(x.Teff),eR=.04,P=137.3748,cyc=[-7,0,1],T14=2.1)
