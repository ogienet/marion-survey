"""blind false-alarm rate of the pass rule: random clocks (period within +-12 % of a claimed one, any phase) in the data with ALL claimed dips cut out,
same +-0.03 d freedom; pass = >=4 sigma in own AND >=4 sigma in K2SFF AND deeper than all shifted clocks is implied by the 4-sigma rule only"""
import run_sig as rs
from run_sig import *
rng=np.random.default_rng(77); rowsout=[]
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()} if os.path.exists(B+'out/extra.json') else {}
for e in [int(x) for x in LIST.epic.unique() if str(int(x)) in CH]:
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; cut=sigs+EX.get(e,[]); L=lcset(own,dur,cut); F=lcset(S,dur,cut); off=np.arange(-0.03,0.0301,0.0075); n=300; A=np.zeros((n,2)); U=np.zeros((n,2))
        for k in range(n):
            P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1)
            for j,X in enumerate((L,F)):
                d,er,_=clock_fast(X,P1,T1+off); z=d/er; A[k,j]=np.nanmax(z) if np.isfinite(z).any() else np.nan; U[k,j]=z[len(off)//2]
        sd=np.nanstd(U,0); Z=A/sd; rowsout.append((r.no,e,sd[0],sd[1],np.nanmax(Z[:,0]),np.nanmax(Z[:,1]),int(np.nansum(Z[:,0]>=4)),int(np.nansum(Z[:,1]>=4)),int(np.nansum((Z[:,0]>=4)&(Z[:,1]>=4))),int(np.nansum(Z[:,0]>=3)),int(np.nansum(Z[:,1]>=3)),int(np.nansum((Z[:,0]>=3)&(Z[:,1]>=3))),float(np.corrcoef(U[np.isfinite(U).all(1)].T)[0,1])))
        print('#%d %d std own %.2f sff %.2f max refined z own %.1f sff %.1f | >=4: own %d sff %d both %d | >=3: own %d sff %d both %d of 300 | own-sff corr %.2f'%rowsout[-1],flush=True)
d=pd.DataFrame(rowsout,columns='no epic sd_own sd_sff max_own max_sff n4own n4sff n4both n3own n3sff n3both corr'.split()); d.to_csv(B+'out/false_alarm.csv',index=False)
print('TOTAL',len(d)*300,'random clocks: own>=4',d.n4own.sum(),'sff>=4',d.n4sff.sum(),'both>=4',d.n4both.sum(),'| own>=3',d.n3own.sum(),'sff>=3',d.n3sff.sum(),'both>=3',d.n3both.sum())
