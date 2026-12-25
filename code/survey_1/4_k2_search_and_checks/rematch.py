# all unlisted signals of the PC run against every published K2 period: by EPIC, by position (another EPIC number of the same star), and by 1:2 / 2:1 periods
import sys,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import litmatch as L; W=L.W
A,I=L.load(); S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); U=pd.read_csv(W+'data/unlisted_pc.csv'); print(U.columns.tolist(),len(U),U.epic.nunique(),'stars')
# not in any table: read in the text of Adams 2021 (USP III, FPP list) and on GitHub
X=[(205002291,.857941,'Adams 2021 (likely false positive)'),(211828293,.699739,'Adams 2021 (likely false positive)'),(246049351,np.nan,'GitHub A. Paliwal (period not read)'),(201395714,7.498,'GitHub A. Paliwal'),(212726424,1.4927,'GitHub A. Paliwal')]
RAT=(('1:1',1.),('1:2',.5),('2:1',2.),('1:3',1/3.),('3:1',3.),('1:4',.25),('4:1',4.),('2:3',2/3.),('3:2',1.5)); out=[]
for u in U.itertuples():
    e=int(u.epic); P=float(u.period_d); T0=float(u.t0_bkjd); ra,de=(S.ra[e],S.dec[e]) if e in S.index else (I.ra.get(e,np.nan),I.dec.get(e,np.nan)); sep=np.hypot((A.ra-ra)*np.cos(np.radians(de)),A.dec-de)*3600; s=A[(A.epic==e)|(sep<8)]; pub=[];other=[]
    for r in s.itertuples():
        kind='raw detection (not claimed)' if r.src.startswith('Dattilo') and r.disp in('J','R','U') else (r.disp if str(r.disp) not in('','nan') else r.kind); n=next((n for n,f in RAT if r.P>0 and abs(r.P/(P*f)-1)<2.5e-3),None)
        if 'Dattilo' in r.src: kind={'C':'labelled planet candidate','E':'labelled eclipsing binary'}.get(r.disp,kind)
        nm=r.src.split(':')[0] if not r.src.startswith('K2 planets') else 'NASA K2 table: '+r.src.split(': ')[1][:24]
        (pub if n else other).append((nm,round(float(r.P),5) if r.P>0 else None,kind[:40],n))
    for q,p,t in X:
        if q==e and (not p>0 or any(abs(p/(P*f)-1)<2.5e-3 for _,f in RAT)): pub.append((t,p if p>0 else None,'candidate','1:1' if p>0 else '?'))
    real=[p for p in pub if 'raw detection' not in p[2]]; raw=[p for p in pub if 'raw detection' in p[2]]; f=lambda v:'; '.join(dict.fromkeys(f"{a} P {b} ({c}{'' if n in('1:1',None,'?') else ', '+n})" for a,b,c,n in v))
    out.append(dict(epic=e,campaigns=u.campaigns,period_d=P,t0_bkjd=T0,dur_h=u.dur_h,score=u.score,public_as=f(real),raw_machine_detection=f(raw),other_known_periods_of_star=f([o for o in other if 'raw' not in o[2] and 'variable' not in o[2]])[:300]))
O=pd.DataFrame(out).rename(columns={'public_as':'public as'}); O.to_csv(W+'out/unlisted_matched.csv',index=False); p=O['public as']!=''; print('public already:',p.sum(),'of',len(O),'| raw only:',((O.raw_machine_detection!='')&~p).sum(),'| unlisted:',(~p).sum()); pd.set_option('display.width',260); pd.set_option('display.max_colwidth',110); print(O[p][['epic','campaigns','period_d','score','public as']].sort_values('score',ascending=False).to_string(index=False))
print(); z=O[~p].sort_values('score',ascending=False); print(z[['epic','campaigns','period_d','t0_bkjd','dur_h','score','raw_machine_detection','other_known_periods_of_star']].to_string(index=False))
