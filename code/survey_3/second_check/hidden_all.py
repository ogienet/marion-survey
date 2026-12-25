"""all my earlier lists: deep events (3 or more K2SFF points in a row, no clipping) that do not belong to a listed or known clock of the star.  Reason: the blind clipping of my own curves throws out points far below the trend, so a deep eclipse could stay unnoticed (it did on line 903 at first)."""
import csv, glob, json, os, sys, numpy as np, pandas as pd
from hidden import scan
R='/home/claude/skeptic/'; CM={'11':[111,112],'10':[102],'11a':[111],'11b':[112]}; ST={}; V={}
def add(e,c,P,T0,d,no): ST.setdefault(int(e),dict(c=set(),k=[],no=[])); ST[int(e)]['c'].update([y for x in str(c).split('/') for y in CM.get(x.strip(),[int(x)])]); ST[int(e)]['k'].append((P,T0,d/24)); ST[int(e)]['no'].append(int(no))
for f in ('k2o/list.csv','k2e/list.csv','k2e/list_more.csv','k2r/list.csv','k2r/list_c.csv'):
    for r in csv.DictReader(open(R+f)): add(r['epic'],r['campaigns'],float(r['period_d']),float(r['t0_bkjd']),float(r['dur_h']),r['no'])
for r in csv.DictReader(open(R+'k2r/list_two.csv')):
    ts=[float(r[k]) for k in ('t1_bkjd','t2_bkjd','t3_bkjd') if r[k]]
    for t in ts: add(r['epic'],r['campaigns'],9999.,t,float(r['dur_h']),r['no'])
for f in ('k2o/verdicts.csv','k2e/verdicts.csv','k2e/verdicts_more.csv','k2r/verdicts.csv','k2r/verdicts_c.csv','k2r/verdicts_two.csv'):
    for r in csv.DictReader(open(R+f)): V[int(r['no'])]=r['verdict']
for f in ('k2o','k2e','k2r'):
    for k,v in json.load(open(R+f+'/out/extra.json')).items():
        if int(k) in ST: ST[int(k)]['k']+=[tuple(a) for a in (v if v and isinstance(v[0],list) else [v])]
for k,v in json.load(open(R+'k2r/out/cutb.json')).items():
    for e,s in ST.items():
        if int(k) in s['no']: s['k']+=[tuple(a) for a in v]
n=0; miss=[]
for e,s in sorted(ST.items(),key=lambda a:min(a[1]['no'])):
    nos=sorted(set(s['no'])); vd=[V.get(a,'?') for a in nos]
    if not any(a in ('STANDS','DOUBTFUL') for a in vd): continue
    for c in sorted(s['c']):
        f=[x for x in (f'{R}{d}/data/sff/{e}-c{c:02d}.fits' for d in ('k2r','k2e','k2o')) if os.path.exists(x)]
        if not f: miss.append((e,c)); continue
        n+=1
        try: sg,o=scan(f[0])
        except Exception as ex: miss.append((e,c,type(ex).__name__)); continue
        left=[]
        for t,m,d,rw,h in o:
            if d>-max(10*sg,2.5e-3) or h>26: continue
            hit=False
            for P,T0,du in s['k']:
                ph=(t-T0) if P>9000 else ((t-T0+P/2)%P)-P/2
                if abs(ph)<max(du,.08)+.06: hit=True
            if not hit: left.append((t,m,d,h))
        if left: print(f"{','.join(map(str,nos))} {'/'.join(vd)} {e} c{c} (point scatter {sg*1e6:.0f}): {len(left)} deep groups: "+'; '.join(f'{t:.2f} (n {m}, {d*1e6:.0f} ppm, {h:.1f} h)' for t,m,d,h in left[:7]),flush=True)
print('light curves looked at',n,'; not found',miss)
