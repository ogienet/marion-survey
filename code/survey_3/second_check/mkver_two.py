"""verdicts_two.csv from the saved measurements of list B"""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
VT=json.load(open(B+'out/verdict_two_text.json')); SH=pickle.load(open(B+'out/shareb.pkl','rb')); SV=pickle.load(open(B+'out/sffall.pkl','rb')); rows=[]
r0=lambda x:'' if not np.isfinite(x) else int(round(x*1e6)); r1=lambda x,n=1:'' if not np.isfinite(x) else round(float(x),n)
for r in TW:
    no=int(r['no']); R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); m=R['m']['PLD']; ts=TIMES[no]; f=f'{B}out/prfb{no}.pkl'; w=pickle.load(open(f,'rb')) if os.path.exists(f) else None; T=VT[str(no)]; q=SV[no][0][2]; O=np.nan;eO=np.nan
    if w is not None and T.get('place',True): O=float(np.hypot(w['E'],w['N'])); u=np.array([w['E'],w['N']])/max(O,1e-9); eO=max(.3,float(np.hypot(u[0]*w['sE'],u[1]*w['sN'])))
    if 'offset' in T: O,eO=T['offset']
    th=[]
    for i,(b,t) in enumerate(zip(R['dips'],R['thr'])):
        if t['inside']<.05: th.append(f'dip {i+1} in a data gap'); continue
        H=max(R['H'],0)/2; rel=[x for x in t['rel']]; th.append(f"dip {i+1}: "+(', '.join(f"firing {abs(x):.1f} h {'before' if x<0 else 'after'} the centre" for x in rel) if rel else 'no firing inside'))
    n=R['nothr']['PLD']; th='; '.join(th)+('; depth without the points next to firings '+' and '.join(f"{a*1e6:.0f}+-{b*1e6:.0f}" for a,b in n if np.isfinite(a)) if any(np.isfinite(a) for a,b in n) and no not in (802,806,820) else '')
    z=SH[no]['z']; oth='; '.join(f"dip {i+1}: {int(np.nansum(z[:,i]>=3))} of {int(np.isfinite(z[:,i]).sum())} other stars" for i in range(z.shape[1])); g=lambda i,k:(m[i][k] if i<len(m) else np.nan); L=[b[1] if np.isfinite(b[0]) else np.nan for b in R['dips']]; cnt=R['cnt']['PLD']; bad=no in (802,806,820)
    rows.append(dict(no=no,epic=int(r['epic']),spacing_d=round(ts[1]-ts[0],4),depth1_ppm=r0(g(0,0)),err1=r0(g(0,1)),sigma1=r1(g(0,2)),depth2_ppm=r0(g(1,0)),err2=r0(g(1,1)),sigma2=r1(g(1,2)),depth3_ppm=r0(g(2,0)),err3=r0(g(2,1)),sigma3=r1(g(2,2)),len1_h=r1(L[0]),len2_h=r1(L[1]),sff_sigma1=r1(q[0][1]),sff_sigma2=r1(q[1][1]),joint_sigma=r1(R['joint']['PLD'][1]),as_strong_dips_elsewhere=T.get('dips',len(cnt[1])),as_strong_brightenings=T.get('bright',len(cnt[2])),offset_arcsec=r1(O),offset_err=r1(eO),thruster=T.get('thruster',th),other_stars=oth,shorter_period=T['shorter'],verdict=T['v'],reason=T['why']))
d=pd.DataFrame(rows); d.to_csv(B+'verdicts_two.csv.part',index=False,quoting=csv.QUOTE_NONNUMERIC); os.replace(B+'verdicts_two.csv.part',B+'verdicts_two.csv'); print(d.verdict.value_counts().to_dict()); pd.set_option('display.width',260); pd.set_option('display.max_columns',30); print(d.drop(columns=['thruster','other_stars','shorter_period','reason']).to_string(index=False))
