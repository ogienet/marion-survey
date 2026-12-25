"""verdicts.csv, campaigns.csv, dips.csv"""
from vl import *
import csv
def ld(k,no): return pickle.load(open(f'{B}out/{k}{no}.pkl','rb'))
F2=pickle.load(open(B+'out/fap2.pkl','rb'))
def s_(q): return f"{q['d']*1e6:.0f}+-{q['err']*1e6:.0f} ppm ({q['sig']:.1f} sigma)"
V={}
def each(R): return ', '.join(f"{a[3]*1e6:.0f}" for a in R['PLD']['ev'] if np.isfinite(a[3]))
def miss(R,m): z=R['frac'][m]['PLD']; v=wm([k[2] for k in z],[k[3] for k in z]); return (R['PLD']['d']-v[0])/np.hypot(v[1],R['PLD']['err'])
def allmiss(R): return min(miss(R,m) for m in R['frac'])
def mk(no):
    R=ld('ev',no); P,Ro,S,E=R['PLD'],R['ROLL'],R['K2SFF'],R['EVEREST']; c=ld('cen',no); a=ld('avg',no); z,mx=F2[(no,'PLD')]; nm=f"scrambled noise of the star reaches {mx.max():.1f} at most, the listed clock {z:.1f}"; wc=f"{P['nge']} of {P['nn']} wrong clocks are as strong"; lim=f"a dip of {5*P['err']*1e6:.0f} ppm would have shown at 5 sigma"; pl=f"{c['R']:.1f}+-{c['eR']:.1f} arcsec from the star"; ed=each(R)
    if no==951: return 'DOUBTFUL',f"All 4 dips are there ({ed} ppm) on the star: {P['sig']:.1f} sigma in my light, {Ro['sig']:.1f} with my second (roll) correction, {E['sig']:.1f} in EVEREST, but {S['sig']:.1f} in K2SFF. Weak test: how unusual it is - scrambled noise of the same star, searched the same way, gives a clock as strong in 3 of 72 searches of the three best curves and in most searches of the roll and K2SFF curves, and 1.3 to 1.9 h is short for 58.7 d. P/2 to P/6 are excluded (P/2 by {miss(R,2):.1f} sigma). An unlisted 1.91852 d signal was cut out first."
    if no==952: return 'STANDS',f"4 of 4 dips ({ed} ppm), {P['sig']:.0f} sigma in my light, {S['sig']:.0f} in K2SFF, alike in three campaigns, on the star; P/2 to P/6 missing by at least {allmiss(R):.0f} sigma."
    if no==953: return 'STANDS',f"5 of 5 dips ({ed} ppm), {P['sig']:.1f} sigma in my light, {Ro['sig']:.1f} with the roll correction, {S['sig']:.1f} in K2SFF; P/2 to P/6 missing by at least {allmiss(R):.0f} sigma. Cut out first: an unlisted 15.4624 d signal (about 195 ppm) and two unlisted 680 ppm dips at 2312.97 and 3294.33. Offset {pl}, no listed neighbour within 26 arcsec."
    if no==954: return 'FALLS',f"No dip: {s_(P)}, K2SFF {s_(S)}; {wc}; {lim}."
    if no==955: return 'DOUBTFUL',f"The dips look real ({P['npos']} of {P['n']} positive, {P['sig']:.1f} sigma in my light, {E['sig']:.1f} in EVEREST, {Ro['sig']:.1f} with the roll correction, {S['sig']:.1f} in K2SFF; no scrambled noise search as strong in my light, in EVEREST and in the mean of the curves, but most are in the roll and K2SFF curves alone). Weak test: the place - the light is lost {pl}, straight towards a 2.9 mag fainter star 5.0 arcsec north, which fits slightly better than the listed star (it would need 0.3% deep dips); an unlisted 19.709 d signal of the same star sits on the star and was cut out first."
    if no==956: return 'FALLS',f"No dip: {s_(P)}, K2SFF {s_(S)}; {wc}. EVEREST alone shows {s_(E)}, mostly at 3381.28, where its light sags just before a thruster firing. The listed star gives only about a tenth of the light, a 2.3 mag brighter one lies 5.6 arcsec away."
    if no==957: return 'STANDS',f"3 of 3 dips ({ed} ppm), {P['sig']:.0f} sigma in my light, {S['sig']:.0f} in K2SFF, on the star; P/2 to P/6 missing by at least {allmiss(R):.0f} sigma. No C16 data exist for this star."
    if no==958: return 'STANDS',f"3 of 3 dips ({ed} ppm), {P['sig']:.0f} sigma in my light, {S['sig']:.0f} in K2SFF, on the star (the neighbour at 10.5 arcsec is excluded); P/2 to P/6 missing by at least {allmiss(R):.0f} sigma."
    if no==959: return 'FALLS',f"No dip: {s_(P)}, with the roll correction {s_(Ro)}, K2SFF {s_(S)}; {wc}. The 9.97 d line and an unlisted 19.709 d signal were cut out first."
    if no==960: return 'FALLS',f"No dip in the pixels: {s_(P)}, K2SFF {s_(S)}. EVEREST alone shows {s_(E)} at the three times; dips that deep put into the raw pixels come back at 7 sigma in my light, so they are not in the data. No C16 data exist."
    if no==961: return 'STANDS',f"3 of 3 dips ({ed} ppm), {P['sig']:.1f} sigma in my light, {S['sig']:.1f} in K2SFF, on the star, about 1.6 h long; P/2 to P/6 missing by at least {allmiss(R):.0f} sigma. Caution: twice the period (137.375 d) fits as well, no date that tells them apart has light. An unlisted 9.917 d signal was cut out first."
    if no==962: return 'FALLS',f"No dip: {s_(P)}, K2SFF {s_(S)}; {wc}. What there is comes from one time in C18 (3433.51), 1.7 h after a thruster firing with lost fine pointing, where EVEREST alone is about 600 ppm low."
    if no==963: return 'STANDS',f"4 of 4 dips ({ed} ppm), {P['sig']:.0f} sigma in my light, {S['sig']:.0f} in K2SFF, 12 to 13.5 h from first to last contact; P/2 to P/6 missing by at least {allmiss(R):.0f} sigma. Offset {pl} (half a pixel, no listed neighbour within 26 arcsec). An unlisted 22.306 d signal was cut out first."
    if no==964: return 'FALLS',f"No dip above the noise: {s_(P)}, K2SFF {s_(S)}; the C16 dip is not seen (55+-183 ppm); {wc}, and {nm}."
    if no==965: return 'STANDS',f"3 of 3 dips ({ed} ppm), {P['sig']:.1f} sigma in my light, {S['sig']:.1f} in K2SFF, on the star (both neighbours near 22 arcsec excluded); P/2 to P/6 missing by at least {allmiss(R):.0f} sigma."
    if no==966: return 'STANDS',f"3 of 3 dips ({ed} ppm), {P['sig']:.1f} sigma in my light, {Ro['sig']:.1f} with the roll correction, {S['sig']:.1f} in K2SFF, {E['sig']:.1f} in EVEREST; the mean of the four curves gives {a['sig']:.1f}, scrambled noise at most 6.3; on the star, both neighbours excluded; P/2 to P/6 missing by at least {allmiss(R):.1f} sigma. The weakest line that stands (in the roll curve alone noise is as strong in 7 of 14 searches). Unlisted 13.794 and 24.313 d signals were cut out first."
    if no==967: return 'FALLS',f"No dip: {s_(P)}, K2SFF {s_(S)}; at the first time (2327.89) my light even rises, right at a thruster firing; {wc}."
    if no==968: return 'FALLS',f"No dip: {s_(P)}, K2SFF {s_(S)}; {P['npos']} of {P['n']} dips positive. Line 973 and unlisted 5.2327 and 2.458 d signals were cut out first."
    if no==969: return 'DOUBTFUL',f"5 of 5 dips are positive ({ed} ppm): {P['sig']:.1f} sigma in my light, {Ro['sig']:.1f} with the roll correction, {E['sig']:.1f} in EVEREST, {S['sig']:.1f} in K2SFF. Weak test: how unusual it is - every one of 12 scrambled noise searches of the same star gives a stronger clock in my light (5.9+-0.3 against {z:.1f}; in EVEREST 3 of 28), and 1.6 h is very short for 39.8 d around a sun-like star. P/2 to P/6 missing by at least {allmiss(R):.1f} sigma."
    if no==970: return 'FALLS',f"No dip: {s_(P)}, {P['d0']*1e6:.0f} ppm at the listed clock, K2SFF {s_(S)}; {P['npos']} of {P['n']} dips positive. Line 971 and an unlisted 9.767 d signal were cut out first."
    if no==971: return 'STANDS',f"{P['npos']} of {P['n']} dips positive, {P['sig']:.1f} sigma in my light, {Ro['sig']:.1f} with the roll correction, {E['sig']:.1f} in EVEREST, {S['sig']:.1f} in K2SFF, on the star; {nm}. An unlisted 9.767 d signal was cut out first."
    if no==972: return 'STANDS',f"3 of 3 dips ({ed} ppm), {P['sig']:.1f} sigma in my light, {S['sig']:.1f} in K2SFF, on the star (the neighbour at 17.6 arcsec is excluded); P/2 to P/6 missing by at least {allmiss(R):.0f} sigma. An unlisted 13.336 d signal was cut out first."
    if no==973: return 'STANDS',f"{P['npos']} of {P['n']} dips positive, {P['sig']:.1f} sigma in my light, {Ro['sig']:.1f} with the roll correction, {E['sig']:.1f} in EVEREST, but only {S['sig']:.1f} in K2SFF, which is noisy for this faint star; on the star; {nm}. Unlisted 5.2327 and 2.458 d signals were cut out first (they cover one of the 7 dips)."
    if no==974: return 'FALLS',f"No repeating dip: {s_(P)} in my light, but {Ro['sig']:.1f} with the roll correction, {S['sig']:.1f} in K2SFF and {E['sig']:.1f} in EVEREST; it rests on the first dip (195+-46 ppm, without it {P['wo'][0]*1e6:.0f}+-{P['wo'][1]*1e6:.0f}); every scrambled noise search is stronger. A pixel-weighted version of my light gives 5.7 sigma, but with four very unequal dips (172, 347, 49, 29 ppm)."
    if no==975: return 'FALLS',f"No dip above the noise: {s_(P)}, K2SFF {s_(S)}; {wc}; {lim}."
    if no==976: return 'FALLS',f"No dip above the noise: {s_(P)}, with the roll correction {s_(Ro)}, K2SFF {s_(S)}; {wc}; {lim}."
    if no==977: return 'STANDS',f"5 of 5 dips ({ed} ppm), {P['sig']:.0f} sigma in my light, {S['sig']:.0f} in K2SFF; P/2 to P/6 missing by at least {allmiss(R):.0f} sigma. Offset {pl} (0.4 pixel, the star is saturated; nearest listed neighbour 36 arcsec away)."
    if no==978: return 'FALLS',f"No dip above the noise: {s_(P)}, with the roll correction {Ro['sig']:.1f}, K2SFF {S['sig']:.1f}, EVEREST {E['sig']:.1f} sigma; the best dip lies 0.6 d after the start of C16; every scrambled noise search is stronger ({mx.mean():.1f} against {z:.1f}). No C18 data exist."
    if no==979: return 'STANDS',f"4 of 4 dips ({ed} ppm), {P['sig']:.1f} sigma in my light, {S['sig']:.1f} in K2SFF, {E['sig']:.1f} in EVEREST, on the star; {nm}; P/2 to P/6 missing by at least {allmiss(R):.1f} sigma. The star flares some hours before two of the dips, not inside them."
rows=[]; camp=[]; dips=[]
for r in LIST.itertuples():
    no=int(r.no); R=ld('ev',no); P,S=R['PLD'],R['K2SFF']; c=ld('cen',no); v,why=mk(no); f=lambda x,n=1: '' if x is None or not np.isfinite(x) else (int(round(float(x))) if n==0 else round(float(x),n))
    h=P['half'][0]/P['half'][1] if P['half'][2] else np.nan; loc=c['a0']/c['ea']>=3.0
    rows.append(dict(no=no,epic=int(r.epic),period_d=r.period_d,campaigns='/'.join(map(str,R['cs'])),n_dips=P['n'],n_positive=P['npos'],depth_own_ppm=f(P['d']*1e6,0),err_own=f(P['err']*1e6,0),sigma_own=f(P['sig']),depth_sff_ppm=f(S['d']*1e6,0),sigma_sff=f(S['sig']),odd_even_sigma=f(P['oe']),half_phase_sigma=f(h),offset_arcsec=f(c['R']) if loc else '',offset_err=f(c['eR']) if loc else '',verdict=v,reason=why))
    for k in R['cs']:
        d=dict(no=no,epic=int(r.epic),campaign=k)
        for n in NAMES:
            q=R.get(n); x=q['camp'].get(k) if q else None; d[f'{n}_ppm']=f(x[0]*1e6,0) if x else ''; d[f'{n}_err']=f(x[1]*1e6,0) if x else ''; d[f'{n}_n']=x[2] if x else 0
        camp.append(d)
    for i,(a,b) in enumerate(zip(P['ev'],R['thr'])):
        d=dict(no=no,epic=int(r.epic),campaign=a[0],t_bkjd=round(a[2],3),PLD_ppm=f(a[3]*1e6,0),PLD_err=f(a[4]*P['infl']*1e6,0))
        for n in NAMES[1:]:
            q=R.get(n); m=[x for x in q['ev'] if x[0]==a[0] and x[1]==a[1]] if q else []; d[f'{n}_ppm']=f(m[0][3]*1e6,0) if m else ''; d[f'{n}_err']=f(m[0][4]*q['infl']*1e6,0) if m else ''
        d['share_of_points_inside']=round(float(b[3]),2); d['thruster_firings_inside']=int(b[2]); dips.append(d)
for fn,x in (('verdicts.csv',rows),('campaigns.csv',camp),('dips.csv',dips)):
    with open(B+fn,'w',newline='') as g: w=csv.DictWriter(g,fieldnames=list(x[0]),quoting=csv.QUOTE_NONNUMERIC); w.writeheader(); w.writerows(x)
print(len(rows),{k:sum(x['verdict']==k for x in rows) for k in ('STANDS','DOUBTFUL','FALLS')},len(camp),len(dips))
