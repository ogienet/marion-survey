# final tables: out/final_k2.csv (signals I stand behind) and out/dropped_k2.csv (everything else, with the reason); candidates.csv is the same as final_k2.csv
import sys,os,json,glob,subprocess,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import kopp; W='/home/claude/marion/k2/'
S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); TIC=json.load(open(W+'data/tic_ids.json')); SH=json.load(open(W+'data/share.json')); V=pd.read_csv(W+'out/vet_table.csv',keep_default_na=False); M=pd.read_csv(W+'out/unlisted_matched.csv',keep_default_na=False)
# (size factor from diluted light and a revised star, words, trusted size) worked out by hand; everything else: 1/sqrt(share of light)
FIX={212092668:(1.058,'size is for the brighter star of the 0.28 arcsec pair; on the fainter star 1.5-1.7 Earth radii'),249693901:(1.05,'size is for one of two equal stars 0.49 arcsec apart')}
OTHER={206215704:'2.2554 d confirmed (NASA); 0.623 d candidate (Vanderburg 2016, Dattilo 2019 C)',211314705:'K2-354 b, 3.7933 d confirmed (Christiansen 2022, de Leon 2021)',247455141:'3.0749 d claimed (skydex.org; GitHub A. Paliwal 2026)',248780202:'3.0483 d claimed (skydex.org; GitHub A. Paliwal 2026)',211718187:'5.5163 d candidate (Kruse 2019)',247094147:'5.614 d (Dattilo 2019 list, label C)'}
ALLOW=json.load(open(W+'data/allow.json')) if os.path.exists(W+'data/allow.json') else {}
G=json.load(open(W+'data/grades.json')) if os.path.exists(W+'data/grades.json') else {}
TEFF={211904757:3554,212609826:3218,212792259:3290}; F=[];D=[]; st=V[V.verdict.str.startswith('stands')]
def fits(e,P):
    out={}
    for src in('own','everest'):
        for f in glob.glob(W+f'out/top/{e}_*_{src}_fit.json'):
            j=json.load(open(f))
            if abs(j['P'][0]/P-1)<2e-3: out[src]=j
    return out
for r in st.itertuples():
    e=int(r.epic); P=float(r.period_d); f=fits(e,P); x=S.loc[e]; key=f'{e}:{P:.3f}'
    if 'own' not in f: print('no fit yet',e,P); continue
    o=f['own']; v=f.get('everest'); ip=W+f'out/top/{e}_info.json'; info=json.load(open(ip)) if os.path.exists(ip) else None; T=info['star']['T'] if info else TEFF.get(e,float(x.Teff)); s=S.loc[e]; sm=next((q for q in (info['summary'] if info else []) if abs(q['P']/P-1)<2e-3),None); dips=pd.read_csv(W+f'out/top/{e}_dips.csv'); d=dips[(np.abs(dips.P/P-1)<1e-3)&(dips.n_pts>0)]; sh=SH.get(str(e)); fac=1.
    if e in FIX: fac=FIX[e][0]
    elif sh and e!=247094147: fac=float(np.mean([q['all'] for q in sh.values()]))**-.5; fac=fac if fac>1.008 else 1.
    a=[o['Rp'][0]*fac,(o['Rp'][2]-o['Rp'][0])*fac,(o['Rp'][0]-o['Rp'][1])*fac]; b=[v['Rp'][0]*fac,(v['Rp'][2]-v['Rp'][0])*fac,(v['Rp'][0]-v['Rp'][1])*fac] if v else [np.nan]*3; Sx,ax,L=kopp.insol(o['P'][0],x.R,x.M,T); pm=lambda q:(q[2]-q[1])/2; evs=sm['depth_ev']/sm['err_ev'] if sm else {211904757:12.2,212609826:10.4}.get(e,{5.6636:10.6,13.8473:8.6,2.71981:7.6}.get(P,np.nan)); g=G.get(key,G.get(str(e),'')) or ('C' if (o['graz']>.25 or (a[1]+a[2])/a[0]>1.) else ('A' if ((a[1]+a[2])/a[0]<=.42 and float(r.own_sigma)>=8 and evs>=8 and float(r.chance_that_star_dims or 1)>=.01 and key not in ALLOW and str(e) not in ALLOW) else 'B')); note=r.why
    if v and max(a[0]/b[0],b[0]/a[0])>1.2:
        t='own' if (e in(247094147,201697553,235631020,249558025,201796374,251557272) or a[1]+a[2]<=b[1]+b[2]) else 'EVEREST'; note=(note+'; ' if note else '')+f"own and EVEREST sizes differ by {100*(max(a[0]/b[0],b[0]/a[0])-1):.0f} percent: I trust {'my own (small aperture without the neighbour; EVEREST is diluted by it)' if e==247094147 else 'my own (corrected for the light of the neighbours)' if e==235631020 else ('my own' if t=='own' else 'EVEREST')}"
    if e in FIX: note=(note+'; ' if note else '')+FIX[e][1]
    F.append(dict(epic=e,tic=TIC.get(str(e),{}).get('tic',''),gaia_dr4=str(x.source_id),campaigns=str(r.campaigns).replace('111/112','11a/11b').replace('102','10'),ra=round(x.ra,5),dec=round(x.dec,5),Kp=round(float(x.Kp),2),dist_pc=round(float(x.dist),1),R_star=round(float(x.R),3),M_star=round(float(x.M),3),Teff=int(round(T)),P=round(o['P'][0],6),eP=round(pm(o['P']),7),T0_bjd=round(o['T0_bjd'][0],4),eT0=round(pm(o['T0_bjd']),4),dur_h=round(o['T14_h'][0],2),depth_ppm=int(round(o['k'][0]**2*1e6*(fac**2 if e not in FIX else 1))),Rp_own=round(a[0],2),Rp_own_up=round(a[1],2),Rp_own_lo=round(a[2],2),Rp_everest=round(b[0],2),Rp_ev_up=round(b[1],2),Rp_ev_lo=round(b[2],2),b=round(o['b'][0],2),grazing_share=round(o['graz'],2),sunlight=round(Sx,2),hz=kopp.zone(Sx,T).replace(' HZ',''),n_dips_seen=int((d.own_ppm>0).sum()),n_dips_expected=len(d),own_sigma=float(r.own_sigma),everest_or_sff_sigma=round(float(evs),1),neighbours_allowed=ALLOW.get(key,ALLOW.get(str(e),'none')),other_planets_on_star_with_source=OTHER.get(e,''),grade=g,note=note))
f=pd.DataFrame(F)
for e,q in f.groupby('epic'):   # partners found here
    if len(q)>1:
        for i in q.index: o_=', '.join(f'{p:.4f} d' for j,p in q.P.items() if j!=i); f.loc[i,'other_planets_on_star_with_source']=(f.loc[i,'other_planets_on_star_with_source']+'; ' if f.loc[i,'other_planets_on_star_with_source'] else '')+o_+' (this survey)'
f=f.sort_values(['grade','own_sigma'],ascending=[True,False]); f.to_csv(W+'out/final_k2.csv',index=False); f.to_csv(W+'candidates.csv',index=False)
fin={(int(a),round(float(b),2)) for a,b in zip(f.epic,f.P)}; near=lambda e,P:any(e==a and abs(P/b-1)<3e-3 for a,b in zip(f.epic,f.P)); V2={(int(r.epic),round(float(r.period_d),3)):r for r in V.itertuples()}
for r in M.itertuples():
    e=int(r.epic);P=float(r.period_d)
    if near(e,P): continue
    pub=r._7 if hasattr(r,'_7') else getattr(r,'public as',''); w=V2.get((e,round(P,3))) or next((q for (a,b),q in V2.items() if a==e and abs(P/b-1)<3e-3),None); hand={212035441:'fails: this dip and the published 2.714 d candidate both come from the K dwarf 13.9 arcsec away (Gaia DR4 664658700297861248, G 14.94), where they have 5.5, 7.1, 10.3 and 20, 14, 18 sigma in C5, C16, C18; neither is seen on the red dwarf',210643901:'fails: 2.7 sigma in C4 and 0.8 sigma in C13 in my own pixels',204999039:'companion 0.5 arcsec away is 3 mag brighter: the dip cannot be assigned',201438360:'RUWE 36.6 and a companion at 0.5 arcsec: host unknown',211038138:'star already in a public GitHub search of A. Paliwal; period not checked, not vetted',220391408:'about 6 Earth radii: not small, not vetted',211101996:'dips of 2-4 percent at several periods: not a small planet, not vetted',201732557:'bound pair 1.6 arcsec apart, host most likely the brighter star above our size limit'}.get(e)
    if pub: why='already public: '+pub
    elif w is not None: why=f'{w.verdict}: {w.why}'
    elif hand: why=hand
    else: why='not vetted: one campaign and search score below 9, outside the agreed list' if float(r.score)<9 else 'not vetted for lack of time'
    D.append(dict(epic=e,campaigns=r.campaigns,period_d=P,search_score=r.score,own_sigma=w.own_sigma if w is not None else '',reason=why))
D+=[] if any(q['epic']==210643901 for q in D) else [dict(epic=210643901,campaigns='4/13',period_d=38.79281,search_score=7.2,own_sigma=0.8,reason='fails: 2.7 sigma in C4 and 0.8 sigma in C13 in my own pixels; first group A list, not among the 152')]
d=pd.DataFrame(D).sort_values('search_score',ascending=False); d.to_csv(W+'out/dropped_k2.csv',index=False); pd.set_option('display.width',260); pd.set_option('display.max_columns',60); print(len(f),'signals on',f.epic.nunique(),'stars; dropped',len(d)); print(d.reason.str.split(':').str[0].str[:46].value_counts().to_string()); print(f[['epic','campaigns','P','T0_bjd','dur_h','depth_ppm','Rp_own','Rp_own_up','Rp_own_lo','Rp_everest','b','grazing_share','sunlight','hz','n_dips_seen','n_dips_expected','own_sigma','everest_or_sff_sigma','grade','R_star','dist_pc']].to_string(index=False)); print(f[['epic','P','neighbours_allowed','note']].to_string(index=False)[:9000])
