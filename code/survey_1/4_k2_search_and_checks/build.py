# verdict table (out/vet_table.csv) and the candidate list (candidates.csv) from the vetting results, the fits and the hand notes
import sys,os,json,glob,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import kopp; W='/home/claude/marion/k2/'
S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); I=pd.read_parquet('/home/claude/marion/known/epic_info.parquet'); I=I[I.epic>2e8].drop_duplicates('epic').set_index('epic'); NOTE=json.load(open(W+'data/notes.json')) if os.path.exists(W+'data/notes.json') else {}
D=pd.read_csv(W+'out/vet_auto2.csv').drop_duplicates(['epic','P'],keep='last')
TICS=json.load(open(W+'data/tic_ids.json')) if os.path.exists(W+'data/tic_ids.json') else {}
import lcen
def star_chi(e,P):
    """centroid against the star's true position (neighbours pull the light centre)"""
    try:
        import pickle; f=sorted(q for q in os.listdir(lcen.V.O) if q.startswith(f'{e}_'))[0]; E=pickle.load(open(lcen.V.O+f,'rb'))['ephs']; k=next(i for i,q in enumerate(E) if abs(q[0]/P-1)<2e-3); r=lcen.run(e,k,verbose=False); return r['chi_star'],r['share']
    except Exception: return np.nan,np.nan
TOP=[dict(epic=211904757,P=26.67149,camps='5/16/18',score=11.8,ev_depth=987,own=1030,own_e=109,own_S=9.5,small=1030,small_S=8.0,per='C5 1009+-181 ; C16 1091+-183 ; C18 982+-204',dips='8/8',oe=2.0,half=1.1,E='+0.30+-0.78',N='+0.14+-0.56',chi2=.2,fake=.90,ruwe=.98,neigh='16.2as dG+3.2'),
 dict(epic=212609826,P=17.95115,camps='6/17',score=8.6,ev_depth=6411,own=5959,own_e=696,own_S=8.6,small=6100,small_S=8.0,per='C6 5964+-963 ; C17 5952+-1008',dips='9/9',oe=.1,half=1.0,E='-0.28+-0.32',N='+0.13+-0.46',chi2=.8,fake=.65,ruwe=1.0,neigh='none'),
 dict(epic=212792259,P=5.66360,camps='6/17',score=11.1,ev_depth=3220,own=4278,own_e=397,own_S=10.8,small=3850,small_S=10.,per='C6 3820+-518 ; C17 4923+-615',dips='25/26',oe=.1,half=1.5,E='+0.32+-0.54',N='+0.50+-0.42',chi2=1.5,fake=.47,ruwe=.99,neigh='19.7as dG-0.7'),
 dict(epic=212792259,P=13.84730,camps='6/17',score=8.0,ev_depth=2845,own=3271,own_e=512,own_S=6.4,small=3540,small_S=8.,per='C6 2897+-842 ; C17 3490+-644',dips='9/10',oe=.6,half=-.1,E='-1.42+-0.85',N='-1.47+-0.70',chi2=6.0,fake=.05,ruwe=.99,neigh='19.7as dG-0.7'),
 dict(epic=212792259,P=2.71981,camps='6/17',score=7.7,ev_depth=2584,own=2995,own_e=483,own_S=6.2,small=2900,small_S=5.,per='C6 2596+-680 ; C17 3403+-687',dips='',oe=.8,half=1.4,E='+1.12+-0.83',N='+1.43+-0.74',chi2=4.9,fake=.09,ruwe=.99,neigh='19.7as dG-0.7')]
T=pd.concat([pd.DataFrame(TOP),D[~D.epic.isin([211904757,212609826,212792259])]],ignore_index=True); rows=[];cand=[]
for r in T.itertuples():
    k=f'{r.epic}:{r.P:.3f}'; n=NOTE.get(k,NOTE.get(str(r.epic),{})); bad=[]; r=r._replace(**{q:n[q] for q in('own','own_e','own_S') if q in n})
    if r.own_S<4: bad.append(f'dip not seen in own pixels ({r.own_S:.1f} sigma)')
    elif r.own_S<5: bad.append(f'own pixels only {r.own_S:.1f} sigma')
    cs_,sh_=star_chi(r.epic,r.P) if r.own_S>=4 else (np.nan,np.nan); pst=float(np.exp(-cs_/2)) if cs_==cs_ else r.fake
    if pst==pst and pst<.003 and r.own_S>=4: bad.append(f'the light that dims is not at the star (chance {pst*100:.2g} percent)')
    if r.oe>=3.2: bad.append('odd and even dips differ')
    if r.half==r.half and r.half>=3.5: bad.append(f'dip at half phase ({r.half:.1f} sigma)')
    v=n.get('verdict') or ('stands' if not bad else ('cannot tell' if len(bad)==1 and 4<=r.own_S<5 else 'fails')); note='; '.join(bad+([n['note']] if n.get('note') else [])); x=S.loc[r.epic]; fit={}
    for f in glob.glob(W+f'out/top/{r.epic}_*_own_fit.json'):
        j=json.load(open(f)); 
        if abs(j['P'][0]/r.P-1)<2e-3: fit=j; ev=f.replace('_own_','_everest_'); fe=json.load(open(ev)) if os.path.exists(ev) else {}
    rows.append(dict(epic=r.epic,period_d=r.P,campaigns=r.camps,search_score=r.score,verdict=v,why=note,own_depth_ppm=r.own,own_err_ppm=r.own_e,own_sigma=r.own_S,small_aperture_ppm=r.small,everest_ppm=r.ev_depth,per_campaign=r.per,dips_positive=r.dips,odd_even_sigma=r.oe,half_phase_sigma=r.half,source_east_as=r.E,source_north_as=r.N,centroid_chi2=r.chi2,share_of_fake_dips_as_far=r.fake,chance_that_star_dims=round(pst,3) if pst==pst else '',star_light_share=round(sh_,2) if sh_==sh_ else '',ruwe=r.ruwe,gaia_neighbours_bright_enough_20as=r.neigh,public_as=n.get('public','')))
    if v.startswith('stands') and fit:
        T_=json.load(open(W+f'out/top/{r.epic}_info.json'))['star']['T'] if os.path.exists(W+f'out/top/{r.epic}_info.json') else {211904757:3554,212609826:3218,212792259:3290}.get(r.epic,float(x.Teff)); Sx,ax,L=kopp.insol(fit['P'][0],x.R,x.M,T_); g=lambda q:(q[0]-q[1]+q[2]-q[0])/2; tic=TICS.get(str(r.epic),{}).get('tic'); cs=[int(c) for c in str(r.camps).split('/')]
        cand.append(dict(epic=r.epic,tic=tic,gaia_dr4=str(x.source_id),ra=round(x.ra,5),dec=round(x.dec,5),Kp=round(float(x.Kp),2),G=round(float(x.G),2),K=round(float(x.K),2),dist_pc=round(float(x.dist),1),R_star=round(float(x.R),3),M_star=round(float(x.M),3),Teff=round(T_),campaigns=r.camps,period_d=round(fit['P'][0],5),period_err=round(g(fit['P']),5),t0_bjd=round(fit['T0_bjd'][0],4),t0_err=round(g(fit['T0_bjd']),4),depth_ppm=r.own,depth_err=r.own_e,snr_own=r.own_S,search_score=r.score,dips=r.dips,duration_h=round(fit['T14_h'][0],2),duration_err=round(g(fit['T14_h']),2),impact=round(fit['b'][0],2),Rp=round(fit['Rp'][0],2),Rp_lo=round(fit['Rp'][0]-fit['Rp'][1],2),Rp_hi=round(fit['Rp'][2]-fit['Rp'][0],2),Rp_everest=round(fe['Rp'][0],2) if fe else '',P_below_1p8=round(fit['p18'],2),a_au=round(ax,4),insolation=round(Sx,2),zone=kopp.zone(Sx,T_),note=n.get('note','')))
rows+=[dict(epic=212035441,period_d=6.91345,campaigns='5/16/18',search_score=10.5,verdict='fails',why='this dip and the published 2.714 d candidate both come from the K dwarf 13.9 arcsec away; not on the red dwarf',own_depth_ppm=-265,own_err_ppm=253,own_sigma=-1.0,everest_ppm=990,per_campaign='C5 0+-387 ; C16 -201+-493 ; C18 -687+-455',gaia_neighbours_bright_enough_20as='13.9as dG-1.6; 15.9as dG+0.7'),dict(epic=210643901,period_d=38.79281,campaigns='4/13',search_score=7.2,verdict='fails',why='not seen in own pixels',own_depth_ppm=468,own_err_ppm=190,own_sigma=2.5,everest_ppm=891,per_campaign='C4 765+-281 ; C13 217+-258')]
V=pd.DataFrame(rows); V.to_csv(W+'out/vet_table.csv',index=False); C=pd.DataFrame(cand); C.to_csv(W+'candidates.csv',index=False); print(V.verdict.str.split(' ').str[0].value_counts().to_dict(),'| candidates with fits',len(C)); pd.set_option('display.width',250); pd.set_option('display.max_columns',50); pd.set_option('display.max_colwidth',60)
if len(sys.argv)>1: print(V[['epic','period_d','verdict','own_sigma','dips_positive','share_of_fake_dips_as_far','why']].to_string(index=False)); print(C[['epic','tic','period_d','t0_bjd','depth_ppm','snr_own','dips','duration_h','impact','Rp','Rp_lo','Rp_hi','Rp_everest','insolation','zone','R_star','dist_pc']].to_string(index=False))
