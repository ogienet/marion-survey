# Marion Survey, Data Release 3: gathers tables, light curves, single dips and checks of every candidate into one folder
import os,sys,re,glob,json,pickle,shutil,hashlib,zipfile,datetime as dt,numpy as np,pandas as pd
H='/home/claude/marion/'; F=H+'final/'; R='/home/claude/results/'; SK='/home/claude/skeptic/'; O=H+'release/marion-survey-data-release-3/'; P3=H+'paper3/'
sys.path[:0]=[H+'release',F]; import build_release as BR; BR.k2.__defaults__=(('k2s','k2t'),)
def load(): M=pd.read_csv(F+'marion_r3.csv'); G=pd.read_csv(F+'marion_g_r3.csv'); return M,G,pd.concat([M,G],ignore_index=True)
def named(A,star,P):
    q=A[(A.star==star)&((A.P/P-1).abs()<3e-3)]['name']; return q.iloc[0] if len(q) else ''
def tables(extra_light):
    """extra_light: {epic: table} for the stars of the paper that are not on our lists"""
    M,G,A=load(); Od=pd.read_csv(H+'fpp/odds_r3.csv').set_index('name'); shutil.rmtree(O,ignore_errors=True); [os.makedirs(O+x) for x in ('tables','lightcurves','figures','paper','code')]
    for D,fn,g in ((M,'marion_candidates_3.csv',False),(G,'marion_g_candidates_3.csv',True)):
        d=BR.clean(D,g); d['position_epoch']=2016.0; d.insert(2,'group',D.grp.map({'red':'red dwarf','orange':'orange dwarf','sun-like':'sun-like star'}).values); at=d.columns.get_loc('search_score')
        for j,(c,s) in enumerate((('odds_false_planet','odds_false'),('odds_eclipsing_pair','odds_pair'),('odds_planet_of_other_star','odds_other_star'))): d.insert(at+j,c,Od.loc[d.name,s].round(4).values)
        d['search_score']=d.search_score.astype(float).round(1); d.to_csv(O+'tables/'+fn,index=False); print(fn,len(d),d.group.value_counts().to_dict(),d.isna().sum()[lambda s:s>0].to_dict())
    pd.concat([BR.singles(r) for _,r in A.iterrows()],ignore_index=True).to_csv(O+'tables/single_dips.csv',index=False)
    FD=pickle.load(open(F+'folds_r3.pkl','rb')); assert set(FD)==set(A.name)
    pd.concat([pd.DataFrame(dict(name=k,hours_from_mid_transit=np.round(v['x'],3),light_change_percent=np.round(v['y'],5),error_percent=np.round(v['e'],5))) for k,v in FD.items()],ignore_index=True).to_csv(O+'tables/folded_transits.csv',index=False)
    import dips as X; from astropy.time import Time
    j0=Time(dt.datetime(2027,1,1),scale='utc').tdb.jd; q=[]
    for _,r in A.iterrows(): n0=int(np.ceil((j0-r['T0'])/r.P)); q+=[(r['name'],r.star,X.rnd(X.geo(r['T0']+n*r.P,r.ra,r.dec)).strftime('%Y-%m-%d %H:%M'),round(r['T0']+n*r.P,4),max(1,round(1440*np.hypot(r.eT0,n*r.eP)))) for n in range(n0,n0+5)]
    pd.DataFrame(q,columns=['name','star','mid_transit_utc_at_earth','mid_transit_bjd_tdb','uncertainty_min']).to_csv(O+'tables/next_transits_2027.csv',index=False)
    # the second check, with the entries that we had planted
    def planted(k,n): s=str(json.load(open(F+k))[str(n)][1]); return 'false signal' if s.startswith('fake') else s if s.startswith('known') else 'no'
    V=[]
    for f,k in (('verdicts.csv','key_k2r.json'),('verdicts_c.csv','key_k2r_c.json')):
        v=pd.read_csv(SK+'k2r/'+f); v['planted']=[planted(k,n) for n in v['no']]; V.append(v)
    V=pd.concat(V,ignore_index=True); V.insert(0,'star','EPIC '+V.epic.astype(int).astype(str)); V.insert(0,'name',[named(A,s,p) for s,p in zip(V.star,V.period_d)]); V=V.rename(columns=dict(depth_own_ppm='depth_ppm',err_own='err_ppm',sigma_own='sigma')); V[['name','star','period_d','campaigns','n_dips','n_positive','depth_ppm','err_ppm','sigma','depth_sff_ppm','sigma_sff','odd_even_sigma','half_phase_sigma','offset_arcsec','offset_err','verdict','planted','reason']].to_csv(O+'tables/second_check.csv',index=False)
    t=pd.read_csv(SK+'k2r/verdicts_two.csv'); t['planted']=[planted('key_k2r_two.json',n) for n in t['no']]
    if os.path.exists(SK+'k2r/verdicts_d.csv'): d=pd.read_csv(SK+'k2r/verdicts_d.csv'); d['planted']=d['no'].map({901:'known K2-222 b, entered with four times its period',902:'no',903:'no, taken for an artifact',904:'no, taken for an artifact'}); t=pd.concat([t,d],ignore_index=True)
    t.insert(0,'star','EPIC '+t.epic.astype(int).astype(str)); t.insert(0,'name',[named(A,s,p) if p==p else '' for s,p in zip(t.star,pd.to_numeric(t.spacing_d,errors='coerce'))]); t.loc[t.planted!='no','name']=''; t.drop(columns=['no','epic']).to_csv(O+'tables/second_check_two_dips.csv',index=False)
    lost=[n for n in A['name'] if n not in set(V[V.planted=='no'].name)|set(t.name)]; print('second check rows',len(V),len(t),'candidates without a row:',lost)
    k=pd.read_csv(F+'k2sc_check.csv'); k=k[(k.release==3)&k.name.isin(A['name'])].drop(columns='release'); k.insert(1,'star','EPIC '+k.EPIC.astype(str)); k.drop(columns='EPIC').to_csv(O+'tables/third_light_version_k2sc.csv',index=False)
    for a in ('noise_test','faint_signals','pairs_real_light','pairs_upside_down','pairs_measured_in_raw_pixels','dates_in_between','fake_planets_long_years'): shutil.copy(P3+f'data/{a}.csv',O+f'tables/{a}.csv')
    shutil.copy(H+'web/Marion Survey all candidates.csv',O+'tables/all_candidates_releases_1_to_3.csv')
    # signals of others and signals set aside: the appendix tables of the paper
    doc=open(P3+'marion3.md').read()
    for t_,fn in (('Table 5','reported_first_by_others.csv'),('Table 6','set_aside.csv')):
        L=[l for l in doc.split(f'**{t_}.')[1].split('\n\n')[1].split('\n') if l.startswith('|')]; c=[[re.sub(r'\[([^]]+)\]\(([^)]+)\)',r'\1 (\2)',x.strip()).replace(' (#references)','') for x in l.strip('|').split('|')] for l in L]; pd.DataFrame(c[2:],columns=['star','period_d','radius_earth','reported_by' if 'first' in fn else 'why']).to_csv(O+'tables/'+fn,index=False)
    n=0
    for i,g in A.groupby('id'):
        r=g.iloc[0]; fn=O+f"lightcurves/{r['name'].rsplit(' ',1)[0]}_{r.star.replace(' ','_')}.csv.gz"; d=BR.k2(int(i))[0]
        if d is None: print('no light curve',r['name'],r.star); continue
        d.to_csv(fn,index=False,compression=dict(method='gzip',mtime=0)); n+=1
    for e,d in extra_light.items(): d.to_csv(O+f'lightcurves/other_EPIC_{e}.csv.gz',index=False,compression=dict(method='gzip',mtime=0)); n+=1
    print(n,'light curves',round(sum(os.path.getsize(f) for f in glob.glob(O+'lightcurves/*'))/1e6,1),'MB')
def pack(cells):
    """cells: {file name: code} for the steps that were run in a notebook"""
    shutil.copy(P3+'styled.pdf',O+'paper/Marion Survey III paper.pdf')
    figs=(('paper3_noise','figure_1_noise'),('paper3_dips','figure_2_transits'),('paper3_map','figure_3_radius_and_light'),('paper3_single_dips','figure_4_single_transits'),('paper3_double_star','figure_5_bright_double_star'),('paper3_k2251','figure_6_k2-251'))
    for a,b in figs: shutil.copy(R+a+'.png',O+'figures/'+b+'.png')
    shutil.copy(H+'release/README3.md',O+'README.md'); t=open(H+'release/marion-survey-data-release-1/LICENSE.txt').read().replace('Data Release 1','Data Release 3'); open(O+'LICENSE.txt','w').write(t)
    C=O+'code/'; shutil.rmtree(C,ignore_errors=True); os.makedirs(C); T=H+'k2t/code/'
    g_={'1_light_curves_and_search':[H+'k2t/pkg/'+x for x in ('run_k2.py','k2search.py','rank.py','k2c.c')]+[T+x for x in ('fetch.py','cleanall.py','export.py','knownexport.py')],'2_search_for_two_dips':[H+'two/two.py',H+'two/inj2.py'],'3_checks_and_fits':[T+x for x in ('vetfast4.py','fast.py','vetall.py','vetpix.py','tpfvet.py','nb.py','nbtab.py','share.py','finish.py','fitfile.py','fit2.py','top.py','kopp.py')]+[F+'k2sc_check.py',F+'double_star_fit.py'],'4_odds':[H+'fpp/fpp_run2.py'],'5_lists_paper_release':[F+x for x in ('newfinds.py','assemble3.py','hz.py','dips.py','folds.py')]+[P3+'facts3.py',H+'release/build_release.py',H+'release/build_release3.py'],'second_check':sorted(f for f in glob.glob(SK+'k2r/code/*.py'))}; bad=[]; pw=re.compile(open(H+'release/private_words.txt').read().strip(),re.I)
    def put(folder,name,s):
        s=re.sub(r"C:\\Users\\\w+\\Documents\\Marion Survey\\data","DATA_FOLDER",s)
        if pw.search(s): bad.append(name)
        os.makedirs(C+folder,exist_ok=True); open(C+folder+'/'+name,'w').write(s)
    for g,L in g_.items():
        for f in L:
            if not os.path.exists(f): print('no',f); continue
            put(g,os.path.basename(f),open(f,errors='replace').read())
    for n,s in cells.items(): put('6_notebook_steps',n,s)
    print('private words left in:',bad); print({g:len(os.listdir(C+g)) for g in sorted(os.listdir(C))})
    for x in glob.glob(O+'**/*',recursive=True):   # the same search through everything else that can be read as text
        if os.path.isfile(x) and x.rsplit('.',1)[-1] in ('csv','md','txt') and pw.search(open(x,errors='replace').read()): print('PRIVATE WORD in',x)
    L=sorted(x for x in glob.glob(O+'**/*',recursive=True) if os.path.isfile(x) and not x.endswith('SHA256SUMS.txt')); open(O+'SHA256SUMS.txt','w').write('\n'.join(f"{hashlib.sha256(open(x,'rb').read()).hexdigest()}  {os.path.relpath(x,O)}" for x in L)+'\n')
    z=H+'release/Marion Survey Data Release 3.zip'
    if os.path.exists(z): os.remove(z)
    with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as h:
        for x in L+[O+'SHA256SUMS.txt']: h.write(x,'marion-survey-data-release-3/'+os.path.relpath(x,O))
    print(len(L)+1,'files',round(os.path.getsize(z)/1e6,1),'MB')
