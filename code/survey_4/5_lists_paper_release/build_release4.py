# Marion Survey, Data Release 4: gathers tables, light curves, single dips and checks of every candidate into one folder
import os,sys,re,glob,json,pickle,shutil,hashlib,zipfile,numpy as np,pandas as pd
H='/home/claude/marion/'; F=H+'final/'; R='/home/claude/results/'; SK='/home/claude/skeptic/'; O=H+'release/marion-survey-data-release-4/'; P4=H+'paper4/'; D=P4+'data/'
sys.path[:0]=[H+'release',F]; import build_release as BR
NOTE={'Marion-4 c':'the third dip (June 16, 2018) falls on a jump of the telescope; K2SFF shows only its first half; by a second estimate the planet gets 0.23 times the light of Earth, between the narrow and the wide limit of the habitable zone','Marion-83 c':'its signal was set aside in Data Release 2; weak in EVEREST (4.4 sigma)',
 'Marion-133 b':'beside a published candidate at 15.46 d and an outer planet whose first dip Kovacs (2020) had noted; the last dip comes 88 minutes late','Marion-G15 c':'beside a published candidate at 5.23 d',
 'Marion-G74 b':'two dips only; the year is open: 53.34 d is the shortest of 18 possible ones','Marion-G75 b':'','Marion-G76 c':'belongs to K2-102, whose planet b has a year of 9.92 d; the year could be twice as long (137.38 d)',
 'Marion-G77 b':'the second dip falls on a jump of the telescope; without it 75.5 and 151.0 d are possible too; the versions of the light disagree about the first dip, so the radius is less certain than its errors say'}
SCORE={'Marion-4 c':15.0,'Marion-83 c':7.6,'Marion-133 b':10.9,'Marion-G15 c':7.3,'Marion-G74 b':17.2,'Marion-G75 b':17.4,'Marion-G76 c':11.7,'Marion-G77 b':25.1}   # strength in the search that found it
GR={'red':'red dwarf','orange':'orange dwarf','sun-like':'sun-like star'}
def lists():
    out=[]
    for fn,g in (('marion_r4.csv',False),('marion_g_r4.csv',True)):
        d=pd.read_csv(F+fn); d['dips']=d.ndip; d['sc']=d.name.map(SCORE); d['note']=d.name.map(NOTE); c=BR.clean(d,g); c['position_epoch']=d.epoch.values; c.insert(2,'group',d.grp.map(GR).values); at=c.columns.get_loc('search_score')
        for j,(a,b) in enumerate((('odds_false_planet','odds_false'),('odds_eclipsing_pair','odds_pair'),('odds_planet_of_other_star','odds_other'))): c.insert(at+j,a,d[b].round(4).values)
        out.append(c)
    return out
def everything():
    """the table of all candidates of the four releases"""
    a=pd.read_csv(F+'all_candidates_1to3.csv'); n=[]
    for c,l in zip(lists(),('main','larger')): c=c.copy(); c['list']=l; c['data_release']=4; c['weak_in_own_pixels']='no'; n.append(c)
    n=pd.concat(n,ignore_index=True)[a.columns]; n['note']=n.note.replace('',np.nan); al=pd.concat([a,n],ignore_index=True); num=al.name.str.extract(r'Marion-G?(\d+) (\w)'); al['k']=(al.list!='main').astype(int)*10000+num[0].astype(int); al['l']=num[1]; al=al.sort_values(['k','l'],kind='stable').drop(columns=['k','l']).reset_index(drop=True); assert al.name.is_unique; return al
def tables():
    shutil.rmtree(O,ignore_errors=True); [os.makedirs(O+x) for x in ('tables','lightcurves','figures','paper','code')]; T=O+'tables/'; M,G=lists(); M.to_csv(T+'marion_candidates_4.csv',index=False); G.to_csv(T+'marion_g_candidates_4.csv',index=False)
    al=everything(); al.to_csv(T+'all_candidates_releases_1_to_4.csv',index=False); al.to_csv(H+'web/Marion Survey all candidates.csv',index=False); print(len(al),'candidates around',al.star.nunique(),'stars',{l:(len(g),g.star.nunique()) for l,g in al.groupby('list')},al.evidence.value_counts().to_dict(),al.telescope.value_counts().to_dict())
    for a,b in (('single_dips_long','single_dips_long_years'),('next_transits_2027',)*2,('years_that_remain',)*2,('dates_in_between',)*2,('shared_dip_test','moments_when_other_stars_dim'),('moments_both_versions',)*2,('signals_long_years',)*2,('pairs_real_light',)*2,('pairs_upside_down',)*2,('clocks_from_single_dips',)*2,('fake_planets_three_dips',)*2,('fake_planets_pairs',)*2,('cosmic_ray_exposures',)*2,('tess_at_predicted_transits',)*2): shutil.copy(D+a+'.csv',T+b+'.csv')
    FC=pickle.load(open(F+'folds_r4c.pkl','rb')); FO=pickle.load(open(F+'folds_r4.pkl','rb')); KEY={'Marion-4 c':FC['211904757'],'Marion-83 c':FO['248604454:4.14'],'Marion-133 b':FC['211711685'],'Marion-G15 c':FO['206344313:10.89'],'Marion-G74 b':FC['212621588'],'Marion-G75 b':FC['211407372'],'Marion-G76 c':FC['211970147'],'Marion-G77 b':FC['211514919']}
    pd.concat([pd.DataFrame(dict(name=k,hours_from_mid_transit=np.round(v['x'],3),light_change_percent=np.round(v['y'],5),error_percent=np.round(v['e'],5))) for k,v in KEY.items()],ignore_index=True).to_csv(T+'folded_transits.csv',index=False)
    A=pd.concat([M,G]); nm={(int(r.star.split()[1]),round(r.period_d)):r['name'] for _,r in A.iterrows()}; Z=pd.read_csv(F+'set_aside_r4.csv')
    # K2SC, which had no part in the search
    k=pd.read_csv(H+'sib/k2sc4.csv'); k.insert(0,'star','EPIC '+k.epic.astype(str)); k['signal']=['outer planet, two dips' if l else '' for l in k.long]; one={211904757:'Marion-4 c',211407372:'Marion-G75 b',211711685:'Marion-133 b',212621588:'Marion-G74 b',211970147:'Marion-G76 c',206344313:'Marion-G15 c'}; k.insert(0,'name',[one.get(e,'') if not l else '' for e,l in zip(k.epic,k.long)]); k['time_bjd']=(k.time_bkjd+2454833).round(4); k[['name','star','signal','campaign','time_bjd','depth_ppm','err_ppm','sigma','points']].round({'depth_ppm':0,'err_ppm':0,'sigma':1}).to_csv(T+'third_light_version_k2sc.csv',index=False)
    # second check, with what each line of the blind lists was
    kind={'ours':'no','noise':'false signal','known':'known planet'}
    for v,key,fn in ((SK+'k2v/verdicts.csv',H+'sib/key_k2v.json','second_check.csv'),(SK+'k2w/verdicts.csv',H+'sib/key_k2w.json','second_check_two_dips.csv')):
        t=pd.read_csv(v); q=json.load(open(key)); c='no' if 'no' in t else 'id'; t['planted']=[kind[q[str(n)][0]] for n in t[c]]; per=[q[str(n)][3] for n in t[c]]
        if fn=='second_check.csv': t['name']=[nm.get((e,round(p)),'') if k_=='no' else '' for e,p,k_ in zip(t.epic,per,t.planted)]
        else: t['dates_bkjd']=[' '.join(f'{x:.2f}' for x in p) for p in per]; t['name']=[{212621588:'Marion-G74 b',211514919:'Marion-G77 b'}.get(e,'') if k_=='no' else '' for e,k_ in zip(t.epic,t.planted)]
        t.insert(0,'star','EPIC '+t.epic.astype(str)); t=t.drop(columns=[c,'epic']); t=t[['name','star']+[x for x in t.columns if x not in ('name','star','verdict','planted','reason')]+['verdict','planted','reason']]; t.to_csv(T+fn,index=False); print(fn,len(t),t.groupby(['planted','verdict']).size().to_dict(),'named',sorted(set(t.name)-{''}))
    # tables of the paper: others first, set aside
    doc=open(P4+'marion4.md').read()
    for t_,fn,cols in (('Table 7','reported_first_by_others.csv',['star','period_d','radius_earth','light_earth','who']),('Table 8','set_aside.csv',['star','period_d','dips','why'])):
        L=[l for l in doc.split(f'**{t_}.')[1].split('\n\n')[1].split('\n') if l.startswith('|')]; c=[[re.sub(r'\[([^]]+)\]\(([^)]+)\)',r'\1 (\2)',x.strip()).replace(' (#references)','') for x in l.strip('|').split('|')] for l in L]; pd.DataFrame(c[2:],columns=cols).to_csv(T+fn,index=False)
    n=0; own={int(r.star.split()[1]):re.sub(r'^Marion-(\d)$',r'Marion-0\1',r['name'].rsplit(' ',1)[0]) for _,r in A.iterrows()}
    for f in sorted(glob.glob(H+'sib/lc4/*.csv')):
        e=int(os.path.basename(f)[:-4]); d=pd.read_csv(f); d.to_csv(O+f"lightcurves/{own.get(e,'other')}_EPIC_{e}.csv.gz",index=False,compression=dict(method='gzip',mtime=0)); n+=1
    print(n,'light curves',round(sum(os.path.getsize(f) for f in glob.glob(O+'lightcurves/*'))/1e6,1),'MB',sorted(os.path.basename(x) for x in glob.glob(O+'lightcurves/*')))
def pack():
    shutil.copy(P4+'styled.pdf',O+'paper/Marion Survey IV paper.pdf')
    for a,b in (('paper4_years','figure_1_years_that_remain'),('paper4_folded','figure_2_transits'),('paper4_single_dips','figure_3_single_transits'),('paper4_map','figure_4_radius_and_light'),('paper4_marion4c','figure_5_marion-4_c')): shutil.copy(R+a+'.png',O+'figures/'+b+'.png')
    shutil.copy(H+'release/README4.md',O+'README.md'); t=open(H+'release/marion-survey-data-release-1/LICENSE.txt').read().replace('Data Release 1','Data Release 4'); open(O+'LICENSE.txt','w').write(t)
    C=O+'code/'; shutil.rmtree(C,ignore_errors=True); os.makedirs(C); L=H+'kep2/long/'; S=H+'sib/'; V=H+'k2e/code/'
    g_={'1_search_for_long_years':[L+x for x in ('k4_tools.py','k4_gsearch.py','k4_msearch.py','k4_nbs.py','k4_duo.py','k4_fake.py','k4_duofake.py','steps_long_years.py')],'2_raw_pixels':[V+x for x in ('vetfast.py','vetpix.py','k2lc.py','nb.py')]+[S+x for x in ('runall.py','cosmic.py')],'3_fits_and_years':[S+x for x in ('duofit.py','fits4.py','free4.py','tessyears.py','lc4.py','fold4c.py','k2sc4.py')],'4_odds':[H+'fpp/fpp_run2.py'],'5_lists_paper_release':[F+x for x in ('assemble4.py','hz.py','light2.py','dips.py')]+[P4+x for x in ('dips4.py','facts4.py','alias4.py','tess4.py','figs4.py')]+[H+'release/build_release4.py'],'second_check':sorted(glob.glob(SK+'k2v/code/*.py'))+sorted(glob.glob(SK+'k2w/code/*.py'))}; bad=[]; pw=re.compile(open(H+'release/private_words.txt').read().strip(),re.I); seen={}
    for g,X in g_.items():
        for f in X:
            if not os.path.exists(f): print('no',f); continue
            s=re.sub(r"C:\\+Users\\+\w+\\+Documents\\+Marion Survey\\+data","DATA_FOLDER",open(f,errors='replace').read()); n=os.path.basename(f)
            if g=='second_check': n=('repeating_' if '/k2v/' in f else 'two_dips_')+n
            if pw.search(s): bad.append(n)
            os.makedirs(C+g,exist_ok=True); open(C+g+'/'+n,'w').write(s)
    print('private words left in:',bad); print({g:len(os.listdir(C+g)) for g in sorted(os.listdir(C))})
    for x in glob.glob(O+'**/*',recursive=True):
        if os.path.isfile(x) and x.rsplit('.',1)[-1] in ('csv','md','txt') and pw.search(open(x,errors='replace').read()): print('PRIVATE WORD in',x)
    L=sorted(x for x in glob.glob(O+'**/*',recursive=True) if os.path.isfile(x) and not x.endswith('SHA256SUMS.txt')); open(O+'SHA256SUMS.txt','w').write('\n'.join(f"{hashlib.sha256(open(x,'rb').read()).hexdigest()}  {os.path.relpath(x,O)}" for x in L)+'\n')
    z=H+'release/Marion Survey Data Release 4.zip'
    if os.path.exists(z): os.remove(z)
    with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as h:
        for x in L+[O+'SHA256SUMS.txt']: h.write(x,'marion-survey-data-release-4/'+os.path.relpath(x,O))
    print(len(L)+1,'files',round(os.path.getsize(z)/1e6,1),'MB')
if __name__=='__main__': tables(); pack()
