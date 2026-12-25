# Marion Survey, Data Release 2: tables, light curves, single dips, checks, fake planets, code, readme, zip
import os,sys,glob,json,shutil,re,zipfile,hashlib,datetime as dt,numpy as np,pandas as pd
H='/home/claude/marion/'; F=H+'final/'; sys.path[:0]=[H+'release',F]; import build_release as BR, folds as FO
BR.k2.__defaults__=(('k2d','k2e'),); BR.NEW+= [H+'pc/'+d+'/' for d in ('lce1','lcf1') if H+'pc/'+d+'/' not in BR.NEW]
if not hasattr(FO,'light0'): FO.light0=FO.light
_l=FO.light0
def light(r):
    if r.tel=='TESS': return _l(r)
    d,_=BR.k2(int(r.id)); g=d.flux.notna()
    if int(r.id)==246112708: g&=np.abs(d.time_bjd-2454833-2962.2)>.5   # one dip is hit by a glitch four times as deep
    if int(r.id)==206119924: g=d.flux_everest.notna(); return d.time_bjd.values[g],d.flux_everest.values[g]-1,d.error_everest.values[g],d.campaign.values[g],.49   # our own light shows only a fifth of the dips of this bright star, its known planet included
    return d.time_bjd.values[g],d.flux.values[g]-1,d.error.values[g],d.campaign.values[g],.49
FO.light=light
O=H+'release/marion-survey-data-release-2/'; R='/home/claude/results/'; SK='/home/claude/skeptic/'
def load(): M=pd.read_csv(F+'marion_r2.csv'); G=pd.read_csv(F+'marion_g_r2.csv'); return M,G,pd.concat([M,G],ignore_index=True)
def folds(A):
    o={}
    for _,r in A.iterrows():
        try: o[r['name']]=FO.fold(r,A)
        except Exception as z: print(r['name'],r.star,type(z).__name__,str(z)[:120])
    return o
def tables(FD):
    M,G,A=load(); Od=pd.read_csv(H+'fpp/odds_r2.csv').set_index('name'); shutil.rmtree(O,ignore_errors=True); [os.makedirs(O+x) for x in ('tables','lightcurves','figures','paper','code')]
    for D,fn,g in ((M,'marion_candidates_2.csv',False),(G,'marion_g_candidates_2.csv',True)):
        d=BR.clean(D,g); d['position_epoch']=np.where(D.tel=='TESS',2000.0,2016.0); d.insert(2,'group',np.where(D.tel=='TESS','red dwarf',np.where(D.grp=='orange','orange dwarf','sun-like star'))); at=d.columns.get_loc('search_score')
        for j,(c,s) in enumerate((('odds_false_planet','odds_false'),('odds_eclipsing_pair','odds_pair'),('odds_planet_of_other_star','odds_other_star'))): d.insert(at+j,c,Od.loc[d.name,s].round(4).values)
        d['search_score']=d.search_score.astype(float).round(1); d.to_csv(O+'tables/'+fn,index=False); print(fn,len(d),d.isna().sum()[lambda s:s>0].to_dict())
    pd.concat([BR.singles(r) for _,r in A.iterrows()],ignore_index=True).to_csv(O+'tables/single_dips.csv',index=False)
    pd.concat([pd.DataFrame(dict(name=k,hours_from_mid_transit=np.round(v['x'],3),light_change_percent=np.round(v['y'],5),error_percent=np.round(v['e'],5))) for k,v in FD.items()],ignore_index=True).to_csv(O+'tables/folded_transits.csv',index=False)
    import dips as X; from astropy.time import Time
    j0=Time(dt.datetime(2027,1,1),scale='utc').tdb.jd; q=[]
    for _,r in A.iterrows(): n0=int(np.ceil((j0-r['T0'])/r.P)); q+=[(r['name'],r.star,X.rnd(X.geo(r['T0']+n*r.P,r.ra,r.dec)).strftime('%Y-%m-%d %H:%M'),round(r['T0']+n*r.P,4),max(1,round(1440*np.hypot(r.eT0,n*r.eP)))) for n in range(n0,n0+5)]
    pd.DataFrame(q,columns=['name','star','mid_transit_utc_at_earth','mid_transit_bjd_tdb','uncertainty_min']).to_csv(O+'tables/next_transits_2027.csv',index=False)
    # the second check, with the entries that we had planted
    V=[]
    for f,k in ((SK+'k2o/verdicts.csv','key_k2o.json'),(SK+'k2e/verdicts.csv','key_k2e.json'),(SK+'k2e/verdicts_more.csv','key_k2e_more.json')):
        v=pd.read_csv(f); key=json.load(open(F+k)); v['planted']=[('false signal' if str(key.get(str(n),['',''])[1]).startswith('fake') else key[str(n)][1] if str(key.get(str(n),['',''])[1]).startswith('known') else 'no') if str(n) in key else ('false signal' if e in (219272438,250034723) else 'no') for n,e in zip(v['no'],v.epic)]; v.loc[v.epic==211730024,'planted']='known K2-334 b, entered with a wrong transit time'; V.append(v)   # 211730024: a known planet that was meant as a test, but entered with the clock of an artifact
    V=pd.concat(V,ignore_index=True); V.insert(0,'star','EPIC '+V.epic.astype(int).astype(str)); V.insert(0,'name',[next(iter(A[(A.star==s)&((A.P/p-1).abs()<3e-3)]['name']),'') for s,p in zip(V.star,V.period_d)]); V=V.rename(columns=dict(depth_own_ppm='depth_ppm',err_own='err_ppm',sigma_own='sigma')); V[[c for c in ('name','star','period_d','campaigns','n_dips','n_positive','depth_ppm','err_ppm','sigma','depth_sff_ppm','sigma_sff','odd_even_sigma','half_phase_sigma','offset_arcsec','offset_err','verdict','planted','reason') if c in V]].to_csv(O+'tables/second_check.csv',index=False); print('second check rows',len(V),'candidates without a row:',[n for n in A[A.tel=='K2']['name'] if n not in set(V.name)])
    k=pd.read_csv(F+'k2sc_check.csv'); k=k[k.release==2].drop(columns='release'); k.insert(1,'star','EPIC '+k.EPIC.astype(str)); k.drop(columns='EPIC').to_csv(O+'tables/third_light_version_k2sc.csv',index=False)
    # signals of others and signals set aside: the appendix tables of the paper
    doc=open(H+'paper2/marion2.md').read()
    for t,fn in (('Table 4','reported_first_by_others.csv'),('Table 5','set_aside.csv')):
        L=[l for l in doc.split(f'**{t}.')[1].split('\n\n')[1].split('\n') if l.startswith('|')]; c=[[re.sub(r'\[([^]]+)\]\(([^)]+)\)',r'\1 (\2)',x.strip()) for x in l.strip('|').split('|')] for l in L]; pd.DataFrame(c[2:],columns=[x.lower().replace(' (days)','_d').replace(' (earth = 1)','_earth').replace(' ','_') for x in c[0]]).to_csv(O+'tables/'+fn,index=False)
    for f,g,fn in (('fakes_orange','orange','fake_planets_orange_dwarfs.csv'),('fakes_sunlike','sun','fake_planets_sunlike_stars.csv')):
        d=pd.read_parquet(H+f'release/{f}.parquet'); pd.DataFrame(dict(star='EPIC '+d.epic.astype(str),kepler_magnitude=d.Kp.round(2),star_radius_sun=d.Rnew.round(3),campaigns=d.camps,period_d=d.P.round(6),t0_bjd=(d['T0']+2454833).round(4),planet_radius_earth=d.Rp2.round(3),impact_parameter=d.b.round(3),found=np.where(d.ok,'yes','no'),searched=np.where(d.searched,'yes','no'))).to_csv(O+'tables/'+fn,index=False)
    n=0
    for i,g in A.groupby('id'):
        r=g.iloc[0]; fn=O+f"lightcurves/{r['name'].rsplit(' ',1)[0]}_{r.star.replace(' ','_')}.csv.gz"; d=BR.tess(int(i)) if r.tel=='TESS' else BR.k2(int(i))[0]
        if d is None: print('no light curve',r['name'],r.star); continue
        d.to_csv(fn,index=False,compression=dict(method='gzip',mtime=0)); n+=1
    print(n,'light curves',round(sum(os.path.getsize(f) for f in glob.glob(O+'lightcurves/*'))/1e6,1),'MB')
def pack():
    shutil.copy(H+'paper2/styled.pdf',O+'paper/Marion Survey II paper.pdf')
    for a,b in (('paper2_dips_1','figure_1a_transits_small'),('paper2_dips_2','figure_1b_transits_larger'),('paper2_map','figure_2_radius_and_period'),('paper2_k2116','figure_3_k2-116')): shutil.copy(R+a+'.png',O+'figures/'+b+'.png')
    shutil.copy(H+'release/README2.md',O+'README.md'); t=open(H+'release/marion-survey-data-release-1/LICENSE.txt').read().replace('Data Release 1','Data Release 2'); open(O+'LICENSE.txt','w').write(t)
    C=O+'code/'; shutil.rmtree(C,ignore_errors=True); os.makedirs(C); g_={'1_light_curves_and_search':sorted(glob.glob(H+'k2e/pkg/*.py'))+sorted(glob.glob(H+'k2e/pkg/*.c'))+[H+'k2e/match.py',H+'k2e/make_sample.py']+[H+'k2e/code/'+x for x in ('fetch.py','cleanall.py','export.py','knownexport.py')],'2_checks_and_fits':[H+'k2e/code/'+x for x in ('vetfast.py','fast.py','vetall.py','vetpix.py','tpfvet.py','nb.py','nbtab.py','share.py','finish.py','fitfile.py','fit2.py','top.py','kopp.py','dipplot.py')],'3_odds':[H+'fpp/fpp_run2.py'],'4_lists_figures_release':[F+x for x in ('newfinds.py','assemble2.py','hz.py','dips.py','folds.py')]+[H+'release/build_release.py',H+'release/build_release2.py'],'5_k2-116_and_third_version':[F+'k2sc_check.py',F+'orbits_k2116.py'],'second_check':sorted(glob.glob(SK+'k2e/code/*.py'))}; bad=[]
    for g,L in g_.items():
        os.makedirs(C+g)
        for f in L:
            if not os.path.exists(f): print('no',f); continue
            s=open(f,errors='replace').read(); s=re.sub(r"C:\\Users\\\w+\\Documents\\Marion Survey\\data","DATA_FOLDER",s)
            if re.search(open(H+'release/private_words.txt').read().strip(),s,re.I): bad.append(f)
            open(C+g+'/'+os.path.basename(f),'w').write(s)
    print('private words left in:',bad); print({g:len(os.listdir(C+g)) for g in g_})
    L=sorted(x for x in glob.glob(O+'**/*',recursive=True) if os.path.isfile(x) and not x.endswith('SHA256SUMS.txt')); open(O+'SHA256SUMS.txt','w').write('\n'.join(f"{hashlib.sha256(open(x,'rb').read()).hexdigest()}  {os.path.relpath(x,O)}" for x in L)+'\n')
    z=H+'release/Marion Survey Data Release 2.zip'
    if os.path.exists(z): os.remove(z)
    with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as h:
        for x in L+[O+'SHA256SUMS.txt']: h.write(x,'marion-survey-data-release-2/'+os.path.relpath(x,O))
    print(len(L)+1,'files',round(os.path.getsize(z)/1e6,1),'MB')
