# Marion Survey, Data Release 1: gathers tables, light curves, single dips and checks of every candidate into one folder
import os,sys,glob,json,gzip,pickle,shutil,numpy as np,pandas as pd
H='/home/claude/marion/'; F=H+'final/'; O=H+'release/marion-survey-data-release-1/'
SIG=np.concatenate([[0.],5e-5*10**(np.arange(255)/40.)]); INTERNAL={42515308:-28653,73349772:-3563,278986868:-24842,255779083:-25251}
OLD=[H+'lc1/',H+'lc2/']; NEW=[H+'pc/'+d+'/' for d in ('lca','lcb1','lcc1','lcd1','lcd2','lcm','lcn')]; _M={}
def tess(tic):
    """the survey's own TESS light curve of one star, all sectors: relative flux with slow changes of the star taken out"""
    t=INTERNAL.get(tic,tic); best={}
    for d in OLD:
        for f in sorted(glob.glob(d+'s*_meta.npz')):
            if f not in _M: z=np.load(f); _M[f]={k:z[k] for k in ('tid','t0','dt','n','off')}
            m=_M[f]; i=np.where(m['tid']==t)[0]
            if not len(i): continue
            i=int(i[0]); a,b=int(m['off'][i]),int(m['off'][i+1]); s=int(os.path.basename(f)[1:4]); r=np.load(f.replace('_meta.npz','_res.npy'),mmap_mode='r')[a:b].astype('f8')*2e-5; g=np.load(f.replace('_meta.npz','_sig.npy'),mmap_mode='r')[a:b].astype('f8'); p=(float(m['t0'][i]),float(m['dt'][i]),r,g)
            if s not in best or (g>0).sum()>(best[s][3]>0).sum(): best[s]=p
    for d in NEW:
        for f in sorted(glob.glob(d+'s*.npz')):
            if f.endswith('.tmp.npz'): continue
            if f not in _M: z=np.load(f); _M[f]=z['tid']
            i=np.where(_M[f]==t)[0]
            if not len(i): continue
            q=np.load(f); i=int(i[0]); a,b=int(q['off'][i]),int(q['off'][i+1]); s=int(os.path.basename(f)[1:4]); y=q['q'][a:b] if 'q' in q.files else np.stack([q['lo'][a:b],q['hi'][a:b]],1).copy().view('<i2')[:,0]; g=SIG[q['code'][a:b]]; p=(float(q['t0'][i]),float(q['dt'][i]),y.astype('f8')*float(q['step'][i]),g)
            if s not in best or (g>0).sum()>(best[s][3]>0).sum(): best[s]=p
    R=[]
    for s,(t0,dt,r,g) in sorted(best.items()):
        k=np.isfinite(r)&(g>0); R.append(pd.DataFrame(dict(sector=s,time_btjd=np.round(t0+np.arange(len(r))*dt,5)[k],flux=np.round(1+r[k],5),flux_err=np.round(g[k],5),exposure_min=round(dt*1440,1))))
    return pd.concat(R,ignore_index=True) if R else None
def k2(epic,bases=('k2','k2b','k2c')):
    for b in bases:
        f=H+f'{b}/out/top/{epic}.csv'
        if os.path.exists(f):
            d=pd.read_csv(f); d=d[[c for c in ('time_bjd','campaign','flux','error','flux_everest','error_everest') if c in d]]; return d,b
    return None,None

import re,glob as _g,datetime as dt
SK='/home/claude/skeptic/'
def deep(tic,P):
    """the raw-pixel measurement of one TESS signal: list of sectors, each with its single dips"""
    for t in (INTERNAL.get(tic,tic),tic):
        for f in _g.glob(H+f'pc/deep/{t}_*.pkl'):
            if abs(float(os.path.basename(f)[:-4].split('_')[1])/P-1)<3e-3: return pickle.load(open(f,'rb'))
    return None
def singles(r):
    """every single dip of one signal: expected time, depth and error"""
    o=[]
    if r.tel=='TESS':
        x=deep(int(r.id),r.P); P,T0=x[0]['P'],x[0]['T0']
        for z in x[2]: o+=[(z['s'],int(c),round(T0+c*P+2457000,4),round(d*1e6),round(e*1e6),None,None) for c,d,e in z['ev']]
    elif r.tel=='K2':   # the final transit shape, scaled to each single dip together with a straight line for the star; 1 = the listed depth
        sys.path.insert(0,F); import folds as FO
        d,_=k2(int(r.id)); T=float(r.dur); aR=4.2083*(r.Ms**(1/3.))*r.P**(2/3.)/r.Rs; p=dict(P=r.P,k=float(r.Rp_fit)*.0091577/r.Rs,b=float(r.b),aR=aR,T14=T,ex=.49,u=(.38,.32)); xm=np.linspace(-6,6,481); mm=FO.model(p,xm); mm=mm/max(-mm.min(),1e-9); D={}
        for src,(f,e) in dict(own=('flux','error'),ev=('flux_everest','error_everest')).items():
            if f not in d: continue
            g=d[f].notna()&d.time_bjd.notna()&(d[e]>0); t=d.time_bjd.values[g]; y=(d[f].values[g]-1)*1e6; er=d[e].values[g]*1e6; c=d.campaign.values[g]; cy=np.round((t-r['T0'])/r.P); x=(t-r['T0']-cy*r.P)*24; w0=max(3.,1.6*T); off=np.abs(x)>.6*T+.3; sc=1.4826*np.median(np.abs(y[off]/er[off])) if off.sum()>50 else 1.
            for n in np.unique(cy):
                m=(cy==n)&(np.abs(x)<w0); md=np.median(y[m&off]) if (m&off).any() else 0.; m&=(y-md<5*er*sc)&(y-md>-5*er*sc-2.5*r.depth); i=m&(np.abs(x)<.35*T+.12)
                if i.sum()<1 or (m&off).sum()<4: continue
                X_=np.stack([np.ones(m.sum()),x[m],np.interp(x[m],xm,mm)],1); W=1/(er[m]*sc)**2
                try: V=np.linalg.inv((X_.T*W)@X_)
                except np.linalg.LinAlgError: continue
                q=V@((X_.T*W)@y[m]); D.setdefault((int(c[m][0]),int(n)),{})[src]=(q[2],np.sqrt(V[2,2]))
        amp=float(r.depth)   # listed depth; the fitted shape has a depth of k^2 times its limb darkening, so scale by the mean of the good dips
        ref={q:(lambda z:np.sum(z[:,0]/z[:,1]**2)/np.sum(1/z[:,1]**2))(np.array([v[q] for v in D.values() if q in v])) for q in ('own','ev') if any(q in v for v in D.values())}; base=-FO.model(p,np.array([0.]))[0]*1e4; k0=p['k']**2*1e6
        for (c,n),v in sorted(D.items(),key=lambda z:z[0][1]):
            z=[]
            for q in ('own','ev'): z+=[round(v[q][0]*amp/base),round(v[q][1]*amp/base)] if q in v else [None,None]
            o.append((c,n,round(r['T0']+n*r.P,4),*z))
    else: o=[(7,c,round(t+2454833,4),round(d*1e6),round(e*1e6),None,None) for c,t,d,e in json.load(open(F+'kic_dips.json'))]
    q=pd.DataFrame(o,columns=['sector_campaign_or_quarter','cycle','expected_mid_transit_bjd','depth_ppm','depth_err_ppm','depth_everest_ppm','depth_everest_err_ppm']); q.insert(0,'star',r.star); q.insert(0,'name',r['name']); return q
def clean(D,g):
    ep=np.where(D.tel=='TESS',2000.0,np.where((D.tel=='K2')&(D.no<=(12 if g else 49)),2017.5,2016.0)); hz=D.hz.map({'conservative':'inside','optimistic':'warm edge'}).fillna('')
    o=pd.DataFrame(dict(name=D.name,star=D.star,telescope=D.tel,ra_deg=D.ra.round(6),dec_deg=D.dec.round(6),position_epoch=ep,magnitude=D.mag.round(2),distance_pc=(D.ly/3.26156).round(1),star_radius_sun=D.Rs.round(3),star_mass_sun=D.Ms.round(3),star_teff_k=D.Teff.round(-1).astype(int),period_d=D.P.round(7),period_err_d=D.eP,t0_bjd_tdb=D['T0'].round(4),t0_err_d=D.eT0.round(4),transit_length_h=D.dur.round(2),depth_ppm=D.depth.round().astype(int),planet_radius_earth=D.Rp.round(2),radius_err_up=D.up.round(2),radius_err_down=D.lo.round(2),grazing=np.where((D.b>=.92)|(D.up>1),'yes','no'),impact_parameter=D.b.round(2),light_earth=D.sun.round(2),habitable_zone=hz,transits_measured=D.dips.astype(int),evidence=D.strength,search_score=D.sc if 'sc' in D else np.nan,own_pixel_sigma=D.own.round(1),other_light_sigma=D.second.round(1),second_check_sigma=D.ind.round(1),status='candidate, not confirmed',note=D.note.fillna('') if 'note' in D else '')); o['period_err_d']=[float(f'{v:.2g}') for v in o.period_err_d]; return o
def build():
    shutil.rmtree(O,ignore_errors=True); [os.makedirs(O+x) for x in ('tables','lightcurves','figures','paper','code')]
    M=pd.read_csv(F+'marion_all.csv'); G=pd.read_csv(F+'marion_g_all.csv'); A=pd.concat([M,G],ignore_index=True)
    # search scores of the first TESS and K2 finds stand in their own tables
    clean(M,False).to_csv(O+'tables/marion_candidates.csv',index=False); clean(G,True).to_csv(O+'tables/marion_g_candidates.csv',index=False)
    pd.concat([singles(r) for _,r in A.iterrows()],ignore_index=True).to_csv(O+'tables/single_dips.csv',index=False)
    fd={k:v for k,v in pickle.load(open(F+'folds.pkl','rb')).items() if k in set(A.name)}; pd.concat([pd.DataFrame(dict(name=k,hours_from_mid_transit=np.round(v['x'],3),light_change_percent=np.round(v['y'],4),error_percent=np.round(v['e'],4))) for k,v in fd.items()],ignore_index=True).to_csv(O+'tables/folded_transits.csv',index=False)
    # next transits at Earth
    sys.path.insert(0,F); import dips as X; from astropy.time import Time
    j0=Time(dt.datetime(2027,1,1),scale='utc').tdb.jd; R=[]
    m1=json.load(open(SK+'ttv/predictions_2027.json'))['1']
    for _,r in A.iterrows():
        if r['name'] in ('Marion-1 b','Marion-1 c'):
            for x in m1[r['name'][-1]][:5]: b=x['btjd']+2457000; R.append((r['name'],r.star,X.rnd(X.geo(b,r.ra,r.dec)).strftime('%Y-%m-%d %H:%M'),round(b,4),20 if r['name'][-1]=='b' else 10,'orbit model of the second check'))
            continue
        n0=int(np.ceil((j0-r['T0'])/r.P)); R+=[(r['name'],r.star,X.rnd(X.geo(r['T0']+n*r.P,r.ra,r.dec)).strftime('%Y-%m-%d %H:%M'),round(r['T0']+n*r.P,4),max(1,round(1440*np.hypot(r.eT0,n*r.eP))),'strictly regular clock') for n in range(n0,n0+5)]
    pd.DataFrame(R,columns=['name','star','mid_transit_utc_at_earth','mid_transit_bjd_tdb','uncertainty_min','from']).to_csv(O+'tables/next_transits_2027.csv',index=False)
    # the second check: its own numbers for every listed signal, and the false signals planted in the later parts
    V=[]
    def add(f,idc,pre,planted=()):
        v=pd.read_csv(f); v['star']=v[idc].astype(str) if idc=='star' else pre+' '+v[idc].astype(int).astype(str); v=v.rename(columns=dict(depth_own_ppm='depth_ppm',err_own='err_ppm',sigma_own='sigma')); v['planted']=[('yes' if int(re.sub(r'\D','',s)) in planted else 'no') for s in v.star]; V.append(v[['star','period_d','n_dips','depth_ppm','err_ppm','sigma','deepest_other_ppm','n_other','odd_even_sigma','offset_arcsec','verdict','planted']])
    k=lambda n:json.load(open(F+n)); a=k('key_tessn.json')
    add(SK+'tess/verdicts.csv','tic','TIC'); add(SK+'k2/verdicts.csv','epic','EPIC'); add(SK+'tessn/verdicts_first13_copy.csv','star','',set(a['tess'])|{a['kepler']}); add(SK+'k2n/verdicts.csv','epic','EPIC',set(k('key_k2n.json')['fakes'])); add(SK+'k2m/verdicts.csv','epic','EPIC',set(k('key_k2m.json')['fakes'])); add(SK+'tessn/verdicts3.csv','star','',set(k('key_tess3.json')['fakes']))
    V=pd.concat(V,ignore_index=True).drop_duplicates(['star','period_d'],keep='last'); nm=[]
    for v in V.itertuples(): q=A[(A.star==v.star)&((A.P/v.period_d-1).abs()<3e-3)]; nm.append(q['name'].iloc[0] if len(q) else '')
    V.insert(0,'name',nm); op=set(re.findall(r'(?:TIC|EPIC|KIC) \d+',open('/home/claude/marion/paper/build/text.py').read().split('Table 12.')[1])); V=V[(V.name!='')|(V.planted=='yes')|V.star.isin(op)]; V.sort_values(['planted','name','star']).to_csv(O+'tables/second_check.csv',index=False); lost=[n for n in A.name if n not in set(V.name)]; print('second check rows',len(V),'missing:',lost)
    # credits and open signals: the two appendix tables of the paper
    doc=open('/home/claude/marion/paper/build/marion.md').read()
    for t,fn in (('Table 11','reported_first_by_others.csv'),('Table 12','open_signals.csv')):
        rows=[l for l in doc.split(f'**{t}.')[1].split('\n\n')[1].split('\n') if l.startswith('|')]; c=[[re.sub(r'\[([^]]+)\]\(([^)]+)\)',r'\1 (\2)',x.strip()) for x in l.strip('|').split('|')] for l in rows]; pd.DataFrame(c[2:],columns=[x.lower().replace(' (days)','_d').replace(' ','_') for x in c[0]]).to_csv(O+'tables/'+fn,index=False)
    # light curves
    n=0
    for i,g in A.groupby('id'):
        r=g.iloc[0]; tag=r['name'].rsplit(' ',1)[0]; z=re.sub(r'(\d+)$',lambda m:m.group(1).zfill(2),tag); fn=O+f"lightcurves/{z}_{r.star.replace(' ','_')}.csv.gz"; d=tess(int(i)) if r.tel=='TESS' else k2(int(i))[0]
        if d is None: print('no light curve',r['name'],r.star); continue
        d.to_csv(fn,index=False,compression=dict(method='gzip',mtime=0)); n+=1
    print(n,'light curves',round(sum(os.path.getsize(f) for f in glob.glob(O+'lightcurves/*'))/1e6,1),'MB')
if __name__=='__main__': build()
