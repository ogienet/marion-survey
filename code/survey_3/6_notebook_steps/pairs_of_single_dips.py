# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
D_=pd.concat([pd.read_pickle(f) for f in sorted(glob.glob('/home/claude/marion/two/out/*_down.pkl'))],ignore_index=True); print(len(U),len(D_))
smp={g:pd.read_parquet(f'/home/claude/marion/{g}/data/sample_k2.parquet').drop_duplicates('epic').set_index('epic') for g in ('k2','k2b','k2c','k2d','k2e')}
def t14(P,R,M): R1=R*1.06/(4.2083*M**(1/3.)); return P/np.pi*np.arcsin(np.minimum(1,R1*P**(-2/3.)))
def pairs(V,z1=5.,zs=3.5,cr=6,nmax=4,dmin=12.,dmax=80.):
    v=V[(V.zE>=z1)&(V.zS>=zs)&(V.crowd<=np.maximum(cr,3*V.hotmed))&V.t.notna()].sort_values('zE',ascending=False).drop_duplicates(['epic','camp','i']); out=[]; many=0
    for (g,e),q in v.groupby(['grp','epic']):
        q=q.drop_duplicates(['camp','t']); 
        if len(q)<2: continue
        if len(q)>nmax: many+=1; continue
        q=q.sort_values('t'); L=q.to_dict('records')
        for a in range(len(L)):
            for b in range(a+1,len(L)):
                x,y=L[a],L[b]; dt=y['t']-x['t']
                if not dmin<=dt<=dmax: continue
                dd=abs(x['depth']-y['depth']); s=np.hypot(x['err'],y['err'])
                if dd>3*s+.1*max(x['depth'],y['depth']): continue
                out.append(dict(grp=g,epic=e,camp=x['camp'],camp2=y['camp'],dir=x['dir'],dir2=y['dir'],row=x['row'],row2=y['row'],t1=x['t'],t2=y['t'],i1=x['i'],i2=y['i'],P=dt,h1=x['h'],h2=y['h'],z1=x['zE'],z2=y['zE'],s1=x['zS'],s2=y['zS'],d1=x['depth'],d2=y['depth'],zpos=max(x['zpos'],y['zpos']),nd=len(q),crowd=max(x['crowd'],y['crowd'])))
    print('stars with more than',nmax,'dips left out:',many); return pd.DataFrame(out)
PU=pairs(U); PD=pairs(D_)
for nm,p in (('up',PU),('down',PD)):
    p['zmin']=p[['z1','z2']].min(axis=1); print(nm,len(p),'pairs on',p.epic.nunique(),'stars', {z:int((p.zmin>=z).sum()) for z in (5,5.5,6,6.5,7,8,10)}, 'with quiet positive side', {z:int(((p.zmin>=z)&(p.zpos<.8*p.zmin)).sum()) for z in (5,5.5,6,6.5,7,8,10)})