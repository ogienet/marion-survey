# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
Vall=V.copy()   # every single dip above 4.5, with the crowd count
def explain(e,ts,allt):
    """which of the dips at times ts belong to a listed period of the star? a dip belongs if another dip of the star lies a whole number of periods away"""
    d=LK.get(int(e)); 
    if d is None:
        try: d=known(epic=int(e))
        except Exception: d=pd.DataFrame()
        LK[int(e)]=d
    ps=[] if isinstance(d,str) or not len(d) else sorted({round(float(p),4) for p in pd.to_numeric(d.period_d,errors='coerce') if p==p and p>.9}); out={}
    for t in ts:
        for p in ps:
            for u in allt:
                k=round((u-t)/p)
                if k!=0 and abs(u-t-k*p)<.035+.0004*abs(k)*p+(.02 if p>8 else 0): out[t]=p; break
            if t in out: break
    return out,ps
iso2=Vall[(Vall.zE>=5.2)&(Vall.zS>=3.2)&(Vall.cw<=2.5*Vall.cm+2)]; rows=[]; many=0
for e,q in iso2.groupby('epic'):
    q=q.sort_values('t').drop_duplicates('t'); 
    if len(q)<2: continue
    if len(q)>9: many+=1; continue
    at=Vall[Vall.epic==e].t.values; ex,ps=explain(e,q.t.values,at); left=q[[t not in ex for t in q.t]]
    if len(left)<2 or len(left)>5: continue
    L_=left.to_dict('records')
    for a in range(len(L_)):
        for b in range(a+1,len(L_)):
            x,y=L_[a],L_[b]; dt=y['t']-x['t']
            if 12<=dt<=80 and abs(x['depth']-y['depth'])<3.2*np.hypot(x['err'],y['err'])+.12*max(x['depth'],y['depth']): rows.append(dict(grp=x['grp'],epic=int(e),camp=x['camp'],camp2=y['camp'],dir=x['dir'],dir2=y['dir'],row=x['row'],row2=y['row'],t1=x['t'],t2=y['t'],P=dt,h1=x['h'],h2=y['h'],z1=x['zE'],z2=y['zE'],s1=x['zS'],s2=y['zS'],d1=x['depth'],d2=y['depth'],zpos=max(x['zpos'],y['zpos']),nleft=len(left),nall=len(q),nex=len(ex),listed=len(ps)))
P3=pd.DataFrame(rows); print('stars with more than 9 dips left out',many,'| pairs',len(P3),'on',P3.epic.nunique(),'stars')
P3['zmin']=P3[['z1','z2']].min(axis=1)
for c in ('R','M','Teff','Kp','dist'): P3[c]=info[c].reindex(P3.epic).values
P3['Rp']=109.1*P3.R*np.sqrt((P3.d1+P3.d2)/2); P3['third']=[third(r) for r in P3.itertuples()]; P3['possible']=[okp(t) for t in P3.third]; Tk=P3.Teff.fillna(3200); P3['S']=P3.R**2*(Tk/5772.)**4/((P3.M*(P3.P/365.25)**2)**(1/3.))**2
C3=P3[(P3.possible.map(len)>0)&(P3.Rp<12)&(P3[['d1','d2']].max(axis=1)<.03)&((P3.zpos<.9*P3.zmin)|(P3.zpos<4.6))].copy(); print(len(C3),C3.epic.nunique()); newe=sorted(set(C3.epic)-set(T2.epic)); print('not yet in the raw pixel run:',len(newe),newe)
own_={(int(a),round(b,2)):c for a,b,c in zip(vt_.epic,vt_.P,vt_.own_S)}
for r in C3.sort_values('S').itertuples(): print(f"{r.grp:3s} {r.epic} C{r.camp}/{r.camp2} {r.t1:.2f} {r.t2:.2f} d {r.P:.2f} z {r.z1:.1f} {r.z2:.1f} s {r.s1:.1f} {r.s2:.1f} ppm {r.d1*1e6:.0f} {r.d2*1e6:.0f} h {(2*r.h1+1)*.49:.1f} {(2*r.h2+1)*.49:.1f} ({24*t14(r.P,r.R,r.M):.1f}) R {r.R:.2f} Kp {r.Kp:.1f} Rp {r.Rp:.1f} S {r.S:.2f} {r.possible} left {r.nleft}/{r.nall} listed {r.listed} own {own_.get((r.epic,round(r.P,2)),'')}")