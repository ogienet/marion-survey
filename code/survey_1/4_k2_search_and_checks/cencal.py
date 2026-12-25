# calibration of the centroid method on known, confirmed K2 planets around red dwarfs of similar brightness and strength
import sys,os,pickle,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import vetpix as V,cenall as A,cen,loc
S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic'); k=pd.read_parquet(V.W+'data/k2pandc.parquet'); k['epic']=pd.to_numeric(k.epic_hostname.astype(str).str.extract(r'(2\d{8})')[0],errors='coerce'); k=k[k.epic.isin(S.index)&(k.disposition=='CONFIRMED')&(k.pl_orbper>0)&(k.pl_tranmid>2.4e6)]
sys.path.insert(0,V.W+'pkg')
import top; DD=top.data(); from tpfvet import tmpl; rows=[]
for e,g in k.groupby('epic'):
    e=int(e); pl={}
    for n,h in g.groupby('pl_name'): 
        h=h.sort_values('default_flag',ascending=False); pl[n]=(float(h.pl_orbper.iloc[0]),float(h.pl_tranmid.iloc[0])-2454833)
    kind,E,Sf=DD.get(e); 
    if not E: continue
    st=S.loc[e]
    for n,(P,T0) in pl.items():
        for c,t,r,w in E:
            if (t[-1]-t[0])<3*P*0.9 and (t[-1]-t[0])<60: pass
            best=(0,)
            for du in(0.03,0.05,0.08):
                n0=np.round((np.median(t)-T0)/P); 
                for dt in np.linspace(-.12,.12,61): 
                    d=top.wdep(t,r,w,P,T0+n0*P+dt,du); 
                    if d[2]>2 and d[0]/d[1]>best[0]: best=(d[0]/d[1],T0+n0*P+dt,du,d[0])
            rows.append((e,n,c,P,*(best if len(best)==4 else (0,np.nan,np.nan,np.nan)),st.Kp,st.R))
T=pd.DataFrame(rows,columns=['epic','name','camp','P','S','T0','du','depth','Kp','R']); T.to_csv(V.W+'out/cencal_list.csv',index=False); print(T.round(4).to_string(),flush=True)
q=T[(T.S>6.5)&(T.S<16)&(T.Kp>13)&(T.Kp<17.3)]; stars=q.groupby(['epic','camp']).size().index.tolist(); print(len(q),'planet-campaigns on',len(stars),'star-campaigns',flush=True); out=[]
for e,c in stars[:int(sys.argv[1]) if len(sys.argv)>1 else 16]:
    x=T[(T.epic==e)&(T.camp==c)&(T.S>4)]; ephs=[(p.P,p.T0,p.du) for p in x.itertuples()]; t0=time.time(); f=V.O+f'{e}_{c}.pkl'
    try:
        if not os.path.exists(f):
            o=V.own(e,c,S.loc[e],ephs,(),('all','small'))
            if o is None: continue
            pickle.dump(o,open(f,'wb'))
        A.one(e,c,S.loc[e],ephs)
    except Exception as z: print(e,c,type(z).__name__,z,flush=True); continue
    for i,p in enumerate(x.itertuples()):
        s=A.sky(e,i,[c],verbose=False)
        if s is None: continue
        sg=np.sqrt(np.diag(s['C'])); out.append((e,p.name,c,p.S,p.Kp,s['p'][0],sg[0],s['p'][1],sg[1],s['chi_star'])); print(f"{e} {p.name} C{c} Kp {p.Kp:.1f} S {p.S:.1f}: east {s['p'][0]:+.2f}+-{sg[0]:.2f} north {s['p'][1]:+.2f}+-{sg[1]:.2f} chi2 {s['chi_star']:.1f} | {time.time()-t0:.0f} s",flush=True)
    pd.DataFrame(out,columns=['epic','name','camp','S','Kp','E','eE','N','eN','chi2']).to_csv(V.W+'out/cencal.csv',index=False)
print('CALDONE',flush=True)
