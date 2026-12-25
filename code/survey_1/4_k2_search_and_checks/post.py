# gather the search output, mark known signals, count noise passes, find ephemerides shared by several stars
import sys,glob,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); sys.path.insert(0,'/home/claude/marion/known'); import knownk,kopp
W='/home/claude/marion/k2/data/'; O='/home/claude/marion/k2/out/'
def load(mode,what=('single','multi','all')):
    I=[];Q=[]
    for w in what:
        for f in glob.glob(O+f'{mode}_{w}_info_*.pkl'): I.append(pd.read_pickle(f)); g=pd.read_pickle(f.replace('_info_','_sig_')); Q.append(g) if len(g) else None
    return (pd.concat(I).drop_duplicates('epic') if I else pd.DataFrame()),(pd.concat(Q).drop_duplicates(['epic','it','kind']) if Q else pd.DataFrame())
def enrich(q,s):
    q=q.copy(); q=q.join(s[['R','M','Teff','dist','Kp','G','ra','dec','MKu','ruwe','c_ra','c_dec']],on='epic'); q['Rp']=np.sqrt(np.clip(q.depth,0,None))*q.R/0.0091577; q['S_e']=(q.R**2*(q.Teff/5772.)**4)/((q.P/365.25)**(4/3.)*q.M**(2/3.)); q['conf']=q.oS/q.S if 'oS' in q else np.nan; q['dratio']=q.odep/q.depth if 'odep' in q else np.nan
    # duration against the longest possible one for the star
    R1=q.R*1.06/(4.2083*q.M**(1/3.)); q['dfrac']=q.dur/(q.P/np.pi*np.arcsin(np.minimum(1,R1*q.P**(-2/3.)))); return q
def grade(q):
    """clean = looks like a transit by the numbers alone"""
    npf=q.npos/q.ntr; c=(q.kind=='multi')&(q.ntr>=3)&(q.sc>=6.5)&(q.chi<2.2)&(npf>=np.where(q.ntr<=6,0.99,0.75))&(q.fmax<np.where(q.ntr<=4,0.72,0.55))&(q.oe.fillna(0)<3.2)&(q.S2<0.55*q.S)&(q.dfrac<1.45)&(q.dfrac>0.25)
    c2=c&((q.oS1.fillna(0)>2.0)&(q.dratio.between(0.4,2.2))); return c,c2
def shared(q,tolP=0.0016,tolT=0.06):
    """number of other stars of the same campaign(s) with the same period and phase"""
    n=np.zeros(len(q),int); a=q.reset_index(drop=True); lp=np.log(a.P.values); o=np.argsort(lp)
    for i in range(len(a)):
        lo,hi=np.searchsorted(lp[o],[lp[i]-tolP,lp[i]+tolP])
        for j in o[lo:hi]:
            if a.epic[j]==a.epic[i] or not set(str(a.camps[i]).split('/'))&set(str(a.camps[j]).split('/')): continue
            dt=(a.T0[j]-a.T0[i]+a.P[i]/2)%a.P[i]-a.P[i]/2
            if abs(dt)<tolT: n[i]+=1
    return n
def mark_known(q,s,k=None):
    k=knownk.table() if k is None else k; x=pd.read_csv(W+'extra_known.csv'); x['epic']=x.epic.astype('int64'); out=[];near=[]
    from scipy.spatial import cKDTree
    v=lambda a,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]
    k=k[k.ra.notna()&k.dec.notna()].reset_index(drop=True); t=cKDTree(v(k.ra.values,k.dec.values)); L=t.query_ball_point(v(q.c_ra.values,q.c_dec.values),np.radians(60/3600.))
    for (e,P),l in zip(zip(q.epic,q.P),L):
        m=[];o=[]
        for j in l:
            h=knownk.harm(P,k.P[j]) if k.P[j]==k.P[j] and k.P[j]>0 else ''; (m if h else o).append(f'{k["name"][j]} [{k.src[j]}] {k.P[j]:.4f} {h}')
        for y in x[x.epic==e].itertuples():
            h=knownk.harm(P,y.period) if y.period==y.period and y.period>0 else ''; (m if h else o).append(f'{y.src} {y.period} {y.note if y.note==y.note else ""} {h}')
        out.append('; '.join(sorted(set(m))[:4])); near.append('; '.join(sorted(set(o))[:5]))
    q=q.copy(); q['known']=out; q['star_has']=near; return q
