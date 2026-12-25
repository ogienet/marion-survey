# full record of one star: every single dip in three photometric versions, odd/even, secondary, depth and timing per campaign, table of the light curve
import sys,os,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2t/code'); sys.path.insert(0,'/home/claude/marion/k2t/pkg'); import phot,k2lc as K,loc,vetpix as V; import run_k2 as R
from tpfvet import tmpl; EXP=0.0204335981; OUT='/home/claude/marion/k2t/out/top/'; os.makedirs(OUT,exist_ok=True)
_D=[None]; SMALL={247094147}
def data():
    if _D[0] is None: _D[0]=R.Data('/home/claude/marion/k2t/tdata',True,False)
    return _D[0]
def wdep(t,z,w,P,T0,du,oth=None):
    q=tmpl((t-T0+P/2)%P-P/2,du); g=(q>0)&(w>0)&np.isfinite(z)
    if oth is not None: g&=~oth
    d=(q[g]**2*w[g]).sum(); return (-(q[g]*z[g]*w[g]).sum()/d,1/np.sqrt(d),int(g.sum())) if d>0 else (np.nan,np.nan,0)
def camp(e,c,o):
    """time stamps, thruster firings, gaps and light curves of one campaign"""
    f=OUT+f'{e}_{c}_tp.pkl'
    if os.path.exists(f): a=pickle.load(open(f,'rb'))
    else:
        d=phot.parse(K.get(K.u_tp(e,c))); t=d['t']; g=np.isfinite(t)&(t>0); a=dict(thr=t[g&((d['q']&(1<<20))!=0)],tall=t[g]); pickle.dump(a,open(f,'wb'))
    ky='small' if e in SMALL and 'small' in o['z'] else 'all'; z=o['z'][ky].astype('f8'); u=o['used'][ky]; s=1.4826*np.nanmedian(np.abs(z[u])); a.update(t=o['t'],z=z,zs=o['z'].get('small',z).astype('f8'),used=u,s=s); zs=a['zs']; a['ss']=1.4826*np.nanmedian(np.abs(zs[u])); tt=np.sort(o['t'][np.isfinite(z)]); i=np.where(np.diff(tt)>2.6*EXP)[0]; a['gap']=np.sort(np.r_[tt[0],tt[-1],tt[i],tt[i+1]]); return a
def record(e,sig,verbose=True):
    kind,E,S=data().get(e); O={}; cs=sorted({c for s in sig for c in s['camps']}); C={}
    for c in cs: o=pickle.load(open(V.O+f'{e}_{c}.pkl','rb')); O[c]=o; C[c]=camp(e,c,o)
    ev={c:next((x for x in E if x[0]==c),None) for c in cs}; sf={c:next((x for x in S if x[0]==c),None) for c in cs}; rows=[]; summ=[]
    for k,s in enumerate(sig):
        P,T0,du=s['P'],s['T0'],s['dur']; hw=0.5*(du+EXP)
        def others(t):
            m=np.zeros(len(t),bool)
            for j,s2 in enumerate(sig):
                if j!=k: m|=np.abs((t-s2['T0']+s2['P']/2)%s2['P']-s2['P']/2)<0.5*(s2['dur']+EXP)
            return m
        for c in cs:
            a=C[c]; n0=int(np.ceil((a['tall'].min()-hw-T0)/P)); n1=int(np.floor((a['tall'].max()+hw-T0)/P))
            for n in range(n0,n1+1):
                tm=T0+n*P; one=lambda t,z,w,oth:wdep(t[np.abs(t-tm)<hw+EXP],z[np.abs(t-tm)<hw+EXP],w[np.abs(t-tm)<hw+EXP],1e4,tm,du,None)
                r=dict(epic=e,P=round(P,5),campaign=c,cycle=n,t_mid_bjd=round(tm+2454833,4)); ok=np.isfinite(a['z'])&(a['z']>-9*max(a['s'],s['depth']/3))&(a['z']<5*a['s'])
                d=one(a['t'],np.where(ok,a['z'],np.nan),np.where(ok,1/a['s']**2,0),None); r.update(own_ppm=d[0]*1e6,own_err=d[1]*1e6,n_pts=d[2]); d=one(a['t'],np.where(ok,a['zs'],np.nan),np.where(ok,1/a['ss']**2,0),None); r.update(small_ppm=d[0]*1e6,small_err=d[1]*1e6)
                for nm,x in(('everest',ev[c]),('k2sff',sf[c])):
                    if x is None: r.update({nm+'_ppm':np.nan,nm+'_err':np.nan}); continue
                    d=one(x[1],x[2],x[3],None); r.update({nm+'_ppm':d[0]*1e6,nm+'_err':d[1]*1e6,'n_'+nm:d[2]})
                th=a['thr']; r.update(h_since_thruster=round((tm-th[th<=tm].max())*24,2) if (th<=tm).any() else np.nan,h_to_thruster=round((th[th>tm].min()-tm)*24,2) if (th>tm).any() else np.nan,h_to_gap=round(np.abs(a['gap']-tm).min()*24,2),other_planet=bool(others(np.array([tm]))[0])); rows.append(r)
        # joined own light curve
        t=np.concatenate([C[c]['t'] for c in cs]); z=np.concatenate([C[c]['z'] for c in cs]); w=np.concatenate([np.where(np.isfinite(C[c]['z'])&(C[c]['z']<5*C[c]['s'])&(C[c]['z']>-9*max(C[c]['s'],s['depth']/3)),1/C[c]['s']**2,0) for c in cs]); cc=np.concatenate([np.full(len(C[c]['t']),c) for c in cs]); oth=others(t)
        te=np.concatenate([ev[c][1] for c in cs if ev[c]]); ze=np.concatenate([ev[c][2] for c in cs if ev[c]]); we=np.concatenate([ev[c][3] for c in cs if ev[c]]); ce=np.concatenate([np.full(len(ev[c][1]),c) for c in cs if ev[c]]); othe=others(te)
        def full(t,z,w,oth,m=None):
            m=np.ones(len(t),bool) if m is None else m; d=wdep(t,z,np.where(m,w,0),P,T0,du,oth); nl=np.array([wdep(t,z,np.where(m,w,0),P,T0+f*P,du,oth)[:2] for f in np.linspace(.03,.97,95)]); g=np.isfinite(nl[:,0]); rn=max(1.,1.4826*np.median(np.abs(nl[g,0]/nl[g,1]-np.median(nl[g,0]/nl[g,1])))); return d[0],d[1]*rn,d[2],rn,nl
        cyc=np.round((t-T0)/P).astype(int); cye=np.round((te-T0)/P).astype(int); A=full(t,z,w,oth); B=full(te,ze,we,othe); f=lambda v:f"{v[0]*1e6:.0f}+-{v[1]*1e6:.0f} ({v[0]/v[1]:.1f})"; q=dict(epic=e,P=P,T0=T0,dur=du,depth_own=A[0]*1e6,err_own=A[1]*1e6,depth_ev=B[0]*1e6,err_ev=B[1]*1e6)
        L=[f"P {P:.5f} T0 {T0+2454833:.4f} dur {du*24:.2f} h | own {f(A)} rn {A[3]:.2f} | EVEREST {f(B)} rn {B[3]:.2f}"]
        for c in cs: a=full(t,z,w,oth,cc==c); b=full(te,ze,we,othe,ce==c) if (ce==c).any() else (np.nan,1,0,1); L.append(f"  C{c}: own {f(a)}, EVEREST {f(b)}"); q[f'own_C{c}']=a[0]*1e6; q[f'eown_C{c}']=a[1]*1e6; q[f'ev_C{c}']=b[0]*1e6; q[f'eev_C{c}']=b[1]*1e6
        for nm,T_,Z_,W_,O_,Y_,rn in(('own',t,z,w,oth,cyc,A[3]),('EVEREST',te,ze,we,othe,cye,B[3])):
            od=wdep(T_,Z_,np.where(Y_%2==1,W_,0),P,T0,du,O_); en=wdep(T_,Z_,np.where(Y_%2==0,W_,0),P,T0,du,O_); x=(od[0]-en[0])/np.hypot(od[1],en[1])/rn; L.append(f"  {nm}: odd {od[0]*1e6:.0f}+-{od[1]*rn*1e6:.0f}, even {en[0]*1e6:.0f}+-{en[1]*rn*1e6:.0f} (difference {abs(x):.1f} sigma)"); q[f'oe_{nm}']=abs(x)
            sec=wdep(T_,Z_,W_,P,T0+P/2,du,O_); L[-1]+=f"; half phase {sec[0]*1e6:.0f}+-{sec[1]*rn*1e6:.0f} ({sec[0]/sec[1]/rn:.1f})"; q[f'sec_{nm}']=sec[0]/sec[1]/rn
        nl=A[4]; j=np.nanargmax(nl[:,0]/nl[:,1]); L.append(f"  deepest other dip in own data at phase {np.linspace(.03,.97,95)[j]:.2f}: {nl[j,0]*1e6:.0f}+-{nl[j,1]*A[3]*1e6:.0f} ({nl[j,0]/nl[j,1]/A[3]:.1f})")
        # timing per campaign
        for c in cs:
            g=np.linspace(-.05,.05,101); m=np.where(cc==c,w,0); l=np.array([(lambda d:(d[0]/d[1])**2*np.sign(d[0]) if d[2] else 0)(wdep(t,z,m,P,T0+x,du,oth)) for x in g]); i=l.argmax(); lo=g[l>l.max()-1]; L.append(f"  C{c} timing: O-C {g[i]*1440:+.0f} min (1 sigma {lo.min()*1440:+.0f} to {lo.max()*1440:+.0f})"); q[f'oc_C{c}']=g[i]*1440
        summ.append(q); 
        if verbose: print(e,'\n'.join(L),flush=True)
    T=pd.DataFrame(rows); T.to_csv(OUT+f'{e}_dips.csv',index=False,float_format='%.4f'); 
    tab=[]
    for c in cs:
        a=C[c]; x=pd.DataFrame(dict(time_bjd=a['t']+2454833,flux=1+a['z'],error=a['s'],campaign=c)); 
        if ev[c] is not None: j=np.searchsorted(ev[c][1],a['t']); j=np.clip(j,1,len(ev[c][1])-1); j=np.where(np.abs(ev[c][1][j]-a['t'])<np.abs(ev[c][1][j-1]-a['t']),j,j-1); near=np.abs(ev[c][1][j]-a['t'])<0.008; good=near&(ev[c][3][j]>0); x['flux_everest']=np.where(good,1+ev[c][2][j],np.nan); x['error_everest']=np.where(good,1/np.sqrt(np.maximum(ev[c][3][j],1e-9)),np.nan)
        tab.append(x)
    tab=pd.concat(tab); 
    for k,s in enumerate(sig): tab[f'phase_d_{k+1}']=((tab.time_bjd-2454833-s['T0']+s['P']/2)%s['P']-s['P']/2).round(5)
    tab[np.isfinite(tab.flux)].to_csv(OUT+f'{e}.csv',index=False,float_format='%.6f'); return T,summ,C,ev,sf
def signals(e,plist):
    Q=pd.read_pickle(V.W+'out/grp_sig.pkl'); out=[]
    for P in plist:
        z=Q[(Q.epic==e)&(Q.alone!=1)&(np.abs(Q.P/P-1)<2e-3)].sort_values('S',ascending=False).iloc[0]; out.append(dict(P=z.P,T0=z.T0,dur=z.dur,depth=z.depth,camps=[int(c) for c in str(z.camps).split('/')],S=z.S))
    return out
if __name__=='__main__':
    pd.set_option('display.width',300); pd.set_option('display.max_columns',40); L=[l.split() for l in open(V.W+'data/groups.txt') if l.strip()]
    for a in sys.argv[1:]:
        e=int(a); sig=signals(e,[float(l[2]) for l in L if int(l[1])==e]); T,s,C,ev,sf=record(e,sig); print(T.drop(columns=['epic','n_everest','n_k2sff'],errors='ignore').round(1).to_string(index=False),flush=True)
