# sharper pixel test for every TESS candidate of the survey: which star loses the light, and how deep is the dip in the light that the target alone should give
import sys,os,pickle,time,glob,warnings,json,numpy as np,pandas as pd,concurrent.futures as cf; warnings.filterwarnings('ignore')
sys.path[:0]=['/home/claude/marion/code','/home/claude/marion/pc']; import cube,vet,lc
from astropy.io import fits; from astropy.wcs import WCS
W='/home/claude/marion/'; OUT=W+'spec/all/'
C=pd.read_csv(W+'github/repo/candidates.csv'); C=C[C.telescope=='TESS'].copy(); C['tid']=C.star.str.extract(r'(\d+)$')[0].astype(int)
ST=pd.read_csv(W+'checker/hub/board/stars.csv',dtype=str); ST=ST[ST.tic.notna()&ST.star.str.startswith('Marion')]; ST['tid']=ST.tic.astype(int); ST=ST.set_index('tid')
PL=[]
for f in [W+'pc/plan_all.parquet']+sorted(glob.glob(W+'pc/plan_[a-z]*.parquet'))+sorted(glob.glob(W+'cube/plan*.parquet')):
    d=pd.read_parquet(f); d=d[d.tid.isin(set(C.tid))]
    if len(d): PL.append(d[['tid','s','cam','ccd']])
PL=pd.concat(PL).drop_duplicates(['tid','s']).sort_values(['tid','s'])
RAD=(1.1,1.6,2.2)
rs=lambda x:1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
def detr(t,y,ok,intr,win=0.7):
    dt=np.median(np.diff(t)); h=int(round(win/2/dt)); Y=np.where(ok&~intr,y,np.nan); V=np.lib.stride_tricks.sliding_window_view(np.pad(Y,h,constant_values=np.nan),2*h+1); bad=np.isnan(V); W0=np.where(bad,0,V); m=np.nanmedian(V,1)
    for _ in range(3):
        d=V-m[:,None]; s=np.nanmedian(np.abs(d),1)[:,None]*6+1e-9; u=np.where(bad,2,d/s); w=np.where(np.abs(u)<1,(1-u*u)**2,0); sw=w.sum(1); m=np.where(sw>0,(W0*w).sum(1)/np.maximum(sw,1e-9),m)
    return m,(~bad).sum(1)/(2*h+1)
def edges(c):
    g=np.isfinite(c['t'])&((c['q']&lc.BAD)==0)&(c['t']>0); t=c['t'][g]
    if len(t)<50: return None
    i=np.where(np.diff(t)>0.25)[0]; return np.r_[t[0],t[i],t[i+1],t[-1]]
def get(a):
    me,s,cam,ccd=a; ra,de=vet.pm(me.ra,me.dec,me.pmra,me.pmdec,vet.yr(s)-2016.0)
    for k in range(3):
        try:
            c=cube.cutout(float(ra),float(de),int(s),int(cam),int(ccd),half=6)
            if c is not None: return s,c
        except Exception as e: time.sleep(1)
    return s,None
def joint(img,Cc,me,G,g=np.arange(-40,40.1,2.),half=3.6):
    DE,DN=np.meshgrid(g,g); pos=np.c_[DE.ravel(),DN.ravel()]; SX=[];SY=[];Y2=[];NP=[];gx=[];gy=[]
    for s,(D,E,ntr,nn) in img.items():
        c=Cc[s]; w=WCS(fits.Header.fromstring(c['wh'])); x0,y0=c['xy']; dy=vet.yr(s)-2016.0; ra,de=vet.pm(me.ra,me.dec,me.pmra,me.pmdec,dy); q=w.all_world2pix([[ra,de],[ra+10/3600/np.cos(np.radians(de)),de],[ra,de+10/3600]],0); M=np.array([(q[1]-q[0])/10,(q[2]-q[0])/10]); X=np.array([x0,y0])+pos@M
        al,dl=vet.pm(G.ra.values,G.dec.values,G.pmra.fillna(0).values,G.pmdec.fillna(0).values,dy); XG=w.all_world2pix(np.c_[al,dl],0)-q[0]+np.array([x0,y0]); nx=D.shape[0]; yy,xx=np.mgrid[:nx,:nx]; m=(np.hypot(xx-x0,yy-y0)<=half)&np.isfinite(D)&(E>0)
        if m.sum()<20: continue
        fl=np.nanmedian(E[m]); W_=1/(E[m]**2+(0.25*fl)**2); d=D[m]; y=d-(d*W_).sum()/W_.sum()
        def pr(XX):
            a=np.empty(len(XX)); b=np.empty(len(XX))
            for i,(u,v) in enumerate(XX):
                if not(-3<u<nx+2 and -3<v<nx+2): a[i]=b[i]=0; continue
                p=vet.prf(nx,u,v)[m]; p=p-(p*W_).sum()/W_.sum(); a[i]=(p*p*W_).sum(); b[i]=(p*y*W_).sum()
            return a,b
        a,b=pr(X); SX.append(a); SY.append(b); a,b=pr(XG); gx.append(a); gy.append(b); Y2.append((y*y*W_).sum()); NP.append(m.sum()-1)
    return dict(g=g,SX=np.array(SX),SY=np.array(SY),Y2=np.array(Y2),NP=np.array(NP),GX=np.array(gx),GY=np.array(gy))
def best(J,idx=None):
    idx=np.arange(len(J['Y2'])) if idx is None else idx; sx=J['SX'][idx].sum(0); sy=J['SY'][idx].sum(0); n=len(J['g']); chi=(J['Y2'][idx].sum()-np.where(sy>0,sy**2/np.maximum(sx,1e-30),0)).reshape(n,n); i=np.unravel_index(chi.argmin(),chi.shape); j,k=np.clip(i[0],1,n-2),np.clip(i[1],1,n-2); st=J['g'][1]-J['g'][0]
    fx=chi[j,k-1:k+2]; fy=chi[j-1:j+2,k]; ex=J['g'][k]+st*0.5*(fx[0]-fx[2])/max(fx[0]-2*fx[1]+fx[2],1e-9); ny=J['g'][j]+st*0.5*(fy[0]-fy[2])/max(fy[0]-2*fy[1]+fy[2],1e-9); return ex,ny,chi
def star(tid):
    fn=f'{OUT}{tid}.pkl'
    if os.path.exists(fn): return tid,'have'
    t0=time.time(); K=C[C.tid==tid]; s0=ST.loc[tid]; s0=s0.iloc[0] if hasattr(s0,'iloc') and getattr(s0,'ndim',1)==2 else s0
    G=vet.gaia_cone(float(s0.ra_2016),float(s0.dec_2016),90.); G=G.copy(); G['source_id']=G.source_id.astype(str); m=G[G.source_id==str(s0.gaia_dr3)]
    if not len(m): return tid,'star not in Gaia cone'
    me=m.iloc[0]; G['sep']=np.hypot((G.ra-me.ra)*np.cos(np.radians(me.dec)),G.dec-me.dec)*3600; Tm=float(K.magnitude.iloc[0])
    ra_,de_=vet.pm(me.ra,me.dec,me.pmra,me.pmdec,7.0); pl=sorted(set(vet.sectors(ra_,de_))|{(int(x.s),int(x.cam),int(x.ccd)) for x in PL[PL.tid==tid].itertuples()})
    with cf.ThreadPoolExecutor(10) as ex: R=dict(ex.map(get,[(me,)+x for x in pl]))
    Cc={s:c for s,c in sorted(R.items()) if c is not None and edges(c) is not None}; t1=time.time(); res={}
    Ft=10**(-0.4*(Tm-20.44)); eph=[(r.period_d,r.t0_bjd_tdb-2457000,r.transit_length_h/24) for r in K.itertuples()]
    LC=[]; KK=[]
    for s,c in Cc.items():
        e=edges(c)
        for r in RAD:
            p=vet.photometry(c,r)
            if p is None: continue
            tot,rows=vet.scene(c['xy'],c['wh'],p['medim'],G,0,0,vet.yr(s)); tg=[q for q in rows if q[0]==me.source_id][0]; share=tg[4][p['ap']].sum()/tot[p['ap']].sum(); frac=tg[4][p['ap']].sum()/tg[3]; cor=p['med']/(Ft*frac)
            t=p['t0']+np.arange(p['n'])*p['dt']; y=p['y'].astype(float); ok=p['ok']; intr=np.zeros(len(t),bool)
            for P,T0,du in eph: intr|=np.abs((t-T0+P/2)%P-P/2)<0.75*du+p['dt']/2
            b,cov=detr(t,y,ok,intr); g=ok&np.isfinite(b)&(cov>0.12); z=np.where(g,(1+y)/(1+b)-1,np.nan); sg=1.4826*np.nanmedian(np.abs(z[g&~intr]-np.nanmedian(z[g&~intr]))); g&=~((z>4.5*sg)|((z<-6*sg)&~intr))
            LC.append(pd.DataFrame(dict(sector=s,aperture=r,t=t[g],y=z[g]*cor,sig=sg*cor,edge=np.min(np.abs(t[g][:,None]-e[None,:]),1)))); KK.append(dict(sector=s,aperture=r,target_share=share,correction=cor,sigma=sg,median=p['med']))
    LC=pd.concat(LC); KK=pd.DataFrame(KK)
    for r_ in K.itertuples():
        P,T0,du=r_.period_d,r_.t0_bjd_tdb-2457000,r_.transit_length_h/24; o=dict(name=r_.name,tid=tid,P=P,sectors=len(Cc)); oth=[x for x in eph if abs(x[0]-P)>1e-6]
        def clean(tc): return all(abs((tc-T+Q/2)%Q-Q/2)>(du+d)/2+0.02 for Q,T,d in oth)
        def fold(L,f,par=None):
            x=(L.t.values-T0-f*P)/P; k=np.round(x); a=(np.abs(x-k)*P<=du/2)&(L.edge.values>=1.0)
            if par is not None: a&=(np.abs(k)%2==par)
            if oth and a.any(): a[a]&=np.array([clean(T0+f*P+kk*P) for kk in k[a]])
            w=1/L.sig.values[a]**2; return -(L.y.values[a]*w).sum()/w.sum() if a.any() else np.nan
        ph=np.arange(0.06,0.94,max(du/P/2,0.004)); ph=ph if len(ph)<240 else np.linspace(0.06,0.94,240)
        for a_ in RAD:
            L=LC[LC.aperture==a_]; cc=np.array([fold(L,f) for f in ph]); d=fold(L,0.); er=max(rs(cc),np.nanstd(cc)*.9); o[f'depth_{a_}']=d*1e6; o[f'err_{a_}']=er*1e6
            if a_==1.1: o['odd'],o['even']=fold(L,0.,1)*1e6,fold(L,0.,0)*1e6; o['err_half']=np.hypot(rs(np.array([fold(L,f,1) for f in ph])),rs(np.array([fold(L,f,0) for f in ph])))*1e6; o['phase_05']=fold(L,0.5)*1e6
        for a_ in RAD: o[f'share_{a_}']=KK[KK.aperture==a_].target_share.median()
        img={}
        for s,c in Cc.items():
            f=c['f'].astype('f4'); ny_,nx_=f.shape[1:]; yy,xx=np.mgrid[:ny_,:nx_]; r=np.hypot(xx-c['xy'][0],yy-c['xy'][1]); med=np.nanmedian(f[(c['q']==0)&np.isfinite(c['t'])],0); bp=(r>3.2)&(med<=np.nanpercentile(med[r>3.2],55)); e=edges(c); di=vet.diffimage(dict(c,f=f-np.nanmedian(f[:,bp],1)[:,None,None]),P,T0,du,keep=lambda tc:np.abs(tc-e).min()>=1.0 and clean(tc))
            if di is not None: img[s]=di
        if img:
            J=joint(img,Cc,me,G); N=len(J['Y2']); ex,ny,chi=best(J); o['images']=N; o['dips_in_images']=int(sum(v[2] for v in img.values()))
            if N>1: jk=np.array([best(J,np.delete(np.arange(N),i))[:2] for i in range(N)]); se=np.sqrt((N-1)/N*((jk-jk.mean(0))**2).sum(0))
            else: se=[np.nan,np.nan]
            rc=max(1,chi.min()/J['NP'].sum()); sx,sy=J['GX'].sum(0),J['GY'].sum(0); A_=sy/np.maximum(sx,1e-30); cg=J['Y2'].sum()-np.where(A_>0,sy**2/np.maximum(sx,1e-30),0); F=10**(-0.4*(G['T'].values-20.44)); i0=int(np.where(G.source_id.values==me.source_id)[0][0])
            o.update(off_e=ex,off_n=ny,off_e_err=se[0],off_n_err=se[1],chi_px=chi.min()/J['NP'].sum(),ours_sigma=float(A_[i0]*np.sqrt(sx[i0])/np.sqrt(rc)),ours_dchi_from_best=float((cg[i0]-chi.min())/rc))
            T_=pd.DataFrame(dict(gaia=G.source_id.values,sep=G.sep.values,T=G['T'].values,needs=A_/F,sigma=A_*np.sqrt(np.maximum(sx,1e-30))/np.sqrt(rc),dchi=(cg-cg[i0])/rc)); o['who']=T_[(T_.sep<62)&(T_.needs>0)&(T_.needs<1.3)|(T_.gaia==me.source_id)].sort_values('dchi')
            o['img']=img
        res[r_.name]=o
    pickle.dump(dict(res=res,KK=KK,LC=LC.astype({'y':'f4','sig':'f4','edge':'f4'}),G=G,me=me,xy={s:(c['xy'],c['wh']) for s,c in Cc.items()}),open(fn,'wb')); return tid,f'{len(Cc)} of {len(pl)} sectors, {t1-t0:.0f}+{time.time()-t1:.0f} s'
if __name__=='__main__':
    part,n=int(sys.argv[1]),int(sys.argv[2]); T=sorted(C.tid.unique(),key=lambda t:(len(PL[PL.tid==t]),t))[part::n]
    for t in T:
        try: print(*star(t),flush=True)
        except Exception as e: import traceback; print(t,'ERR',repr(e)[:200],traceback.format_exc()[-300:],flush=True)
    print('END',flush=True)
