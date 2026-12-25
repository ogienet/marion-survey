# independent look: NASA's own light curves (SPOC 2-minute, TESS-SPOC and QLP full-frame) of a star, folded at a claimed planet's clock
import sys,os,io,json,requests,numpy as np,pandas as pd,warnings,time; warnings.filterwarnings('ignore')
from astropy.io import fits
H='/home/claude/marion/pc/off/'; S=requests.Session()
def mast(tic):
    for k in range(4):
        try:
            r=S.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(dict(service='Mast.Caom.Filtered',params=dict(columns='obs_id,obs_collection,provenance_name,target_name,sequence_number,t_exptime,dataproduct_type',filters=[dict(paramName='target_name',values=[str(tic)]),dict(paramName='obs_collection',values=['TESS','HLSP'])]),format='json',pagesize=2000,page=1))},timeout=90); return r.json().get('data',[])
        except Exception: time.sleep(3)
    return []
def uri(d,tic):
    o=d['obs_id']; s=int(d['sequence_number'] or 0); t=f'{tic:016d}'; p=d['provenance_name']; q=f'{t[:4]}/{t[4:8]}/{t[8:12]}/{t[12:]}'
    if d['obs_collection']=='TESS' and p=='SPOC' and o.endswith('-s'): return 'SPOC',s,f'mast:TESS/product/{o}_lc.fits'
    if p=='TESS-SPOC': return 'TESS-SPOC',s,f'mast:HLSP/tess-spoc/s{s:04d}/target/{q}/{o.replace("_tp","_lc")}.fits'
    if p=='QLP': return 'QLP',s,f'mast:HLSP/qlp/s{s:04d}/{q}/{o}.fits'
    return None
def get(u):
    f=H+u.split('/')[-1]
    if os.path.exists(f): return f
    for k in range(3):
        try:
            r=S.get('https://mast.stsci.edu/api/v0.1/Download/file',params=dict(uri=u),timeout=90)
            if r.status_code==200 and len(r.content)>5000: open(f,'wb').write(r.content); return f
            if r.status_code in (404,403): return None
        except Exception: time.sleep(2)
    return None
def read(kind,f):
    h=fits.open(f); d=h[1].data; n=d.columns.names; t=np.asarray(d['TIME'],float)
    if kind=='QLP':
        fl=np.asarray(d['SAP_FLUX'],float); q=np.asarray(d['QUALITY'],int); ok=(q&~4096)==0
    else: fl=np.asarray(d['PDCSAP_FLUX'],float); ok=np.asarray(d['QUALITY'],int)&0b1101101010111111==0
    ok&=np.isfinite(t)&np.isfinite(fl); t,fl=t[ok],fl[ok]
    return t,fl/np.median(fl) if len(fl) else fl
def flat(t,f,inn,w=.6):
    """running median trend from the points outside the planet's dips; every gap over half a day starts anew"""
    o=np.full(len(t),np.nan); cut=np.r_[0,np.where(np.diff(t)>.5)[0]+1,len(t)]
    for a,b in zip(cut[:-1],cut[1:]):
        if b-a<20: continue
        tt=t[a:b]; ff=f[a:b]; u=~inn[a:b]&np.isfinite(ff)
        if u.sum()<20: continue
        # robust local straight line
        g=np.arange(tt[0],tt[-1]+.1,.1); tr=np.full(len(g),np.nan)
        for j,x in enumerate(g):
            m=u&(np.abs(tt-x)<w)
            if m.sum()>=12:
                c=np.polyfit(tt[m]-x,ff[m],1); r=ff[m]-np.polyval(c,tt[m]-x); s=1.4826*np.median(np.abs(r-np.median(r))); k=np.abs(r)<3.5*s
                if k.sum()>=10: tr[j]=np.polyfit(tt[m][k]-x,ff[m][k],1)[1]
        v=np.isfinite(tr)
        if v.sum()<4: continue
        o[a:b]=ff/np.interp(tt,g[v],tr[v])
        edge=(tt<g[v][0]-.05)|(tt>g[v][-1]+.05); o[a:b][edge]=np.nan
    return o
def whiten(t,y,inn,nmax=14,fmin=1.2,fmax=30.,snr=4.5):
    """take out steady ripples (pulsation or fast rotation, periods 0.8 to 20 hours), found and fitted outside the planet's dips"""
    g=np.isfinite(y)&~inn; dt=np.median(np.diff(t)); n=max(1,int(round(8/1440/dt))); T=t[-1]-t[0]; F=[]; y=y.copy(); y0=y.copy()
    fr=np.arange(fmin,fmax,.12/T)
    for k in range(nmax):
        gg=np.isfinite(y)&~inn; sd=1.4826*np.median(np.abs(y[gg]-np.median(y[gg]))); gg&=np.abs(y-np.median(y[gg]))<5*sd; tt,yy=t[gg],y[gg]-y[gg].mean()
        m=len(tt)//n*n; tb=tt[:m].reshape(-1,n).mean(1); yb=yy[:m].reshape(-1,n).mean(1)
        A=np.concatenate([2*np.abs(np.exp(-2j*np.pi*fr[i:i+300,None]*tb[None])@yb)/len(yb) for i in range(0,len(fr),300)]); j=A.argmax(); loc=np.median(A[max(0,j-400):j+400])/.83
        if A[j]<snr*loc: break
        F.append(fr[j]); B=[np.ones(len(tt))]; Bf=[np.ones(len(t))]
        for f in F: B+=[np.sin(2*np.pi*f*tt),np.cos(2*np.pi*f*tt)]; Bf+=[np.sin(2*np.pi*f*t),np.cos(2*np.pi*f*t)]
        c=np.linalg.lstsq(np.array(B).T,y0[gg],rcond=None)[0]; y=y0-(np.array(Bf).T@c-c[0])
    return y,F
def look(tic,sig,kinds=('SPOC','TESS-SPOC','QLP'),quiet=False):
    """sig: list of (name,P,T0,duration in hours)"""
    L=mast(tic); best={}
    for d in L:
        x=uri(d,tic)
        if x: best.setdefault(x[0],{})[x[1]]=x[2]
    out=[]; data={}; FR=[]
    print(f'TIC {tic}: '+'; '.join(f"{k} sectors {sorted(v)}" for k,v in best.items()),flush=True)
    for kind in kinds:
        for s,u in sorted(best.get(kind,{}).items()):
            f=get(u)
            if not f: continue
            try: t,fl=read(kind,f)
            except Exception as e: print(kind,s,repr(e)[:80]); continue
            if len(t)<100: continue
            inn=np.zeros(len(t),bool)
            for nm,P,T0,dh in sig: inn|=np.abs((t-T0+P/2)%P-P/2)<.6*dh/24+.01
            y=flat(t,fl,inn); y,Fr=whiten(t,y,inn); FR.append((kind,s,[round(1/f,4) for f in Fr])); g=np.isfinite(y); sd=1.4826*np.nanmedian(np.abs(np.diff(y[g])-np.median(np.diff(y[g]))))/np.sqrt(2); g&=(y<1+4.5*sd)&(y>1-12*sd); data[(kind,s)]=(t[g],y[g],sd)
    if any(len(x[2]) for x in FR) and not quiet: print('  ripples taken out (periods in days): '+' | '.join(f'{a} S{b}: '+' '.join(map(str,c)) for a,b,c in FR if c)[:900])
    for nm,P,T0,dh in sig:
        for kind in kinds:
            K=[k for k in data if k[0]==kind]
            if not K: continue
            num=den=0; row=[]
            for k in K:
                t,y,sd=data[k]; dt=np.median(np.diff(t)); x=(t-T0+P/2)%P-P/2; oth=np.zeros(len(t),bool)
                for n2,P2,T2,d2 in sig:
                    if n2!=nm: oth|=np.abs((t-T2+P2/2)%P2-P2/2)<.6*d2/24+.01
                i=(np.abs(x)<.45*dh/24)&~oth; o_=(np.abs(x)>.75*dh/24)&(np.abs(x)<2.5*dh/24)&~oth
                if i.sum()<2 or o_.sum()<4: row.append((k[1],np.nan,np.nan)); continue
                # scatter of averages as long as the dip, taken elsewhere in the same light curve
                b=np.floor((t-t[0])/(.9*dh/24)).astype(int); far=(np.abs(x)>.75*dh/24)&~oth; c=np.bincount(b[far]); m=np.bincount(b[far],y[far]); full=c>=.7*.9*dh/24/dt; mm=m[full]/c[full]; sb=1.4826*np.median(np.abs(mm-np.median(mm)))
                ne=len(np.unique(np.floor((t[i]-T0)/P+.5))); dep=1-np.average(y[i])/1.+ (np.average(y[o_])-1); e=sb*np.sqrt(1/ne+1/(ne*3)); row.append((k[1],dep*1e6,e*1e6)); num+=dep/e**2; den+=1/e**2
            if den: print(f'  {nm} P {P:.5f} {kind}: depth {num/den*1e6:.0f}+-{den**-.5*1e6:.0f} ppm = {num/den**.5:.1f} sigma | '+' '.join(f'S{a}:{b:.0f}+-{c:.0f}' for a,b,c in row),flush=True); out.append((tic,nm,P,kind,num/den*1e6,den**-.5*1e6,num/den**.5))
    return out,data
if __name__=='__main__':
    look(42515308,[('b',4.868469,3498.9305,1.33),('c',6.519823,3501.7553,1.33)])
