# folded light of every numbered signal, from the survey's own light curves; saved once in final/folds.pkl
import sys,os,glob,pickle,json,numpy as np,pandas as pd; H='/home/claude/marion/'; F=H+'final/'; sys.path[:0]=[H+'release',F]; import build_release as BR
SHB={12:13.3,38:-3.6,65:28.9,99:-3.6,100:-.9,101:2.3,102:10.5,103:20.8}; SHC={12:-3.2,38:1.2,65:-11.1,99:6.4,100:8.4,101:4.6,102:-2.3,103:-7.0}   # Marion-1: minutes by which the dips of each sector run late (second check)
def transit(x_h,P,k,b,aR,u=(.25,.28),n=60):
    """light lost when a dark disk of radius k crosses a limb-darkened star; x_h hours from the middle"""
    z=np.sqrt((aR*np.sin(2*np.pi*np.asarray(x_h)/24/P))**2+(b*np.cos(2*np.pi*np.asarray(x_h)/24/P))**2); r=(np.arange(n)+.5)/n; th=np.linspace(0,2*np.pi,4*n,endpoint=False); R,Q=np.meshgrid(r,th); X=R*np.cos(Q)*k; Y=R*np.sin(Q)*k; w=R/n*(2*np.pi/len(th))*k*k; tot=np.pi*(1-u[0]/3-u[1]/6); o=[]
    for zz in z:
        q=(X+zz)**2+Y**2; m=np.sqrt(np.clip(1-q,0,None)); o.append(-(np.where(q<1,1-u[0]*(1-m)-u[1]*(1-m)**2,0)*w).sum()/tot)
    return np.array(o)
def model(p,x): return np.mean([transit(np.asarray(x)+d,p['P'],p['k'],p['b'],p['aR'],p['u']) for d in np.linspace(-.5,.5,7)*p['ex']],0)*100
def light(r):
    if r.tel=='TESS':
        d=BR.tess(int(r.id)); return d.time_btjd.values+2457000,d.flux.values-1,d.flux_err.values,d.sector.values,.17
    d,_=BR.k2(int(r.id),('k2','k2b','k2c')); g=d.flux.notna(); return d.time_bjd.values[g],d.flux.values[g]-1,d.error.values[g],d.campaign.values[g],.49
def fold(r,D,nb=18):
    t,y,e,s,ex=light(r); T=max(float(r.dur),.45); win=2.2*max(1.,T); t=t.copy()
    if r.no==1 and r.id==42515308: SH=SHB if r['name'].endswith(' b') else SHC; t=t-np.array([SH.get(int(q),0.) for q in s])/1440
    ph=lambda P,T0:((t-T0+P/2)%P-P/2)*24; x=ph(r.P,r['T0']); m=np.abs(x)<win
    for _,q in D[(D.id==r.id)&(D['name']!=r['name'])].iterrows(): m&=np.abs(ph(q.P,q['T0']))>.6*q.dur+.3
    cyc=np.round((t-r['T0'])/r.P); out=np.abs(x)>.62*T+ex/2; m&=(e>0); X,Y,E,C=x[m],y[m]*100,e[m]*100,cyc[m]; O=out[m]; Y=Y.copy(); df=pd.DataFrame(dict(c=C,y=Y,w=1/E**2,o=O)); a=df[df.o]; mu=(a.y*a.w).groupby(a.c).sum()/a.w.groupby(a.c).sum(); base=df.c.map(mu).values; k=np.isfinite(base); X,Y,E,O=X[k],Y[k]-base[k],E[k],O[k]
    sd=1.4826*np.median(np.abs((Y/E)[O])) if O.sum()>20 else 1.; g=np.abs(Y)<5*sd*E+2.5*r.depth/1e4; b=np.linspace(-win,win,nb+1); q=np.digitize(X,b)-1; cx,cy,ce=[],[],[]
    for z in range(nb):
        i=g&(q==z)
        if i.sum()>1: w=1/E[i]**2; cx.append((X[i]*w).sum()/w.sum()); cy.append((Y[i]*w).sum()/w.sum()); ce.append(sd/np.sqrt(w.sum()))
    k_=float(r.Rp_fit)*.0091577/r.Rs; aR=4.2083*(r.Ms**(1/3.))*r.P**(2/3.)/r.Rs; p=dict(P=r.P,k=k_,b=float(r.b),aR=aR,T14=T,ex=ex,u=(.25,.28) if r.tel=='TESS' else (.38,.32)); xm=np.linspace(-win,win,161); mm=model(p,xm); d=np.interp(cx,xm,mm); w=1/np.array(ce)**2; A=(np.array(cy)*d*w).sum()/(d*d*w).sum()
    return dict(name=r['name'],x=np.array(cx),y=np.array(cy),e=np.array(ce),T=T,xm=xm,m=mm*A,scale=A,X=X[g] if r.tel!='TESS' else None,Y=Y[g] if r.tel!='TESS' else None,P=r.P)
if __name__=='__main__':
    D=pd.read_csv(F+'marion_all.csv'); G=pd.read_csv(F+'marion_g_all.csv'); A=pd.concat([D,G],ignore_index=True); O={}
    for _,r in A.iterrows():
        try: O[r['name']]=fold(r,A)
        except Exception as z: print(r['name'],r.star,type(z).__name__,str(z)[:120])
    pickle.dump(O,open(F+'folds.pkl','wb')); print(len(O),'of',len(A)); bad=[(k,round(v['scale'],2)) for k,v in O.items() if not .6<v['scale']<1.5]; print('model depth scaled by an unusual factor:',bad)
