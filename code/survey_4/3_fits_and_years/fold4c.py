# folded dips of the long-year planets from the same light that was fitted, and the input of the odds calculation
import sys,json,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/sib'); import duofit as DF
H='/home/claude/marion/'; O=pickle.load(open(H+'sib/fits4.pkl','rb')); S=dict(d212621588=(.3777,.3661,3549.9,71.2741,14.361),d211711685L=(.9162,.9417,5491.9,290.706,12.372),d211351097=(1.0992,1.0594,5928.6,380.098,12.329),d212563850=(.6085,.5948,4305.2,119.214,13.172),d211514919=(1.0865,1.0499,5906.4,397.204,12.466),d212157852=(.9422,.9638,5584.4,153.266,10.99),d211904757=(.3411,.3239,3554.,79.426,14.058),d211407372=(.4590,.4560,3706.,106.924,14.411),d211711685=(.9162,.9417,5491.9,290.706,12.372),d211970147=(.7087,.7194,4543.2,185.333,12.872))
CAMP={'212621588':(6,17),'211711685L':(5,16),'211351097':(5,18),'212563850':(6,17),'211904757':(5,16,18),'211407372':(5,5,18),'211711685':(5,5,16,16,18),'211514919':(16,18),'212157852':(5,16,18),'211970147':(5,16,18)}
DIP={k:[(c,t[0]) for c,t in zip(v,O[k]['tc'])] for k,v in CAMP.items()}
PY={'212621588':53.3385,'211711685L':196.2624,'211351097':53.0224,'212563850':85.1453}
def fold(nm,nb=18,win=None):
    o=O[nm]; T=o['T14_h'][0]; D=DF.light(o['epic'],DIP[nm],o['src'],T14=T,paths=('sib/vp_all/',) if nm.startswith('211711685') else ('sib/vp/','sib/vp_duo/')); X=[];Y=[];E=[];C=[]
    for i,(x,v,s) in enumerate(D):
        x=(x+DIP[nm][i][1]-o['tc'][i][0])*24; out=(np.abs(x)>T*.56)&(np.abs(x)<T*.5+14); q=np.polyfit(x[out],v[out],1); X.append(x); Y.append((v-np.polyval(q,x))*100); E.append(np.full(len(x),s*100)); C.append(np.full(len(x),i))
    X,Y,E,C=map(np.concatenate,(X,Y,E,C)); win=win or 2.2*max(1.,T); b=np.linspace(-win,win,nb+1); q=np.digitize(X,b)-1; cx,cy,ce=[],[],[]
    for z in range(nb):
        i=q==z
        if i.sum()>1: w=1/E[i]**2; cx.append((X[i]*w).sum()/w.sum()); cy.append((Y[i]*w).sum()/w.sum()); ce.append(1/np.sqrt(w.sum()))
    k,bb=o['k'][0],o['b'][0]; xm=np.linspace(-win,win,241); u=DF.ld(S['d'+nm][2]); m=DF.model(xm/24,np.array([k]),np.array([bb]),np.array([T/24]),np.array([0.]),u)[0]*100; d=np.interp(cx,xm,m); w=1/np.array(ce)**2; A=float((np.array(cy)*d*w).sum()/(d*d*w).sum())
    return dict(name=nm,x=np.array(cx),y=np.array(cy),e=np.array(ce),T=T,xm=xm,m=m,scale=A,X=X,Y=Y,E=E,C=C)
if __name__=='__main__':
    J=[]; F={}
    for nm in O:
        if nm not in DIP: continue
        f=fold(nm); F[nm]=f; R,M,Te,dist,mag=S['d'+nm]; P=O[nm]['P'][0] if 'P' in O[nm] else PY[nm]; print(f"{nm:12s} P {P:.3f} scale {f['scale']:.2f} depth of the fit {-f['m'].min():.4f} % deepest point {f['y'].min():.4f} T {f['T']:.2f} h")
        g=pd.read_csv(H+f"fpp/gaia/EPIC_{O[nm]['epic']}.csv"); g=g[g.g.notna()]; g['c']=g.c.fillna(1.); bw=float(np.median(np.diff(f['x']))); J.append(dict(name=nm+f':{P:.2f}',star=f"EPIC {O[nm]['epic']}",tel='K2',P=float(P),M=M,R=R,Teff=Te,plx=1000/dist,mag=mag,h=[round(float(v),4) for v in f['x']],d=[round(float(v),5) for v in f['y']],e=[round(float(v),5) for v in f['e']],exp_h=float(np.hypot(.49,bw)),bg=[[float(a),float(b),int(c)] for a,b,c in zip(g.g,g.c,g.n)]))
    pickle.dump(F,open(H+'final/folds_r4c.pkl','wb')); json.dump(J,open('/mnt/user-data/outputs/marion/fpp/in_r4c.json','w')); print(len(J))
