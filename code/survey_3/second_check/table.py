"""compact table of the final numbers (best-weight own curve, simple aperture, K2SFF, place) before the verdicts are written"""
import pickle, pandas as pd, numpy as np
B='/home/claude/skeptic/k2r/'; L=pd.read_csv(B+'list.csv'); P=lambda f:pickle.load(open(B+'out/'+f,'rb'))
rows=[]
for x in L.itertuples():
    c=P(f'col{x.no}.pkl'); h=P(f'half{x.no}.pkl')
    if x.no==410: w=P('wt410.pkl'); st,g,ev=w['s'],w['g'],w['ev']; R,eR,pr,pc=0.7,1.0,.26,.13
    else: w=P(f'pl2_{x.no}.pkl'); st,g,ev=w['st'],w['g'],w['ev']; R,eR,pr,pc=w['R'],w['eR'],w['p_r'],w['p_c']
    err=max(st['err'],st['ferr'])
    rows.append(dict(no=x.no,n=g['n'],pos=g['npos'],dW=st['depth']*1e6,eW=err*1e6,sW=st['depth']/err,othW=st['deepest_other']*1e6,nO=st['n_other'],rk=st['rankd'],oe=g['oe'],chi2=g['chi2'],dA=c['own']['depth']*1e6,sA=c['own']['depth']/max(c['own']['err'],c['own']['ferr']),dS=c['sff']['depth']*1e6,sS=c['sff']['depth']/max(c['sff']['err'],c['sff']['ferr']),oeA=c['own']['oe'],oeS=c['sff']['oe'],halfW=h['weighted']['half0']*1e6,halfs=h['weighted']['half0']/h['weighted']['er'],R=R,eR=eR,pr=pr,pc=pc,evn=len(ev)))
d=pd.DataFrame(rows); pd.set_option('display.width',250); print(d.round(dict(dW=0,eW=0,sW=1,othW=0,oe=1,chi2=0,dA=0,sA=1,dS=0,sS=1,oeA=1,oeS=1,halfW=0,halfs=1,R=1,eR=1,pr=3,pc=3)).to_string(index=False))
d.to_csv(B+'out/table.csv',index=False)
