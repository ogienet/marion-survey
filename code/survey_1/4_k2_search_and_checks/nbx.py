# neighbours that the centroid cannot exclude (chi2 below 13.8 = 0.1 percent) and that need less than a total eclipse
import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import lcen,pandas as pd,pickle,os
D=pd.read_csv(lcen.V.W+'out/vet_auto2.csv').drop_duplicates(['epic','P'],keep='last')
for r in D[D.own_S>=4].itertuples():
    if len(sys.argv)>1 and str(r.epic) not in sys.argv[1:]: continue
    f=sorted(q for q in os.listdir(lcen.V.O) if q.startswith(f'{r.epic}_')); o=pickle.load(open(lcen.V.O+f[0],'rb'))
    if 'res' not in o: continue
    k=next(i for i,q in enumerate(o['ephs']) if abs(q[0]/r.P-1)<2e-3); j=lcen.run(r.epic,k,verbose=False); b=[(round(a,1),round(d,1),round(f_*100,1),round(c,1),round(r.own*1e-6/f_*100,1)) for a,d,f_,c in j['nb'] if c<13.8 and r.own*1e-6/f_<1]; print(r.epic,r.P,f"star chi2 {j['chi_star']:.1f}, share {j['share']*100:.0f}% | possible others (sep, dG, light %, chi2, eclipse %):",b or 'none',flush=True)
