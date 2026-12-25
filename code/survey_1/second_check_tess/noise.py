import json,glob,os,numpy as np,pandas as pd
B='/home/claude/skeptic/tess/'; L=pd.read_csv(B+'list.csv')
for r in L.itertuples():
    f=B+'logs/L%02d.json'%r.no
    try: o=json.load(open(f))
    except Exception: continue
    if not o.get('n'): continue
    F=10**(-0.4*(r.Tmag-20.44)); npx=5; ex=np.sqrt((F*0.85+npx*110)*0.8*3600)/(F*0.85*0.8*3600)*1e6
    n1=o['white']*np.sqrt(o['n']*r.dur_h); 
    # per sector: error per dip against the others
    ps=[(p[0],p[3]*np.sqrt(p[1])) for p in o['per_sector']]; bad=[]
    for i,(s,e) in enumerate(ps):
        m=[x for j,(_,x) in enumerate(ps) if j!=i]
        if m and e<0.5*np.median(m): bad.append('S%d err/dip %.0f vs %.0f'%(s,e,np.median(m)))
    print('L%02d T=%.1f 1h noise %.0f expected %.0f ratio %.2f red %.2f'%(r.no,r.Tmag,n1,ex,n1/ex,o['redf']),'<<<' if not 0.7<n1/ex<2.2 else '',('LOWERR '+'; '.join(bad)) if bad else '', o.get('info') or '','new' if os.path.getmtime(f)>os.path.getmtime(B+'code/pass2.sh') else 'OLD')
