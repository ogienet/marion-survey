import pickle,json,glob,sys
sys.path.insert(0,'.')
from lib import *
P_=lambda f:pickle.load(open(B+'out/'+f,'rb')); st=P_('stars.pkl'); bl={}
for f in glob.glob(B+'out/blind_*.json'):
    for b in json.load(open(f)):
        if b['match'].startswith('#'): bl.setdefault(int(b['match'].split()[0][1:]),[]).append((b['rank'],round(b['P'],4),round(b['z'],1),b['match']))
for r in LIST.itertuples():
    n=r.no; t=P_(f't{n}.pkl'); a,b,c=t['pld'],t['roll'],t['sff']; f=lambda q:q['d']/q['err']
    if f(a)<3: print(f"#{n} own {f(a):.1f} roll {f(b):.1f} sff {f(c):.1f} | {a['npos']}/{a['n']} | rank {a['rk']}/{a['no']} | limit {round((max(a['d'],0)+3*a['err'])*1e6)} ppm"); continue
    w=P_(f'prf{n}.pkl') if os.path.exists(B+f'out/prf{n}.pkl') else None; fl=[]; oe=[round(float(q['oe']),1) for q in (a,b,c)]
    if max(oe)>=1.9: fl.append(f'odd/even {oe}')
    for nm,q in (('own',a),('sff',c)):
        v=list(q['camp'].items())
        if len(v)>1: fl.append(f"{nm} "+' '.join(f"{k}:{x[0]*1e6:.0f}+-{x[1]*1e6:.0f}" for k,x in v))
    dd=(a['d']-c['d'])/np.hypot(a['err'],c['err'])
    if abs(dd)>=1.7: fl.append(f"K2SFF {c['d']*1e6:.0f} vs {a['d']*1e6:.0f} ({dd:+.1f}s)")
    wo=a['wo1']; print(f"#{n} own {f(a):.1f} roll {f(b):.1f} sff {f(c):.1f} | {a['npos']}/{a['n']} other {a['oth']*1e6:.0f} of {a['d']*1e6:.0f} | w/o best {wo[0]/wo[1]:.1f}s | place {np.hypot(w['E'],w['N']):.1f} p {w['p']:.3f} | R {st[n]['rp']:.1f} ruwe {st[n]['ruwe']:.2f} tmax {st[n]['tmax']:.1f} T {t['shape']['Tlo']*24:.1f}-{t['shape']['Thi']*24:.1f} flat {t['shape']['flo']:.1f}-{t['shape']['fhi']:.1f} | thr {t['thr'][1]:.3f} | blind {bl.get(n)} | "+'; '.join(fl))
S={}
for r in LIST.itertuples(): S.setdefault(r.epic,[]).append(r)
for e,v in S.items():
    if len(v)==2: a,b=v; k=np.arange(-60,60); A=a.t0_bkjd+k*a.period_d; C=b.t0_bkjd+k*b.period_d; A=A[(A>3262.4)&(A<3342)]; C=C[(C>3262.4)&(C<3342)]; d=np.array([min(abs(x-C)) for x in A])*24; print(e,a.no,b.no,'ratio %.4f'%(a.period_d/b.period_d),'closest %.1f h, overlapping %d of %d'%(d.min(),(d<(a.dur_h+b.dur_h)/2).sum(),len(A)))
