import pickle,json,glob,sys
sys.path.insert(0,'.')
from lib import *
P_=lambda f:pickle.load(open(B+'out/'+f,'rb')); st=P_('stars.pkl')
bl={}
for f in glob.glob(B+'out/blind_*.json'):
    for b in json.load(open(f)):
        if b['match'].startswith('#'): bl.setdefault(int(b['match'].split()[0][1:]),[]).append((b['rank'],round(b['P'],4),round(b['z'],1),b['match']))
for r in LIST.itertuples():
    n=r.no; t=P_(f't{n}.pkl'); a,b,c=t['pld'],t['roll'],t['sff']; f=lambda q:q['d']/q['err']
    if f(a)<3: continue
    fl=[]; w=P_(f'prf{n}.pkl') if os.path.exists(B+f'out/prf{n}.pkl') else None
    oe=[round(q['oe'],1) for q in (a,b,c)]; 
    if max(oe)>=2: fl.append(f'odd/even {oe} ({a["odd"][0]*1e6:.0f}/{a["even"][0]*1e6:.0f})')
    for nm,q in (('own',a),('sff',c)):
        v=list(q['camp'].items())
        if len(v)==2: d=abs(v[0][1][0]-v[1][1][0])/np.hypot(v[0][1][1],v[1][1][1]); fl.append(f"{nm} campaigns "+' '.join(f"{k}:{x[0]*1e6:.0f}+-{x[1]*1e6:.0f}" for k,x in v)+f" ({d:.1f}s)")
    dd=(a['d']-c['d'])/np.hypot(a['err'],c['err']); 
    if abs(dd)>=1.8: fl.append(f"K2SFF differs {dd:+.1f}s")
    wo=a['wo1']; fl.append(f"w/o best {wo[0]*1e6:.0f}+-{wo[1]*1e6:.0f} ({wo[0]/wo[1]:.1f}s)")
    sh=t['shape']; T=sh['best'][1]*24; tm=st[n]['tmax']; fl.append(f"T {T:.1f} h ({sh['Tlo']*24:.1f}-{sh['Thi']*24:.1f}) of {tm:.1f}, flat {sh['flo']:.1f}-{sh['fhi']:.1f}, V-box {sh['vee'][0]-sh['box'][0]:+.0f}")
    if st[n]['ruwe']>1.4: fl.append(f"RUWE {st[n]['ruwe']:.2f}")
    if abs(t['pbest'][0]**2-(a['d']/1)**0)>0 and t['pbest'][0]**2-( (a['d']/a['err'])*0+0)>0: fl.append(f"best P {t['pbest'][1]:.5f}")
    print(f"#{n} own {f(a):.1f} roll {f(b):.1f} sff {f(c):.1f} | {a['npos']}/{a['n']} | half {a['half']:.1f} | place {np.hypot(w['E'],w['N']):.1f} p {w['p']:.3f} | R {st[n]['rp']:.1f} | blind {bl.get(n)} | "+'; '.join(fl))
S={}
for r in LIST.itertuples(): S.setdefault(r.epic,[]).append(r)
for e,v in S.items():
    if len(v)==2:
        a,b=v; o=[fits.getdata(f'{B}data/tpf/{e}-c{c:02d}.fits.gz',1)['TIME'] for c in camps(a)]; T=[(np.nanmin(x[x>0]),np.nanmax(x)) for x in o]; k=np.arange(-900,900); A=[x for x in a.t0_bkjd+k*a.period_d if any(p<=x<=q for p,q in T)]; C=[x for x in b.t0_bkjd+k*b.period_d if any(p<=x<=q for p,q in T)]; d=np.array([min(abs(x-y) for y in C) for x in A])*24; hw=(a.dur_h+b.dur_h)/2; print(f"{e}: #{a.no} {a.period_d} and #{b.no} {b.period_d}: ratio {max(a.period_d,b.period_d)/min(a.period_d,b.period_d):.4f}; closest approach {d.min():.1f} h; {int((d<hw).sum())} of {len(A)} dips of #{a.no} overlap")
