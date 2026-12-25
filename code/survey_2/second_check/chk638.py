import run_sig as rs, pld, pickle, prf2, io, contextlib
from run_sig import *
EXc={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+'out/extra.json')).items()}
e=211765695; P,T0=2.60752,3264.128; cut=EXc[e]+[(25.4294,3277.458,2.6/24)]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,16,CH[str(e)]['16'])]; S=[sff_campaign(e,16,CH[str(e)]['16'])]
if 'a' in sys.argv[1:]:
    for nm,f in (('PLD',lambda d:pld.pset(Q,d,cut)),('roll',lambda d:lcset(own,d,cut)),('K2SFF',lambda d:lcset(S,d,cut))):
        for lab,k in (('A',0),('B',1)):
            s=f'638 {nm} set {lab}:'; b=(0,)
            for dh in (0.5,0.8,1.0,1.4,2.0,3.0):
                L=f(dh/24); off=np.arange(-.06,.0601,.005); d,u,n=clock_fast(L,2*P,T0+k*P+off); z=d/u; i=int(np.nanargmax(z)); s+=f" {dh}h: {f0(d[12])} (z {z[12]:.1f}; best {off[i]*24:+.1f} h z {z[i]:.1f});"
            print(s,flush=True)
        L=f(0.8/24); ev=clock(L,P,T0)[2]; print('     single dips: '+' '.join(f"{x[2]:.1f}:{f0(x[3])}" for x in ev))
    for p2,t2 in ((5.21504,3264.128),(5.21504,3266.7355)):
        L=pld.pset(Q,0.8/24,cut); N=nullscan(L,p2,t2,0.8/24); er=float(np.nanstd(N['d0'])); print('  as a clock of its own',p2,t2,f"{f0(N['claim'][0])}+-{f0(er)} ({N['claim'][0]/er:.1f}s) deepest other {f0(np.nanmax(N['dr'][N['zr']>-50]))} of {len(N['zr'])}")
if 'b' in sys.argv[1:]:
    ch=prf2.CH['206437226']['3']; o0=dict(ch)
    for lab,kw,rad in (('3 px',{},3.0),('5.5 px',{},5.5),('trend 1.0 d',dict(dt=1.),4.2),('stiffer roll',dict(win=8.,deg=4),4.2),('softer roll',dict(win=2.,deg=5),4.2)):
        ch.clear(); ch.update(o0); ch.update(kw); f=io.StringIO()
        with contextlib.redirect_stdout(f): prf2.go(634,rad=rad,nn=300,save=False)
        t=[l for l in f.getvalue().splitlines() if 'free place' in l or 'alone' in l]; print('634',lab,'|',t[0].split('alone:')[1],'|',t[1].strip()[:200],flush=True)
