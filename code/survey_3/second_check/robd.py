"""list D: each dip in many versions of my curve and in all K2SFF apertures (common length of the line).  usage: robd.py no[:t1,t2,..] ..."""
from twod import *
from robust_d import ver_pld
SV=pickle.load(open(B+'out/sffalld.pkl','rb')) if os.path.exists(B+'out/sffalld.pkl') else {}
for a in sys.argv[1:]:
    no=int(a.split(':')[0]); e,cl=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; ts=[b[2] for b in R['dips']]
    if ':' in a: ts=[float(x) for x in a.split(':')[1].split(',')]; cl=[cl[0]]*len(ts)
    SV[no]=[]
    for c in sorted(set(cl)):
        tt=[t for t,x in zip(ts,cl) if x==c]; ch=CH[str(e)][str(c)]; o=load_tpf(e,c); roll_pos(o); print(f"#{no} C{c} {H} h, dips "+' '.join(f'{t:.3f}' for t in tt))
        def m(l):
            z,s,ok=strength(l,tt); v=[]
            for t in tt: i=int(round((t-l.tc[0])/l.step)); v.append((float(-l.N[i]/l.D[i]),float(z[i])) if 0<=i<len(z) and np.isfinite(z[i]) else (np.nan,np.nan))
            return v
        f=lambda v:' | '.join(f"{a*1e6:.0f}({b:.1f})" for a,b in v)
        s=[]
        for r in (102.1,102.6,103.2,104.0,105.0):
            for dt in (1.0,2.0): s.append(f"r{r} dt{dt}: {f(m(pld.pset([ver_pld(o,e,ch,r,dt,.01,.1,tt)],H/24,None)[0]))}")
        print('   pixel shares: '+' ; '.join(s)); s=[]
        for l1,l2 in ((1e-1,1.),(1.,10.),(10.,100.)): s.append(f"penalty {l1}: {f(m(pld.pset([ver_pld(o,e,ch,103.2,1.0,l1,l2,tt)],H/24,None)[0]))}")
        print('   weaker correction: '+' ; '.join(s)); s=[]
        for r in (102.1,103.2,105.0):
            for dt,win,deg in ((1.,3.,5),(1.5,8.,4)): s.append(f"r{r} win{win:.0f}: {f(m(lcset([regood(own_campaign(e,c,ch,r=r,dt=dt,win=win,deg=deg,o=o),tt)],H/24,None)[0]))}")
        print('   roll model: '+' ; '.join(s)); s=[]
        for sc,n,x,q in sff_quiet(e,c,ch,tt)[:8]: v=m(lcset([regood(q,tt)],H/24,None)[0]); s.append(f"{n} ({sc*1e6:.0f}): {f(v)}"); SV[no].append((c,n,sc,v))
        print('   K2SFF from the quietest: '+' ; '.join(s)); s=[]
        for col in ('FLUX','FCOR'): s.append(f"{col}: {f(m(lcset([regood(eve_campaign(e,c,ch,col),tt)],H/24,None)[0]))}")
        print('   EVEREST: '+' ; '.join(s),flush=True)
pickle.dump(SV,open(B+'out/sffalld.pkl','wb'))
