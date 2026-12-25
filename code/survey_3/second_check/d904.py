"""line 904: how strong is each dip in every version of my curves, in every K2SFF aperture and in EVEREST; free centre and length"""
from twod import *
from robust_d import ver_pld
e,c=212087708,16; ts=TIMES[904]; ch=CH[str(e)][str(c)]; o=load_tpf(e,c); roll_pos(o)
def line(lab,f):
    s=lab
    for h in (3.0,4.9,7.0):
        l=f(h); z,sz,ok=strength(l,ts); s+=f" | {h} h:"
        for t in ts:
            m=np.abs(l.tc-t)<=.0801; i=int(np.argmax(np.where(m&np.isfinite(z),z,-99))); j=int(round((t-l.tc[0])/l.step)); s+=f" {-l.N[i]/l.D[i]*1e6:.0f}({z[i]:.1f} at {l.tc[i]-t:+.3f}; listed time {z[j]:.1f})"
        sc=np.std((-l.N/np.maximum(l.D,1e-9))[ok&(np.abs(l.tc-ts[0])>.3)&(np.abs(l.tc-ts[1])>.3)]); s+=f" sd {sc*1e6:.0f}"
    print(s,flush=True)
for r in (102.1,102.6,103.2,104.0):
    for dt in (1.0,2.0):
        q=ver_pld(o,e,ch,r,dt,.01,.1,ts); line(f"PLD r{r} dt{dt}",lambda h:pld.pset([q],h/24,None)[0])
for r in (102.1,103.2):
    for dt,win,deg in ((1.,3.,5),(1.5,5.,4)): q=regood(own_campaign(e,c,ch,r=r,dt=dt,win=win,deg=deg,o=o),ts); line(f"roll r{r} win{win}",lambda h:lcset([q],h/24,None)[0])
h_=sff_quiet(e,c,ch,ts)
for sc,n,x,q in h_[:5]: q=regood(q,ts); line(f"K2SFF {n}",lambda h:lcset([q],h/24,None)[0])
for col in ('FLUX','FCOR'): q=regood(eve_campaign(e,c,ch,col),ts); line(f"EVEREST {col}",lambda h:lcset([q],h/24,None)[0])
