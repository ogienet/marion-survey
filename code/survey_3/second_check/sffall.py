"""list B: every dip in all apertures of the K2SFF file (the best-aperture curve is only one of twenty).  usage: sffall.py no ..."""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
SV={}
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,c=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; ts=TIMES[no]; tc=[b[2] for b in R['dips']]; cut=CB.get(no,[]); ch=CH[str(e)][str(c)]; h=fits.open(f'{B}data/sff/{e}-c{c:02d}.fits'); s=[]; al=[]
    for x in range(1,min(22,len(h))):
        try:
            q=regood(sff_campaign(e,c,ch,ext=x),ts); l=lcset([q],H/24,cut or None)[0]; z,sg,ok=strength(l,ts); v=[]
            for t in tc:
                i=int(round((t-l.tc[0])/l.step)); v.append((-l.N[i]/l.D[i],z[i]) if 0<=i<len(z) and np.isfinite(z[i]) else (np.nan,np.nan))
            sc=1.4826*np.nanmedian(np.abs((-l.N/np.maximum(l.D,1e-9))[ok])); al.append((sc,h[x].name,v)); 
        except Exception as ex: s.append(f'{h[x].name}:{type(ex).__name__}')
    al.sort(key=lambda a:a[0]); SV[no]=al; print(f"#{no} {e} length {H} h, PLD "+' | '.join(f"{m[0]*1e6:.0f}" for m in R['m']['PLD'])+'; K2SFF apertures from the quietest: '+' ; '.join(f"{n} ({sc*1e6:.0f}): "+' | '.join(f"{a*1e6:.0f}({b:.1f})" for a,b in v) for sc,n,v in al[:8]),flush=True)

old=pickle.load(open(B+'out/sffall.pkl','rb')) if os.path.exists(B+'out/sffall.pkl') else {}; old.update(SV); pickle.dump(old,open(B+'out/sffall.pkl','wb'))
