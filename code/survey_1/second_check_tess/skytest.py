# per dip: change of the sky level (in ppm of the star light in the aperture) next to the star's own dip; star depth again without the dips where the sky moved
from loc import *
import sys
for a in sys.argv[1].split(','):
    no=int(a); r,g,P,tz,dur,Ss=prepare(no); red=json.load(open(B+'logs/L%02d.json'%no))['redf']; E=clock(Ss,P,tz,dur)[2]; sk={}
    for S in Ss:
        y=S.b*len(S.ap)/S.apT; A0=S.A; nb=A0.shape[1]-4*(len(S.freqs)+(1 if S.freqs else 0))-1; S.A=np.delete(A0,nb,1); S.K=S.A.shape[1]; prep(S,y,S.oth); o=events(S,P,tz,dur) or []
        for e in o: sk[(e[0],S.s)]=(e[2]*1e6,e[2]/e[3])
        S.A=A0; S.K=A0.shape[1]; prep(S,S.best,S.oth)
    rows=[(e[1],int(e[4]),e[2]*1e6,e[2]/e[3])+sk.get((e[0],e[4]),(0,0)) for e in E]; R=np.array(rows); w=1/E[:,3]**2
    # does the depth follow the sky?  weighted slope of depth against sky change
    x=R[:,4]; yv=R[:,2]; xm=(w*x).sum()/w.sum(); ym=(w*yv).sum()/w.sum(); sl=(w*(x-xm)*(yv-ym)).sum()/(w*(x-xm)**2).sum(); es=1/np.sqrt((w*(x-xm)**2).sum())*1e6*red
    q=np.abs(x)<np.median(np.abs(x))*2+300; d=(w[q]*yv[q]).sum()/w[q].sum(); ed=red/np.sqrt(w[q].sum())*1e6
    print('L%02d all %d dips %.0f ppm; calm-sky dips only (%d): %.0f +- %.0f ppm = %.1f sigma; slope depth/sky %.3f +- %.3f'%(no,len(E),ym,q.sum(),d,ed,d/ed,sl,es)); print('    ',[(round(v[0],1),v[1],round(v[2]),round(v[4])) for v in rows][:14])
