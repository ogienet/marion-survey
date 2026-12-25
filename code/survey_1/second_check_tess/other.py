# where are the deepest other clocks of lines 8 and 53, one event or many?
from loc import *
for no in (8,53):
    r,g,P,tz,dur,Ss=prepare(no)
    for S in Ss: prep(S,S.best,S.own|S.oth)
    ph=np.arange(0.1,P-0.1,0.01); z=np.array([(lambda c:(c[0]*1e6,c[0]/c[1]) if c else (0,0))(clock(Ss,P,tz+p,dur)) for p in ph]); i=int(np.argmax(z[:,1])); c=clock(Ss,P,tz+ph[i],dur); print('L%d deepest other clock: +%.2f d (phase %.3f) %.0f ppm; events (time, ppm, sigma):'%(no,ph[i],ph[i]/P,z[i,0]),[(round(e[1],2),round(e[2]*1e6),round(e[2]/e[3],1)) for e in c[2]],flush=True)
