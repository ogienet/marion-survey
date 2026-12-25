# best dip length from my own data against the longest a circular orbit around this star allows
import sys; from loc import *
PA=json.load(open(B+'picks_all.json')); out={}
def go(no):
    tic=str(int(LIST[LIST.no==no].tic.iloc[0])); r,g,P,tz,dur,Ss=prepare(no,PA.get(tic) if len(PA.get(tic,[]))<20 else None); k=0.05; a=(r.M_star*(P/365.25)**2)**(1/3)*215.03; Tm=P*24/np.pi*r.R_star*(1+k)/a
    o=json.load(open([x for x in (B+'logs/L%02d_deep.json'%no,B+'logs/L%02d.json'%no) if os.path.exists(x)][0])); res=[]
    for d in np.array([0.5,0.65,0.8,1.0,1.2,1.45,1.75,2.1])*dur:
        best=max(((lambda c:(c[0]/c[1],c[0]*1e6,s) if c else (-9,0,s))(clock(Ss,P,tz+s,d)) for s in (-.012,-.006,0,.006,.012)),key=lambda v:v[0]); res.append((d,)+best)
    z=np.array(res); i=int(np.argmax(z[:,1])); zz=z[:,1]; okd=z[zz>zz.max()-1.0*o['redf'],0]
    print('L%02d claimed %.2f h; longest possible %.2f h; my best %.2f h (range %.2f-%.2f) ratio %.2f %s | depth there %.0f | sig by length %s'%(no,dur,Tm,z[i,0],okd.min(),okd.max(),z[i,0]/Tm,'<<< TOO LONG' if okd.min()>1.15*Tm else '',z[i,2],np.round(zz/o['redf'],1)),flush=True); json.dump(dict(no=no,claimed=dur,tmax=Tm,best=z[i,0],lo=okd.min(),hi=okd.max()),open(B+'logs/dur%02d.json'%no,'w'))
for a in sys.argv[1].split(','):
    try: go(int(a))
    except Exception as ex: print('L',a,'ERR',repr(ex))
