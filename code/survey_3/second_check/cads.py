"""the points around one time in my curves and K2SFF (trend taken off without the dip), thruster and quality flags.  usage: cads.py epic campaign time halfwidth_d [dip length h]"""
import run_sig as rs, pld, pickle
from run_sig import *
e,c,t0,hw=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); dl=float(sys.argv[5])/24 if len(sys.argv)>5 else .1
Q=[q for q in pickle.load(open(f'{B}out/Q_{e}.pkl','rb')) if q.c==c][0]; ch=CH[str(e)][str(c)]; o=load_tpf(e,c); roll_pos(o)
def off(t,y,A,pen,good):
    m=good&(np.abs(t-t0)>dl/2+.02); M=A[m].T@A[m]; M[np.diag_indices_from(M)]+=pen+1e-9*np.trace(M)/len(M); return y-A@np.linalg.solve(M,A[m].T@y[m])
rp=off(Q.t,Q.y,Q.A,Q.pen,Q.good); R={}
for rad in (ch['r'],2.6,4.0): q=own_campaign(e,c,ch,r=rad,o=o); R[rad]=(q.t,off(q.t,q.y,q.A,0,q.good),q.good)
s=sff_campaign(e,c,ch); rs_=off(s.t,s.y,s.A,0,s.good); print(f'{e} C{c} around {t0}; ppm; good flags PLD/roll; thruster marks'); hd=' '.join(f'roll_r{k}' for k in R); print('   time     PLD  '+hd+'  K2SFF  roll_pos  flags')
i=np.where(np.abs(o.t-t0)<hw)[0]
for k in i:
    t=o.t[k]; f=lambda T,v: (lambda j: f"{v[j]*1e6:7.0f}" if np.abs(T[j]-t)<.004 else '      -')(int(np.argmin(np.abs(T-t)))); j=int(np.argmin(np.abs(Q.t-t))); gd='+' if np.abs(Q.t[j]-t)<.004 and Q.good[j] else 'x'
    print(f"{t:9.3f} {f(Q.t,rp)}{gd} "+' '.join(f(*v[:2]) for v in R.values())+f" {f(s.t,rs_)} {o.s[k]:7.2f}  {int(o.q[k])}{'  THRUSTER' if o.q[k]&(1048576|524288) else ''}")
