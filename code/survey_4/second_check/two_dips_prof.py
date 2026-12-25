"""time profile of an event from the raw light at the same pointing: deficit in 1.5 h steps; everything within the masked span is left out of the reference"""
from curves import *
sys.modules['__main__'].Cv=Cv
def prof(t,s,y,x,m0,m1,W,bw,deg,edges):
    out=((t-x<m0)|(t-x>m1))&(np.abs(t-x)<W); to,so,yo=t[out]-x,s[out],y[out]; P=np.vander(to/W,deg+1); f=np.zeros(len(so)); wt=np.ones(len(so)); K=np.exp(-0.5*((so[:,None]-so)/bw)**2)
    for _ in range(12):
        c=np.linalg.lstsq(P*wt[:,None],(yo-f)*wt,rcond=None)[0]; r=yo-P@c; f=(K*wt)@r/((K*wt).sum(1)); e=yo-P@c-f; sg=1.4826*np.median(np.abs(e)); wt=(np.abs(e)<4*sg).astype(float)
    w=np.abs(t-x)<edges[-1]; ti,si,yi=t[w]-x,s[w],y[w]; Ki=np.exp(-0.5*((si[:,None]-so)/bw)**2)*wt; n=Ki.sum(1); d=yi-np.vander(ti/W,deg+1)@c-(Ki@(yo-P@c))/np.maximum(n,1e-9); d[n<2.5]=np.nan
    return [np.nanmean(d[(ti>=a)&(ti<b)]) if np.isfinite(d[(ti>=a)&(ti<b)]).any() else np.nan for a,b in zip(edges[:-1],edges[1:])],sg
if __name__=='__main__':
  for i,x,c,m0,m1 in ((1001,2319.71,5,-.2,.2),(1001,2356.26,5,-.22,.22),(1001,3452.83,18,-.2,.2),(1009,2328.84,5,-.18,.18),(1009,3442.31,18,-.18,.18),(1016,2459.24,6,-.16,.16),(1016,3395.84,17,-.16,.16),(1018,2333.26,5,-.3,.3),(1018,3446.71,18,-.3,.3),(1020,2344.18,5,-.17,.19),(1020,3432.73,18,-.17,.17),(1025,2411.29,6,-.1,.1),(1025,3371.38,17,-.1,.1),(1014,2385.55,6,-.15,.15),(1014,3397.38,17,-.15,.15)):
    R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); o=load(line(i).e,c); roll(o); q=R[c]['PLD']; g=o.g0; e=np.arange(-12,12.1,1.5)/24
    v,sg=prof(o.t[g],o.s[g],q.y,x,m0,m1,1.6,.025,2,e); print(i,f'C{c} {x} (length {line(i).dur*24:.1f} h; 1.5 h steps from -12 h; point noise {sg*1e6:.0f}):',' '.join('.' if not np.isfinite(a) else f'{a*1e6:.0f}' for a in v),flush=True)
