"""third way, without any fitted correction: raw sum of light in the dip against the light at the same pointing within a few days (kernel in pointing, straight line or parabola in time)"""
from curves import *
sys.modules['__main__'].Cv=Cv
def meas(t,s,b,y,x,dur,W,bw,deg):
    ins=np.abs(t-x)<dur/2; out=(np.abs(t-x)>dur/2+0.04)&(np.abs(t-x)<W)
    if ins.sum()<0.5*dur/CAD or out.sum()<60: return None
    # alternate: smooth function of the pointing (kernel) + polynomial in time, outside the dip
    to,so,yo=t[out]-x,s[out],y[out]; ti,si,yi=t[ins]-x,s[ins],y[ins]; P=np.vander(to/W,deg+1); f=np.zeros(len(so)); wt=np.ones(len(so)); K=np.exp(-0.5*((so[:,None]-so)/bw)**2)
    for _ in range(12):
        c=np.linalg.lstsq(P*wt[:,None],(yo-f)*wt,rcond=None)[0]; r=yo-P@c; f=(K*wt)@r/((K*wt).sum(1)); e=yo-P@c-f; sg=1.4826*np.median(np.abs(e)); wt=(np.abs(e)<4*sg).astype(float)
    Ki=np.exp(-0.5*((si[:,None]-so)/bw)**2)*wt; n=Ki.sum(1); k=n>2.5
    if k.sum()<0.4*len(si): return None
    fi=(Ki@(yo-P@c))/n; d=-(yi-np.vander(ti/W,deg+1)@c-fi)[k]; return np.median(d),k.sum()
def go(i,rset=None):
    l=line(i); D=dips_of(l.e); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb'))
    for x in l.tt:
        c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; o=load(l.e,c); roll(o); q=R[c]['PLD']; g=o.g0; t=o.t[g]; s=o.s[g]; y=q.y; out=[]
        for W,bw,deg in ((1.5,.02,2),(2.5,.02,3),(2.5,.04,3)):
            m=meas(t,s,None,y,x,l.dur,W,bw,deg); nu=[]
            for z in np.arange(t[0]+.8,t[-1]-.8,max(l.dur/2,.06)):
                if near(np.array([z]),D,l.dur/2+.05)[0]: continue
                v=meas(t,s,None,y,z,l.dur,W,bw,deg)
                if v: nu.append(v[0])
            nu=np.array(nu); v=nu-np.median(nu)
            for _ in range(6): sd=np.std(v); v=v[np.abs(v-v.mean())<4*sd]
            ln=[n for n,z in zip(nu,range(len(nu)))]; out.append(f"W{W} bw{bw}: "+(f"{m[0]*1e6:.0f}+-{np.std(v)*1e6:.0f} ({(m[0]-np.median(nu))/np.std(v):.1f}s, deeper at {np.mean(nu>=m[0])*100:.1f}% of {len(nu)} times)" if m else 'no match'))
        print(i,l.e,f'C{c} {x:.2f} raw sum r{q.r:g}:',' | '.join(out),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: go(int(a))
