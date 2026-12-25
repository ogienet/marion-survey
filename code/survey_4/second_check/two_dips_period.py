"""stars of the lines that look real: is there another, periodic dip?  own curve, listed dips cut out, all campaigns together; the best period is then measured in EVEREST and K2SFF"""
from meas import *
import numba as nb
@nb.njit(fastmath=True,cache=False)
def scan(Ps,st,en,t0,step,N,D,mn,pstep,nmin):
    Z=np.zeros(len(Ps)); T=np.zeros(len(Ps))
    for ip in range(len(Ps)):
        P=Ps[ip]; nph=int(P/pstep)
        for j in range(nph):
            T0=t0[0]+j*pstep; sn=0.;sd=0.;n=0
            for c in range(len(st)):
                a=t0[c]; m=en[c]-st[c]; k=np.ceil((a-T0)/P); x=(T0+k*P-a)/step; dx=P/step
                while x<m-.5:
                    i=st[c]+int(x+.5)
                    if D[i]>mn[c]: sn+=N[i]; sd+=D[i]; n+=1
                    x+=dx
            if n>=nmin and sd>0:
                z=-sn/np.sqrt(sd)
                if z>Z[ip]: Z[ip]=z; T[ip]=T0
    return Z,T
def maps(R,l,k,T,D):
    L=[]
    for c in l.camps:
        if k not in R[c]: continue
        o=scanit(R[c][k],T,D,step=0.01); cut=near(o.tc,D,T/2+.05); o.D=np.where(cut|~o.ok,0,o.D); L.append(o)
    return L
def meas(L,P,T0):
    sn=sd=0; ev=[]
    for o in L:
        k=np.arange(np.ceil((o.tc[0]-T0)/P),np.floor((o.tc[-1]-T0)/P)+1)
        for x in T0+k*P:
            j=at(o,x)
            if o.D[j]>.25*o.full: sn+=o.N[j]/o.sd**2; sd+=o.D[j]/o.sd**2; ev.append((x,-o.N[j]/o.D[j],o.sd/np.sqrt(o.D[j])))
    return (-sn/sd,sd**-.5,ev) if sd>0 else (np.nan,np.nan,ev)
if __name__=='__main__':
    for i in [int(a) for a in sys.argv[1:]]:
        T_=time.time(); l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e); 
        if i==1001: D=D+[(2319.71,l.dur,0)]
        if i==1018: D=D+[(2309.02,.75,0),(2353.91,.95,0),(3438.08,.95,0)]
        if i==1019: D=D
        best=[]
        for h in (2.,3.5,6.):
            T=h/24; L=maps(R,l,'PLD',T,D); st=[];en=[];t0=[];N=[];Dd=[];mn=[];p=0
            for o in L: n=len(o.tc); st.append(p);en.append(p+n);p+=n;t0.append(o.tc[0]);N.append(o.N/o.sd**2);Dd.append(o.D/o.sd**2);mn.append(.3*o.full/o.sd**2)
            span=L[-1].tc[-1]-L[0].tc[0]; r=0.45*T/span; Ps=1.2*np.exp(np.arange(int(np.log(37/1.2)/r))*r); Z,TT=scan(Ps,np.array(st),np.array(en),np.array(t0),.01,np.concatenate(N),np.concatenate(Dd),np.array(mn),max(.01,T/4),4)
            u=Z.copy()
            for _ in range(2):
                j=int(np.argmax(u)); best.append((float(u[j]),float(Ps[j]),float(TT[j]),h)); 
                for m in (1,2,.5,3,1/3,1.5,2/3): u[np.abs(Ps/Ps[j]/m-1)<.003]=0
        best.sort(reverse=True); s=f'{i} {l.e}:'
        for z,P,T0,h in best[:3]:
            v=meas(maps(R,l,'EVE',h/24,D),P,T0); w=meas(maps(R,l,'SFF',h/24,D),P,T0); a=meas(maps(R,l,'PLD',h/24,D),P,T0); x=np.array([e[1]/e[2] for e in a[2]]); s+=f' [P {P:.4f} T0 {T0:.2f} T{h:.1f}h z{z:.1f} depth {f0(a[0])}+-{f0(a[1])} n{len(a[2])}, strongest single {x.max():.1f}s; EVE {v[0]/v[1]:.1f}s, SFF {w[0]/w[1]:.1f}s]'
        print(s,f'{time.time()-T_:.0f}s',flush=True)
