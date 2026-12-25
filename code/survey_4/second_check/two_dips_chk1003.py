from period import *
i=1003; l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e)
for k in ('PLD','EVE','SFF'):
    a=meas(maps(R,l,k,2.6/24,D),15.4625,2310.875); print(k,f"P 15.4625: {f0(a[0])}+-{f0(a[1])}",' '.join(f'[{x:.2f}: {f0(d)}+-{f0(e)}]' for x,d,e in a[2]))
# noise level of the search: the same search in the light curve turned upside down
for sgn in (1,-1):
    L=maps(R,l,'PLD',2./24,D); st=[];en=[];t0=[];N=[];Dd=[];mn=[];p=0
    for o in L: n=len(o.tc); st.append(p);en.append(p+n);p+=n;t0.append(o.tc[0]);N.append(sgn*o.N/o.sd**2);Dd.append(o.D/o.sd**2);mn.append(.3*o.full/o.sd**2)
    span=L[-1].tc[-1]-L[0].tc[0]; r=0.45*(2/24)/span; Ps=1.2*np.exp(np.arange(int(np.log(37/1.2)/r))*r); Z,TT=scan(Ps,np.array(st),np.array(en),np.array(t0),.01,np.concatenate(N),np.concatenate(Dd),np.array(mn),.02,4); j=np.argsort(-Z)[:1]; print('dips' if sgn==1 else 'upside down','best z',round(float(Z[j[0]]),1),'at P',round(float(Ps[j[0]]),4))
