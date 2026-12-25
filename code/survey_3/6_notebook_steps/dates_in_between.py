# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
print(inspect.getsource(lcs)[:900]); 
VT4=pd.read_csv('/home/claude/marion/k2t/out/vet_auto2.csv').set_index(['epic']); GR={int(w[0]):w[1] for w in W2}
def inbetween(e,g,P,T0,du,D,nmax=6):
    """mean depth at the dates in between if the year were P/n; D = depth of the real dips (ppm)"""
    t,r,w=[np.asarray(a,float) for a in lcs(e,g)['E']]; ok=np.isfinite(r)&(w>0)&np.isfinite(t); t,r,w=t[ok],r[ok],w[ok]; out=[]
    sc=1.4826*np.median(np.abs(r*np.sqrt(w)))
    for n in range(2,nmax+1):
        a=[]
        for j in range(-6*n,7*n):
            if j%n==0: continue
            tm=T0+P*j/n
            if tm<t.min() or tm>t.max(): continue
            i=np.abs(t-tm)<du/2*.9; b=(np.abs(t-tm)>du*.65)&(np.abs(t-tm)<du*.65+.35)
            if i.sum()>=3 and b.sum()>=8: 
                d=-(np.average(r[i],weights=w[i])-np.median(r[b]))*1e6; er=1e6*sc*np.sqrt(1/w[i].sum()+1.57/w[b].sum()); a.append((tm,d,er))
        if a: x=np.array(a); W_=1/x[:,2]**2; m=(x[:,1]*W_).sum()/W_.sum(); s=1/np.sqrt(W_.sum()); out.append((n,len(a),round(m),round(s),round((D-m)/np.hypot(s,.1*D),1),round(max((D-q[1])/np.hypot(q[2],.1*D) for q in a),1)))
        else: out.append((n,0,None,None,None,None))
    return out
IB=[]
for e,L_ in LU.items():
    for q_ in L_:
        D=q_['depth']*1e6; o=inbetween(e,GR[e],q_['P'],q_['T0'],q_['dur'],D); print(e,round(q_['P'],3),'depth',round(D),o); IB+=[dict(epic=e,P=q_['P'],depth=round(D),part=f'1/{n}',dates_seen=k,mean_depth=m,err=s,full_dip_excluded_sigma=x,best_single_date_sigma=z) for n,k,m,s,x,z in o]
IB=pd.DataFrame(IB); IB.to_csv('/home/claude/marion/final/in_between_r3.csv',index=False)