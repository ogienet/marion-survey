"""line 902: tune the prediction of the target's light centre by other stars, blind to the dips (smallest scatter of 4.2 h boxes at other times)"""
from cen2 import *
def build3(c,stars,tcad,n1,n2,nq,n3=0,t=None,win=8.):
    Z,q2,ok_=build(c,stars,tcad,n1,n2) if nq<=40 else buildq(c,stars,tcad,n1,n2,nq)
    return Z,q2,ok_
def buildq(c,stars,tcad,n1,n2,nq):
    ok_=np.ones(len(tcad),bool); L=[]; Q2=[]
    for k in stars:
        cad,ok,P,o=shares(k,c); ix=np.clip(np.searchsorted(cad,tcad),0,len(cad)-1); hit=cad[ix]==tcad; okk=hit&ok[ix]; ok_&=okk; P=P[ix]; med=np.nanmedian(P[okk],0); P=np.where(okk[:,None],P,med)-med; s=1.4826*np.median(np.abs(P[okk]),0)+1e-9; w=np.abs(P/s).max(1); ok_&=~(okk&(w>60)); u,sv,v=np.linalg.svd((P*np.where(ok_,1,0)[:,None]),full_matrices=False); T_=P@v.T[:,:n1]; T_=T_/(np.std(T_[ok_],0)+1e-12); L.append(T_); Q2.append(T_[:,:n2])
    Z=np.hstack(L); W=np.hstack(Q2); i,j=np.triu_indices(W.shape[1]); q2=W[:,i]*W[:,j]; q2=q2-q2[ok_].mean(0); u,sv,v=np.linalg.svd(np.where(ok_[:,None],q2,0),full_matrices=False); q2=q2@v.T[:,:nq]; q2=q2/(np.std(q2[ok_],0)+1e-12); return Z,q2,ok_
if __name__=='__main__':
    H=4.2; which=sys.argv[1:] 
    for c in (111,112):
        o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); X,F=cen(o,G); g=o.g0; cad=o.cad[g]; t=o.t[g]; tc=TD[c]; y=X[g]-np.median(X[g])
        base=[k for k,q in pool(c) if k!=e and k!=234541521 and q.scat<1.2e-3 and str(k)[:3] in ('236','234')]
        for sel,lab in ((base,'10 stars'),([k for k in base if str(k).startswith('236')],'5 stars of the channel'),([k for k in base if k in (236306411,236320208,234550163,234576833,236385674,234528067)],'6 good')):
            for n1,n2,nq in ((10,4,40),(20,4,80),(20,6,150),(30,6,200)):
                Z,q2,ok_=buildq(c,sel,cad,n1,n2,nq); s=f"C{c} {lab} {Z.shape[1]}+{q2.shape[1]}: "
                for dt in (1.0,2.0):
                    S=spline_basis(t,dt)
                    for l1,l2 in ((1e-4,1e-3),(1e-3,1e-2),(1e-2,1e-1),(1e-3,1e-3)):
                        A,pen=solve(t,y,S,Z,q2,l1,l2,None); gd,sg,_=pld.clip(np.where(ok_,y,0),A,pen,6.0); gd|=np.abs(t-tc)<.2; gd&=ok_; l,v=boxr(t,y,A,pen,gd,H); m=np.isfinite(v)&(np.abs(l.tc-tc)>H/24+.05); w=v[m]; s1=1.4826*np.median(np.abs(w-np.median(w))) if m.sum()>200 else np.nan; s+=f"dt{dt} {l1:g}/{l2:g}: {s1*1e6:.0f}(sd {np.std(w)*1e6 if m.sum()>200 else np.nan:.0f},D {l.D[int(round((tc-l.tc[0])/l.step))]/l.full:.2f}) "
                print(s,flush=True)
