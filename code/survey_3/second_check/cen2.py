"""line 902, second try: the motion of the telescope is taken from OTHER bright stars (their pixel shares cannot know about the dip), not from POS_CORR.
target quantity: X = light centre over the columns (columns 2-7), and the ratio of the single columns.  Regressors: trend spline, pixel shares of the comparison stars (first order, and products of the leading ones), ridge penalty chosen by the scatter of 4.2 h boxes away from the dip."""
from cen902 import *
from share2 import pool
def shares(k,c,r=104.0,n=12):
    o=load_tpf(k,c); roll_pos(o); ch=CH[str(k)][str(c)]; sc=satcols(o); ap=aperture(o,*ch['cen'],r if len(sc) else 4.0)>0; m=ap.copy(); m[:,sc]=False; f=np.where(np.isfinite(o.g),o.g,0); P=f[:,m]; P=np.hstack([P]+[np.where(ap[:,x],f[:,:,x],0).sum(1)[:,None] for x in sc if ap[:,x].any()]) if len(sc) else P; tot=P.sum(1); P=P/np.where(tot>0,tot,np.nan)[:,None]; keep=np.nanmedian(P,0)>.004; P=P[:,keep]; ok=o.ok&np.isfinite(P).all(1); return o.cad,ok,P,o
def build(c,stars,tcad,n1=10,n2=4):
    """regressors on the cadences of the target; cadences bad in any star are returned as False"""
    ok_=np.ones(len(tcad),bool); L=[]; Q2=[]
    for k in stars:
        cad,ok,P,o=shares(k,c); ix=np.searchsorted(cad,tcad); ix=np.clip(ix,0,len(cad)-1); hit=cad[ix]==tcad; okk=hit&ok[ix]; ok_&=okk; P=P[ix]; med=np.nanmedian(P[okk],0); P=np.where(okk[:,None],P,med)-med; s=1.4826*np.median(np.abs(P[okk]),0)+1e-9; w=np.abs(P/s).max(1); bad=okk&(w>60); ok_&=~bad
        u,sv,v=np.linalg.svd((P*np.where(ok_,1,0)[:,None]),full_matrices=False); T_=P@v.T[:,:n1]; T_=T_/(np.std(T_[ok_],0)+1e-12); L.append(T_); Q2.append(T_[:,:n2])
    Z=np.hstack(L); W=np.hstack(Q2); i,j=np.triu_indices(W.shape[1]); q2=W[:,i]*W[:,j]; q2=q2-q2[ok_].mean(0); u,sv,v=np.linalg.svd(np.where(ok_[:,None],q2,0),full_matrices=False); q2=q2@v.T[:,:min(40,v.shape[0])]; q2=q2/(np.std(q2[ok_],0)+1e-12); return Z,q2,ok_
def solve(t,y,S,Z,q2,l1,l2,g):
    A=np.hstack([S,Z,q2]); pen=np.r_[np.zeros(S.shape[1]),np.full(Z.shape[1],l1),np.full(q2.shape[1],l2)]; return A,pen
def boxr(t,y,A,pen,g,H,step=.005):
    l=pld.mkb(t,y,A,pen,g,H/24,'x',step); ok=l.D>.4*l.full; v=np.where(ok,l.N/np.maximum(l.D,1e-9),np.nan); return l,v
if __name__=='__main__':
    H=4.2
    for c in (111,112):
        o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); X,F=cen(o,G); j,C_=cols(o,G); g=o.g0; cad=o.cad[g]; t=o.t[g]; tc=TD[c]
        st=[k for k,q in pool(c) if k!=e and k not in (234541521,) and q.scat<1.2e-3 and (str(k).startswith('236') or str(k).startswith('234'))]; print(f'C{c} comparison stars',st,flush=True)
        for sel in (st,[k for k in st if str(k).startswith('236')]):
            Z,q2,ok_=build(c,sel,cad)
            for dt in (1.0,):
                S=spline_basis(t,dt)
                for l1,l2 in ((1e-2,1e-1),(1e-1,1.),(1.,10.),(10.,100.)):
                    y=X[g]-np.median(X[g]); A,pen=solve(t,y,S,Z,q2,l1,l2,None); gd,sg,_=pld.clip(np.where(ok_,y,0),A,pen,6.0); gd|=np.abs(t-tc)<.2; gd&=ok_; l,v=boxr(t,y,A,pen,gd,H); m=np.isfinite(v)&(np.abs(l.tc-tc)>H/24+.05); w=v[m]; s1=1.4826*np.median(np.abs(w-np.median(w))); i=int(round((tc-l.tc[0])/l.step)); print(f"  {len(sel)} stars, {Z.shape[1]}+{q2.shape[1]} terms, penalty {l1}: point scatter {sg*1e6:.0f}e-6, X in the dip {v[i]*1e6:+.0f}+-{s1*1e6:.0f} (sd {np.std(w)*1e6:.0f}) e-6 px, points {gd.sum()}",flush=True)
