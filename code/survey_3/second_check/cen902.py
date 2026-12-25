"""line 902: which of the two bright stars (1.9 arcsec apart) dips?  Overflowing charge stays in its column, so the light centre along the columns' direction (x) is still good.
If the listed star A dips, the centre of the lost light lies at A, 0.12 px to the right of the mean light; if the companion B dips, 0.17 px to the left.
X(t) = sum(j S_j)/sum(S_j) over the columns 2-7; the change of X during the dips is measured like a depth, with the error from the same at other times."""
from twod import *
e=236344753; TD={111:2835.844,112:2869.684}; DEP=463e-6
def cols(o,G):
    x0=int(round(G.px[0])); j=np.arange(max(0,x0-2),min(o.img.shape[1],x0+4)); C_=np.nansum(np.where(o.val,o.g,0),1)[:,j]; return j,C_
def cen(o,G): j,C_=cols(o,G); return (C_*j).sum(1)/C_.sum(1),C_.sum(1)
def box(t,y,A,g,tc,H,cut):
    q=orth(A[g]); r=y[g]-q@(q.T@y[g]); T_,N,D,full=ses(t[g],r,q,H/24,.005); ok=D>.5*full; v=np.where(ok,N/np.maximum(D,1e-9),np.nan); m=np.isfinite(v)
    for x in cut: m&=np.abs(T_-x)>H/24+.05
    w=v[m]; s=1.4826*np.median(np.abs(w-np.median(w))); s2=np.std(w[np.abs(w-np.median(w))<5*s]); i=int(round((tc-T_[0])/.005)); return v[i],s,s2,np.sqrt(np.mean(r**2))
if __name__=='__main__':
    for c in (111,112):
        o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); X,F=cen(o,G); fB=1/(1+10**(.4*(G.phot_g_mean_mag[1]-G.phot_g_mean_mag[0]))); dx=G.px[1]-G.px[0]; dy=G.py[1]-G.py[0]; mA=-DEP*(-fB*dx); mB=-DEP*((1-fB)*dx)
        print(f"C{c}: B has {fB:.3f} of the light, lies {dx:+.3f}/{dy:+.3f} px from A; expected change of X in the dip: {mA*1e6:+.0f}e-6 px if A dips, {mB*1e6:+.0f}e-6 if B dips; X median {np.nanmedian(X[o.g0]):.3f}, rms {np.nanstd(X[o.g0]):.3f} px")
        g=o.g0; t=o.t[g]; y=X[g]-np.median(X[g])
        for dt,win,deg in ((1.,3.,5),(1.,5.,4),(1.,2.,4),(.75,3.,6)):
            A=design(t,dt,o.s[g],o.b[g],win,deg); gd,sg,r=robust_fit(y,A,dn=6.,up=6.); gd|=np.abs(t-TD[c])<.2
            s=f"   dt {dt} win {win} deg {deg}: point scatter {sg*1e6:.0f}e-6; "
            for H in (3.,4.2,5.): v,s1,s2,rm=box(t,y,A,gd,TD[c],H,[TD[c]]); s+=f" {H} h: {v*1e6:+.0f}+-{s1*1e6:.0f} (sd {s2*1e6:.0f})e-6 |"
            print(s,flush=True)
