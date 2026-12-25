"""Cosmic-ray hits near a dip: a single pixel that is brighter than in the two exposures before and after by more than lim times its usual scatter in that measure, while no other pixel falls by as much."""
import sys,io,gzip,numpy as np,astropy.io.fits as pf; sys.path[:0]=['/home/claude/marion/k2e/code']; import k2lc as KL
def tpf(e,c):
    b=KL.get(KL.u_tp(e,c)); b=gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b; d=pf.open(io.BytesIO(b))[1].data; return d['TIME']+0.,d['FLUX'].astype(float),d['QUALITY'].astype(int),d['POS_CORR1']+0.
def hits(e,c,tc,hw,lim=6.):
    """star, campaign, middle of the dip (BKJD), hours on each side; returns hours from the middle, sigma, electrons per second in that pixel, and what it adds to the light of the star in ppm"""
    t,F,q,p=tpf(e,c); ok=np.isfinite(t)&(np.nansum(F.reshape(len(t),-1),1)>0); ix=np.where(ok)[0]; t,F,q=t[ix],F[ix],q[ix]; n=len(t); R=np.full(F.shape,np.nan)
    for i in range(2,n-2): R[i]=F[i]-np.median(F[[i-2,i-1,i+1,i+2]],0)
    med=np.nanmedian(np.nansum(F.reshape(n,-1),1)); out=[]
    for i in np.where(np.abs(t-tc)*24<hw)[0]:
        a,b=max(0,i-60),min(n,i+61); s=1.4826*np.nanmedian(np.abs(R[a:b]-np.nanmedian(R[a:b],0)),0); z=R[i]/np.where(s>0,s,np.nan); k=np.unravel_index(np.nanargmax(z),z.shape); neg=np.nanmin(R[i])
        if z[k]>lim and R[i][k]>2.5*abs(neg) and not q[i]&(1<<20): box=R[i][max(0,k[0]-1):k[0]+2,max(0,k[1]-1):k[1]+2]; out.append((round((t[i]-tc)*24,2),round(float(z[k]),1),round(float(R[i][k]),1),round(1e6*np.nansum(box)/med)))
    return out
if __name__=='__main__':
    e,c,tc,hw=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); print(hits(e,c,tc,hw))
