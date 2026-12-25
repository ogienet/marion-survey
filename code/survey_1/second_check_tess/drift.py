# time of the dip in each sector (is the clock right all along?)
import sys; from run import *
def drift(no,span=0.12,secs=None,knots=0.7,grp=None):
    r=LIST[LIST.no==no].iloc[0]; tic=int(r.tic); P,tz,dur=float(r.period_d),float(r.t0_btjd),float(r.dur_h); g=gaia_of(tic,r.ra_2016,r.dec_2016,r.Tmag); PK=json.load(open(B+'picks.json'))
    oth=[(q.period_d,q.t0_btjd,q.dur_h) for q in LIST[(LIST.tic==tic)&(LIST.no!=no)].itertuples()]; out=[]
    for s in secs or PK[str(tic)]:
        f=B+'cut/%d_s%04d.npz'%(tic,s)
        if not os.path.exists(f): continue
        S=load(tic,s,g,r)
        if not 0.6<S.scale<1.6: continue
        S=clean(S,[(P,tz,dur)]+oth); S=design(S,knots,[(P,tz,dur+2*24*span*0.5)]+oth,5); ex=np.zeros(len(S.t),bool)
        for (p2,t2,d2) in oth: ex|=in_clock(S.t,p2,t2,d2,0.012+S.exp/2)
        sg={}
        for w in ('f1','f3'): prep(S,w); sg[w]=S.sig
        prep(S,min(sg,key=sg.get),ex); d=np.arange(-span,span+1e-9,0.01 if dur>1 else 0.005); z=[]
        for x in d:
            c=clock([S],P,tz+x,dur); z.append((np.nan,np.nan) if c is None else (c[0]*1e6,c[0]/c[1]))
        z=np.array(z); 
        if not np.isfinite(z).any(): continue
        k=int(np.nanargmax(z[:,1])); i0=int(np.argmin(np.abs(d))); out.append((s,float(np.median(S.t)),d[k],z[k,0],z[k,1],z[i0,0],z[i0,1]))
        print('L%d S%d t~%.0f cycles %.0f best dt %+.3f d depth %.0f (%.1f white sigma) | at claimed clock %.0f (%.1f)'%(no,s,np.median(S.t),(np.median(S.t)-tz)/P,d[k],z[k,0],z[k,1],z[i0,0],z[i0,1]),flush=True)
    return out
if __name__=='__main__':
    for a in sys.argv[1].split(','): drift(int(a))
