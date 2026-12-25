# would a planet of 1 Earth radius at such a clock have been seen? dips are put into the raw pixels' star light before cleaning and detrending
import sys; from run import *
def go(no,n=12,rp=1.0,secs=None):
    r=LIST[LIST.no==no].iloc[0]; tic=int(r.tic); P,tz,dur=float(r.period_d),float(r.t0_btjd),float(r.dur_h); g=gaia_of(tic,r.ra_2016,r.dec_2016,r.Tmag); PK=json.load(open(B+'picks.json'))
    oth=[(q.period_d,q.t0_btjd,q.dur_h) for q in LIST[(LIST.tic==tic)&(LIST.no!=no)].itertuples()]; d=(rp*0.00917/r.R_star)**2; raw=[]
    for s in secs or PK[str(tic)]:
        if not os.path.exists(B+'cut/%d_s%04d.npz'%(tic,s)): continue
        S=load(tic,s,g,r)
        if 0.6<S.scale<1.6: raw.append(S)
    import copy; rng=np.random.default_rng(3); out=[]
    base=[copy.copy(S) for S in raw]
    for t in range(n):
        tj=tz+rng.uniform(0.1,P-0.1) if t else tz; Ss=[]
        for S0 in base:
            S=copy.copy(S0); ph=(S.t-tj+P/2)%P-P/2; D=dur/24; h=np.clip((np.minimum(ph+S.exp/2,D/2)-np.maximum(ph-S.exp/2,-D/2))/S.exp,0,1)
            for a in ('f1','f2','f3'): setattr(S,a,getattr(S,a)-d*h)
            cl=[(P,tj,dur)]+oth; S=clean(S,cl); S=design(S,0.7,cl); S.oth=np.zeros(len(S.t),bool)
            for (p2,t2,d2) in oth: S.oth|=in_clock(S.t,p2,t2,d2,0.012+S.exp/2)
            sg={}
            for w in ('f1','f3'): prep(S,w); sg[w]=S.sig
            prep(S,min(sg,key=sg.get),S.oth); Ss.append(S)
        c=clock(Ss,P,tj,dur); out.append((c[0]*1e6,c[1]*1e6))
    out=np.array(out); o=json.load(open([x for x in (B+'logs/L%02d_deep.json'%no,B+'logs/L%02d.json'%no) if os.path.exists(x)][0])); e=o['err']
    print('L%02d inject %.0f ppm (%.1f Earth radii) at %d other clock times: recovered mean %.0f, scatter %.0f, err %.0f; seen at >=3 sigma %d, >=4 sigma %d; at the claimed clock itself: %.0f (without: %.0f)'%(no,d*1e6,rp,n-1,out[1:,0].mean(),out[1:,0].std(),e,(out[1:,0]/e>=3).sum(),(out[1:,0]/e>=4).sum(),out[0,0],o['depth']),flush=True)
if __name__=='__main__':
    for a in sys.argv[1].split(','): 
        for rp in ([float(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else [1.0]): go(int(a),rp=rp)
