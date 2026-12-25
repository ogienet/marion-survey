"""list D (overflowing stars): light lost in parts of the image during the dips, each dip by itself: overflowing columns, left, right, and a small circle on every neighbour that could make the dip; error = the same at random good times.
usage: satd.py no[:t1,t2,...] ... (other times instead of the listed ones)"""
from twod import *
from place2 import evfun,EX
for a in sys.argv[1:]:
    no=int(a.split(':')[0]); e,cl=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; T_=[b[2] for b in R['dips']]
    if ':' in a: T_=[float(x) for x in a.split(':')[1].split(',')]; cl=[cl[0]]*len(T_)
    for c in sorted(set(cl)):
        tk=[t for t,x in zip(T_,cl) if x==c]; ch=CH[str(e)][str(c)]; q=regood(own_campaign(e,c,ch,r=103.2),tk); o=q.o; l=mk(q.t,q.y,q.A,q.good,H/24,'x'); idx=np.where(q.g)[0][q.good]; Y=o.g[idx].reshape(len(idx),-1); Y=np.where(np.isfinite(Y),Y,0); RY=Y-l.Q@(l.Q.T@Y)
        def loss(t):
            S=tmpl(l.t,t,H/24); qS=l.Q.T@S; D=S@S-qS@qS; return -(S@RY)/D if D>0.35*l.full else None
        rng=np.random.default_rng(4); NU=[]
        while len(NU)<400:
            t=rng.uniform(l.t[0],l.t[-1])
            if min(abs(t-x) for x in T_)<H/24+.1: continue
            v=loss(t)
            if v is not None: NU.append(v)
        NU=np.array(NU).reshape(-1,*o.img.shape); G=gaia_px(o,e,EPOCH[c]); yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; val=o.val; S=np.where(val,o.img,0); sc=satcols(o); core=np.isin(xx,sc)&val; sd=lambda m:1.4826*np.median(np.abs(NU[:,m].sum(1)-np.median(NU[:,m].sum(1))))
        W=[]
        for t in tk:
            I=loss(t).reshape(o.img.shape); near=val&(np.abs(xx-G.px[0])<4.6)&(np.abs(yy-G.py[0])<6.6); near|=core; tot=I[near].sum(); s=f"#{no} C{c} dip at {t:.3f}, {H} h: lost near the star {tot:.0f}+-{sd(near):.0f} e/s of {S[near].sum():.0f} = {tot/S[near].sum()*1e6:.0f} ppm; "
            for nm,m in (('overflowing columns '+'-'.join(str(int(x)) for x in (sc.min(),sc.max())),core),('left',near&(xx<sc.min())),('right',near&(xx>sc.max()))): s+=f"{nm} {I[m].sum():.0f}+-{sd(m):.0f} (star: {tot*S[m].sum()/S[near].sum():.0f}); "
            print(s)
            dep=tot/S[near].sum(); W.append((t,tot,sd(near)))
            for i in range(1,len(G)):
                x,y=G.px[i],G.py[i]; dm=G.phot_g_mean_mag[i]-G.phot_g_mean_mag[0]
                if not(-1<x<o.img.shape[1] and -1<y<o.img.shape[0]) or not np.isfinite(dm) or dep/10**(-.4*dm)>1.3 or np.isin(int(round(x)),sc): continue
                m=val&(np.hypot(xx-x,yy-y)<1.5); own_=tot*S[m].sum()/S[near].sum() if m.any() else np.nan; print(f"      neighbour {G.sep[i]:.1f}\" {dm:+.1f} mag at px {x:.1f}/{y:.1f}: lost there {I[m].sum():.0f}+-{sd(m):.0f}; the star's own share {own_:.0f}; if it made the dip about {0.6*tot:.0f} -> {(I[m].sum()-own_)/sd(m):+.1f} sigma from the star, {(I[m].sum()-0.6*tot)/sd(m):+.1f} from the neighbour")
