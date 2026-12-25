"""line 904: a better own curve: aperture sum explained by the star's own pixel shares AND the pixel shares of other stars (motion, focus), settings chosen by the scatter of boxes away from the listed times only"""
import cen3
from cen3 import *
e4,c4=212087708,16; ts=TIMES[904]
def ownshares(o,cen,r,n1,nq,nseg):
    sc=satcols(o); ap=aperture(o,*cen,r)>0; m=ap.copy(); m[:,sc]=False; f=np.where(np.isfinite(o.g),o.g,0)[o.g0]; P=np.hstack([f[:,m]]+[np.where(ap[:,x],f[:,:,x],0).sum(1)[:,None] for x in sc if ap[:,x].any()]); y=P.sum(1); P=P/y[:,None]; P=P[:,np.median(P,0)>.002]; P=P-P.mean(0); u,s,v=np.linalg.svd(P,full_matrices=False); T_=u[:,s>1e-9*s[0]][:,:n1]; T_=T_/T_.std(0); i,j=np.triu_indices(min(12,T_.shape[1])); q=T_[:,i]*T_[:,j]; q-=q.mean(0); u,s,v=np.linalg.svd(q,full_matrices=False); q=u[:,:nq]; q=q/q.std(0); H=hats(o.t[o.g0],(o.t[o.g0][-1]-o.t[o.g0][0])/nseg); return y/np.median(y)-1,np.hstack([H*T_[:,k:k+1] for k in range(T_.shape[1])]),q
o=load_tpf(e4,c4); roll_pos(o); g=o.g0; t=o.t[g]; cad=o.cad[g]; cen_=CH[str(e4)][str(c4)]['cen']; st=[212091090,212084055,212086639,212089069,212091132,251282639,211611158,211435959,211730024]
ok1=[]
for k in st:
    try: Z,q2,ok_=buildq(c4,[k],cad,5,2,3); ok1.append((k,ok_.mean(),ok_[np.min(np.abs(t[:,None]-np.array(ts)[None]),1)<.25].mean()))
    except Exception as ex: print(k,type(ex).__name__,str(ex)[:80])
print('stars',[(a,round(float(b),3),round(float(d),2)) for a,b,d in ok1]); use=[a for a,b,d in ok1 if b>.97 and d>.9]
best=[]
for r in (102.1,103.2,105.0):
    for n1,nq,ns in ((15,20,3),(20,40,5),(25,60,8)):
        y,A1,A2=ownshares(o,cen_,r,n1,nq,ns)
        for nm,sel in (('own pixels only',[]),('with other stars',use)):
            if sel: Z,q2,ok_=buildq(c4,sel,cad,8,3,60); B1=np.hstack([A1,Z]); B2=np.hstack([A2,q2])
            else: B1,B2,ok_=A1,A2,np.ones(len(t),bool)
            for dt in (.75,1.,1.5):
                S_=spline_basis(t,dt)
                for l1,l2 in ((1e-2,1e-1),(1e-1,1.),(1.,10.)):
                    A,pen=solve(t,y,S_,B1,B2,l1,l2,None); gd,sg,_=pld.clip(np.where(ok_,y,0),A,pen,6.); q=Camp(); q.t=t; q.y=y; q.A=A; q.pen=pen; q.good=gd&ok_; q.c=c4; regood(q,ts); q.good&=ok_; sc=[]
                    for H in (3.0,4.9): l=pld.mkb(t,y,A,pen,q.good,H/24,'x'); z,s,ok=strength(l,ts); d=(-l.N/np.maximum(l.D,1e-9))[ok&np.all([np.abs(l.tc-x)>.3 for x in ts],0)]; sc.append(float(np.std(d[np.abs(d)<5*np.std(d)])))
                    best.append((sc[0]+sc[1],sc,r,n1,nq,ns,nm,dt,l1,q))
best.sort(key=lambda a:a[0]); print('quietest settings:')
for b in best[:5]+[x for x in best if x[6]=='own pixels only'][:3]:
    s=f"r{b[2]} {b[3]}/{b[4]}/{b[5]} {b[6]} dt{b[7]} l{b[8]:g}: scatter 3 h {b[1][0]*1e6:.0f}, 4.9 h {b[1][1]*1e6:.0f} ppm;"
    for H in (3.0,4.9):
        l=pld.mkb(t,b[9].y,b[9].A,b[9].pen,b[9].good,H/24,'x'); z,sg,ok=strength(l,ts); pk=peaks(z,l.tc,1,2.,.35); up=peaks(z,l.tc,-1,2.,.35); v=[]
        for x in ts: m=np.abs(l.tc-x)<=.0801; i=int(np.argmax(np.where(m&np.isfinite(z),z,-9))); v.append((l.tc[i],-l.N[i]/l.D[i],z[i]))
        lo=min(a[2] for a in v); s+=f" {H} h: "+' | '.join(f'{a:.3f} {d*1e6:.0f} ({zz:.1f}s)' for a,d,zz in v)+f", others as strong as the weaker: {sum(1 for a in pk if a[1]>=lo and min(abs(a[0]-x) for x in ts)>.1)} dips, {sum(1 for a in up if a[1]>=lo)} up;"
    print(s,flush=True)
pickle.dump(best[0],open(B+'out/d904best.pkl','wb'))
