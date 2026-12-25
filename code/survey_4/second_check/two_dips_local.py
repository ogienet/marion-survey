"""bright stars: loss image from a short window round the dip (cubic in time + pointing + box), regions and wings; errors from the same fit at other times of the campaign"""
from place import *
def fitwin(o,idx,t,x,dur,W,F):
    w=np.where(np.abs(t-x)<W)[0]
    if len(w)<0.75*2*W/CAD: return None
    tt=(t[w]-x)/W; s=o.s[idx[w]]; b=o.b[idx[w]]; s=(s-s.mean())/(s.std()+1e-6); b=(b-b.mean())/(b.std()+1e-6); arc=np.cumsum(np.r_[0,(np.diff(s)*np.sign(np.median(np.diff(s)))<-1.0)]); 
    A=np.c_[np.ones(len(w)),tt,tt**2,tt**3,s,s**2,s**3,b,tt*s]; T=tmpl(t[w],x,dur); Q,_=np.linalg.qr(A); Tr=T-Q@(Q.T@T); Fr=F[w]-Q@(Q.T@F[w]); D=Tr@T; return -(Tr@Fr)/D,D
def go(i,W=None):
    l=line(i); D_=dips_of(l.e); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb'))
    from pics import nbrs
    for x in l.tt:
        c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; o=load(l.e,c); roll(o); q=R[c]['PLD']; idx=q.idx[q.good]; t=q.t[q.good]; W_=W or max(1.0,2.2*l.dur); W_=min(W_,x-t[0]+.01,t[-1]-x+.01) if min(x-t[0],t[-1]-x)>0.6 else W_
        ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; im=o.im0; F=np.nan_to_num(o.g[idx]).reshape(len(idx),-1); I,Dn=fitwin(o,idx,t,x,l.dur,W_,F); nul=[]
        for y in np.arange(t[0]+W_,t[-1]-W_,l.dur*0.7):
            if near(np.array([y]),D_,l.dur/2+0.05)[0]: continue
            v=fitwin(o,idx,t,y,l.dur,W_,F)
            if v is not None and v[1]>0.5*Dn: nul.append(v[0]*np.sqrt(v[1]/Dn))
        NU=np.array(nul); val=o.val.ravel(); tot=NU[:,val].sum(1); k=np.abs(tot-np.median(tot))<4*1.4826*np.median(np.abs(tot-np.median(tot))); NU=NU[k]
        mx=np.nanmax(np.where(np.isfinite(o.f[o.ok]),o.f[o.ok],0),0); hot=mx>1.1e5; cols=np.where(hot.any(0))[0]; core=np.isin(xx,cols)&(im>0.002*im.max()); wing=o.val&~core&(im>0.0002*im.max()); cx,cy=R[c]['meta']['cen']
        reg={'all pixels':o.val,'overflow columns':core,'wings':wing,'wing left':wing&(xx<cx),'wing right':wing&(xx>cx),'wing low':wing&(yy<cy),'wing high':wing&(yy>cy)}; px,nb=nbrs(l.e,c,o)
        for n in nb:
            if -0.5<n[1]<nx-.5 and -.5<n[2]<ny-.5 and n[3]<19.6: reg[f'neighbour Kp{n[3]:.1f} ({n[1]-px[0]:+.1f},{n[2]-px[1]:+.1f})']=o.val&(np.abs(xx-n[1])<1.5)&(np.abs(yy-n[2])<1.5)
        T=I[val].sum(); s=f'{i} {l.e} C{c} {x:.2f} window +-{W_:.1f} d, {len(NU)} other times:'
        for nm,m in reg.items(): u=m.ravel(); e=np.std(NU[:,u].sum(1)); s+=f"\n     {nm}: lost {I[u].sum():.0f}+-{e:.0f} e/s ({I[u].sum()/e:.1f}s) of {im[m].sum():.3g} = {I[u].sum()/im[m].sum()*1e6:.0f}+-{e/im[m].sum()*1e6:.0f} ppm"+(f'; needed if this one dims: {0.75*T:.0f}' if 'neigh' in nm else '')
        print(s,flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        try: go(int(a))
        except Exception:
            import traceback; traceback.print_exc()
