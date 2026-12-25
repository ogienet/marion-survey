"""pictures: every dip in four curves; correction trained with the dips masked"""
from curves import *
sys.modules['__main__'].Cv=Cv
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def flat(q):
    k=q.good&~q.mask; A=q.A[k]; M=A.T@A; M[np.diag_indices_from(M)]+=q.pen+1e-9*np.trace(M)/len(M); return q.y-q.A@np.linalg.solve(M,A.T@q.y[k])
def panel(ax,R,l,x,c,ylab=True):
    W=max(0.9,2.2*l.dur); off=0; sg=None; al=[]
    for k,col in (('PLD','k'),('ROLL','tab:green'),('EVE','tab:blue'),('SFF','tab:red')):
        if k not in R[c]: continue
        q=R[c][k]; f=flat(q); w=np.abs(q.t-x)<W; 
        if w.sum()<5: continue
        if sg is None: sg=q.sg*1e6; st=max(6*sg,3.2*abs(np.median(f[np.abs(q.t-x)<l.dur/2]))*1e6 if (np.abs(q.t-x)<l.dur/2).any() else 0)
        g=q.good&w; b=w&~q.good; ax.plot((q.t[g]-x)*24,f[g]*1e6-off,'.',c=col,ms=5); ax.plot((q.t[b]-x)*24,np.clip(f[b]*1e6,-st,st)-off,'x',c=col,ms=4,alpha=.5); ax.axhline(-off,c=col,lw=.4)
        # running mean over a third of the dip
        n=max(3,int(round(l.dur/CAD/4))); s=np.convolve(np.where(g,f,0)[w],np.ones(n),'same')/np.maximum(np.convolve(g[w].astype(float),np.ones(n),'same'),1); ax.plot((q.t[w]-x)*24,s*1e6-off,'-',c=col,lw=1); ax.text(-W*24,-off+0.25*st,k,color=col,fontsize=8); off+=st
    ax.axvspan(-l.dur*12,l.dur*12,color='orange',alpha=.2); th=R[c]['PLD'].thr; th=th[np.abs(th-x)<W]
    for a in th: ax.axvline((a-x)*24,c='gray',lw=.6,ls=':')
    ax.set_xlim(-W*24,W*24); ax.set_ylim(-off+0.2*st,1.0*st); ax.set_title(f'{l.id} {l.e} C{c} {x:.2f}',fontsize=9); ax.tick_params(labelsize=7)
def sheet(ids,fn):
    n=len(ids); m=max(len(line(i).tt) for i in ids); fig,ax=plt.subplots(n,m,figsize=(7*m,4.0*n),squeeze=False)
    for i,row in zip(ids,ax):
        l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb'))
        for a in row[len(l.tt):]: a.axis('off')
        for a,x in zip(row,l.tt): c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; panel(a,R,l,x,c)
    plt.tight_layout(); plt.savefig(fn,dpi=55); plt.close(fig)
if __name__=='__main__':
    ids=[int(a) for a in sys.argv[2:]]; sheet(ids,f'{B}plots/{sys.argv[1]}.png')
