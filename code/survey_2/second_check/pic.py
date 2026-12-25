"""one row of pictures per line: folded PLD / roll / K2SFF curve, whole orbit (binned), single dips, star image and light lost.  usage: pic.py outname no ..."""
import run_sig as rs
from run_sig import *
import pld, pickle
from place2 import evfun,mean_loss,EX
def flat(q,sigs):
    m=q.good&~in_dips(q.t,sigs,0.012); A=q.A[m]; M=A.T@A; M[np.diag_indices_from(M)]+=getattr(q,'pen',0)+1e-9*np.trace(M)/len(M); return q.y-q.A@np.linalg.solve(M,A.T@q.y[m])
def main(name,nos,ncol=7):
    fig,ax=plt.subplots(len(nos),ncol,figsize=(26,3.5*len(nos)),squeeze=False)
    for i,no in enumerate(nos):
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; j=[x.no for x in rows].index(no); P,T0,dur=sigs[j]; oth=others(sigs,j,EX.get(e,[])); al=sigs+EX.get(e,[])
        Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
        for k,(qs,nm) in enumerate(((Q,'PLD'),(own,'roll'),(S,'K2SFF'))):
            PH=[];Y=[]
            for q in qs:
                y=flat(q,al); q.flat=y; ph=(q.t-T0+P/2)%P-P/2; w=q.good&(~in_dips(q.t,oth,0.01) if oth else np.ones(len(q.t),bool)); PH.append(ph[w]); Y.append(y[w])
            PH=np.concatenate(PH); Y=np.concatenate(Y); a=ax[i,k]; z=np.abs(PH)<5*dur; bw=max(dur/5,0.007); bb=np.arange(-5*dur,5*dur+bw,bw); ix=np.digitize(PH,bb); J=[u for u in range(1,len(bb)) if (ix==u).sum()>1]; x=np.array([(bb[u]-bw/2)*24 for u in J]); m=np.array([Y[ix==u].mean()*1e6 for u in J]); er=np.array([Y[ix==u].std()/np.sqrt((ix==u).sum())*1e6 for u in J])
            if len(Y[z])<900: a.plot(PH[z]*24,Y[z]*1e6,'.',ms=3,c='0.75')
            a.errorbar(x,m,er,fmt='o',c='C3',ms=4); a.axvspan(-dur*12,dur*12,color='gold',alpha=.2); a.axhline(0,c='k',lw=.4); lo,hi=min(m),max(m); a.set_ylim(lo-0.6*(hi-lo),hi+0.6*(hi-lo)); a.set_title(f'#{no} {e} C{r.campaigns} P={P} {nm} (h, ppm)',fontsize=9)
            if k==0:
                b=ax[i,3]; nb=max(24,min(90,int(P/ (dur/2)))); bb=np.linspace(-.5,.5,nb+1)*P; ix=np.digitize(PH,bb); J=[u for u in range(1,nb+1) if (ix==u).sum()>2]; b.errorbar([(bb[u-1]+bb[u])/2/P for u in J],[Y[ix==u].mean()*1e6 for u in J],[Y[ix==u].std()/np.sqrt((ix==u).sum())*1e6 for u in J],fmt='.-',lw=.6,ms=4); b.axhline(0,c='k',lw=.4); b.set_title('whole orbit, PLD, binned (phase)',fontsize=8)
        a=ax[i,4]; s=0; st=None; W=max(3.5*dur,0.22)
        for q in Q:
            k,tk=events(P,T0,q.t[0]-.1,q.t[-1]+.1); st=st or 5*q.sg*1e6
            for t in tk[:8]:
                w=(np.abs(q.t-t)<W)&q.good; a.plot((q.t[w]-t)*24,q.flat[w]*1e6+s*st,'.-',ms=4,lw=.4); th=q.thr2[np.abs(q.thr2-t)<W]; a.plot((th-t)*24,np.full(len(th),s*st-0.35*st),'k|',ms=6); a.text(W*24,s*st,f'{t:.1f}',fontsize=6); s+=1
        a.axvspan(-dur*12,dur*12,color='gold',alpha=.2); a.set_title('single dips (PLD); ticks: thrusters',fontsize=8)
        q=own[0]; o=q.o; l=mk(q.t,q.y,q.A,q.good&(~in_dips(q.t,oth,.03) if oth else True),dur,'x'); ev=evfun(q,l,dur); k,tk=events(P,T0,l.tc[0],l.tc[-1]); I,n,D=mean_loss(ev,tk,l.full); G=gaia_px(o,e,EPOCH[q.c]); im=np.where(o.val,o.img,np.nan); a=ax[i,5]; a.imshow(np.log10(np.clip(im,3,None)),origin='lower',cmap='gray_r'); g=G[G.sep<30]; a.scatter(g.px,g.py,s=np.clip(90*10**(-0.15*(g.phot_g_mean_mag-G.phot_g_mean_mag[0])),6,260),facecolors='none',edgecolors='r'); a.plot(G.px[0],G.py[0],'c+',ms=10); a.set_xlim(-.5,im.shape[1]-.5); a.set_ylim(-.5,im.shape[0]-.5); a.set_title(f'star image (log), Gaia, c{q.c}',fontsize=8)
        a=ax[i,6]; I=np.where(o.val,I.reshape(o.img.shape),np.nan); v=np.nanmax(np.abs(I)); a.imshow(I,origin='lower',cmap='RdBu_r',vmin=-v,vmax=v); a.plot(G.px[0],G.py[0],'k+',ms=12); a.contour(np.nan_to_num(im),levels=[np.nanmax(im)*x for x in (.1,.5)],colors='k',linewidths=.5); a.set_title(f'light lost in dips (red), max {v:.1f} e/s',fontsize=8)
    plt.tight_layout(); fn=f'{B}plots/{name}.png'; plt.savefig(fn,dpi=52); print(fn)
if __name__=='__main__': main(sys.argv[1],[int(x) for x in sys.argv[2:]])
