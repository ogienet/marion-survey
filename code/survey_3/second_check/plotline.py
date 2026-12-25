"""picture of one or more lines: folded light (PLD and roll curve), single dips, difference image.  usage: plotline.py no ..."""
import run_sig as rs
from run_sig import *
import pld, pickle
def resid(q,sigs,ridge):
    m=q.good&~in_dips(q.t,sigs,0.01); A=q.A[m]; M=A.T@A; M[np.diag_indices_from(M)]+=(q.pen if ridge else 0)+1e-9*np.trace(M)/len(M); return q.y-q.A@np.linalg.solve(M,A.T@q.y[m])
def main(nos,fn=None):
    n=len(nos); fig,ax=plt.subplots(n,4,figsize=(20,3.6*n),squeeze=False)
    for i,no in enumerate(nos):
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; med=float(np.median([s[2] for s in sigs]))
        Q=[pld.campaign(e,c,sigs,med,ch[str(c)]) for c in cs]; own=[own_campaign(e,c,ch[str(c)]) for c in cs]
        for k,(qs,rd,nm) in enumerate(((Q,True,'PLD'),(own,False,'roll'))):
            PH=[];Y=[]
            for q in qs: y=resid(q,sigs,rd); q.flat=y; ph=(q.t-T0+P/2)%P-P/2; oth=[s for s,x in zip(sigs,rows) if x.no!=no]; w=q.good&(np.abs(ph)<5*dur); w&=~in_dips(q.t,oth,0.01) if oth else True; PH.append(ph[w]); Y.append(y[w])
            PH=np.concatenate(PH); Y=np.concatenate(Y); a=ax[i,k]; a.plot(PH*24,Y*1e6,'.',ms=2,c='0.7'); bw=max(dur/5,0.007); bb=np.arange(-5*dur,5*dur+bw,bw); ix=np.digitize(PH,bb); J=[j for j in range(1,len(bb)) if (ix==j).sum()>1]; x=[(bb[j]-bw/2)*24 for j in J]; m=[Y[ix==j].mean()*1e6 for j in J]; er=[Y[ix==j].std()/np.sqrt((ix==j).sum())*1e6 for j in J]; a.errorbar(x,m,er,fmt='o',c='C3',ms=4); a.axvspan(-dur*12,dur*12,color='gold',alpha=.2); a.axhline(0,c='k',lw=.4); lo,hi=min(m),max(m); a.set_ylim(lo-0.7*(hi-lo),hi+0.7*(hi-lo)); a.set_title(f'#{no} {e} P={P} {nm}',fontsize=9)
        a=ax[i,2]; s=0; st=None
        for q in Q:
            k,tk=events(P,T0,q.t[0],q.t[-1]); st=st or 5*q.sg*1e6
            for kk,t in list(zip(k,tk))[:9]:
                w=(np.abs(q.t-t)<max(4*dur,0.25))&q.good; a.plot((q.t[w]-t)*24,q.flat[w]*1e6+s*st,'.-',ms=3,lw=.4); b=(np.abs(q.t-t)<max(4*dur,0.25))&~q.good; a.plot((q.t[b]-t)*24,np.clip(q.flat[b]*1e6,-2*st,2*st)+s*st,'x',c='0.5',ms=3); th=q.thr[np.abs(q.thr-t)<max(4*dur,0.25)]; a.plot((th-t)*24,np.full(len(th),s*st-0.4*st),'k|',ms=6); a.text(max(4*dur,.25)*24,s*st,f'{t:.1f}',fontsize=6); s+=1
        a.axvspan(-dur*12,dur*12,color='gold',alpha=.2); a.set_title('single dips (PLD), ticks thrusters',fontsize=8)
        a=ax[i,3]; L=pld.pset(Q,dur); N=nullscan(L,P,T0,dur); a.plot(N['ph']/P,N['d0']*1e6,lw=.7); a.plot(0,N['claim'][0]*1e6,'rv'); a.axhline(0,c='k',lw=.4); a.set_title('depth at shifted clocks (phase)',fontsize=8)
    plt.tight_layout(); fn=fn or f'{B}plots/l{nos[0]}_{nos[-1]}.png'; plt.savefig(fn,dpi=60); print(fn)
if __name__=='__main__': main([int(x) for x in sys.argv[1:]])
