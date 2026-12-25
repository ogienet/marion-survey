import run_sig as rs
from run_sig import *
import pickle
def fitpix(r,own,e):
    """centre of the lost light against the star's own position; and which Gaia star explains it best"""
    for q,pp in zip(own,r['pix']):
        G=gaia_px(q.o,e,EPOCH[q.c]); ch=CH[str(e)][str(q.c)]
        if not hasattr(q,'sc'): q.sc=scene(q.o,G,*ch['cen'])
        sc=q.sc; ps=sc['psf']; x0,y0=sc['x0'],sc['y0']; pp['G']=G.to_dict('list'); pp['sh']=list(map(float,sc['shift'])); pp['x0'],pp['y0']=float(x0),float(y0)
        ok=pp['val']; sd=pp['NU'].std(0); sd=np.sqrt(sd**2+(0.25*np.median(sd[ok]))**2)
        yy,xx=np.mgrid[0:ok.shape[0],0:ok.shape[1]]; near=ok&((xx-x0)**2+(yy-y0)**2<4.0**2)
        W=1/sd[near]
        grid=[(dx,dy) for dx in np.arange(-3,3.01,0.25) for dy in np.arange(-3,3.01,0.25)]
        if not hasattr(q,'GM'): q.GM=np.array([ps(x0+dx,y0+dy).ravel() for dx,dy in grid])
        GM=q.GM.reshape(len(grid),*ok.shape)[:,near]*W; nn=(GM*GM).sum(1)
        def fit(I):
            v=I[near]*W; a=(GM@v)/nn; gain=np.where(a>0,a*a*nn,-1); j=int(np.argmax(gain)); dx,dy=grid[j]
            # parabola refinement
            n=25; ix,iy=divmod(j,n); G2=gain.reshape(n,n)
            if 0<ix<n-1: d=G2[ix-1,iy]-2*G2[ix,iy]+G2[ix+1,iy]; dx+=0.25*np.clip(0.5*(G2[ix-1,iy]-G2[ix+1,iy])/d,-.5,.5) if d<0 else 0
            if 0<iy<n-1: d=G2[ix,iy-1]-2*G2[ix,iy]+G2[ix,iy+1]; dy+=0.25*np.clip(0.5*(G2[ix,iy-1]-G2[ix,iy+1])/d,-.5,.5) if d<0 else 0
            return a[j],dx,dy,float((v@v)-gain[j])
        a,dx,dy,chi=fit(pp['I']); pp['fit']=(float(a),float(x0+dx),float(y0+dy),float(chi))
        M=ps(x0,y0)[near]*W; v=pp['I'][near]*W; a0=(M@v)/(M@M); na=np.array([(M@(n[near]*W))/(M@M) for n in pp['NU']]); pp['a0']=float(a0); pp['ea0']=float(np.std(na)); pp['zloss']=float(a0/np.std(na)); pp['chi_t']=float(((v-a0*M)**2).sum()); pp['npix']=int(near.sum())
        pp['dxy']=(float(dx),float(dy)); pp['offas']=float(np.hypot(dx,dy)*3.98)
        base=max(a0,0)*ps(x0,y0); d=np.array([fit(base+n)[1:3] for n in pp['NU']]); pp['nulloff']=d; pp['exy']=(float(np.std(d[:,0])),float(np.std(d[:,1]))); pp['eoff']=float(np.sqrt((d**2).sum(1).mean()/2)*3.98); pp['off_p']=float((np.hypot(d[:,0],d[:,1])>=np.hypot(dx,dy)).mean())
        tot=(ps(x0,y0)*q.ap).sum(); H=[]; F0=sc['co'][0]
        # how much of the light in the aperture is the target's
        pp['tgt_frac']=float(F0*tot/q.med); pp['F0']=float(F0); pp['depth_pix']=float(a0/F0)
        for j in range(len(G)):
            X=G.px[j]+sc['shift'][0]; Y=G.py[j]+sc['shift'][1]
            if np.hypot(X-x0,Y-y0)*3.98>24: continue
            fr=sc['Fg'][j]; 
            if fr<2e-4: continue
            m=ps(X,Y); Mj=m[near]*W
            if (Mj@Mj)<1e-3*(M@M): continue
            aj=(Mj@v)/(Mj@Mj); cj=float(((aj*Mj-v)**2).sum())
            H.append((j,round(float(G.sep[j]),1),round(float(G.phot_g_mean_mag[j]-G.phot_g_mean_mag[0]),2),round(cj,1),float(aj/(F0*fr)),float(fr*(m*q.ap).sum()/tot)))
        pp['hyp']=H
def figure(R,i,fn):
    r=R['res'][i]; own=R['own']; S=R['sff']; P,T0,dur,Tb=r['P'],r['T0'],r['dur'],r['Tb']; fig=plt.figure(figsize=(17,11)); gs=fig.add_gridspec(4,6)
    for col,(qs,nm) in enumerate(((own,'own'),(S,'K2SFF'))):
        ax=fig.add_subplot(gs[0,col*2:col*2+2]); PH=[];YY=[]
        for q in qs:
            g=q.good; m=g&~in_dips(q.t,[(P,Tb,dur)],0.01); Am=q.A[m]; M=Am.T@Am; M[np.diag_indices_from(M)]+=1e-9*np.trace(M)/len(M); k=np.linalg.solve(M,Am.T@q.y[m]); y=q.y-q.A@k; ph=(q.t-Tb+P/2)%P-P/2
            w=g&(np.abs(ph)<4.5*dur); ax.plot(ph[w]*24,y[w]*1e6,'.',ms=3,alpha=.5,label=f'c{q.c}'); PH.append(ph[w]);YY.append(y[w]); q.flat=y
        PH=np.concatenate(PH);YY=np.concatenate(YY); bw=max(dur/3,0.012); bb=np.arange(-4.5*dur,4.5*dur+bw,bw); ix=np.digitize(PH,bb); J=[j for j in range(1,len(bb)) if (ix==j).sum()>2]
        bx=[bb[j]-bw/2 for j in J]; by=[np.mean(YY[ix==j]) for j in J]; be=[np.std(YY[ix==j])/np.sqrt((ix==j).sum()) for j in J]
        ax.errorbar(np.array(bx)*24,np.array(by)*1e6,np.array(be)*1e6,fmt='ro',ms=5); ax.axvspan(-dur*12,dur*12,color='orange',alpha=.15); ax.axhline(0,c='gray',lw=.5)
        lim=np.percentile(np.abs(YY),98)*1e6; dd=r['own']['depth']*1e6; ax.set_ylim(-max(lim*1.3,1.5*dd),lim*1.3); ax.set_title(f'{nm} folded; hours from dip'); ax.legend(fontsize=7)
    ax=fig.add_subplot(gs[0,4:6])
    for ss,cc in ((r['own'],'C0'),(r['sff'],'C1')):
        N=ss['N']; ax.plot(N['ph']/P,N['d0']*1e6,'-',c=cc,lw=.8); ax.plot(0,ss['depth0']*1e6,'v',c=cc,ms=10)
    ax.set_title('depth at shifted clocks (phase): blue own, orange SFF'); ax.axhline(0,c='gray',lw=.5)
    ax=fig.add_subplot(gs[1,0:3]); u={v:n for n,v in enumerate(sorted(set([a[1] for a in r['ev']]+[a[1] for a in r['evf']])))}
    for col,ev,o in (('C0',r['ev'],-.1),('C1',r['evf'],.1)): ax.errorbar([u[a[1]]+o for a in ev],[a[3]*1e6 for a in ev],[a[4]*1e6 for a in ev],fmt='o',c=col)
    ax.axhline(0,c='gray'); ax.axhline(r['own']['depth']*1e6,c='C0',ls=':'); ax.set_title('single dips (ppm) own/SFF')
    ax=fig.add_subplot(gs[1,3:6]); off=0; sgm=np.median([q.sg for q in own])*1e6
    for q in own:
        ax.plot(q.t-q.t[0]+off,q.flat*1e6,'k.',ms=1.5); k,tk=events(P,Tb,q.t[0],q.t[-1]); ax.plot(tk-q.t[0]+off,np.full(len(tk),-6*sgm),'r^',ms=5); off+=q.t[-1]-q.t[0]+3
    ax.set_ylim(-7*sgm,6*sgm); ax.set_title('own, trend+roll removed (dips masked)')
    ax=fig.add_subplot(gs[2:4,0:2]); n=0; step=5*sgm; evs=r['ev'][:14]
    for a,k,t,x,s,f in evs:
        q=[q for q in own if f'c{q.c}'==a][0]; w=(np.abs(q.t-t)<0.3); ax.plot((q.t[w]-t)*24,q.flat[w]*1e6+n*step,'-',c='gray',lw=.6); ax.plot((q.t[w&q.good]-t)*24,q.flat[w&q.good]*1e6+n*step,'k.',ms=4); ax.plot((q.t[w&~q.good]-t)*24,q.flat[w&~q.good]*1e6+n*step,'rx',ms=4)
        tt=q.thr[np.abs(q.thr-t)<0.3]; ax.plot((tt-t)*24,np.full(len(tt),n*step-1.5*sgm),'b|',ms=8); ax.text(7.3,n*step,f'{a} {k} {x*1e6:.0f}',fontsize=7); n+=1
    ax.axvspan(-dur*12,dur*12,color='orange',alpha=.15); ax.set_ylim(-step,n*step); ax.set_title('single dips, own (blue ticks = thrusters)')
    for j,pp in enumerate(r['pix'][:3]):
        ax=fig.add_subplot(gs[2,2+j]); im=np.where(pp['val'],pp['img'],np.nan); ax.imshow(np.log10(np.clip(im,3,None)),origin='lower',cmap='gray'); G=pd.DataFrame(pp['G']); ax.contour(pp['ap'],[0.5],colors='c',linewidths=1)
        gg=G[(G.phot_g_mean_mag<G.phot_g_mean_mag[0]+5)]; ax.scatter(gg.px+pp['sh'][0],gg.py+pp['sh'][1],s=np.clip(60*10**(-0.2*(gg.phot_g_mean_mag-G.phot_g_mean_mag[0])),4,200),facecolors='none',edgecolors='r'); ax.set_xlim(-.5,im.shape[1]-.5); ax.set_ylim(-.5,im.shape[0]-.5); ax.set_title(f"c{pp['c']} star (log), Gaia red",fontsize=8)
        ax=fig.add_subplot(gs[3,2+j]); ax.imshow(np.where(pp['val'],pp['I'],np.nan),origin='lower',cmap='RdBu_r',vmin=-np.nanmax(np.abs(pp['I'])),vmax=np.nanmax(np.abs(pp['I']))); ax.plot(pp['x0'],pp['y0'],'k*',ms=9); ax.plot(pp['fit'][1],pp['fit'][2],'gx',ms=9,mew=2); ax.set_title(f"light lost e/s; off {pp['offas']:.1f}+-{pp['eoff']:.1f}\" z{pp['zloss']:.1f}",fontsize=8)
    ax=fig.add_subplot(gs[2:4,5]); ax.axis('off'); so,sf,g=r['own'],r['sff'],r['g']
    ax.text(0,1,f"#{r['no']} EPIC {r['epic']} C{r['camps']}\nP={P} T0={T0} dur={dur*24:.2f}h\nown {so['depth']*1e6:.0f}+-{so['err']*1e6:.0f} ({so['sig']:.1f}s)\n deepest other {so['deepest_other']*1e6:.0f} of {so['n_other']}\nSFF {sf['depth']*1e6:.0f}+-{sf['err']*1e6:.0f} ({sf['sig']:.1f}s)\n deepest other {sf['deepest_other']*1e6:.0f}\nodd/even {g['oe']:.1f}s\nchi2 {g['chi2']:.1f}/{g['n']-1}\nhalf-P {r['half'][0]*1e6:.0f}",va='top',fontsize=10)
    plt.tight_layout(); plt.savefig(fn,dpi=58); plt.close(fig)
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
    import io, contextlib
    for e in want:
        T=time.time()
        try:
            with contextlib.redirect_stdout(io.StringIO()): R=analyse_star(e,rand=400)
            for i,r in enumerate(R['res']):
                fitpix(r,R['own'],e)
                # combined offset over campaigns in sky frame is not needed: offsets are reported per campaign
                for q,pp in zip(R['own'],r['pix']):
                    H=sorted(pp['hyp'],key=lambda h:h[3]); 
                    print(f"#{r['no']} {e} c{pp['c']}: loss at star {pp['a0']:.1f}+-{pp['ea0']:.1f} e/s z={pp['zloss']:.1f} -> {pp['depth_pix']*1e6:.0f} ppm of the star; free centre dx {pp['dxy'][0]:+.2f}+-{pp['exy'][0]:.2f} dy {pp['dxy'][1]:+.2f}+-{pp['exy'][1]:.2f} px = {pp['offas']:.1f}+-{pp['eoff']:.1f}\" p={pp['off_p']:.2f}; target share {pp['tgt_frac']:.2f}; chi_target {pp['chi_t']:.0f}/{pp['npix']} | "+' '.join(f"[sep{h[1]} dG{h[2]:+.1f} chi{h[3]:.0f} needs{h[4]*100:.1f}% apfrac{h[5]:.3f}]" for h in H[:4]))
                try: figure(R,i,f"{B}plots/sig{r['no']:02d}_{e}.png")
                except Exception as ex: print('fig',ex)
                pickle.dump(r,open(f"{B}out/pix{r['no']:02d}.pkl",'wb'))
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
