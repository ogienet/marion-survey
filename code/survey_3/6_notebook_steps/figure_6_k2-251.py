# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
def k2251(fn,dpi=200):
    apply_figure_style(sizes=(9,8,7)); ns=[0,2,4,6,3,5]; fig,axs=plt.subplots(1,6,figsize=(7.0,2.15),sharex=True,sharey=True,layout='constrained'); fig.get_layout_engine().set(w_pad=.01,h_pad=.012,wspace=0,hspace=0)
    M=.4775; k=np.sqrt(.001935); aR=4.2083*(M**(1/3.))*P2**(2/3.)/.49; xm=np.linspace(-6,6,241); mm=FO.model(dict(P=P2,k=k,b=.2,aR=aR,T14=3.1,ex=.49,u=(.38,.32)),xm)
    for ax,n in zip(axs,ns):
        tm=T2+n*P2/2; ax.axhline(0,color='#D9D9D9',lw=.6,zorder=0)
        for v,kw in (('S',dict(ms=3.4,mfc='white',mec='#2F6DA8',mew=.8,zorder=2)),('E',dict(ms=2.6,mfc='k',mec='none',zorder=3))):
            t,r,w=[np.asarray(a,float) for a in L251[v]]; ok=np.isfinite(r)&(w>0)&(np.abs(t-tm)*24<5.95); x=(t[ok]-tm)*24; y=r[ok]*100; off=np.abs(x)>1.9; y=y-np.median(y[off]) if off.sum()>3 else y; ax.plot(x,y,'o',**kw)
        odd=n%2==1; ax.plot(xm,mm,color='#C8102E',lw=1.1,ls=(0,(2,1.5)) if odd else '-',zorder=4); ax.set_xlim(-6,6); ax.set_ylim(-.47,.33); ax.set_xticks([-4,0,4],['−4','0','4']); ax.set_yticks([-.4,-.2,0,.2],['−0.4','−0.2','0','0.2']); ax.tick_params(labelsize=7,length=2); ax.text(-5.7,.315,Time(tm+2454833,format='jd').strftime('%b %-d'),fontsize=8,va='top',fontweight='bold'); ax.text(5.8,-.462,'missing' if odd else 'dip',fontsize=7,ha='right',va='bottom',color='#555555')
    fig.supxlabel('Hours from the time that the listed year predicts (2016)',fontsize=9); axs[0].set_ylabel('Change of light (%)')
    h=[plt.Line2D([],[],marker='o',ls='',ms=3.6,mfc='k',mec='none'),plt.Line2D([],[],marker='o',ls='',ms=4,mfc='white',mec='#2F6DA8',mew=.8),plt.Line2D([],[],color='#C8102E',lw=1.1)]; fig.legend(h,['EVEREST','K2SFF','dip of the known planet'],loc='outside upper center',ncols=3,frameon=False,handletextpad=.4,columnspacing=2.)
    fig.savefig(fn,dpi=dpi); check_figure(fig,fn,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
# Shows: K2-251 b at the dates of its listed 9.30-day year: six panels, hours across, change of light up, EVEREST and K2SFF. Four dates that lie 18.60 days apart show the dip; the two dates in between do not.
# Methods:
# 1. Took the two published versions of the light of K2-251 (EPIC 228758778, campaign 10), cleaned as for the search.
# 2. Cut out six hours on each side of every date that the listed year predicts; one further date falls into the data gap of the campaign.
# 3. Subtracted the median of the points outside the dip.
# 4. Drew a transit of the measured depth (0.19%) in red, dashed where the light does not follow it.
k2251('paper3_k2251.png')