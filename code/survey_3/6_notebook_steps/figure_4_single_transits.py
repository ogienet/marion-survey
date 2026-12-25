# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
def singles3(fn,dpi=200,nc=8):
    apply_figure_style(sizes=(9,8,7)); nr=int(np.ceil(len(SP)/nc)); fig,axs=plt.subplots(nr,nc,figsize=(7.0,1.25*nr+.55),sharex=True,sharey=True,layout='constrained'); fig.get_layout_engine().set(w_pad=.01,h_pad=.012,wspace=0,hspace=0)
    for ax,(nm,t0,o,xm,mm) in zip(axs.ravel(),SP):
        ax.axhline(0,color='#D9D9D9',lw=.6,zorder=0); q=np.abs(xm)<2.1; 
        if o[1] is not None: ax.plot(o[1][0],np.clip(o[1][1],-2.25,1.2),'o',ms=2.3,mfc='white',mec='#2F6DA8',mew=.7,zorder=2)
        if o[0] is not None: ax.plot(o[0][0],np.clip(o[0][1],-2.25,1.2),'o',ms=1.9,mfc='k',mec='none',zorder=3)
        ax.plot(xm[q],mm[q],color='#C8102E',lw=1.1,zorder=4); ax.set_xlim(-2.1,2.1); ax.set_ylim(-2.75,1.85); ax.text(-2,1.78,nm.replace('Marion-',''),fontsize=8,va='top',fontweight='bold'); ax.text(2.03,-2.7,Time(t0,format='jd').strftime('%b %-d, %Y'),fontsize=7,va='bottom',ha='right',color='#555555')
        ax.set_xticks([-1,0,1]); ax.set_yticks([-2,-1,0,1],['2','1','0','−1']); ax.tick_params(labelsize=7,length=2)
    fig.supxlabel('Time from the predicted middle of the dip (in dip lengths)',fontsize=9); fig.supylabel('Light lost (1 = depth of the fitted dip)',fontsize=9)
    h=[plt.Line2D([],[],marker='o',ls='',ms=3.4,mfc='k',mec='none'),plt.Line2D([],[],marker='o',ls='',ms=3.8,mfc='white',mec='#2F6DA8',mew=.8),plt.Line2D([],[],color='#C8102E',lw=1.1)]; fig.legend(h,['our own light','EVEREST','fitted dip'],loc='outside upper center',ncols=3,frameon=False,handletextpad=.4,columnspacing=2.)
    fig.savefig(fn,dpi=dpi); check_figure(fig,fn,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
# Shows: Single dips of nine candidates: 24 small panels, one per transit, time in dip lengths across, light lost in units of the fitted depth up, our own light and EVEREST. Every panel shows a dip at the predicted time in both.
# Methods:
# 1. Took all transits of the six candidates with only two transits, and of the three with the mildest temperatures among the others.
# 2. Cut out the light around each predicted time from our own light curve and from the published EVEREST light curve, 30 minutes per point.
# 3. Subtracted the median of the points outside the dip and divided by the depth of the fitted dip.
# 4. Drew the dip that was fitted to all transits together in red. Points beyond the frame stand at its edge.
singles3('paper3_single_dips.png')