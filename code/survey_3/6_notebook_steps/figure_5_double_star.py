# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
DSF=json.load(open('/home/claude/marion/final/double_star_fit.json')); Lk=lcs(236344753,'k2e'); mn=lambda k:(DSF['brighter_E'][k][0]+DSF['brighter_S'][k][0])/2
T1d,Pd=mn('T1')-2454833,mn('P'); print('first dip',T1d,Time(T1d+2454833,format='jd').iso,'second',Time(T1d+Pd+2454833,format='jd').iso,'half way',Time(T1d+Pd/2+2454833,format='jd').iso,'k',mn('k'),'b',mn('b'),'T14',mn('T14'))
for v in 'ES':
    for tm in (T1d,T1d+Pd/2,T1d+Pd): print(v,round(tm,3),dipat(236344753,'k2e',tm,mn('T14'),v))
def double3(fn,dpi=200):
    apply_figure_style(sizes=(9,8,7)); fig,axs=plt.subplots(1,3,figsize=(7.0,2.5),sharex=True,sharey=True,layout='constrained'); fig.get_layout_engine().set(w_pad=.012,h_pad=.012,wspace=0,hspace=0)
    aR=4.2083*.83**(1/3.)*Pd**(2/3.)/.80; xm=np.linspace(-11,11,441); mm=FO.model(dict(P=Pd,k=mn('k'),b=mn('b'),aR=aR,T14=mn('T14'),ex=.49,u=(.50,.18)),xm)
    for ax,tm,lab in zip(axs,(T1d,T1d+Pd/2,T1d+Pd),('first dip','half way','second dip')):
        ax.axhline(0,color='#D9D9D9',lw=.6,zorder=0)
        for v,kw in (('S',dict(ms=3.6,mfc='white',mec='#2F6DA8',mew=.8,zorder=2)),('E',dict(ms=2.8,mfc='k',mec='none',zorder=3))):
            t,r,w=[np.asarray(a,float) for a in Lk[v]]; ok=np.isfinite(r)&(w>0)&(np.abs(t-tm)*24<10.8); x=(t[ok]-tm)*24; y=r[ok]*100; off=np.abs(x)>2.9; ax.plot(x,y-np.median(y[off]),'o',**kw)
        if lab!='half way': ax.plot(xm,mm,color='#C8102E',lw=1.2,zorder=4)
        ax.set_xlim(-11,11); ax.set_ylim(-.075,.045); ax.set_xticks([-10,-5,0,5,10],['−10','−5','0','5','10']); ax.set_yticks([-.06,-.04,-.02,0,.02],['−0.06','−0.04','−0.02','0','0.02']); ax.tick_params(length=2); ax.text(-10.5,.0425,Time(tm+2454833,format='jd').strftime('%b %-d, %Y'),fontsize=8,va='top',fontweight='bold'); ax.text(10.6,-.0735,lab,fontsize=7,ha='right',va='bottom',color='#555555')
    fig.supxlabel('Hours from the middle of the dip',fontsize=9); axs[0].set_ylabel('Change of light (%)')
    h=[plt.Line2D([],[],marker='o',ls='',ms=3.6,mfc='k',mec='none'),plt.Line2D([],[],marker='o',ls='',ms=4,mfc='white',mec='#2F6DA8',mew=.8),plt.Line2D([],[],color='#C8102E',lw=1.2)]; fig.legend(h,['EVEREST','K2SFF','fitted transit'],loc='outside upper center',ncols=3,frameon=False,handletextpad=.4,columnspacing=2.)
    fig.savefig(fn,dpi=dpi); check_figure(fig,fn,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
# Shows: Two dips of the bright double star EPIC 236344753: three panels, hours across, change of light up, EVEREST and K2SFF. Both versions show the dips 33.84 days apart, and no dip half way between them.
# Methods:
# 1. Took the two published versions of the light of EPIC 236344753 (campaign 11), cleaned as for the search, 30 minutes per point.
# 2. Cut out the hours around the two dips and around the moment half way between them.
# 3. Subtracted the median of the points outside the dip.
# 4. Drew the transit that was fitted to both dips together in red, as the mean of the fits to the two versions.
double3('paper3_double_star.png')