"""The five figures of the fourth paper of the Marion Survey (Data Release 4). Run after final/assemble4.py, paper4/dips4.py and paper4/facts4.py.
usage: python figs4.py [folder for the pictures]"""
import sys,os,io,gzip,json,pickle,warnings,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg') if __name__=='__main__' else None
import matplotlib.pyplot as plt
from astropy.time import Time; import astropy.io.fits as pf; warnings.filterwarnings('ignore')
H='/home/claude/marion/'; sys.path[:0]=[H+'sib',H+'k2e/code',H+'k2/code']; import k2lc as KL
if 'apply_figure_style' not in globals():      # plain look where the helpers of the figure skill are not loaded
    def apply_figure_style(sizes=(9,8,7),**k): plt.rcParams.update({'font.size':sizes[0],'axes.labelsize':sizes[0],'axes.titlesize':sizes[0],'legend.fontsize':sizes[1],'xtick.labelsize':sizes[2],'ytick.labelsize':sizes[2],'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'axes.titlelocation':'left','savefig.bbox':'tight'})
    def check_figure(*a,**k): pass
BLUE,BROWN,RED,PURPLE,SKY,ORANGE='#1F4E79','#A65628','#C8102E','#6A3D9A','#2F6DA8','#D98218'
AA=pd.concat([pd.read_csv(H+'final/marion_r4.csv'),pd.read_csv(H+'final/marion_g_r4.csv')],ignore_index=True); ZZ=pd.read_csv(H+'final/set_aside_r4.csv').set_index('key'); OUT='outer planet of EPIC 211711685'
DP=pickle.load(open(H+'final/dips_r4.pkl','rb')); FC=pickle.load(open(H+'final/folds_r4c.pkl','rb')); FO=pickle.load(open(H+'final/folds_r4.pkl','rb')); Y=pd.read_csv(H+'paper4/data/years_that_remain.csv'); ALL=pd.read_csv(H+'final/all_candidates_1to3.csv'); K=pd.read_csv(H+'known/raw/nea/mild_small.csv'); K=K[K.tran_flag==1]
SHARED={('Marion-4 c',2),('Marion-133 b',3),('Marion-G77 b',1)}      # dips at a moment when more than 1% of the other stars dim in EVEREST
KEY={'Marion-4 c':FC['211904757'],'Marion-83 c':FO['248604454:4.14'],'Marion-133 b':FC['211711685'],'Marion-G15 c':FO['206344313:10.89'],'Marion-G74 b':FC['212621588'],'Marion-G75 b':FC['211407372'],'Marion-G76 c':FC['211970147'],'Marion-G77 b':FC['211514919']}
KC={'recent Venus':(1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15),'runaway greenhouse':(1.107,1.332e-4,1.580e-8,-8.308e-12,-1.931e-15),'maximum greenhouse':(.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16),'early Mars':(.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16)}   # Kopparapu et al. 2014
lim_=lambda T:{k:sum(c*(min(T,7200.)-5780.)**i for i,c in enumerate(v)) for k,v in KC.items()}
sys.path.insert(0,H+'final'); import light2; _q=AA[AA.name=='Marion-4 c'].iloc[0]; L2_4C=light2.two(light2.kmag(211904757),_q.ly/3.26156,_q.Rs,_q.Teff,_q.Ms,_q.P)[2]   # light of Marion-4 c by the second estimate
def done(fig,fn,dpi): fig.savefig(fn,dpi=dpi); check_figure(fig,fn,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
def singles4(fn,dpi=200,nc=7):
    SP=[z for n in DP for z in DP[n]]; mark=[(n,i) in SHARED for n in DP for i in range(len(DP[n]))]
    apply_figure_style(sizes=(9,8,7)); nr=int(np.ceil(len(SP)/nc)); fig,axs=plt.subplots(nr,nc,figsize=(7.0,1.35*nr+.6),sharex=True,sharey=True,layout='constrained'); fig.get_layout_engine().set(w_pad=.01,h_pad=.012,wspace=0,hspace=0)
    for ax,z,mk in zip(axs.ravel(),SP,mark):
        T,d=z['T'],z['depth']; oth=z['name']==OUT; ax.axhline(0,color='#D9D9D9',lw=.6,zorder=0)
        if oth: ax.set_facecolor('#F3F3F3')
        x,y=z['q']['flux_everest'][:2]; s=np.abs(x/T)<2.15; ax.plot(x[s]/T,np.clip(y[s]/d,-2.25,1.25),'o',ms=2.5,mfc='white',mec=SKY,mew=.7,zorder=2)
        x,y=z['q']['flux'][:2]; s=np.abs(x/T)<2.15; ax.plot(x[s]/T,np.clip(y[s]/d,-2.25,1.25),'o',ms=2.1,mfc='k',mec='none',zorder=3)
        q=np.abs(z['xm']/T)<2.15; ax.plot(z['xm'][q]/T,z['m'][q]/d,color=RED,lw=1.1,zorder=4); ax.set_xlim(-2.15,2.15); ax.set_ylim(-2.8,1.95)
        ax.text(-2.05,1.88,'not counted' if oth else z['name'].replace('Marion-',''),fontsize=8,va='top',fontweight='normal' if oth else 'bold'); ax.text(2.08,-2.74,Time(z['t'],format='jd').strftime('%b %-d, %Y')+('*' if mk else ''),fontsize=7,va='bottom',ha='right',color='#555555')
        ax.set_xticks([-1,0,1]); ax.set_yticks([-2,-1,0,1],['2','1','0','−1']); ax.tick_params(labelsize=7,length=2)
    fig.supxlabel('Time from the fitted middle of the dip (in dip lengths)',fontsize=9); fig.supylabel('Light lost (1 = depth of the fitted dip)',fontsize=9)
    h=[plt.Line2D([],[],marker='o',ls='',ms=3.6,mfc='k',mec='none'),plt.Line2D([],[],marker='o',ls='',ms=4,mfc='white',mec=SKY,mew=.8),plt.Line2D([],[],color=RED,lw=1.1)]; fig.legend(h,['our own light','EVEREST','fitted transit'],loc='outside upper center',ncols=3,frameon=False,handletextpad=.4,columnspacing=2.); done(fig,fn,dpi)
def folded4(fn,dpi=200):
    apply_figure_style(sizes=(9,8,7)); fig,axs=plt.subplots(2,4,figsize=(7.0,3.75),sharex=True,sharey=True,layout='constrained'); fig.get_layout_engine().set(w_pad=.01,h_pad=.012,wspace=0,hspace=0)
    for ax,(k,f) in zip(axs.ravel(),KEY.items()):
        r=AA[AA.name==k].iloc[0]; T=f['T']; d=-f['m'].min(); q=np.abs(f['xm']/T)<2.1; ax.axhline(0,color='#D9D9D9',lw=.6,zorder=0); ax.plot(f['xm'][q]/T,f['m'][q]/d,color=RED,lw=1.1,zorder=2); s=np.abs(f['x']/T)<2.1
        ax.errorbar(f['x'][s]/T,np.clip(f['y'][s]/d,-1.75,.7),yerr=np.minimum(f['e'][s]/d,.7),fmt='o',ms=2.6,color='k',elinewidth=.6,zorder=3); ax.set_ylim(-2.05,1.6); ax.set_xlim(-2.15,2.15)
        yr='year open' if k=='Marion-G74 b' else f'{r.P:.1f} d'; ax.text(-2.05,1.54,k.replace('Marion-',''),fontsize=8,va='top',fontweight='bold'); ax.text(2.08,-2.0,f'{d:.2f}%' if d>.1 else f'{d:.3f}%',fontsize=7,va='bottom',ha='right',color='#555555'); ax.text(2.08,1.54,yr,fontsize=7,va='top',ha='right',color='#555555'); ax.set_xticks([-1,0,1]); ax.set_yticks([-1,0],['1','0']); ax.tick_params(labelsize=7,length=2)
    fig.legend([plt.Line2D([],[],marker='o',ls='',ms=4,color='k'),plt.Line2D([],[],color=RED,lw=1.2)],['our own light, all transits together','fitted transit'],loc='outside upper center',ncols=2,frameon=False,handletextpad=.5,columnspacing=2.)
    fig.supxlabel('Time from the middle of the dip (in dip lengths)',fontsize=9); fig.supylabel('Light lost (1 = depth of the fitted dip)',fontsize=9); done(fig,fn,dpi)
def map4(fn,dpi=200):
    apply_figure_style(sizes=(9,8,7)); fig,(ax,az)=plt.subplots(1,2,figsize=(7.0,3.7),layout='constrained',width_ratios=[1,1.08]); a,b,c_,d_=[lim_(3500.)[k] for k in ('recent Venus','runaway greenhouse','maximum greenhouse','early Mars')]
    N=AA.set_index('name'); old=ALL; st={'strong':lambda c,p:dict(mfc=c,mec=c),'fair':lambda c,p:dict(mfc=p,mec=c),'thin':lambda c,p:dict(mfc='white',mec=c)}
    for x in (ax,az):
        x.set_xscale('log'); x.axvspan(b,c_,color='#CDE8CF',lw=0,zorder=0); x.axvspan(a,b,color='#E8F5E9',lw=0,zorder=0); x.axvspan(c_,d_,color='#E8F5E9',lw=0,zorder=0); x.axhline(1.6,color='#8C8C8C',lw=.8,ls=(0,(4,3)),zorder=.6); x.set_xlabel('Light the planet gets (Earth = 1)')
        if x is ax: x.plot(old.light_earth,old.planet_radius_earth,'o',ms=2.8,mfc='#BDBDBD',mec='none',zorder=1)
        for nm,r in N.iterrows():
            m,c,p=('s',BROWN,'#E3C2AC') if '-G' in nm else ('o',BLUE,'#9DB8D2'); gr=r.b>=.92 or r.up>1
            if x is az and (r.sun>2.6 or r.Rp>2.9): continue
            x.errorbar(r.sun,r.Rp,yerr=[[r.lo],[0 if gr else r.up]],fmt='none',ecolor='#8C8C8C',elinewidth=.7,zorder=2)
            if gr: x.annotate('',(r.sun,r.Rp+.45),(r.sun,r.Rp+.05),arrowprops=dict(arrowstyle='->',lw=.8,color='#6B6B6B'),zorder=2)
            x.plot(r.sun,r.Rp,m,ms=5 if x is ax else 6.5,mew=1,zorder=4,**st[r.strength](c,p))
    ax.set_xlim(9000,.12); ax.set_ylim(.3,5); ax.set_ylabel('Planet radius (Earth = 1)'); ax.set_xticks([1000,100,10,1],['1,000','100','10','1']); ax.minorticks_off(); ax.set_title('All candidates of the survey')
    k=K[(K.pl_rade<=2.6)&K.pl_insol.between(.12,2.3)]; az.plot(k.pl_insol,k.pl_rade,'D',ms=3,mfc='#8E8E8E',mec='none',zorder=1.5); o=old[old.light_earth<2.3]; mm=o.name.str.contains('-G')
    for g,m,c,p in ((o[~mm],'o',BLUE,'#9DB8D2'),(o[mm],'s',BROWN,'#E3C2AC')): az.plot(g.light_earth,g.planet_radius_earth,m,ms=4.4,mfc=p,mec=c,mew=.6,zorder=2)
    q=N.loc['Marion-4 c']; az.plot([q.sun,L2_4C],[q.Rp,q.Rp],'-',color=BLUE,lw=1.2,zorder=3); az.plot([L2_4C],[q.Rp],'|',ms=6,mew=1.2,color=BLUE,zorder=3)
    r=N.loc['Marion-G74 b']; az.annotate('',(.128,r.Rp),(r.sun,r.Rp),arrowprops=dict(arrowstyle='->',lw=1,ls='--',color=BROWN,shrinkA=4),zorder=3)
    az.set_xlim(2.4,.12); az.set_ylim(.6,2.85); az.set_xticks([2,1,.5,.3,.2],['2','1','0.5','0.3','0.2']); az.minorticks_off(); az.set_title('Planets with mild light')
    def lab(t,xy,to,ha='left',c='k'): az.annotate(t,xy,to,textcoords='data',ha=ha,va='center',fontsize=8,color=c,fontweight='bold',arrowprops=dict(arrowstyle='-',lw=.5,color='#555555',shrinkA=0,shrinkB=3),zorder=6)
    P=lambda n:(N.sun[n],N.Rp[n]); lab('Marion-4 c',P('Marion-4 c'),(.262,1.54),c=BLUE); lab('Marion-G74 b',P('Marion-G74 b'),(.4,2.45),c=BROWN); lab('Marion-G75 b',P('Marion-G75 b'),(.88,2.58),c=BROWN)
    kk=k.set_index('pl_name'); pos={'Kepler-186 f':(.335,1.27,'right'),'TRAPPIST-1 f':(.42,.8,'right'),'TRAPPIST-1 g':(.215,1.0,'left'),'TRAPPIST-1 h':(.15,.66,'right'),'Kepler-62 f':(.47,1.53,'left'),'LHS 1140 b':(.37,1.84,'left'),'Kepler-441 b':(.19,1.76,'left')}
    for n,(x,y,ha) in pos.items(): az.annotate(n,(kk.pl_insol[n],kk.pl_rade[n]),(x,y),textcoords='data',ha=ha,va='center',fontsize=7,color='#555555',arrowprops=dict(arrowstyle='-',lw=.4,color='#8C8C8C',shrinkA=0,shrinkB=2),zorder=5)
    for nm,s,R in (('Venus',1.91,.95),('Earth',1.,1.)): az.plot(s,R,'*',ms=9,color=RED,mew=0,zorder=5); az.annotate(nm,(s,R),(0,-11),textcoords='offset points',ha='center',color=RED,fontsize=8)
    az.text(np.sqrt(b*c_),2.83,'Habitable zone',ha='center',va='top',color='#2E6B34',fontsize=8)
    k_=dict(marker='o',ls='',ms=5,mew=1,mec='#555555'); hd=[plt.Line2D([],[],marker='o',ls='',ms=5,color=BLUE),plt.Line2D([],[],marker='s',ls='',ms=5,color=BROWN),plt.Line2D([],[],mfc='#555555',**k_),plt.Line2D([],[],mfc='white',**k_),plt.Line2D([],[],marker='o',ls='',ms=3.2,mfc='#BDBDBD',mec='none'),plt.Line2D([],[],marker='o',ls='',ms=4.4,mfc='#9DB8D2',mec=BLUE,mew=.6),plt.Line2D([],[],marker='D',ls='',ms=3.2,mfc='#8E8E8E',mec='none')]
    fig.legend(hd,['this paper, main list','this paper, Marion-G','strong evidence','thin','papers I to III (left)','papers I to III (right)','known planets'],loc='outside lower center',ncols=4,frameon=False,handletextpad=.25,columnspacing=1.2); done(fig,fn,dpi)
def point(e,c,tc,hw):
    """raw light and pointing around one dip, from the K2 pixel file"""
    b=KL.get(KL.u_tp(e,c)); b=gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b; d=pf.open(io.BytesIO(b))[1].data; t=d['TIME']+0.; tot=np.nansum(d['FLUX'].reshape(len(t),-1),1); ok=(np.abs(t-tc)<hw/24)&np.isfinite(tot)&(tot>0)
    return dict(x=(t[ok]-tc)*24,raw=tot[ok]/np.median(tot[ok]),p1=d['POS_CORR1'][ok]+0.,q=d['QUALITY'][ok].astype(int))
def dips4c(fn,dpi=200,w=8.5):
    import duofit; BK=2454833.; z2=DP['Marion-4 c'][1]; tq=duofit.HIT[(211904757,16)][0]; o=pickle.load(open(H+'sib/vp/211904757_16.pkl','rb')); j=int(np.argmin(np.abs(o['t']-tq))); y_=o['z']['all'].astype(float)*1e6; x_=(o['t']-(z2['t']-BK))*24; off=(np.abs(x_)<9)&(np.abs(x_)>.58*z2['T']+.25)&np.isfinite(y_); p_=np.polyfit(x_[off],y_[off],1); CR=(float(x_[j]),float(y_[j]-np.polyval(p_,x_[j])))   # the exposure that a cosmic ray has spoiled
    PT=[point(211904757,c,z['t']-BK,9.) for c,z in zip((5,16,18),DP['Marion-4 c'])]
    apply_figure_style(sizes=(9,8,7)); fig,axs=plt.subplots(3,3,figsize=(7.0,4.4),sharex=True,sharey='row',layout='constrained',height_ratios=[1.6,1.05,.85]); fig.get_layout_engine().set(w_pad=.015,h_pad=.02,wspace=0,hspace=0)
    for j,(z,p) in enumerate(zip(DP['Marion-4 c'],PT)):
        a,b,c=axs[:,j]; T=z['T']
        for x in (a,b,c): x.axvspan(-T/2,T/2,color='#F1E9DC',lw=0,zorder=0)
        a.axhline(0,color='#D9D9D9',lw=.6,zorder=.5)
        for v,sty in (('flux_k2sff',dict(marker='^',ms=3.1,mfc=ORANGE,mec='none',zorder=1.6)),('flux_everest',dict(marker='o',ms=3.2,mfc='white',mec=SKY,mew=.8,zorder=2)),('flux',dict(marker='o',ms=2.8,mfc='k',mec='none',zorder=3))): x,y=z['q'][v][:2]; i=np.abs(x)<w; a.plot(x[i],y[i]/1e4,ls='',**sty)
        i=np.abs(z['xm'])<w; a.plot(z['xm'][i],z['m'][i]/1e4,color=RED,lw=1.2,zorder=4); a.set_ylim(-.235,.12)
        if j==1: a.plot(CR[0],CR[1]/1e4,'x',ms=4.5,mew=1.1,color='#5B5B5B',zorder=5)
        a.set_title(Time(z['t'],format='jd').strftime('%B %-d, %Y'),fontsize=9)
        n=np.abs(p['x'])<w; g=n&(p['q']&(1<<20)==0); b.plot(p['x'][g],(p['raw'][g]-1)*100,'o',ms=2.8,mfc='#6B6B6B',mec='none',zorder=3); k=n&np.isfinite(p['p1']); m0=np.nanmedian(p['p1'][k&(p['x']<0)]); c.plot(p['x'][k],p['p1'][k]-m0,'-',color=PURPLE,lw=1,zorder=2); c.plot(p['x'][k],p['p1'][k]-m0,'o',ms=2.2,color=PURPLE,zorder=3)
        for q in p['x'][n&(p['q']&(1<<20)>0)]:
            for x in (a,b,c): x.axvline(q,color=PURPLE,lw=.8,ls=(0,(2,2)),zorder=1)
        c.set_xticks([-6,-3,0,3,6]); c.set_xlim(-8.9,8.9)
    axs[0,0].set_ylabel('Change in light (%)'); axs[1,0].set_ylabel('Raw light (%)'); axs[2,0].set_ylabel('Pointing (pixels)'); fig.supxlabel('Hours from the fitted middle of the dip',fontsize=9); fig.align_ylabels(axs[:,0])
    hd=[plt.Line2D([],[],marker='o',ls='',ms=3.8,mfc='k',mec='none'),plt.Line2D([],[],marker='o',ls='',ms=4.2,mfc='white',mec=SKY,mew=.9),plt.Line2D([],[],marker='^',ls='',ms=4,mfc=ORANGE,mec='none'),plt.Line2D([],[],color=RED,lw=1.2),plt.Line2D([],[],marker='x',ls='',ms=4.5,mew=1.1,color='#5B5B5B'),plt.Line2D([],[],color=PURPLE,lw=.9,ls=(0,(2,2)))]; fig.legend(hd,['our own light','EVEREST','K2SFF','fitted transit','cosmic ray','thrusters fire'],loc='outside upper center',ncols=6,frameon=False,handletextpad=.4,columnspacing=1.4); done(fig,fn,dpi)
def years4(fn,dpi=200):
    apply_figure_style(sizes=(9,8,7)); fig,axs=plt.subplots(1,2,figsize=(7.0,3.0),layout='constrained'); off={64.0062:(5,0,'left'),60.0058:(5,2,'left')}
    for ax,e,r,c,lb,ti in zip(axs,(211711685,212621588),(ZZ.loc['211711685c'],AA[AA.name=='Marion-G74 b'].iloc[0]),('#555555',BROWN),((196.2623,245.3279,122.6639),(53.3385,60.0058,64.0062,80.0078,106.677,192.0186,480.0465)),('EPIC 211711685, outer planet','Marion-G74 b')):
        y=Y[Y.star==f'EPIC {e}']; L=lim_(r.Teff); dof=lambda s:365.25*np.sqrt((r.Rs**2*(r.Teff/5772)**4/s)**1.5/r.Ms); a,b,c_,d_=[dof(L[k]) for k in ('recent Venus','runaway greenhouse','maximum greenhouse','early Mars')]; g=e==212621588
        ax.set_xscale('log'); ax.axvspan(b,c_,color='#CDE8CF',lw=0,zorder=0); ax.axvspan(a,b,color='#E8F5E9',lw=0,zorder=0); ax.axvspan(c_,d_,color='#E8F5E9',lw=0,zorder=0); ax.vlines(y.year_d,0,y.weight_percent,color=c,lw=1.1,zorder=2); ax.plot(y.year_d,y.weight_percent,'o',ms=4.5,color=c,zorder=3); ax.plot(y.year_d,y.weight_percent_without_tess,'o',ms=4.5,mfc='white',mec=c,mew=.9,zorder=2.5); top=27 if g else 118; ax.set_ylim(-top*.02,top)
        for P in lb:
            v=y[(y.year_d/P-1).abs()<2e-3].iloc[0]; dx,dy,ha=off.get(P,(0,4,'center')) if g else (0,4,'center'); ax.annotate(f'{v.year_d:.0f}',(v.year_d,v.weight_percent),(dx,dy),textcoords='offset points',ha=ha,va='bottom' if dx==0 else 'center',fontsize=8)
        ax.set_xlim((20,1300) if g else (70,1300)); t=[25,50,100,200,400,800] if g else [100,200,400,800]; ax.set_xticks(t,[str(x) for x in t]); ax.minorticks_off(); ax.set_title(ti); ax.set_xlabel('Year (days)'); ax.text(np.sqrt(b*c_),top*.985,'habitable zone',ha='center',va='top',color='#2E6B34',fontsize=8)
    axs[0].set_ylabel('Weight of the year (%)'); k_=dict(marker='o',ls='',ms=4.5,mec='#555555',mew=.9); fig.legend([plt.Line2D([],[],mfc='#555555',**k_),plt.Line2D([],[],mfc='white',**k_)],['K2 and TESS','K2 alone'],loc='outside lower center',ncols=2,frameon=False,handletextpad=.3); done(fig,fn,dpi)
if __name__=='__main__':
    o=(sys.argv[1] if len(sys.argv)>1 else '.')+'/'; os.makedirs(o,exist_ok=True)
    for n,f in (('single_dips',singles4),('folded',folded4),('map',map4),('marion4c',dips4c),('years',years4)): f(o+f'paper4_{n}.png'); print('drawn',n)
