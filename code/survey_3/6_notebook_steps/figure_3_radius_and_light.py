"""Figure 3 of the third paper: planet radius against the light that the planet gets.
Draws the figure from the tables of this data release; run it inside this folder. Needs numpy, pandas and matplotlib."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
T=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','tables','')
def apply_figure_style(sizes=(9,8,7)): plt.rcParams.update({'font.size':sizes[0],'axes.labelsize':sizes[0],'axes.titlesize':sizes[0],'legend.fontsize':sizes[1],'xtick.labelsize':sizes[2],'ytick.labelsize':sizes[2],'axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight'})
def check_figure(*a,**k): pass
al=pd.read_csv(T+'all_candidates_releases_1_to_3.csv').rename(columns=dict(light_earth='sun',planet_radius_earth='Rp',radius_err_up='up',radius_err_down='lo',impact_parameter='b',habitable_zone='hz',evidence='strength'))
old_=al[al.data_release<3]; AA3=al[al.data_release==3]; M3=AA3[~AA3.name.str.contains('-G')]; G3=AA3[AA3.name.str.contains('-G')]
hint=pd.DataFrame(dict(sun=[1.34,1.80,1.44],Rp=[1.31,1.75,1.66]))   # EPIC 202067585 (13.85 d), EPIC 247832255 (21.47 d) and EPIC 212365619 (12.60 d), see Section 6 of the paper
# limits of the habitable zone for a star of 3,500 K and a planet of one Earth mass, Kopparapu et al. 2013 and 2014
KC={'recent Venus':(1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15),'runaway greenhouse':(1.107,1.332e-4,1.580e-8,-8.308e-12,-1.931e-15),'maximum greenhouse':(.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16),'early Mars':(.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16)}
l_={k:sum(c*(3500.-5780.)**i for i,c in enumerate(v)) for k,v in KC.items()}
def map3(fn,dpi=200):
    apply_figure_style(sizes=(9,8,7)); fig,ax=plt.subplots(figsize=(7.0,4.6),layout='constrained'); ax.set_xscale('log'); xmax=1.15*max(old_.sun.max(),AA3.sun.max()); ax.set_xlim(xmax,.18); ax.set_ylim(.38,4.12)
    a,b,c_,d_=l_['recent Venus'],l_['runaway greenhouse'],l_['maximum greenhouse'],l_['early Mars']; ax.axvspan(b,c_,color='#CDE8CF',lw=0,zorder=0); ax.axvspan(a,b,color='#E8F5E9',lw=0,zorder=0); ax.axvspan(c_,d_,color='#E8F5E9',lw=0,zorder=0); ax.axhline(1.6,color='#8C8C8C',lw=.8,ls=(0,(4,3)),zorder=.6)
    q=old_[(old_.Rp<4.1)]; ax.plot(q.sun,q.Rp,'o',ms=3,mfc='#C4C4C4',mec='none',zorder=1)
    def put(D,m,c,pale,ms):
        st={'strong':dict(mfc=c,mec=c),'fair':dict(mfc=pale,mec=c),'thin':dict(mfc='white',mec=c)}
        for _,r in D.iterrows():
            hz=isinstance(r.hz,str) and r.hz!=''; gr=r.b>=.92 or r.up>1; ax.errorbar(r.sun,r.Rp,yerr=[[r.lo],[0 if gr else r.up]],fmt='none',ecolor='#8C8C8C',elinewidth=.6,zorder=2)
            if gr: ax.annotate('',(r.sun,r.Rp+.36),(r.sun,r.Rp+.04),arrowprops=dict(arrowstyle='->',lw=.8,color='#6B6B6B'),zorder=2)
            ax.plot(r.sun,r.Rp,m,ms=ms*(1.25 if hz else 1),mew=1,zorder=4 if hz else 3,**st[r.strength])
    put(G3,'s','#A65628','#E3C2AC',4.6); put(M3,'o','#1F4E79','#9DB8D2',5.); ax.plot(hint.sun,hint.Rp,'x',ms=5,mew=1.2,color='#5B5B5B',zorder=3)
    for nm,s,R,dx,dy,ha in (('Venus',1.91,.95,0,-12,'center'),('Earth',1.,1.,7,-3,'left'),('Mars',.431,.532,7,-3,'left')): ax.plot(s,R,'*',ms=9,color='#C8102E',mew=0,zorder=5); ax.annotate(nm,(s,R),(dx,dy),textcoords='offset points',ha=ha,color='#C8102E',fontsize=8)
    N=AA3.set_index('name'); L={'Marion-G68 b':(.62,2.55,'left'),'Marion-G73 b':(1.35,2.9,'right'),'Marion-130 b':(.86,1.36,'left'),'Marion-123 b':(3.6,.6,'center')}
    for k,(x,y,ha) in L.items():
        r=N.loc[k]; ax.annotate(k,(r.sun,r.Rp),(x,y),textcoords='data',ha=ha,va='center',fontsize=8,arrowprops=dict(arrowstyle='-',lw=.6,color='#444444',shrinkA=1,shrinkB=3),zorder=6)
    ax.text(np.sqrt(b*c_),4.05,'Habitable zone',ha='center',va='top',color='#2E6B34',fontsize=8); ax.text(.192,1.63,'1.6',ha='right',va='bottom',color='#555555',fontsize=7)
    ax.set_xticks([1000,300,100,30,10,3,1,.3],['1,000','300','100','30','10','3','1','0.3']); ax.minorticks_off(); ax.set_yticks([.5,1,1.5,2,2.5,3,3.5,4]); ax.set_xlabel('Light the planet gets (Earth = 1)'); ax.set_ylabel('Planet radius (Earth = 1)')
    k=dict(marker='o',ls='',ms=5,mew=1,mec='#555555'); h=[plt.Line2D([],[],marker='o',ls='',ms=5,color='#1F4E79'),plt.Line2D([],[],marker='s',ls='',ms=4.6,color='#A65628'),plt.Line2D([],[],mfc='#555555',**k),plt.Line2D([],[],mfc='#C9C9C9',**k),plt.Line2D([],[],mfc='white',**k),plt.Line2D([],[],marker='x',ls='',ms=5,mew=1.2,color='#5B5B5B'),plt.Line2D([],[],marker='o',ls='',ms=3.4,mfc='#C4C4C4',mec='none')]
    fig.legend(h,['main list','Marion-G','strong evidence','fair','thin','not counted','papers I and II'],loc='outside lower center',ncols=7,frameon=False,handletextpad=.25,columnspacing=1.15); fig.savefig(fn,dpi=dpi); check_figure(fig,fn,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
# Shows: Planet radius against light received: scatter plot, light on a log scale falling to the right, radius up, new main list and Marion-G candidates over those of the first two papers. Of the 27 new ones only Marion-G63 b has strong evidence.
# Methods:
# 1. Took the radius, its uncertainty, the light received and the evidence grade of all candidates from the final lists of the three papers.
# 2. Light follows from the radius and temperature of the star and the size of the orbit.
# 3. Shaded the habitable zone of Kopparapu et al. for a star of 3,500 K: dark for the conservative limits, pale for the optimistic ones.
# 4. An arrow in place of an upper bar marks a grazing dip, whose planet could be larger.
# 5. Crosses are three signals with mild temperatures that missed one of our limits. Earlier candidates larger than 4.1 Earth radii are left out.
map3('figure_3_radius_and_light.png')
