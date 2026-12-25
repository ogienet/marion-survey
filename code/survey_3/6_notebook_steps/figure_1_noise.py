"""Figure 1 of the third paper: strength of noise and of signals in our own pixels.
Draws the figure from the tables of this data release; run it inside this folder. Needs numpy, pandas and matplotlib."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
T=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','tables','')
def apply_figure_style(sizes=(9,8,7)): plt.rcParams.update({'font.size':sizes[0],'axes.labelsize':sizes[0],'axes.titlesize':sizes[0],'legend.fontsize':sizes[1],'xtick.labelsize':sizes[2],'ytick.labelsize':sizes[2],'axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight'})
def check_figure(*a,**k): pass
nt=pd.read_csv(T+'noise_test.csv'); fs=pd.read_csv(T+'faint_signals.csv'); al=pd.read_csv(T+'all_candidates_releases_1_to_3.csv')
e12=al[(al.telescope=='K2')&(al.data_release<3)].own_pixel_sigma.dropna()   # three candidates at K2-116 have no value, because the image of the star overflows
def noise3(fn,dpi=200):
    apply_figure_style(sizes=(9,8,7)); fig,ax=plt.subplots(figsize=(7.0,3.0),layout='constrained'); U=lambda g:nt[nt.group==g].sigma_upside_down.values
    G_=[('Upside down, smaller red dwarfs',U('smaller red dwarfs'),'#C8102E'),('Upside down, larger red dwarfs',U('larger red dwarfs'),'#C8102E'),('Upside down, orange and sun-like stars',U('orange and sun-like stars'),'#C8102E'),('Faint signals of this paper',fs.sigma_own.dropna().values,'#1F4E79'),('K2 candidates of papers I and II',e12.values,'#555555')]
    for i,(nm,v,c) in enumerate(G_):
        y=len(G_)-1-i; x=np.sort(v); b=np.floor(x/.4); off=np.zeros(len(x))
        for k in np.unique(b): j=np.flatnonzero(b==k); off[j]=(np.arange(len(j))-(len(j)-1)/2)*min(.11,.74/max(len(j),1))
        ax.plot(x,y+off,'o' if i>2 else 'v',ms=3.2,mfc=c if i>2 else 'white',mec=c,mew=.8,zorder=3); ax.text(-1.25,y,f'{nm}\n({len(v)})',ha='right',va='center',fontsize=8)
    ax.axvline(5,color='#8C8C8C',lw=.9,ls=(0,(4,3)),zorder=1); ax.axvline(6.2,color='#222222',lw=1.1,zorder=1); ax.text(4.9,4.62,'5σ',ha='right',va='bottom',fontsize=8,color='#555555'); ax.text(6.3,4.62,'6.2σ, the limit of this paper',ha='left',va='bottom',fontsize=8)
    ax.set_xlim(-1.1,15.4); ax.set_ylim(-.6,4.6); ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.set_xticks([0,2.5,5,7.5,10,12.5,15],['0','2.5','5','7.5','10','12.5','15']); ax.set_xlabel('Strength of the dips in our own measurement of the raw pixels (σ)')
    fig.savefig(fn,dpi=dpi); check_figure(fig,fn,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
# Shows: Noise test: strip plot, strength in our own pixels across, five rows: three groups of upside-down signals, the 62 faint signals and 133 K2 candidates of the first two papers. Of 78 upside-down signals 13 reach 5 sigma and two reach 6.2.
# Methods:
# 1. Searched the K2 light curves upside down with the programs of the first two papers and kept what passes the search.
# 2. Measured each of these signals in the raw pixels with the same program as a real signal, and turned the sign of the result.
# 3. Did the same, without the change of sign, for the 62 faint signals; for the K2 candidates of papers I and II took the published values.
# 4. Left out the three candidates at K2-116, whose image overflows, so that our own pixels give no value.
# 5. Spread the points up and down so that each can be seen.
noise3('figure_1_noise.png')
