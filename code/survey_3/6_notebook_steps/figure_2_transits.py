# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
import os
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import matplotlib.pyplot as plt
def gallery3(G,fn,nc=7,dpi=200,hh=1.05):
    apply_figure_style(sizes=(9,8,7)); nr=int(np.ceil(len(G)/nc)); fig,axs=plt.subplots(nr,nc,figsize=(7.0,hh*nr+.45),sharex=True,sharey=True,layout='constrained'); fig.get_layout_engine().set(w_pad=.01,h_pad=.012,wspace=0,hspace=0); A=np.atleast_2d(axs).ravel()
    for a in A[len(G):]: a.set_visible(False)
    for ax,(_,r) in zip(A,G.iterrows()):
        f=FD3[r['name']]; T=f['T']; d=-f['m'].min(); q=np.abs(f['xm']/T)<2; ax.axhline(0,color='#D9D9D9',lw=.6,zorder=0); ax.plot(f['xm'][q]/T,f['m'][q]/d,color='#C8102E',lw=1.1,zorder=2); s=np.abs(f['x']/T)<2; ax.errorbar(f['x'][s]/T,np.clip(f['y'][s]/d,-1.68,.55),yerr=np.minimum(f['e'][s]/d,.6),fmt='o',ms=1.8,color='k',elinewidth=.5,zorder=3)
        ax.set_ylim(-1.85,1.52); ax.set_xlim(-2.1,2.1); ax.text(-2,1.46,r['name'].replace('Marion-',''),fontsize=8,va='top',fontweight='bold'); ax.text(2.03,1.45,(f'{r.P:.2f} d' if r.P<1 else f'{r.P:.1f} d'),fontsize=7,va='top',ha='right',color='#555555'); ax.tick_params(labelsize=7,length=2); ax.set_xticks([-1,0,1]); ax.set_yticks([-1,0],['1','0'])
    k=len(G)%nc
    if k:
        for a in np.atleast_2d(axs)[nr-2,k:]: a.xaxis.set_tick_params(labelbottom=True)
    fig.supxlabel('Time from the middle of the dip (in dip lengths)',fontsize=9); fig.supylabel("Light lost (1 = depth of the fitted dip)",fontsize=9); fig.savefig(fn,dpi=dpi); check_figure(fig,fn,final_width_in=7.2,min_pt=7,pictures=False); plt.close(fig)
# Shows: Folded dips of the 27 new candidates: one small panel per candidate, time in dip lengths across, light lost in units of the fitted depth up. Each dip matches the fitted transit shape in width and depth.
# Methods:
# 1. Took our own light curve of each star, made from the raw pixels of the K2 mission.
# 2. Folded all transits of a candidate on its period and averaged the points in 18 time bins.
# 3. Subtracted the level outside the transit, cycle by cycle, and left out the dips of other signals of the star.
# 4. Drew the fitted transit in red, averaged over the 29.4-minute exposures, and scaled each panel by its depth.
# 5. Error bars show the scatter of the light outside the transit.
gallery3(AA3,'paper3_dips.png')