# every single dip of a signal, and the folded light curve: own photometry (filled) and EVEREST (open), best model with the 29.4 min exposures
import glob as _glob, os, pathlib, sys, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f, os.R_OK) and (_plugins == os.environ.get("CS_PLUGINS") or os.name == "posix" and all(not s.st_mode & (0o22 if s.st_gid else 2) and s.st_uid in (0, os.getuid()) for s in map(os.stat, [f, *list(pathlib.Path(f).parents)[:8]])))]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime) if len({f.rpartition("/claude-science")[0] for f in _helper_files}) == 1 else "/helpers-not-found").read_text(encoding="utf-8"))
except OSError:
    print("figure helpers not loaded")
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = goodness_arrow = check_figure = lambda *a, **k: None
    panel_crops = lambda *a, **k: {}
    render_check = lambda *a, **k: dict.fromkeys(("overlaps", "outside", "cut", "small", "on_data"), ())
import matplotlib.pyplot as plt
sys.path.insert(0,'/home/claude/marion/k2e/code'); import top, fit as F
OUT='/home/claude/marion/k2e/out/top/'; BLUE='#1F5FA8'; ORANGE='#C8641B'
def fig(e,k,sig,name):
    d=pd.read_csv(OUT+f'{e}.csv'); s=sig[k]; ph=d[f'phase_d_{k+1}'].values*24; t=d.time_bjd.values-2454833; cyc=np.round((t-s['T0'])/s['P']).astype(int); oth=np.zeros(len(d),bool)
    for j,q in enumerate(sig):
        if j!=k: oth|=np.abs(d[f'phase_d_{j+1}'])<0.5*q['dur']+.012
    f=OUT+f'{e}_{k+1}_own_fit.json'; b=json.load(open(f))['best'] if os.path.exists(f) else None; win=max(4.,s['dur']*24*2.6); g=np.linspace(-win,win,400)
    m=(F.model(b[0]+g/24,b[1],b[0],np.exp(b[2]),b[3],b[4],2*np.sqrt(b[5])*b[6],np.sqrt(b[5])*(1-2*b[6]))-1)*1e3 if b else None
    if len(np.unique(cyc[np.abs(ph)<1.2]))>42: return waterfall(e,k,sig,name)
    use=np.abs(ph)<win; n=np.unique(cyc[use]); n=[c for c in n if (use&(cyc==c)&(np.abs(ph)<1.2)).sum()>0]; nc=6; nr=int(np.ceil(len(n)/nc)); apply_figure_style(); fg,ax=plt.subplots(nr,nc,figsize=(7.2,1.15*nr+.75),sharex=True,sharey=True,squeeze=False); depth=-(m.min() if m is not None else -s['depth']*1e3); sd=np.median(d.error)*1e3; lo,hi=-(depth+3.6*sd),3.6*sd
    for a in ax.flat[len(n):]: a.set_visible(False)
    for a,c in zip(ax.flat,n):
        i=use&(cyc==c); 
        if m is not None: a.plot(g,m,color='0.35',lw=.9,zorder=1)
        a.plot(ph[i&~oth],(d.flux.values[i&~oth]-1)*1e3,'o',ms=3,color=BLUE,mew=0,zorder=3,label='own pixels'); a.plot(ph[i&oth],(d.flux.values[i&oth]-1)*1e3,'x',ms=3,color='0.6',zorder=2); a.plot(ph[i&~oth]+.0,(d.flux_everest.values[i&~oth]-1)*1e3,'s',ms=3.4,mfc='none',mec=ORANGE,mew=.7,zorder=2,label='EVEREST'); a.set_ylim(lo,hi); a.set_xlim(-win,win); a.text(.03,.04,f"C{d.campaign.values[i][0]}  {s['T0']+c*s['P']+2454833-2450000:.2f}",transform=a.transAxes,fontsize=6.5,va='bottom')
    for r in range(nr): ax[r,0].set_ylabel('Change (ppt)')
    for c in range(nc):
        v=[a for a in ax[:,c] if a.get_visible()]
        if v: v[-1].tick_params(labelbottom=True)
    h,l=ax[0,0].get_legend_handles_labels(); fg.legend(h,l,loc='upper right',ncols=2,fontsize=7,bbox_to_anchor=(.995,1.0)); fg.suptitle(f"EPIC {e}, P = {s['P']:.4f} d: every dip (time: BJD − 2450000)",x=.01,ha='left',fontsize=9,y=.995); fg.supxlabel('Hours from the middle of the predicted transit',fontsize=8,y=.004); fg.tight_layout(rect=(0,.012 if nr>4 else .03,1,.965 if nr>2 else .93),h_pad=.4,w_pad=.3); p=OUT+f'{e}_{name}_dips.png'; fg.savefig(p,dpi=170)
    try: check_figure(fg,p,final_width_in=7.2,min_pt=6,pictures=False) if len(n)<13 else None
    except Exception as z: print('check:',z)
    plt.close(fg); return p
def waterfall(e,k,sig,name):
    d=pd.read_csv(OUT+f'{e}.csv'); s=sig[k]; ph=d[f'phase_d_{k+1}'].values*24; t=d.time_bjd.values-2454833; cyc=np.round((t-s['T0'])/s['P']).astype(int); win=4.; b=np.arange(-win,win+.01,.5); use=np.abs(ph)<win; n=np.unique(cyc[use]); I=np.full((len(n),len(b)-1),np.nan); ix=np.searchsorted(n,cyc[use]); iy=np.clip(np.digitize(ph[use],b)-1,0,len(b)-2); v=(d.flux.values[use]-1)*1e3; su=np.zeros_like(I)*0; cn=np.zeros_like(su); su=np.zeros(I.shape); np.add.at(su,(ix,iy),v); np.add.at(cn:=np.zeros(I.shape),(ix,iy),1); I=np.where(cn>0,su/np.maximum(cn,1),np.nan); apply_figure_style(); fg,a=plt.subplots(figsize=(3.6,4.6)); m=3*np.median(d.error)*1e3; im=a.imshow(I,aspect='auto',origin='lower',extent=(-win,win,-.5,len(n)-.5),cmap='RdBu',vmin=-m,vmax=m,interpolation='nearest'); a.axvline(-1.2,color='0.3',lw=.6,ls=':'); a.axvline(1.2,color='0.3',lw=.6,ls=':'); a.set_xlabel('Hours from the predicted middle'); a.set_ylabel('Dip number (all campaigns)'); a.set_title(f"EPIC {e}, P = {s['P']:.4f} d: all {len(n)} dips",fontsize=8.5); c=fg.colorbar(im,ax=a); c.set_label('Change in brightness (ppt)'); fg.tight_layout(); p=OUT+f'{e}_{name}_dips.png'; fg.savefig(p,dpi=200); plt.close(fg); return p
def folded(e,sig,names):
    d=pd.read_csv(OUT+f'{e}.csv'); apply_figure_style(); fg,ax=plt.subplots(1,len(sig),figsize=(3.5 if len(sig)==1 else 7.2,2.7),squeeze=False,sharey=True); cam=sorted(d.campaign.unique()); mk=dict(zip(cam,('o','s','^','D'))); col=dict(zip(cam,('#1F5FA8','#C8641B','#4B8B5A','#7A4FA0')))
    for k,s in enumerate(sig):
        a=ax[0,k]; ph=d[f'phase_d_{k+1}'].values*24; oth=np.zeros(len(d),bool)
        for j,q in enumerate(sig):
            if j!=k: oth|=np.abs(d[f'phase_d_{j+1}'])<0.5*q['dur']+.012
        win=max(4.,s['dur']*24*2.6); i=(np.abs(ph)<win)&~oth; f=OUT+f'{e}_{k+1}_own_fit.json'; b=json.load(open(f))['best']; g=np.linspace(-win,win,500); m=(F.model(b[0]+g/24,b[1],b[0],np.exp(b[2]),b[3],b[4],2*np.sqrt(b[5])*b[6],np.sqrt(b[5])*(1-2*b[6]))-1)*1e3
        for c in cam: j=i&(d.campaign.values==c); a.plot(ph[j],(d.flux.values[j]-1)*1e3,mk[c],ms=2.2,color=col[c],mew=0,alpha=.45,label=f'C{c}')
        e_=np.arange(-win-.25,win+.26,.5); w=1/d.error.values**2; dv=d.flux.values-1; i=i&(dv<3.2*d.error.values)&(dv>-(max(-m.min()/1e3,0)+5*d.error.values)); x=[];y=[];s_=[]
        for lo,hi in zip(e_[:-1],e_[1:]):
            j=i&(ph>=lo)&(ph<hi)
            if j.sum(): x.append(np.average(ph[j],weights=w[j]));y.append((np.average(d.flux.values[j],weights=w[j])-1)*1e3);s_.append(1e3/np.sqrt(w[j].sum()))
        a.errorbar(x,y,s_,fmt='o',ms=3.6,color='black',lw=.9,capsize=0,zorder=5,label='30 min means, 1σ'); a.plot(g,m,color='0.3',lw=1.1,zorder=4); a.set_xlim(-win,win); a.set_title(f"{names[k]}  P = {s['P']:.4f} d",fontsize=8); a.set_xlabel('Hours from mid-transit')
    dm=max(-m.min(),max(s['depth'] for s in sig)*1e3); sd=np.median(d.error)*1e3; ax[0,0].set_ylim(-(dm+3.5*sd),3.5*sd); ax[0,0].set_ylabel('Change in brightness (ppt)'); h,l=ax[0,0].get_legend_handles_labels(); fg.legend(h,l,loc='lower center',ncols=5,fontsize=7,bbox_to_anchor=(.5,-.01)); fg.tight_layout(rect=(0,.07,1,.93)); fg.suptitle(f'EPIC {e}: own K2 pixel photometry, folded',x=.01,ha='left',fontsize=9,y=.99); p=OUT+f'{e}_folded.png'; fg.savefig(p,dpi=220)
    try: check_figure(fg,p,final_width_in=3.5 if len(sig)==1 else 7.2,min_pt=6,pictures=False)
    except Exception as z: print('check:',z)
    plt.close(fg); return p
if __name__=='__main__':
    L=[l.split() for l in open('/home/claude/marion/k2e/data/groups.txt') if l.strip()]
    for a in sys.argv[1:]:
        e=int(a); sig=top.signals(e,[float(l[2]) for l in L if int(l[1])==e]); names=[f'signal {i+1}' for i in range(len(sig))]
        for k in range(len(sig)): print(fig(e,k,sig,f"{sig[k]['P']:.2f}d"),flush=True)
        print(folded(e,sig,names),flush=True)
