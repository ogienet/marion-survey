from analyse import *
from astropy.timeseries import LombScargle
ap=json.load(open(B+'out/apertures.json'))
fig,ax=plt.subplots(29,1,figsize=(16,58)); n=0
for e in LIST.epic.unique():
    rows=LIST[LIST.epic==e]; cs=camps(rows.iloc[0]); sig=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows.itertuples()]
    for c in cs:
        o=load_tpf(int(e),c); roll_pos(o); v=ap[str(e)][str(c)]; g=o.g0
        A=aperture(o,*v['cen'],2.0); y=np.nansum(o.g[g]*A,axis=(1,2)); y=y/np.median(y)-1; t=o.t[g]
        # joint: long trend + roll only, then LS of the residual+trend
        M=np.hstack([design(t,6.0,o.s[g],o.b[g],5.0,4)]); k,*_=np.linalg.lstsq(M,y,rcond=1e-8); r=y-M@k
        f=np.arange(1/20.,12,0.002); p=LombScargle(t,r).power(f); i=[]; pp=p.copy()
        for _ in range(4):
            j=pp.argmax(); i.append((1/f[j],pp[j])); pp[np.abs(f-f[j])<0.06]=0
        print(e,c,'Kp',o.p['KEPMAG'],'rms after 6-d trend+roll %.0f ppm'%(np.std(r)*1e6),'LS peaks:',' '.join(f'{a:.3f}d({b:.2f})' for a,b in i),flush=True)
        nT=spline_basis(t,6.0).shape[1]; yy=y-M[:,nT:]@k[nT:]
        a=ax[n]; a.plot(t,yy*1e3,'k.',ms=2); a.set_ylabel(f'{e}\nc{c} ppt',fontsize=8); a.set_xlim(t[0],t[-1]); lo,hi=np.percentile(yy*1e3,[0.3,99.5]); a.set_ylim(lo-0.15*(hi-lo),hi+0.15*(hi-lo)); n+=1
plt.tight_layout(); plt.savefig(B+'plots/raw_all.png',dpi=55)
