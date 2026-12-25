from lib import *
S=[]
for r in LIST.itertuples():
    if any(x[0]==r.epic for x in S): continue
    for c in camps(r):
        o=load_tpf(int(r.epic),c); im=np.where(o.val,o.img,np.nan); pk=np.nanmax(im); n=(im>9e4).sum(); cols=sorted(set(np.where(im>9e4)[1])) if n else []; mx=np.nanmax(o.f[o.ok]); edge=np.nanmax(np.r_[im[0],im[-1]])
        S.append((r.epic,c)); print(r.epic,c,'Kp',o.p['KEPMAG'],'stamp',im.shape,'peak pixel %.0f (max ever %.0f)'%(pk,mx),'pixels >9e4:',int(n),'in columns',[int(x) for x in cols],'brightest at top/bottom edge %.0f'%edge,'| good cadences',int(o.ok.sum()),flush=True)
