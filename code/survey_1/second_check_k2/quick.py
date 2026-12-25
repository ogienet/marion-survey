"""stage 1: choose aperture blind to the claims (lowest scatter of single-event depths outside the claimed dips); print noise"""
from analyse import *
import pickle
def build(e,cs,sigs_all,dts=(0.75,),win=5.0,deg=4,aps=(1.3,1.7,2.1,2.6,3.2,4.0),dur=1.2/24):
    out={}
    for c in cs:
        o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c])
        yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; im=np.where(o.val,o.img,0)
        px,py=G.px[0],G.py[0]; w=np.where((xx-px)**2+(yy-py)**2<=4,np.clip(im,0,None),0); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
        g=o.g0; t=o.t[g]; dip=in_dips(t,sigs_all,0.02); res=[]
        for r in aps:
            ap=aperture(o,cx,cy,r)
            if ap.sum()<2: continue
            y=(o.g[g]*ap).sum((1,2)) if False else np.nansum(o.g[g]*ap,axis=(1,2))
            A=design(t,dts[0],o.s[g],o.b[g],win,deg)
            L=prep(t,y,A,dur,f'c{c}')
            # scatter of single-event depth outside claimed dips
            m=(L.D>0.6*L.full)&~in_dips(L.tc,sigs_all,0.05); d=-(L.N/np.maximum(L.D,1e-9))[m]
            sc=1.4826*np.median(np.abs(d-np.median(d))); res.append((sc,r,int(ap.sum()),L.sg,L.nclip,L.med,np.std(d)))
        res.sort(); out[c]=dict(best=res[0],all=res,cen=(cx,cy))
        print(e,c,'n',len(t),'cen %.2f %.2f'%(cx,cy),'| '+' ; '.join(f'r{a[1]} np{a[2]} sc{a[0]*1e6:.0f} rms{a[6]*1e6:.0f} pt{a[3]*1e6:.0f} clip{a[4]} F{a[5]:.0f}' for a in res),flush=True)
    return out
if __name__=='__main__':
    T=time.time(); R={}
    for e in LIST.epic.unique():
        rows=LIST[LIST.epic==e]; cs=camps(rows.iloc[0]); sig=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows.itertuples()]
        R[int(e)]=build(int(e),cs,sig); print('   %.0fs'%(time.time()-T),flush=True)
        json.dump({str(k):{str(c):dict(best=[float(x) for x in v['best']],cen=[float(x) for x in v['cen']]) for c,v in d.items()} for k,d in R.items()},open(B+'out/apertures.json','w'))
