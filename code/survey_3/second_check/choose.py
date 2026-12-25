"""choose aperture and trend model per star and campaign, blind to the claims: smallest scatter of single-event depths outside the claimed dips"""
from analyse import *
PROT={247230044:[0.21189]}   # fast variables of this list (rot_p.py, fastw.py)
FAST={246645815,210814335,204210698,205072354}   # wave period close to the listed clock: no harmonics (they would take the dip with them), short spline steps instead
def scat(L,sigs):
    m=(L.D>0.6*L.full)&~in_dips(L.tc,sigs,0.05); d=-(L.N/np.maximum(L.D,1e-9))[m]
    if m.sum()<50: return 9e9,9e9   # FIX: a trend that swallows most of the dip leaves nothing to measure; nan used to be sorted first and was taken as the best model
    return 1.4826*np.median(np.abs(d-np.median(d))),np.std(d)
if __name__=='__main__':
    T=time.time(); R={}
    want=[int(x) for x in sys.argv[1:]] or list(LIST.epic.unique()); FN=f'{B}out/choice_{want[0]}.json'
    for e in want:
        e=int(e); rows=LIST[LIST.epic==e]; cs=camps(rows.iloc[0]); sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows.itertuples()]; dur=float(np.median([s[2] for s in sigs]))
        R[str(e)]={}
        for c in cs:
            o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; im=np.where(o.val,o.img,0)
            px,py=G.px[0],G.py[0]; rr=2.0
            cx,cy=px,py
            for _ in range(3):
                w=np.where((xx-cx)**2+(yy-cy)**2<=rr**2,np.clip(im,0,None),0); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
            g=o.g0; t=o.t[g]; P=PROT.get(e,[]); res=[]
            dts=[0.5,0.75,1.0,1.5] if dur<4.5/24 else [1.0,1.5,2.0,3.0]; opts=[(d,[]) for d in dts]
            if P: opts=[(d,P) for d in (0.5,1.0,1.5)]+[(0.2,[]),(0.3,[]),(0.3,P)]
            if e in FAST: opts=[(0.15,[]),(0.2,[]),(0.3,[]),(0.5,[])]
            aps=(1.2,1.45,1.7,2.1,2.6,3.2,4.0,5.0)+((102.1,102.6,103.2,104.0,105.0) if len(satcols(o)) else ())
            d0,p0=opts[1]
            AA=design(t,d0,o.s[g],o.b[g],5.0,4,p0); ra=[]
            for r in aps:
                ap=aperture(o,cx,cy,r)
                if ap.sum()<3: continue
                y=np.nansum(o.g[g]*ap,axis=(1,2)); L=prep(t,y,AA,dur); s=scat(L,sigs); ra.append((s[0],r,int(ap.sum()),L.med,L.sg,L.nclip))
            ra.sort(); r=ra[0][1]; ap=aperture(o,cx,cy,r); y=np.nansum(o.g[g]*ap,axis=(1,2))
            def one(d,p,win,deg):
                L=prep(t,y,design(t,d,o.s[g],o.b[g],win,deg,p),dur); s=scat(L,sigs); res.append((s[0],s[1],d,bool(p),win,deg,L.sg,L.nclip,L.Q.shape[1]))
            for d,p in opts: one(d,p,5.0,4)
            res.sort(key=lambda a:a[0]); b=res[0]
            for win,deg in ((3.0,3),(8.0,5),(3.0,5)): one(b[2],P if b[3] else [],win,deg)
            res.sort(key=lambda a:a[0]); b=res[0]
            R[str(e)][str(c)]=dict(cen=[float(cx),float(cy)],r=float(r),npix=int(ap.sum()),dt=b[2],prots=P if b[3] else [],win=b[4],deg=b[5],scat=float(b[0]),rms=float(b[1]),pt=float(b[6]),flux=float(ra[0][3]),shift=[float(cx-px),float(cy-py)])
            print(e,c,'cen %.2f %.2f (wcs %+.2f %+.2f)'%(cx,cy,cx-px,cy-py),'ap:',' '.join(f'r{a[1]}:{a[0]*1e6:.0f}' for a in ra),'| best trend dt%.2f harm%d win%.0f deg%d scat %.0f rms %.0f pt %.0f clip%d npar%d'%(b[2],b[3],b[4],b[5],b[0]*1e6,b[1]*1e6,b[6]*1e6,b[7],b[8]),'| worst %.0f'%(res[-1][0]*1e6),'t%.0f'%(time.time()-T),flush=True)
        json.dump(R,open(FN,'w'))
