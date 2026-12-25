"""list D: place of the lost light along the rows (perpendicular to the overflow): shift of the light centre X over the star's columns during the dips, the telescope's motion taken from other bright stars.
offset = -shift/depth in pixels (0 = on the star's own light centre).  Settings chosen by the scatter of boxes away from the dips."""
import cen3
from cen3 import *
import cen902
JOB={901:(220709978,8,[2566.066,2581.453,2596.840,2612.227,2627.614],4.2,415e-6,[220708401,220709430,220713029,220703606,220716995,220712266,220710598,220710320,220713255,220709838]),
     9031:(234541521,111,[2836.291],5.0,3300e-6,[234550163,234528067,234576833,234582700,234548139,236306411,236320208,236385674]),9032:(234541521,112,[2877.650],5.0,3400e-6,[234550163,234528067,234576833,234582700,234548139,236306411,236320208,236385674]),
     904:(212087708,16,[3268.368,3313.313],3.0,150e-6,[212091090,212084055,212086639,212089069,212091132])}
OUT={}
for key in [int(x) for x in sys.argv[1:]] or list(JOB):
    e_,c,td,H,dep,st=JOB[key]; o=load_tpf(e_,c); roll_pos(o); G=gaia_px(o,e_,EPOCH[c]); g=o.g0; cad=o.cad[g]; t=o.t[g]; sc=satcols(o); j=np.arange(max(0,sc.min()-2),min(o.img.shape[1],sc.max()+3)); rows=o.val; C_=np.nansum(np.where(rows,o.g,0),1)[:,j]; X=(C_*j).sum(1)/C_.sum(1); y=X[g]-np.median(X[g]); near=np.min(np.abs(t[:,None]-np.array(td)[None]),1); use=[]
    for k in st:
        try: Z,q2,ok_=buildq(c,[k],cad,5,2,3)
        except Exception as ex: print('  ',k,type(ex).__name__); continue
        if ok_.mean()>.95 and ok_[near<.25].mean()>.85: use.append(k)
        else: print('   left out',k,round(float(ok_.mean()),3),round(float(ok_[near<.25].mean()),2))
    best=[]
    for n1,n2,nq in ((8,3,20),(15,3,60),(20,4,150),(20,5,250)):
        Z,q2,ok_=buildq(c,use,cad,n1,n2,nq)
        for dt in (1.0,2.0):
            S=spline_basis(t,dt)
            for l1,l2 in ((1e-4,1e-3),(1e-3,1e-2),(1e-2,1e-1)):
                A,pen=solve(t,y,S,Z,q2,l1,l2,None); gd,sg,_=pld.clip(np.where(ok_,y,0),A,pen,6.0); gd|=near<.2; gd&=ok_; l,v=boxr(t,y,A,pen,gd,H); m=np.isfinite(v)&(np.min(np.abs(l.tc[:,None]-np.array(td)[None]),1)>H/24+.05)
                if m.sum()<200: continue
                w=v[m]; s1=float(np.std(w[np.abs(w-np.median(w))<4*1.4826*np.median(np.abs(w-np.median(w)))])); best.append((s1,Z.shape[1],q2.shape[1],dt,l1,[float(v[int(round((x-l.tc[0])/l.step))]) for x in td]))
    best.sort(key=lambda a:a[0]); b=best[0]; off=np.array([-x/dep for x in b[5]]); er=b[0]/dep; k=np.isfinite(off); print(f"{key} C{c}: {len(use)} stars, {b[1]}+{b[2]} terms dt{b[3]} l{b[4]:g}: shift of X in the dips "+' '.join(f'{x*1e6:+.0f}' for x in b[5])+f" +-{b[0]*1e6:.0f}e-6 px -> offset (px) "+' '.join(f'{x:+.2f}' for x in off)+f" +-{er:.2f}; mean {off[k].mean():+.3f}+-{er/np.sqrt(k.sum()):.3f} px = {off[k].mean()*3.98:+.2f}+-{er/np.sqrt(k.sum())*3.98:.2f} arcsec; next settings "+' ; '.join(' '.join(f'{-x/dep:+.2f}' for x in a[5]) for a in best[1:4]),flush=True); OUT[key]=(off,er)
pickle.dump(OUT,open(B+'out/offx.pkl','wb'))
