"""list D: which catalogued stars could make the dips (needs an eclipse of 100% or less), and where they fall in the stamp and in my aperture"""
from twod import *
from place2 import EX
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,cl=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); dep=R['joint']['PLD'][0]
    for c in sorted(set(cl)):
        q=[q for q in pickle.load(open(f'{B}out/Q_{e}.pkl','rb')) if q.c==c][0]; o=load_tpf(e,c); roll_pos(o); ap=aperture(o,*CH[str(e)][str(c)]['cen'],q.r); G=gaia_px(o,e,EPOCH[c]); ny,nx=o.img.shape; F0=10**(-.4*G.phot_g_mean_mag[0]); sc=list(map(int,satcols(o))); print(f"#{no} {e} C{c} depth {dep*1e6:.0f}; aperture r{q.r} {int((ap>0).sum())} pixels, saturated columns {sc}; star at px {G.px[0]:.2f}/{G.py[0]:.2f}, stamp {nx}x{ny}")
        for i in range(1,len(G)):
            dm=G.phot_g_mean_mag[i]-G.phot_g_mean_mag[0]; need=dep/10**(-.4*dm)*1.0
            if need>1.3: continue
            x,y=G.px[i],G.py[i]; ins=-1<x<nx and -1<y<ny; j,k=int(round(y)),int(round(x)); a=ins and 0<=j<ny and 0<=k<nx and ap[j,k]>0
            print(f"     neighbour {G.sep[i]:5.1f}\" {dm:+.2f} mag at px {x:.1f}/{y:.1f} {'in the stamp' if ins else 'outside the stamp'}{', in the aperture' if a else ''}: would need an eclipse of {need*100:.1f}% (light all inside)")
