"""519: is the brightness wave locked to the dip clock? 529, 512, 535, 516: dip length and shape against what a transit across this star can last; with a slow trend so that a short period is not eaten"""
import run_sig as rs
from run_sig import *
import pld, pickle
from astropy.timeseries import LombScargle
def star(e,c):
    o=load_tpf(e,c); G=gaia_px(o,e,EPOCH[c]); g=G.iloc[0]; col=g.phot_bp_mean_mag-g.phot_rp_mean_mag; MG=g.phot_g_mean_mag+5*np.log10(max(g.parallax,.1)/100)
    T=np.array([[0.82,1.00,1.00],[0.98,0.81,0.88],[1.10,0.78,0.82],[1.21,0.75,0.78],[1.34,0.71,0.73],[1.43,0.70,0.70],[1.53,0.67,0.67],[1.70,0.63,0.64],[1.84,0.59,0.59],[1.97,0.55,0.54],[2.09,0.50,0.50],[2.23,0.45,0.44],[2.39,0.42,0.40],[2.50,0.36,0.37],[2.78,0.30,0.27],[3.0,0.26,0.22],[3.35,0.196,0.162]])
    MGs=np.array([4.7,5.55,5.92,6.26,6.65,6.96,7.24,7.72,8.2,8.5,8.8,9.3,9.8,10.2,11.1,11.9,13.5]); R1,M1=np.interp(col,T[:,0],T[:,1]),np.interp(col,T[:,0],T[:,2]); MG0=np.interp(col,T[:,0],MGs); R=R1*10**(-0.2*(MG-MG0)); return dict(G=float(g.phot_g_mean_mag),col=float(col),MG=float(MG),R=float(np.clip(R,0.6*R1,2*R1)),R1=float(R1),M=float(M1),ruwe=float(g.ruwe),plx=float(g.parallax),over=float(MG0-MG))
def tmax(P,s,k=0.0): a=4.2083*(s['M']*P**2)**(1/3)/s['R']; return P*24/np.pi*np.arcsin(min(1,(1+k)/a))
if __name__=='__main__':
    out={}
    for r in LIST.itertuples():
        s=star(int(r.epic),camps(r)[0]); f=f'{B}out/t{r.no}.pkl'; t=pickle.load(open(f,'rb')) if os.path.exists(f) else None; tm=tmax(r.period_d,s); sh=t['shape'] if t else dict(best=(0,0,0),Tlo=0,Thi=0); d=t['pld']['d'] if t else np.nan; rp=109.1*s['R']*np.sqrt(max(d,0)); out[r.no]=dict(s,tmax=tm,rp=rp)
        print(f"#{r.no} {r.epic} G {s['G']:.2f} BP-RP {s['col']:.2f} M_G {s['MG']:.2f} ({s['over']:+.2f} mag above the dwarf line) R {s['R']:.2f} M {s['M']:.2f} ruwe {s['ruwe']:.2f} | P {r.period_d} listed {r.dur_h} h; longest central transit {tm:.1f} h; my trapezoid {sh['best'][1]*24:.1f} h flat {sh['best'][2]:.1f} (range {sh['Tlo']*24:.1f}-{sh['Thi']*24:.1f}); size {rp:.1f} Earth radii",flush=True)
    pickle.dump(out,open(B+'out/stars.pkl','wb'))
