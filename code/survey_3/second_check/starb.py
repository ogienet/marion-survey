"""list B: kind of star, size of the body, longest transit for the claimed period and for the free length, and which period the length would point to"""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
from spec1 import star,tmax
for no in TIMES:
    e,c=EP[no]; s=star(e,c); R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); P=R['P']; T=[x['T'] for x in R['shape']['PLD']]; d=R['joint']['PLD'][0]; over=s['over']; kind='dwarf' if over<1.2 else ('evolved' if over<3 else 'giant'); 
    # for stars far above the dwarf line R from the temperature of the colour and the brightness, M ~1.1
    Rst=s['R1']*10**(0.2*over); M=s['M'] if over<1.2 else 1.1; aR=4.2083*(M*P**2)**(1/3)/Rst; tm=P*24/np.pi*np.arcsin(min(1,1/aR)); rp=109.1*Rst*np.sqrt(max(d,0)) if np.isfinite(d) else np.nan
    print(f"#{no} {e} G {s['G']:.1f} BP-RP {s['col']:.2f} M_G {s['MG']:.2f} ({over:+.2f} above the dwarf line: {kind}) plx {s['plx']:.2f} ruwe {s['ruwe']:.2f} R {Rst:.2f} M {M:.2f}; spacing {P:.2f} d: longest central transit {tm:.1f} h, measured {' '.join(f'{x:.1f}' for x in T)} h; size {rp:.1f} Earth radii")
