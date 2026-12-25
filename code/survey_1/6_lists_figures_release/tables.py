# tables of the Marion Survey paper in Markdown, from final/marion.csv and final/larger.csv
import pandas as pd,numpy as np,math
def paren(v,e):
    """4.868470(16): value with the error of its last two (or one) digits"""
    if not e or e!=e: return f'{v}'
    n=max(0,-int(math.floor(math.log10(e)))+1); k=round(e*10**n)
    if k>=100: n-=1; k=round(e*10**n)
    if n>0 and k%10==0 and k>=30: n-=1; k=k//10
    return f'{v:.{n}f}({k})'
def width(r):
    if r.up>1: return f'{r.Rp:.1f} or more'
    return f'{r.Rp:.2f} +{r.up:.2f} −{r.lo:.2f}'
def light(s): return f'{s:.2f}' if s<2 else f'{s:.1f}' if s<9.95 else f'{s:.0f}'
def dist(ly): d=ly/3.26156; return f'{d:.1f}' if d<100 else f'{d:.0f}'
def deg(x,k=4): return f'{x:.{k}f}'.replace('-','−')
def pos(D): return ['| Name | Star | RA (°) | Dec (°) | Mag | Period (days) | Mid-transit (BJD − 2,450,000) | Dips |','| --- | --- | --- | --- | --- | --- | --- | --- |']+[f"| {r['name']} | {r.star} | {deg(r.ra)} | {deg(r.dec)} | {r.mag:.1f} | {paren(r.P,r.eP)} | {paren(r['T0']-2450000,r.eT0)} | {int(r.dips)} |" for _,r in D.iterrows()]
def star(D): return ['| Name | Distance (pc) | Star radius | Star mass | Star temp. (K) | Depth (%) | Length (h) | Planet width | Light | Evidence |','| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |']+[f"| {r['name']} | {dist(r.ly)} | {r.Rs:.2f} | {r.Ms:.2f} | {int(round(r.Teff,-1))} | {r.depth/1e4:.2f} | {r.dur:.1f} | {width(r)} | {light(r.sun)} | {r.strength} |" for _,r in D.iterrows()]
if __name__=='__main__':
    D=pd.read_csv('/home/claude/marion/final/marion.csv'); print('\n'.join(pos(D))); print(); print('\n'.join(star(D)))
