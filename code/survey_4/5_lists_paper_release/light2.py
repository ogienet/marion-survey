"""The light on a planet, worked out in a second way: from the brightness of the star in the infrared K band and the table of dwarf stars of Pecaut & Mamajek (2013)."""
import re,sys,numpy as np,pandas as pd; H='/home/claude/marion/'; sys.path.insert(0,H+'final'); import hz
def table():
    L=open(H+'known/raw/zen/24851371/data__EEM_dwarf_UBVIJHK_colors_Teff.txt',errors='replace').read().split('\n'); h=[l for l in L if l.startswith('#SpT')][0].lstrip('#').split(); rows=[l.split() for l in L if re.match(r'^[OBAFGKMLT]\d',l)]; i=h.index('logL'); k=h.index('M_Ks')
    def f(x):
        try: return float(re.sub(r'[:*]','',x))
        except ValueError: return np.nan
    T=np.array([[f(r[k]),f(r[i])] for r in rows if len(r)>max(i,k)]); T=T[np.isfinite(T).all(1)]; return T[np.argsort(T[:,0])]
T=table()
def two(K,d,R,Te,M,P):
    MK=K-5*np.log10(d/10); L1=R**2*(Te/5772)**4; L2=10**np.interp(MK,T[:,0],T[:,1]); a=(M*(P/365.25)**2)**(1/3); return MK,L1/a**2,L2/a**2
def kmag(e):
    for f in ('k2d','k2','k2b','k2c','k2e'):
        try: x=pd.read_parquet(H+f+'/data/sample_k2.parquet').drop_duplicates('epic').set_index('epic').loc[e]; return float(x.K)
        except (KeyError,FileNotFoundError): continue
if __name__=='__main__':
    r4=pd.concat([pd.read_csv(H+'final/marion_r4.csv'),pd.read_csv(H+'final/marion_g_r4.csv')])
    for _,r in r4.iterrows():
        e=int(r.star.split()[1]); MK,s1,s2=two(kmag(e),r.ly/3.26156,r.Rs,r.Teff,r.Ms,r.P); l=hz.lim(r.Teff); print(r['name'],round(r.P,2),'M_K',round(MK,2),'light',round(s1,3),'second',round(s2,3),'ratio',round(s2/s1,3),'|',hz.zone(s1,r.Teff),'|',hz.zone(s2,r.Teff),{k:round(v,3) for k,v in l.items()})
    print('Marion-4 b',two(kmag(211904757),79.426,.3411,3554.,.3239,26.67138))
