# habitable-zone limits of Kopparapu et al. 2013/2014 for a star of temperature Teff (Earth-mass planet)
C={'recent Venus':(1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15),'runaway greenhouse':(1.107,1.332e-4,1.580e-8,-8.308e-12,-1.931e-15),'maximum greenhouse':(.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16),'early Mars':(.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16)}
def lim(T): t=T-5780.; return {k:sum(c*t**i for i,c in enumerate(v)) for k,v in C.items()}
def zone(S,T):
    l=lim(T); return 'conservative' if l['maximum greenhouse']<=S<=l['runaway greenhouse'] else 'optimistic' if l['early Mars']<=S<=l['recent Venus'] else ''
if __name__=='__main__':
    for n,S,T in (('EPIC 212609826',.72,3158),('EPIC 212609826',.79,3158),('EPIC 211904757',1.09,3500),('EPIC 211904757',1.2,3500),('TIC 118391363 25.9 d',1.04,3480),('EPIC 212792259 13.8 d',1.37,3300),('TIC 421939803',.78,3350),('TIC 319259160',.68,3478),('EPIC 248818307',1.31,3300)): print(n,S,zone(S,T),{k:round(v,3) for k,v in lim(T).items()})
