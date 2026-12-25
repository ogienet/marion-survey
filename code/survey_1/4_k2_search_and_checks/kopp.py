# Kopparapu et al. (2014) habitable zone limits and planet properties
import numpy as np
C=dict(rv=(1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15),rg=(1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15),rg5=(1.188,1.433e-4,1.707e-8,-8.968e-12,-2.084e-15),mg=(0.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16),em=(0.32,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16))
def lim(T): x=np.clip(T,2600,7200)-5780; return {k:v[0]+v[1]*x+v[2]*x**2+v[3]*x**3+v[4]*x**4 for k,v in C.items()}
def insol(P,R,M,T): a=(P/365.25)**(2/3.)*M**(1/3.); L=R**2*(T/5772.)**4; return L/a**2,a,L
def zone(S,T):
    l=lim(T); return 'conservative HZ' if l['mg']<=S<=l['rg'] else ('optimistic HZ' if l['em']<=S<=l['rv'] else ('too hot' if S>l['rv'] else 'too cold'))
