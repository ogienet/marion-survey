"""bright observed stars (Kp 8.5-11.8) on the same detector channel as a list star: headers only.  usage: nearbright.py campaign epic [n]"""
from nearby import *
c=int(sys.argv[1]); e0=int(sys.argv[2]); s=f'{e0:09d}'; h0=head(e0,c); F=subs(c,s[:4]); L=[]
f0=int(s[4:6]); F=sorted(F,key=lambda f:abs(int(f)-f0))
for f in F[:int(sys.argv[4]) if len(sys.argv)>4 else 12]: L+=folder(c,s[:4],f)
L=sorted(set(L)-{e0},key=lambda a:abs(a-e0))[:int(sys.argv[3]) if len(sys.argv)>3 else 400]
with ThreadPoolExecutor(8) as ex: H=list(ex.map(lambda a:head(a,c),L))
H=[h for h in H if np.isfinite(h[3])]; d=lambda h:np.hypot((h[3]-h0[3])*np.cos(np.radians(h0[4])),h[4]-h0[4]); print(h0,len(L),'files',len(H),'headers')
def f(x):
    try: return float(x)
    except Exception: return 99.
B_=sorted([h for h in H if 8.0<f(h[2])<12.0 and h[1]==h0[1]],key=d); print('same channel:'); [print('  ',h[0],'Kp',h[2],'%.2f deg'%d(h),'%.1f MB'%(h[5]/1e6)) for h in B_[:20]]
B_=sorted([h for h in H if 8.0<f(h[2])<11.5 and h[1]!=h0[1]],key=d); print('other channels:'); [print('  ',h[0],'ch',h[1],'Kp',h[2],'%.2f deg'%d(h),'%.1f MB'%(h[5]/1e6)) for h in B_[:12]]
