from lib import *
# is the brightest pixel cut off at the full well?  compare its highest values: a saturated pixel piles up at one level and its neighbour in the column takes the excess
for e,c in ((251282639,16),(211730024,16),(212744475,17),(201713915,1),(246001913,12),(220592745,8),(246124330,12),(247418783,13),(206119924,3)):
    o=load_tpf(e,c); f=np.where(np.isfinite(o.f[o.ok]),o.f[o.ok],0); y,x=np.unravel_index(np.argmax(f.max(0)),f.shape[1:]); p=np.sort(f[:,y,x])[::-1]; q=[f[:,yy,x] for yy in (y-1,y+1) if 0<=yy<f.shape[1]]; top=f[:,y,x]>np.percentile(f[:,y,x],98)
    print(e,c,'brightest pixel: max %.0f, 1%% %.0f, 5%% %.0f, 20%% %.0f, median %.0f; '%(p[0],p[len(p)//100],p[len(p)//20],p[len(p)//5],np.median(p)),'pixels above 1.5e5/1.7e5 at any time',int((f.max(0)>1.5e5).sum()),int((f.max(0)>1.7e5).sum()),'| neighbours along the column at its highest:',[int(np.median(a[top])) for a in q])
