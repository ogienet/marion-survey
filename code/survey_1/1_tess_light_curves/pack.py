# pack cleaned sector files into small transfer files (per-star step size, one-byte noise code)
import numpy as np, os, sys, glob, time
def pack(s,src,dst):
    m=np.load(src+f's{s:03d}_meta.npz'); r=np.load(src+f's{s:03d}_res.npy'); g=np.load(src+f's{s:03d}_sig.npy').astype('f4'); off=m['off']; n=m['n']
    med=np.array([np.median(g[a:b][g[a:b]>0]) if (g[a:b]>0).any() else 1. for a,b in zip(off[:-1],off[1:])]); step=np.maximum(2e-5,med/12).astype('f4')
    q=np.clip(np.rint(r*2e-5/np.repeat(step,n)),-32767,32767).astype('<i2'); q[g<=0]=0
    code=np.where(g>0,np.clip(1+np.rint(40*np.log10(np.maximum(g,1e-9)/5e-5)),1,255),0).astype('u1'); b=q.view('u1').reshape(-1,2)
    t=dst+f'.tmp_s{s:03d}.npz'; np.savez_compressed(t,lo=b[:,0],hi=b[:,1],code=code,tid=m['tid'],t0=m['t0'],dt=m['dt'],n=n,off=off,cc=m['cc'],crowd=m['crowd'].astype('f4'),tmag=m['tmag'].astype('f4'),step=step,info=m['info'].astype('f4')); os.replace(t,dst+f's{s:03d}.npz'); return os.path.getsize(dst+f's{s:03d}.npz')
def unpack(p):
    z=np.load(p); b=np.empty((len(z['lo']),2),'u1'); b[:,0]=z['lo']; b[:,1]=z['hi']; q=b.view('<i2')[:,0]; c=z['code']; sig=np.where(c>0,5e-5*10**((c.astype('f4')-1)/40),0).astype('f4')
    return dict(q=q,sig=sig,**{k:z[k] for k in ('tid','t0','dt','n','off','cc','crowd','tmag','step','info')})
if __name__=='__main__':
    src,dst=sys.argv[1],sys.argv[2]; os.makedirs(dst,exist_ok=True); idle=0
    while idle<int(sys.argv[3]):
        new=[int(os.path.basename(f)[1:4]) for f in glob.glob(src+'s*_sig.npy') if time.time()-os.path.getmtime(f)>4 and not os.path.exists(dst+os.path.basename(f)[:4]+'.npz')]
        for s in sorted(new,reverse=True): print(s,pack(s,src,dst),flush=True)
        idle=0 if new else idle+1; time.sleep(10 if not new else 0)
