import numpy as np
JR=np.array([2,2,2,2,3,3,3,3,4,4,4,4]); JP=np.array([1,3,5,7,0,2,4,6,1,3,5,7])
def spread(v):
    v=v.astype('i8'); r=np.zeros_like(v)
    for i in range(16): r|=((v>>i)&1)<<(2*i)
    return r
def ang2pix_nest(order,ra,dec):
    ns=1<<order; z=np.sin(np.radians(np.asarray(dec,float))); za=np.abs(z); tt=(np.radians(np.asarray(ra,float))%(2*np.pi))*2/np.pi
    t1=ns*(0.5+tt); t2=ns*z*0.75; jp=np.floor(t1-t2).astype('i8'); jm=np.floor(t1+t2).astype('i8'); ifp=jp>>order; ifm=jm>>order
    fe=np.where(ifp==ifm,(ifp&3)+4,np.where(ifp<ifm,ifp&3,(ifm&3)+8)); ixe=jm&(ns-1); iye=ns-(jp&(ns-1))-1
    ntt=np.minimum(3,np.floor(tt).astype('i8')); tp=tt-ntt; tmp=ns*np.sqrt(3*(1-za)); a=np.minimum(ns-1,np.floor(tp*tmp).astype('i8')); b=np.minimum(ns-1,np.floor((1-tp)*tmp).astype('i8'))
    fp=np.where(z>=0,ntt,ntt+8); ixp=np.where(z>=0,ns-b-1,a); iyp=np.where(z>=0,ns-a-1,b)
    eq=za<=2/3.; f=np.where(eq,fe,fp); ix=np.where(eq,ixe,ixp); iy=np.where(eq,iye,iyp); return spread(ix)+(spread(iy)<<1)+(f<<(2*order))
