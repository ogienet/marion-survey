from others import *
for i,x,c in ((1016,3395.84,17),(1003,2312.99,5),(1003,3294.30,16),(1005,2313.05,5),(1011,2319.67,5),(1011,3422.86,18),(1020,2344.18,5),(1025,3371.38,17),(1004,2403.69,6),(1022,2314.11,5)):
    l=line(i); tc,Z,ids,sc=zmap(c,l.dur); j=int(round((x-tc[0])/.02)); w=[(ids[k],round(float(Z[k][max(0,j-3):j+4].max()),1),f0(np.nanmax(Z[k][max(0,j-3):j+4])*sc[k])) for k in range(len(ids)) if ids[k]!=l.e and np.isfinite(Z[k][j]) and np.nanmax(Z[k][max(0,j-3):j+4])>3]
    print(i,c,x,'stars with a dip above 3 sigma (within 1.4 h):',w)
