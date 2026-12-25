"""is the place of line 955 robust?  other pixel radii, and first/second half of the dips"""
import cen, io, contextlib, re
from vl import *
S=Star(201542987)
for rad in (2.2,2.8,3.6,4.6):
    b=io.StringIO()
    with contextlib.redirect_stdout(b): cen.run(201542987,S,only=[955],rad=rad)
    print('radius',rad,b.getvalue().split('| C1')[0][:200],'|',re.findall(r'\[5.0.*?\]',b.getvalue()))
o_=cen.events
for nm,sel in (('dips 1,3,5,7',lambda k:k%2==0),('dips 2,4,6,8',lambda k:k%2==1),('first four',lambda k:k<4),('last four',lambda k:k>=4)):
    def ev2(P,T0,a,b,sel=sel):
        k,t=o_(P,T0,a,b)
        if abs(P-9.9779)<.01: m=sel(k-k.min()); return k[m],t[m]
        return k,t
    cen.events=ev2; b=io.StringIO()
    with contextlib.redirect_stdout(b): cen.run(201542987,S,only=[955])
    print(nm,b.getvalue()[:190],'|',re.findall(r'\[5.0.*?\]',b.getvalue()))
cen.events=o_
cen.run(201542987,S,only=[955])
