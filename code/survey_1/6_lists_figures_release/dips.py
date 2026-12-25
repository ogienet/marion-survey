# next dips as seen from Earth, in UTC (light travel time taken out with astropy)
import pandas as pd,numpy as np,datetime as dt
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u
from astropy.utils import iers; iers.conf.auto_download=False
D=pd.read_csv('/home/claude/marion/final/marion.csv').set_index('name'); loc=EarthLocation.from_geocentric(0,0,0,unit=u.m)
def geo(bjd,ra,dec):
    c=SkyCoord(ra*u.deg,dec*u.deg); t=Time(bjd,format='jd',scale='tdb',location=loc)
    for _ in range(3): t=Time(bjd-t.light_travel_time(c,'barycentric').to(u.day).value,format='jd',scale='tdb',location=loc)
    return t.utc.datetime
def nxt(nm,k=3,start=dt.datetime(2026,12,25)):
    r=D.loc[nm]; j0=Time(start,scale='utc').tdb.jd; n0=int(np.ceil((j0-r['T0'])/r.P)); return [(geo(r['T0']+n*r.P,r.ra,r.dec),24*60*np.hypot(r.eT0,n*r.eP)) for n in range(n0,n0+k)]
def rnd(t): t=t+dt.timedelta(seconds=30); return t.replace(second=0,microsecond=0)
if __name__=='__main__':
    for nm in ('Marion-1 b','Marion-1 c','Marion-2 d','Marion-3 b','Marion-4 b','Marion-5 b','Marion-6 c','Marion-44 b'):
        r=D.loc[nm]; print(nm,r.star,round(r.P,5),[rnd(a).strftime('%b %d %H:%M') for a,_ in nxt(nm,4)],f'+-{nxt(nm,1)[0][1]:.0f} min',f'lasts {r.dur:.1f} h, {r.depth/1e4:.2f}%')
