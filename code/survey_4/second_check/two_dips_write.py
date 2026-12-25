"""verdicts.csv from the printed measurements (out/meas_*.pkl, alike_*.pkl) and the texts written after looking at every dip"""
from base import *
import csv
def f(x): return round(x*1e6)
T={
1001:('STANDS',7.2,'on the star: 0.6" (p 0.17) and 1.0" (p 0.09) from it; loss star-shaped and the same in apertures of 1.5 to 4.2 px','1: 2319.71, same depth and length, one series with P 36.55 d; also one short single dip at 3442.67 (676 ppm, 1.5-2 h)','clean dips with a floor in four curves and in the raw light at equal pointing; none of 72 other stars dims with it; depths 2.0 sigma apart; the third dip at 2319.71 fits P 36.55 d (31 cycles)'),
1002:('FALLS',3.2,'nothing to place','7 of 3.5 sigma or more, none seen in all curves','no dip at either time in any of the four curves'),
1003:('STANDS',10.3,'on the star: 0.3" (p 0.66) and 0.1" (p 0.78) from it; loss star-shaped','0 of this strength; a weaker series of P 15.4625 d (about 190 ppm, 9 sigma in all curves)','two clean flat dips of equal depth and length (difference 0.3 sigma) in four curves and in the raw light at equal pointing'),
1004:('FALLS',4.8,'nothing to place','1','no dip in own light or K2SFF; the C6 time is a glitch of the whole campaign (2403.71: 10 of 56 other stars dip above 3 sigma); in C17 only EVEREST shows something (3.9 sigma)'),
1005:('DOUBTFUL',9.5,'C16: on the star (0.5", p 0.38); C5: loss depends on the aperture (-204+-166 ppm at 2.0 px, 494+-48 at 4.2 px)','0 of this strength, but C5 light is restless up to 2314','the C16 dip is clean (box of 9-10 h), the C5 event is not a transit: it drops at once by about 1000 ppm 6 h before the listed time, recovers slowly and lasts about 15 h; halves differ by 5.4 sigma; so the two are not alike'),
1006:('FALLS',2.5,'nothing to place','10 of 3.5 sigma or more','seen only by EVEREST (5.6 and 3.2 sigma); own light 19+-43 and 3+-31 ppm and K2SFF show nothing'),
1007:('FALLS',5.5,'not measurable (overflowing star, weak events)','4 of 3.7 sigma or more','C18 is a downward jump at 3449.27 without a clean end (step fits better than a dip, chi2 81 against 41), C16 a weak hollow of 4.6 sigma (3.0 against the noise near by) with only 2.9 in K2SFF'),
1008:('FALLS',2.5,'nothing to place','5 of 3.5 sigma or more','seen only by EVEREST (3.2 and 3.9 sigma); own light -108+-172 and 191+-137 ppm, K2SFF nothing'),
1009:('STANDS',7.2,'on the star: 0.7" (p 0.52) and 1.7" (p 0.30) from it; loss star-shaped','0','two clean dips of equal depth, length and shape (depths 1.4 sigma apart) in four curves and in the raw light at equal pointing; no other star dims'),
1010:('FALLS',2.5,'nothing to place','3 of 3.5 sigma or more','no dip in own light (1.3 and 0.9 sigma) or K2SFF; EVEREST alone has 4.0 sigma in C2 and only 1.1 in C15'),
1011:('STANDS',7.0,'on the star or within its overflow: 259+-68 ppm lost in the full columns in C5; the two faint catalogue neighbours lose nothing (2+-3 and -2+-4 e/s, 123 needed)','0','three dips of 299+-36, 293+-45, 321+-44 ppm and the same box of about 7 h; also in the raw light at equal pointing (312+-60, 270+-64, 278+-69 ppm); times fit one clock of P 91.93 d; K2SFF has no data at the C16 dip'),
1012:('FALLS',6.2,'nothing to place','0','no dip at either time in any curve (19+-97 and -50+-80 ppm)'),
1013:('FALLS',2.5,'nothing to place','5 of 3.5 sigma or more','no dip at either time in any curve; the C2 time lies at a data gap'),
1014:('FALLS',5.5,'not measurable','2 of 3.5 sigma or more, one equal in all curves at 2388.92 (104 ppm)','too weak: C6 3.5 sigma among wiggles of the same size; the C17 dip is missing in the pointing-fit curve (-12+-48), in K2SFF (-19+-29) and in the raw light at equal pointing (10+-55 ppm)'),
1015:('FALLS',2.5,'nothing to place','11 of 3.5 sigma or more','no dip at either time in any curve (44+-39 and 14+-40 ppm)'),
1016:('STANDS',5.2,'on the star, not on the Kp 14.6 star 9" away (loss there 3+-3 and 0+-4 e/s, at the target 71+-9 and 44+-7); offsets 1.2" (p 0.10) and 2.3" (p 0.04), both away from that neighbour','no other of this length; 11 shorter ones (2 h, 580 ppm) of another series, P 14.309 d','two clean dips of equal depth and length (difference 0.8 sigma) in four curves and in the raw light at equal pointing'),
1017:('FALLS',2.5,'nothing to place','10 of 3.5 sigma or more','no dip in C5 (-76+-46 ppm); 2.3 sigma in C18, seen only by EVEREST (4.4)'),
1018:('STANDS',12.5,'on the star (overflowing): 702+-77 and 605+-103 ppm lost in its full columns; the Kp 14.0 neighbour loses -215+-224 and 122+-260 e/s, 1917 and 1688 needed','3 deeper dips of other lengths (2309.02: 1500 ppm; 2353.91 and 3438.08: 5000 ppm, 17 h) and a weaker series of P 15.572 d (350 ppm); none like the pair','two flat dips with sharp edges, equal in depth and length (difference 0.5 sigma), in all curves and in the raw light at equal pointing; the star has several sets of clean dips'),
1019:('STANDS',6.2,'C18: on the star (0.2", p 0.83); C16: loss found in the target aperture (86+-17 and 94+-16 e/s), nothing significant in that of the brighter neighbour, but the image fit is spoiled by two brighter stars 20" to 30" away','0','three dips of 577+-114, 631+-109, 626+-79 ppm, alike in length and shape, times on one clock of P 50.33 d; EVEREST 5.4, 5.8, 7.2 sigma; K2SFF weaker (2.1, 5.5, 3.3)'),
1020:('STANDS',6.8,'on the star: 0.5" (p 0.05) and 0.1" (p 0.91) from it','0','two deep clean dips of equal depth, length and shape (difference 0.6 sigma) in four curves and in the raw light at equal pointing; middle of the C5 dip is 0.5 h later than listed'),
1021:('FALLS',2.5,'nothing to place','7 of 3.5 sigma or more','C16 not there (65+-52 ppm; EVEREST alone has 479), C18 only 3.4 sigma in own light and 2.3 in K2SFF'),
1022:('FALLS',2.5,'nothing to place','11 of 3.5 sigma or more','no dip at either time; at the C5 time 8 of 66 other stars dip above 3 sigma; EVEREST has no usable data at the C16 time'),
1023:('FALLS',4.5,'nothing to place','4 of 3.5 sigma or more','C16 time is 0.7 d after the start, between two brightenings of the whole image (3262.8 and 3263.26), and the dip goes away with the pixel correction; C18 only 1.9 sigma'),
1024:('FALLS',9.8,'nothing to place','6 of 3.5 sigma or more','no dip at either time in own light or K2SFF (33+-103 and 82+-145 ppm)'),
1025:('STANDS',3.2,'on the star: 0.2" (p 0.86) and 0.5" (p 0.67) from it','0','two deep dips of equal depth (0.7 sigma apart) and length in four curves and in the raw light at equal pointing; the shape is close to a V, so a star as the cause is not excluded by this test'),
}
rows=[]
for l in LINES:
    m=pickle.load(open(f'{B}out/meas_{l.id}.pkl','rb')); v=T[l.id]
    def each(k):
        o=[]
        for x in l.tt:
            r=m['per'][x][1].get(k); o.append((r['d'],r['e']) if r else (np.nan,np.nan))
        return np.array(o)
    def tog(a): k=np.isfinite(a[:,0]); a=a[k]; w=1/a[:,1]**2; return ((a[:,0]*w).sum()/w.sum(),w.sum()**-.5) if len(a) else (np.nan,np.nan)
    p=each('PLD'); d,e=tog(p); ev=tog(each('EVE')); sf=tog(each('SFF')); z=p[:,0]/p[:,1]; eve=each('EVE'); sff=each('SFF')
    rows.append(dict(id=l.id,epic=l.e,verdict=v[0],sigma_own=f'{d/e:.1f}',sigma_each='/'.join(f'{a:.1f}' for a in z),depth_ppm=f(d),depth_err_ppm=f(e),sigma_everest=f'{ev[0]/ev[1]:.1f}',sigma_k2sff=f'{sf[0]/sf[1]:.1f}',length_h=v[1],place=v[2],other_dips=v[3],reason=v[4]))
    print(l.id,l.e,v[0],f'{d/e:.1f}',rows[-1]['sigma_each'],f'{f(d)}+-{f(e)}','EVE','/'.join('-' if not np.isfinite(a) else f'{a:.1f}' for a in eve[:,0]/eve[:,1]),rows[-1]['sigma_everest'],'SFF','/'.join('-' if not np.isfinite(a) else f'{a:.1f}' for a in sff[:,0]/sff[:,1]),rows[-1]['sigma_k2sff'],'T',v[1])
with open(B+'verdicts.csv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(rows[0]),quoting=csv.QUOTE_MINIMAL); w.writeheader(); w.writerows(rows)
c=pd.read_csv(B+'verdicts.csv'); print(c.shape,c.verdict.value_counts().to_dict(),list(c.columns))
