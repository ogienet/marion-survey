import sys; from run import *
PA=json.load(open(B+'picks_all.json'))
for no in [int(a) for a in sys.argv[1].split(',')]:
    tic=str(int(LIST[LIST.no==no].tic.iloc[0])); res=[]
    for kn,mf in ((1.5,5),(1.0,5),(0.7,0),(0.7,5),(0.5,5),(0.4,3)):
        try: o,_=analyse(no,secs=PA.get(tic),plot=False,knots=kn,maxf=mf); res.append('%.1f/%d: %.0f+-%.0f=%.1fs(oth %.1f)'%(kn,mf,o['depth'],o['err'],o['sigma'],o['deepest_other_sigma']))
        except Exception as ex: res.append('ERR '+repr(ex)[:40])
    print('L%02d'%no,' | '.join(res),flush=True)
