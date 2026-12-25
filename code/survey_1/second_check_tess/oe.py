# odd against even dips of line 65 with other baselines, and line 63 with other lengths against its own shifted clocks
from run import *
PA=json.load(open(B+'picks_all.json'))
for kn,mf in ((1.2,5),(0.7,0),(0.45,5)):
    o,_=analyse(65,secs=PA['32092042'],plot=False,knots=kn,maxf=mf); print('L65 knots %.2f: %.0f+-%.0f = %.1f s; odd %.0f+-%.0f even %.0f+-%.0f = %.1f s apart; ap %s small %s psf %s'%(kn,o['depth'],o['err'],o['sigma'],o['odd'],o['odd_e'],o['even'],o['even_e'],o['odd_even_sigma'],o['depth_ap'],o['depth_smallap'],o['depth_psf']),flush=True)
for df in (0.5,0.65,0.8,1.0):
    o,_=analyse(63,plot=False,durf=df); print('L63 length %.2f h: %.0f+-%.0f = %.1f s, best within 0.03 d %.1f, deepest other %.1f (N=%d)'%(1.25*df,o['depth'],o['err'],o['sigma'],o['best_sigma'],o['deepest_other_sigma'],o['n_other']),flush=True)
