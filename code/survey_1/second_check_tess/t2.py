import sys; from run import *
for no in [int(a) for a in sys.argv[1].split(',')]:
    for kn in (1.2,0.7,0.45,0.3):
        for mf in (5,10):
            o,_=analyse(no,plot=False,knots=kn,maxf=mf)
            print(no,'knots',kn,'maxf',mf,'depth %.0f white %.0f red %.2f sd %.2f err %.0f sig %.1f other %.1f half %.1f %ds'%(o['depth'],o['white'],o['redf'],o['sdf'],o['err'],o['sigma'],o['deepest_other_sigma'],o['half_sigma'],o['sec']),flush=True)
