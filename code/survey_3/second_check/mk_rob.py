s=open('robust.py').read(); i=s.index('def ver_pld'); j=s.index('for no in '); open('robust_d.py','w').write('from twod import *\n'+s[i:j])
