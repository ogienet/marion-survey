from inject2 import *
import sys
PA=json.load(open(B+'picks_all.json'))
if sys.argv[1]=='58': go(58,n=13,rp=1.0,secs=PA['382526856'])
else: go(61,n=25,rp=1.0,secs=PA['17382436'])
