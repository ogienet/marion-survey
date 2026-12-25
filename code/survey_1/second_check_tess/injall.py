import json; from inject import *
PA=json.load(open(B+'picks_all.json'))
go(10,n=16,rp=1.0,secs=PA['61817631']); go(10,n=16,rp=0.8,secs=PA['61817631']); go(24,n=16,rp=1.0); go(24,n=16,rp=0.8)
