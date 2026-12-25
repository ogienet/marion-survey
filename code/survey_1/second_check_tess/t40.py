from two import *
two(40,rival=12.6,rads=(2.6,3.2,4.0),NB=240); print('--- without S87'); two(40,rival=12.6,rads=(2.6,3.2,4.0),NB=240,skip=(87,)); print('--- lam .15'); two(40,rival=12.6,rads=(3.2,),NB=240,lam=0.15); print('--- lam .6'); two(40,rival=12.6,rads=(3.2,),NB=240,lam=0.6)
