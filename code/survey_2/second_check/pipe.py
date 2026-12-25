"""standard pass, batch by batch: choose (blind aperture and trend) -> pass_n (own photometry, K2SFF, other clocks, odd/even, half phase, campaigns)"""
import sys, time, os, json, glob, csv
sys.path.insert(0,'/home/claude/skeptic/k2e/code'); import runner
O='/home/claude/skeptic/k2e/out/'
S=runner.stars(); done=set(); t0=time.time(); k=0
def ready():
    r=set()
    for f in glob.glob(O+'rot_*.json'):
        try: r|=set(json.load(open(f)))
        except Exception: pass
    return r
CHO={}
while len(done)<len(S) and time.time()-t0<900:
    r=ready(); have=[e for e in S if e in r and e not in done]
    if len(have)>=4 or (have and len(done)+len(have)==len(S)) or (have and time.time()-t0>200):
        have=have[:14]; runner.go('choose.py',have,f'choose{k}_')
        for f in glob.glob(O+'choice_*.json'): CHO.update(json.load(open(f)))
        json.dump(CHO,open(O+'choice.json','w'))
        runner.go('pass_n.py',[e for e in have if e in CHO],f'pass{k}_'); done|=set(have); k+=1
        print(k,len(done),'%.0f s'%(time.time()-t0),flush=True)
    else: time.sleep(1)
print('done',len(done),'missing',[e for e in S if e not in done])
