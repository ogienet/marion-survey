import json,glob
B='/home/claude/skeptic/k2r/'; R={}
for f in sorted(glob.glob(B+'out/choice_*.json')): R.update(json.load(open(f)))
json.dump(R,open(B+'out/choice.json','w')); print(len(R),'stars with a blind choice')
