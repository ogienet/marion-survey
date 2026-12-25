"""extra.json from the finished blind searches: unlisted clocks with z>=7, seen in K2SFF (z>=3.5), at least 3 dips, not a multiple of a listed one"""
import json,glob
B='/home/claude/skeptic/k2r/'; E={}
for f in glob.glob(B+'out/blind_*.json'):
    e=f.split('_')[-1][:-5]; v=[[b['P'],b['T0'],b['dh']/24] for b in json.load(open(f)) if b['match']=='unlisted' and b['z']>=7 and b['sffz']>=3.5 and b['n']>=3]
    if v: E[e]=v
json.dump(E,open(B+'out/extra.json','w'))
