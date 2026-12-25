import sys; sys.path[:0]=['/home/claude/marion/k2e/code','/home/claude/marion/k2e/pkg','/home/claude/marion/k2/code','/home/claude/marion/k2/pkg']
import vetfast as VF, vetall as VA, os
VF.OUT='/home/claude/marion/sib/vet_all.csv'; VF.V.O='/home/claude/marion/sib/vp_all/'; print(VF.W)
Q=VA.load(VF.W+'out/all.pkl')
VF.star(211711685,Q,extra=[(49.84319,3270.7716,6.0/24,.00019,(5,16,18),11.),(981.3120,2312.9862,9.6/24,.00068,(5,16),20.),(15.4625,2310.87,3.2/24,.00020,(5,16,18),14.)])
