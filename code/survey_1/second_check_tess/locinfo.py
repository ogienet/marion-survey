import json,sys,os
for n in sys.argv[1].split(','):
    tag=sys.argv[2] if len(sys.argv)>2 else ''
    o=json.load(open('/home/claude/skeptic/tess/logs/L%02d%s.json'%(int(n),tag))); print('L%s sig %.1f off (%.1f,%.1f) err %.1f locsnr %.1f dq95 %.1f max %.1f target dq %.1f need %.4f'%(n,o['sigma'],o['off_x'],o['off_y'],o['offset_err'],o['loc_snr'],o['dq95'],o['dqmax'],o['target_dq'],o['target_need'])); print('  tshift',o.get('tshift')); print('  sec_off',o.get('sec_off'))
    for x in o['bright_nb'][:7]: print('     sep %.1f (%.1f,%.1f) T%.1f need %.3f dq %.1f'%(x['sep'],x['ox'],x['oy'],x['T'],x['need'],x['dq']))
