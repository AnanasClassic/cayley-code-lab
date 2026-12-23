from validate import *
for n in range(10):
    h='dev%03d'%n
    assert invoke(h,"sweep","sd-0-14-4-50-1",bases=80)==invoke(h,"expert","xd-0-14-4-50-1",bases=80)
    for m in ['xp','xr','xt','xu','xf','xs','xy','xz']:
        method=m+'-0-'+('9' if m in ('xs','xy','xz') else '13')+'-4-50-1'
        assert invoke(h,'expert',method,bases=75)==invoke(h,'expert_scalar',method,bases=75)
print('90 equal prefixes')
