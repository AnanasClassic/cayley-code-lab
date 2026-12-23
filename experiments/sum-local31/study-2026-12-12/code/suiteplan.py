from pathlib import Path
import json
D='b-3-0-5-5-19-1-1-100-50-4'
B='b-3-1-5-3-18-1-1-74-42-10'
J='j-2-1-2-48-3-0-4-4-19-1-0-100-50-4'
H='hit-h68_4_70-8-2-3-18-100-64-256-2048-135'
A='hit-log-8-2-3-18-100-64-128-2048-100'
R='hit-corr-8-2-3-18-100-64-256-2048-135'
T='t-1-10-20-100-50-3-0-5-5-19-1-1-100-50-4'
E='e-1-3-64-4-256-16-'+T
K='c-1-1-25-1-3-1-6-3-18-1-1-100-50-4'
U='u-1-5-50-0-4-0-128-1-3-0'
def suite(flags=29,depth=20,small=10,need=65,dense=D,walk=H,local=E):
    return '/'.join(map(str,('q',flags,depth,small,need,dense,walk,local)))
