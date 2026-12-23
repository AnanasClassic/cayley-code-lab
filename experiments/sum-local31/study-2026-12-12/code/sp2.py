from launch import make
from pathlib import Path
import json
names=[a['id']for a in json.loads(Path('spdev.json').read_text())]
modes=[f'td-{b}-0-{s}-0-13-50-2048' for b in (60,75,100)for s in (72,160,320)]
modes+=['td-75-0-72-0-13-50-128','td-75-0-72-0-13-50-512','td-75-0-72-0-13-50-8192','td-75-0-72-0-13-50-512-8','td-75-0-72-0-13-50-512-1','td-75-0-72-0-10-50-2048','ta-75-0-72-0-13-50-2048','td-0-0-72-0-13-50-2048','i-1-8-0-0','i-4-10-0-0','i-4-8-1-24','i-10-10-1-32','i-25-10-0-24']
make('sptwo',names,range(76112121,76112124),modes,2,8714138)
