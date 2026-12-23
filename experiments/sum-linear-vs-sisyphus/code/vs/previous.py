"""Extract only the old measurements and check against historical.csv."""
import tarfile,gzip,sys,csv,json,hashlib
from pathlib import Path
def extract(folder):
    rows=list(csv.DictReader(open('historical.csv')))
    for server in ['bench','common']:
        with tarfile.open(Path(folder)/(server+'.tar')) as tar:
            names=set(tar.getnames())
            for row in rows:
                if row['server']!=server:continue
                name='results/{id}_{seed}_{method}.json.gz'.format(**row)
                assert name in names
                blob=tar.extractfile(name).read()
                d=json.loads(gzip.decompress(blob))
                assert d['method']==row['method'] and d['id']==row['id'] and d['seed']==int(row['seed'])
                h=Path('H',d['id']).read_bytes()
                assert hashlib.sha256(h).hexdigest()==d['sha']
                assert d['seconds']==600
                for k in row:
                    if k.startswith('w'):
                        assert int(row[k])==min(w for t,w,x in d['events'] if t<=int(k[1:]))
                Path('previous',Path(name).name).write_bytes(blob)
if __name__=='__main__':
    Path('previous').mkdir(exist_ok=True)
    extract(sys.argv[1])
