from diverse import create,digest,canonical,ALL
from pathlib import Path
import os,json,sys
def verify(label):
    cases=json.load(open(label+'.json'))
    rank=int(os.environ.get("SLURM_PROCID",0));nt=int(os.environ.get("SLURM_NTASKS",1))
    for ix in range(rank,len(cases),nt):
        h=cases[ix];p=Path("inputs",h['id']+".txt")
        j=int(h['id'][-3:]);g=h['family']
        raw,a=create(g,j,h['seed'])
        assert a==h['params'] or json.loads(json.dumps(a))==h['params']
        assert digest(raw)==h['sha256'] and canonical(raw)==(h['n'],h['r'],h['rref_sha256']),p
        if p.exists():assert p.read_bytes()==raw,p
        else:p.write_bytes(raw)
    print("verified",label,rank,len(cases[rank::nt]),flush=True)
if __name__=="__main__":verify(sys.argv[1])
