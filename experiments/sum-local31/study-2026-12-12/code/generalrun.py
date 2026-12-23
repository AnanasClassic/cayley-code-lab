from addscheck import *
import divpanel as p
def verify_dev(label):
    D=json.load(open('results/'+label+'/plan.json'))
    M=D['groups'][0][2]
    cases={v['family']:v['id']for v in p.inputs(label)}
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.environ.get('SLURM_NTASKS',1))
    n=0
    for h in list(cases.values())[rank::tasks]:
        for m in M:
            invoke(Path('inputs',h+'.txt'),m,os.path.join(os.environ['BINDIR'],'general'),827890,8,7)
            n+=1
    print('suite checks',rank,n,'OK',flush=True)
if __name__=="__main__":
    if len(sys.argv)>2:verify_dev(sys.argv[1])
    else:
        p.select=lambda m:'general'
        p.runall(sys.argv[1])
