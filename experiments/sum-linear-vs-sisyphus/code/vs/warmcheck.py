"""Sensitivity check. Rerun the complete first wave with a pre-launched binary."""
from compare import *
def rerun():
    for k in ('ROUNDS','VALIDATE'):os.environ.pop(k,None)
    plan=json.loads(Path('schedule.json').read_text())[:1]
    subprocess.check_output(['build/sum','warm.txt','linear-0-15-4','7247','0.2'])
    Path('warm').mkdir(exist_ok=True)
    os.chdir('warm')
    for name in ['H','build','warm.txt']:
        if not Path(name).exists():Path(name).symlink_to(Path('..')/name)
    Path('results').mkdir(exist_ok=True)
    ctx=mp.get_context('spawn')
    barrier=ctx.Barrier(4)
    workers=[ctx.Process(target=work,args=(i,plan,barrier)) for i in range(4)]
    for p in workers:p.start()
    for p in workers:p.join()
    assert all(p.exitcode==0 for p in workers)
if __name__=='__main__':rerun()
