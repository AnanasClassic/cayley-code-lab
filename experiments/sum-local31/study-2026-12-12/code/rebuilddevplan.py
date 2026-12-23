from addsplan import *
def design():
    d={}
    # Eight policies per group. No trial here makes a confidence claim.
    for group in (0,1,2):
        for i in range(8):
            d[f'u{group}-{i}']=policy(32+8*group+i,40,12,45)
    for i in (0,1,3):
        for r in (12,24,40,64):
            d[f'g{i}-{r}']=policy(i,r,12,45)
    for g in (0,1,2,3,4,5):
        d[f'q{g}']=policy(32+8*g+5,24,12,45)
    assert len(set(d.values()))==len(d)
    return d
def prep():
    label='rebuilddev';Q=json.load(open('veildev.json'))
    Path(label+'.json').write_text(json.dumps(Q,indent=2)+'\n')
    make(label,[x['id']for x in Q],[708145230,708145231],list(design().values()),1.2,4446263)
if __name__=="__main__":prep()
