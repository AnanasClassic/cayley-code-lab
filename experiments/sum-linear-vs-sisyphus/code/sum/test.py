import random,subprocess,os,pathlib,tempfile
r=random.Random(123)
def trial(file,mode,rounds,params='0-15-4'):
    data=subprocess.check_output(['build/sum8192' if mode=='sum' else 'build/sum',file,mode+'-'+params,'777','86400'],env=dict(os.environ,ROUNDS=str(rounds),VALIDATE='1'),text=True).splitlines()
    best=min(int(s.split()[2]) for s in data if s.startswith('W '))
    return best,data[-1].split()[1:6]
with tempfile.TemporaryDirectory() as tmp:
    files=[]
    for k in [15,32,57,199,256,257,300,511,512,513,795]:
        f=pathlib.Path(tmp,str(k))
        f.write_text(''.join(format(r.getrandbits(k),'0%db'%k)+format(1<<j,'096b')+'\n' for j in range(96)))
        files.append(str(f))
        for params in ['0-15-4','13-21-4-2-3']:
            a=trial(f,'sum',5,params)
            b=trial(f,'linear',5,params)
            assert a==b,(k,a,b)
        if k==32:
            a=trial(f,'sum',2050)
            assert int(a[1][0])==2050 and a==trial(f,'linear',2050)
    subprocess.run(['build/check',*files],check=True)
print('22 paired tests with basis verification and 1 separate 2050-pass restart test passed')
