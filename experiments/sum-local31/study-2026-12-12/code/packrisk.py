from panelkit import *
k=Kit('risk')
k.tex('risk','risk-rule risk-geometry risk-algorithm risk-data risk-greedy risk-refs')
panels(k,'assurehold','ASSUREHOLD')
k.add('assureholdstats.py orderlaw.py ordercheck.py prefixbounds.py prefixcheck.py logs/assurehold-verify.txt logs/assurecheck.log logs/coverpairscheck.log logs/ordercheck.log logs/uniformcheck.log logs/quotientcheck.log logs/separate-test.log')
k.defs('analysis','import numpy as np,csv\nfrom pathlib import Path\nT=Path("tables");T.mkdir(exist_ok=True)','write')
k.defs("panostats","import numpy as np,collections,math\nfrom analysis import write","ci sign")
k.defs('xmake','', 'replace')
k.put("verify.py",Path("panelverify.py").read_text().split("    if not full:")[0]+"""    if full:
        with tempfile.TemporaryDirectory()as d:
            t=setup(d)
            msg=run(t,'assureholdstats.py')
            for line in msg.splitlines():
                if line.startswith("verified"):print(line,flush=True)
            want=set(p.name for p in Path("tables").iterdir())
            assert want==set(p.name for p in (t/"tables").iterdir()) and len(want)==4
            for name in sorted(want):compare(Path("tables",name),t/"tables"/name)
            print("4 tables recomputed",flush=True)
            for test in ("assurecheck","coverpairscheck","ordercheck"):
                out=run(t,test+".py")
                assert out.split()==Path("logs",test+".log").read_text().split(),test
                print(test,out.strip().splitlines()[-1],flush=True)
            data=run(t,"uniformcases.py")
            for name in ('uniformcheck','quotientcheck','separate'):
                exe=t/"build"/name
                subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-march=native",name+".cpp","-o",str(exe)],check=True)
                if name!='separate':
                    out=subprocess.check_output([exe],input=data,text=True)
                    print(name,out.strip().splitlines()[-1],flush=True)
            os.environ["SPECTRA"]=str(exe)
            print(run(t,"certcheck.py").strip(),flush=True)
            path="inputs/assurehold1000.txt"
            res=json.loads(run(t,"certify.py",path,"--exe",str(exe),"--space","kernel","--goal","minimum","--D","8","--pack","pick","--seed","10","--log"))
            from certcheck import test_log
            test_log(res,Path(path))
            assert res['best']==res['lower']==res['exact_lower']==8 and res['deterministic']
            print("Kernel example verified, d = 8")
analysis('','','')
print("PASS")
""")
k.put('README.md',Path('risk-readme.md').read_bytes())
k.save()
(root/'risk.pdf').write_bytes((paper/'risk.pdf').read_bytes())
