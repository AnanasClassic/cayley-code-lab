from panelkit import *
k=Kit('weighted')
draft='--test'in sys.argv
helpers(k)
k.add('companion.py compcheck.py guards.cpp guardaudit.py guardstats.py guardrun.py guardplan.py')
k.add('weightcheck.py weighted.py recordlaw.py blendmean.py fixedprob.py ajprob.py')
k.add('tables/weighted-bounds.csv')
k.add('logs/weightcheck.log logs/weighted.log logs/recordlaw.log logs/compcheck.log logs/fixedprob.log logs/ajprob.log tables/ajprob.csv inputs/AJ_95.txt source/Webster-data-LICENSE')
k.cpplibs('costrecords.cpp bundle.cpp locks.cpp guards.cpp companion.cpp blendmeter.cpp protect.cpp')
k.add('pairpanel.py protectaudit.py protectstats.py protectplan.py protectrun.py')
k.add('lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp neighbase.hpp')
labels='bundledev bundlehold guardhold localdev costdev'
frozen='BUNDLEHOLD GUARDHOLD'
programs='bundletune bundleholdstats companion guardaudit guardstats localstats coststats'
k.add('localcases.py localplan.py localrun.py localstats.py localholdplan.py localholdstats.py costcases.py costplan.py coststats.py costholdplan.py costholdstats.py costholdrun.py')
for s in ('localhold','costhold','protecthold'):
    if not draft or Path('tables/'+s+'-primary.csv').exists():
        labels+=' '+s;frozen+=' '+s.upper();programs+=' '+('protectstats' if s=='protecthold' else s+'stats')
panels(k,labels,frozen)
verify(k,labels,programs,'weightcheck weighted recordlaw fixedprob ajprob',checks="""if full:
    with tempfile.TemporaryDirectory()as d:
        t=setup(d)
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-march=native","companion.cpp","-o",str(t/"build/companion")],check=True)
        s=run(t,"compcheck.py")
        assert s.split()==Path("logs/compcheck.log").read_text().split(),s
        print(s.strip())
""")
if draft:dry(k)
else:
    k.tex('weighted','fresh-table weighted-basis locked-fixed weighted-projection list-cost weighted-data local-data')
    k.put('README.md',Path('weighted-readme.md').read_bytes())
    k.put('repeat.py',Path('weighted-replay.py').read_bytes())
    k.save();(root/'weighted.pdf').write_bytes((paper/'weighted.pdf').read_bytes())

