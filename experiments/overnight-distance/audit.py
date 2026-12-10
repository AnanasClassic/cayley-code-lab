"""Run from the extracted archive with Python 3.9+ (without -O)."""
from aux import queries
from night import *
if not __debug__: raise RuntimeError('Enable assertions')
hashes={p:h for h,p in (s.split() for s in Path('frozen.sha256').read_text().splitlines())}
for p in ['meta.json']+['inputs/'+n+'.txt' for n in META]:
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==hashes[p],p
counts=Counter()
expected={}
for plan in OUT.glob('*.plan'):
    for j in get(plan):
        assert j['stage']==plan.stem and key(j) not in expected
        expected[key(j)]=j
for line in open('runs.jsonl'):
    z=json.loads(line)
    j=z['job']
    assert expected.pop(key(j))==j
    assert weight(z)!=999
    for e in z['events']:
        verify(j['name'],e['w'],e['ix'])
        counts['words']+=1
    counts['runs']+=1
assert not expected
for task in queries():
    n,s,m,target,w=task
    z=get(OUT/'syndrome'/(key(task)+'.json'))
    assert (z['name'],z['seed'],z['method'],z['syndrome'],z['planted'])==task
    width,h=matrix(n)
    for t,ix in z['events']:
        assert 0<=t<=2 and len(set(ix))==len(ix) and all(1<=i<=width for i in ix)
        x=sum(1<<(i-1) for i in ix)
        assert ''.join(str(bin(v&x).count('1')%2) for v in h)==target
        counts['coset_words']+=1
    assert z['weight']==len(z['events'][-1][1])
    counts['queries']+=1
for n in DEV:
    with open(OUT/'retention'/(n+'.csv')) as f:
        assert {int(r['basis']) for r in csv.DictReader(f)}==set(range(8))
print(dict(counts))
