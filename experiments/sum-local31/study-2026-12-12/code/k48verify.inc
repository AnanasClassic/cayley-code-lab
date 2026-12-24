# Rebuild the input independently by layer and verify the row parity identity.
H=[int(x[::-1],2)for x in Path("qc/K48.txt").read_text().split()]
E=json.load(open("source/kasai.json"))[0]['E']
assert all(sum(1<<j for j in range(584)if (j%73+E[i//73][j//73])%73==i%73)==h for i,h in enumerate(H))
assert len(H)==292 and len(E)==4
for j in range(4):assert sum(H[73*j:73*(j+1)])==(1<<584)-1
# Check the full orbit of every supplied representative.
W=set()
for v in csv.DictReader(open("tables/K48-words.csv")):
    p=[int(c)-1 for c in v['block1'].split()]
    assert int(v['weight'])==46 and len(p)==len(set(p))==46
    for s in range(73):
        x=sum(1<<((u//73)*73+(u+s)%73)for u in p)
        assert x.bit_count()==46 and all((x&h).bit_count()%2==0 for h in H)
        assert x not in W;W.add(x)
assert len(W)==657
# Compare plan fingerprints and check every claimed leaf task in each logged shard.
keys=[]
for i in range(192):
    path=Path(f"results/qr36/checkpoints/{i:04d}.ckpt")
    v=json.loads(path.read_bytes())[1]["0:Z"][0]
    assert v[4][7]==[i,192];keys.append(v[4][10])
assert len({json.dumps(x,sort_keys=True)for x in keys})==1
print("Common frontier",bytes(keys[0]['frontier_plan_sha256']).hex())
print("Verified 657 distinct words of weight 46")
with tempfile.TemporaryDirectory()as d:
    t=Path(d)
    for p in [*Path('.').glob('*.py'),*Path('.').glob('*.cpp'),*map(Path,['source','qc','exact-data','results'])]:
        (t/p).symlink_to(p.resolve(),target_is_directory=p.is_dir())
    (t/'tables').mkdir()
    print(run(t,"witness.py","k48","kplus","kbias","kshift").strip())
    print(run(t,"qraudit.py","36").strip())
    for z in ("proof30","proof32"):
        q=Path("tables",z+'-frontier.json')
        if full:print(run(t,"cover.py","generate",z).strip())
        else:(t/q).write_bytes(q.read_bytes())
        print(run(t,"cover.py",z).strip())
    ref=set(p.name for p in Path("tables").iterdir())
    assert ref==set(p.name for p in (t/"tables").iterdir())
    for path in sorted(Path("tables").iterdir()):compare(path,t/path)
print("PASS. This verifies consistency and coverage of the logs. It does not rerun the deep trees.")
