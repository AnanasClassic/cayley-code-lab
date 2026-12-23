from pathlib import Path
for name in ['starlong.json','results/starlong/plan.json']:
    a=Path(name);b=Path(name.replace('starlong','starclean'));b.parent.mkdir(exist_ok=True,parents=True)
    if not b.exists():b.write_bytes(a.read_bytes())
    assert b.read_bytes()==a.read_bytes()
