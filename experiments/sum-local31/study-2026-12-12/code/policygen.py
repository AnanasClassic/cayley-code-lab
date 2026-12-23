from pathlib import Path
src=Path('levelwork.cpp').read_text()
assert src.count('    void runenergy(')==1
src=src.replace('    void runenergy(', '#include "family.inc"\n    void runenergy(')
src=src.replace('if(method=="e-pair"||method=="e-rich"', 'if(method=="e-policy")fit_parameters();\n        else if(method=="e-pair"||method=="e-rich"')
src=src.replace('while((elapsed()<wall_target||bases<budget_bases)', '''if(getenv("QUOTA_WALL")&&budget_bases==0)limit=wall_target;
        while((elapsed()<wall_target||bases<budget_bases)''')
Path('policy.cpp').write_text(src)
