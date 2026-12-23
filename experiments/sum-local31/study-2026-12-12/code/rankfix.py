"""Fix ONLY the validator. A loop index hid the dimension k on a second frame."""
from pathlib import Path
import re
def main():
    s=Path("rankaudit.py").read_text()
    a=s.index("                        for k in active:")
    b=s.index("                assert expected==",a)
    s=s[:a]+re.sub(r'\bk\b','cut_index',s[a:b])+s[b:]
    Path('rankauditfix.py').write_text(s)
    r=Path('rankrun.py').read_text().replace('import rankaudit as exaudit','import rankauditfix as exaudit')
    Path('rankres.py').write_text(r)
    r=Path('rank.sh').read_text().replace('rankaudit','rankauditfix').replace('rankrun','rankres')
    Path('rankres.sh').write_text(r)
if __name__=='__main__':main()
