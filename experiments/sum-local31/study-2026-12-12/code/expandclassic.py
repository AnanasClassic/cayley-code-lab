from pathlib import Path
src=Path('historical.cpp').read_text()
assert src.count('line.size() > 512')==src.count('case 8: Search<8>')==1
src=src.replace('line.size() > 512','line.size() > 1024').replace('at most 512','at most 1024')
anchor='case 8: Search<8>(rows, mode, seed, start, budget).run(rounds); break;'
assert src.count(anchor)==1
src=src.replace(anchor,anchor+'\n        '+' '.join('case '+str(i)+':' for i in range(9,17))+' Search<16>(rows, mode, seed, start, budget).run(rounds); break;')
q=Path('historywide.cpp')
if q.exists():assert q.read_text()==src
else:q.write_text(src)

