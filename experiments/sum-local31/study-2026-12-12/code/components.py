"""Embed two previously validated operations without duplicating an executable entry point."""
from pathlib import Path
src=Path('impulse.cpp').read_text()
s=src[src.index('    vector<vector<int>> edges;'):src.index('    void execute(')]
s=s.replace('void graph()', 'void network()').replace('void local()', 'void perturbations()')
Path('network.inc').write_text(s)
src=Path('recover.cpp').read_text()
s=src[:src.index('static void serial')]
Path('reveal.hpp').write_text('#pragma once\n'+s)
