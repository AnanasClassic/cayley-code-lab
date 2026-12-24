from pathlib import Path
src=Path('coverdense.cpp').read_text()
Path('cover_core.hpp').write_text('#pragma once\n'+src[:src.index('int main(')])
