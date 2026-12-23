from pathlib import Path
s=Path('report_bw.py').read_text().replace('mentor-v2','mentor-v3')
s=s.replace('def fmt(t):',Path('web_update.py').read_text()+'\ndef fmt(t):')
s=s.replace("Собственные замеры, 14 декабря 2026, 18:38 мск'", "Собственные замеры, 14 декабря 2026      /      '+('mipt-prep   ·   1 с' if len(pages)<3 else 'Immers Cloud   ·   120 с   ·   срез 18:38 мск')")
s=s.replace('doc.save(out/',"""doc.set_metadata({'title':'Минимальное расстояние линейных кодов. WEB171, SCALE360 и COMMON48','subject':'Сравнение времени до цели и веса найденных слов'})
doc.set_toc([[1,pg.get_text().splitlines()[0],j+1]for j,pg in enumerate(doc)])
doc.save(out/""")
exec(compile(s,'report_v3','exec'))
