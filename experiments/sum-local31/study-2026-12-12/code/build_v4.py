from pathlib import Path
s=Path('report_bw.py').read_text().replace('mentor-v2','mentor-v4')
start=s.index("page('WEB171   /   Доля")
end=s.index("page('SCALE360   /   Время",start)
old=s[start:end]
s=s[:start]+s[end:]
table=s[s.index('table(exact,'):s.index('table(other,')]
s=s.replace(table,'')
table=table.replace('Время до первого слова доказанного минимального веса','Приложение А   /   Время до минимума с учётом запуска C++').replace('WEB171  ·  153 матрицы с известным минимумом × 3 старта. Последний столбец отдельно показывает 60 матриц SCALE360 × 1 старт.','Прежняя серия, 120 с. Для каждого запуска C++ создавался новый процесс. Python был прогрет. Сравнение после прогрева — на с. 1–3.').replace('WEB171 — архив Cayley Code Lab. Первый столбец объединяет следующие четыре. В SCALE360 взяты регулярные матрицы с долей информационных битов k/n = ¾.','WEB171 — три старта на матрицу. Первый столбец объединяет следующие четыре. Последний столбец — 60 регулярных матриц SCALE360 с k/n = ¾, один старт.')
old=old.replace('WEB171   /   Доля запусков, достигших доказанного минимума','Приложение Б   /   WEB171 с учётом запуска C++').replace('Чем выше линия при одном и том же времени, тем чаще метод уже нашёл минимальное слово. Левее при одной доле — быстрее.','Прежняя серия, 120 с. C++ запускался заново, Python был прогрет. Выше при одном бюджете — лучше. Прогретые методы показаны на с. 3.')
s=s.replace('doc=fitz.open()',table+old+'doc=fitz.open()')
s=s.replace("Собственные замеры, 14 декабря 2026, 18:38 мск'", "Собственные замеры, 14 декабря 2026      /      '+('mipt-prep   ·   1 с   ·   WEB171' if len(pages)<4 else 'Immers Cloud   ·   120 с   ·   C++ с запуском процесса, Python с прогревом')")
s=s.replace('def fmt(t):',Path('web_update.py').read_text().replace("page('Как устроены",'''page('WEB171   /   Доля запусков, достигших минимума после прогрева','Все пять методов работали в прогретых процессах. Выше при одном бюджете — больше попаданий. Левее при одной доле — быстрее.')
legend(warm)
for ax,key in zip(panels().flat,exact[1:5]):
 for m in warm:
  times=[v[m] for (i,j),v in hits.items() if ref[i]['exact'] and ref[i]['group']==key[1]]
  n=len(times);t=sorted(u for u in times if u<=1)
  assert len(t)==int(stats[key[1],m]['hits_1s']) and min(t)>.00001
  ax.step([.00001,*t,1],100*np.r_[0,np.arange(1,len(t)+1),len(t)]/n,where='post',color=pal[m],lw=1.9)
 ax.set_title(f'{key[1]}   ·   {n//3} × 3 запуска',loc='left',weight='bold')
 ax.set_xscale('log');ax.set_xlim(.00001,1);ax.set_xticks([.00001,.0001,.001,.01,.1,1],['0,01 мс','0,1 мс','1 мс','10 мс','100 мс','1 с']);ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%']);ax.set_ylim(-3,105);ax.minorticks_off();ax.grid(alpha=.22)
finish('web-curves','Время до первого слова доказанного минимального веса, логарифмическая шкала. В знаменателе все запуски группы, включая промахи.','153 матрицы × 3 старта. Для m4riRW Auto и Sisyphus нет замеров в этом режиме. Кривые прежней серии на 120 с приведены в приложении Б.')
page('Как устроены''')+'\ndef fmt(t):')
s=s.replace('table(exact,','table(exact,')
i=s.index('def legend(sel');j=s.index("page('SCALE360   /   Время",i)
helper=s[i:j];s=s.replace(helper,'').replace('import tarfile,shutil',helper+'import tarfile,shutil')
s=s.replace('doc.save(out/',"""doc.set_metadata({'title':'Минимальное расстояние линейных кодов. WEB171, SCALE360 и COMMON48'})
doc.set_toc([[1,pg.get_text().splitlines()[0],j+1]for j,pg in enumerate(doc)])
doc.save(out/""")
exec(Path("customize14.py").read_text())
exec(compile(s,'report_v4','exec'))
