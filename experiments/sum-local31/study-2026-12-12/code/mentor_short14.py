from pathlib import Path
import pymupdf as pdf
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
from matplotlib.backends.backend_pdf import PdfPages
mpl.rcParams.update({'pdf.fonttype':42,'font.size':12})
root=next(Path('../../outputs').glob('01a*'))
full=pdf.open(root/'mentor-v4/report.pdf')
out=root/'mentor-brief.pdf'
def page(t,s):
 global fig
 fig=p.figure(figsize=(16,10))
 fig.text(.045,.912,t,size=24,weight='bold')
 fig.text(.045,.85,s,size=14,color='#34434e')
def line(y,title,*notes):
 fig.text(.045,y,title,size=16,weight='bold')
 for j,n in enumerate(notes):fig.text(.045,y-.047-j*.038,n,size=13)
def table(rows,win):
 ax=fig.add_axes([.045,.505,.91,.285]);ax.axis('off')
 for j,r in enumerate(rows):
  for k,s in enumerate(r):
   x=[0,.30,.476,.654,.83,1]
   hit=(j,k)in win
   ax.add_patch(p.Rectangle((x[k]+.001,1-(j+1)/len(rows)),x[k+1]-x[k]-.002,1/len(rows),color='#bcbcbc'if hit else '#efefef' if j%2 else 'white',lw=0))
   ax.text(x[k]+.01 if k==0 else (x[k]+x[k+1])/2,1-(j+.5)/len(rows),s,ha='left' if not k else 'center',va='center',weight='bold'if not j or hit else 'normal',size=13)
 ax.axhline(1-1/len(rows),color='#333',lw=1);ax.set(xlim=(0,1),ylim=(0,1))
def end(num):
 fig.text(.045,.04,'†  Наши методы     /     Поиск ненулевого слова минимального веса     /     14 декабря 2026',color='#555',size=11)
 fig.text(.95,.04,str(num),ha='right')
 fig.canvas.draw()
 for obj in fig.texts:assert obj.get_window_extent().x1<fig.bbox.x1*.984,obj.get_text()
 pp.savefig(fig);p.close(fig)
with PdfPages('../tmp/brief14.pdf')as pp:
 page('SCALE360   /   Какой вес найден за 120 секунд','360 синтетических матриц, один старт на метод. Побеждает метод с меньшим весом. Ничья означает равный вес.')
 table([['Сравнение SUM† с методом','Победы SUM†','Ничьи','Поражения','Δ, бит'],['QDistEvol','138','222','0','+4,73'],['m4riRW Auto','99','261','0','+1,76'],['Sisyphus','95','263','2','+0,97'],['local31†','20','281','59','−0,08']],set())
 line(.44,'Как читать результат','Δ — средний вес соперника минус вес SUM†. Положительное значение означает преимущество SUM†.','На 180 плотных и 180 регулярных матрицах SUM† ни разу не уступил QDistEvol по весу. На том же наборе','наш local31† чаще обходит SUM†, хотя разность средних мала. Ни один из вариантов не лидирует во всех парах.')
 line(.23,'Условия и ограничения','Длины от 96 до 732, скорости кода ¼, ½ и ¾. Замеры на Immers Cloud. Время запуска C++ включено, Python прогрет.','Один старт не позволяет оценить разброс по случайным инициализациям. Равный вес не доказывает минимальность.','На следующей странице показано, как меняется разница между SUM† и QDistEvol при увеличении бюджета.')
 end(1)
 page('WEB171   /   Проверка на матрицах из статьи о QDistEvol','Из 140 матриц статьи выбраны 130 с известным минимумом. На каждой выполнено три запуска с лимитом 1 с.')
 table([['Прогретый метод','Медиана, мс ↓','До 1 мс','До 10 мс','До 1 с'],['SUM†','0,1400','390 / 390','390 / 390','390 / 390'],['SD†','0,1430','388 / 390','390 / 390','390 / 390'],['QDistEvol','0,7485','225 / 390','347 / 390','389 / 390']],{(1,1),(1,2),(1,3),(2,3),(1,4),(2,4)})
 line(.443,'Что объясняет 390 побед SUM† по времени','В 295 из 390 запусков достаточно начального перебора базисных слов и их пар. Только в 95 случаях потребовалось','продолжить поиск. Затем SUM† сопоставляет пары по короткой подписи и проверяет полный вес отобранных слов.','Похожее время SD† с той же начальной фазой не позволяет приписать весь выигрыш фильтру SUM†.')
 line(.251,'Почему это сравнение реализаций','На mipt-prep таймер включает чтение матрицы. В отдельном контроле на другом узле с матрицей уже в памяти','медиана QDistEvol составила 0,3905 мс. Вклад реализации существенен. WEB171 уже использовался при разработке.')
 fig.text(.045,.094,'Матрицы из таблиц 5 и 7 Webster, Jacob и Higgott (arXiv 2603.22532v2). Все времена измерены нами. Серым отмечены лучшие значения.',size=11)
 end(3)
d=pdf.open('../tmp/brief14.pdf');doc=pdf.open()
for j,(f,i) in enumerate([(d,0),(full,10),(d,1),(full,11)]):
 doc.insert_pdf(f,from_page=i,to_page=i)
 if j in [1,3]:
  a=doc[-1];a.draw_rect(pdf.Rect(1068,677,1140,718),color=None,fill=(1,1,1));a.insert_text((1090,698),str(j+1),fontsize=12)
doc.set_toc([[1,t,j+1]for j,t in enumerate(['Сравнение по весу','Динамика по группам','Проверка на матрицах статьи','Длина 960'])])
doc.save(out,garbage=4,deflate=True)
for j,a in enumerate(pdf.open(out)):a.get_pixmap(matrix=pdf.Matrix(.49,.49)).save('../tmp/brief%d.png'%j)
