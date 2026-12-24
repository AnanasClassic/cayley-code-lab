from analyze import *
from fractions import Fraction
def table(file):
    return list(csv.DictReader(open(file+'.csv')))
def f(x,d=2,sign=False):
    if x=='' or x==None:return '—'
    return format(float(x),('+' if sign else '')+'.%df'%d).replace('.',',').replace('-','−')
def tri(r):return ' / '.join(str(r[k]) for k in ['wins','ties','losses'])
def paint(row):
    cols=['#047666','#c7cece','#c46722']
    return '<div class="bar">'+''.join(f'<i style="background:{c};width:{float(row[k])/float(row["count"])*100:.5f}%"></i>' for c,k in zip(cols,('wins','ties','losses')) )+'</div>'
def spark(a,b):
    # Absolute weights from the later of the two first answers until 5 s.
    t0=max(.1,a[0][0],b[0][0])
    if t0>=5:return ''
    m=min(a[-1][1],b[-1][1])
    M=max(at(a,t0),at(b,t0))
    def x(t):return 38+232*(t-t0)/(5-t0)
    def y(w):return 12+62*(M-w)/max(1,M-m)
    code='<svg viewBox="0 0 282 99" role="img" aria-label="Лучшие веса по времени">'
    for v in sorted(set([m,M])):
        code+=f'<text x="32" y="{y(v)+4}" text-anchor="end">{v}</text><path d="M38 {y(v)}H270" stroke="#dbe2df"/>'
    for t in [t0,5]:
        code+=f'<text x="{x(t)}" y="94" text-anchor="middle">{f(t,2) if t!=5 else 5} с</text>'
    for seq,col in [(b,'#c46722'),(a,'#047666')]:
        p=f'M38 {y(at(seq,t0)):.2f}'
        for t,w,_ in seq:
            if t>t0:p+=f'H{x(t):.2f}V{y(w):.2f}'
        p+='H270'
        code+=f'<path d="{p}" stroke="{col}" stroke-width="2.3" fill="none"/>'
    return code+'</svg>'
def head(cols):
    return '<div class="scroll"><table><thead><tr>'+''.join(f'<th>{s}</th>' for s in cols.split('|'))+'</tr></thead><tbody>'
def line(*items):
    return '<tr>'+''.join(f'<td>{a}</td>' for a in items)+'</tr>'
end='</tbody></table></div>'
style="""
*{box-sizing:border-box}body{color:#192e35;background:#f3f5f2;margin:0;font:16px/1.52 -apple-system,BlinkMacSystemFont,Arial,sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1060px;margin:0 auto;padding:36px 24px 80px}
h1{font-size:clamp(29px,5vw,51px);letter-spacing:-.035em;margin:10px 0;line-height:1.14}
h2{margin:42px 0 8px;line-height:1.2;letter-spacing:-.015em}p{max-width:880px;margin:8px 0 16px}
small,.eyebrow{font-size:12px;letter-spacing:.06em;color:#52646a;font-weight:600}
.metrics{display:grid;grid-template-columns:repeat(3,1fr);gap:14px;margin:24px 0}
.metrics>div{border-top:3px solid #047666;padding:10px 0 0}
strong{font-size:clamp(23px,3.6vw,37px);display:block;line-height:1.25}
.l{color:#00685b}.s{color:#a74d16}
table{width:100%;border-collapse:collapse;background:white;font-size:14px}
td,th{padding:10px 12px;text-align:right;white-space:nowrap;border-bottom:1px solid #dfe6e2}
td:first-child,th:first-child{text-align:left}th{font-size:13px;background:#e3ebe7;color:#405759}
.scroll{overflow:auto;margin:14px 0} .bar{display:flex;height:13px;min-width:120px;gap:1px;overflow:hidden;border-radius:2px}.bar i{display:block}
details{background:white;margin-top:6px;border:1px solid #dae3de;border-radius:6px;padding:0 14px}
summary{cursor:pointer;font-weight:600;padding:12px 0}summary:hover{color:#047666}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:12px;padding:6px 0 14px}
.grid>div{border:1px solid #dbe2df;border-radius:5px;padding:12px;font-size:14px}
svg{width:100%;display:block;margin-top:8px}svg text{font:11px Arial;fill:#52646a}
.note{font-size:14px;color:#485e61} .legend{display:flex;flex-wrap:wrap;gap:18px;font-size:14px;font-weight:600}
@media(max-width:600px){main{padding:20px 12px}.metrics{gap:7px}.metrics>div{font-size:12px}td,th{padding:8px}summary{font-size:14px}}
@media print{body{background:white}main{padding:0}details:not([open]){display:none}tr,.grid>div{break-inside:avoid}h2{break-after:avoid}.bar{print-color-adjust:exact}}
"""
def render():
    summary=table('summary');tim=table('times');cells=table('cells')
    def group(m='main',n=0,t=5):
        return next(d for d in summary if d['series']==m and int(d['n'])==n and int(d['t'])==t)
    g=group();total=next(r for r in tim if r['series']=='main' and r['n']=='0')
    html=f'''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>SUM Linear и Sisyphus · 60 матриц</title><style>{style}</style><main>
    <div class="eyebrow">ТЕОРИЯ КОДИРОВАНИЯ　/　16 ДЕКАБРЯ 2026　/　APPLE M4</div>
    <h1>SUM Linear и Sisyphus</h1>
    <p>Поиск ненулевого слова малого веса в плотных двоичных кодах. На каждой из 60 матриц выполнено два парных старта. У каждого метода было 5 секунд. Чем меньше найденный вес, тем лучше.</p>
    <div class="metrics"><div><strong class="l">{g['wins']} из 120</strong>побед SUM Linear</div><div><strong>{g['ties']}</strong>ничьих</div><div><strong class="s">{g['losses']} из 120</strong>побед Sisyphus</div></div>
    <p>Средний вес в долях длины кода составил <b class="l">{f(g['l_pct'],3)}%</b> у SUM Linear и <b class="s">{f(g['s_pct'],3)}%</b> у Sisyphus. Разница в пользу SUM Linear составила <b>{f(g['delta_pp'],3)} п. п.</b> с 95%-м интервалом от {f(g['lo'],3)} до {f(g['hi'],3)} п. п.</p>
    <h2>Результат через 5 секунд</h2><div class="legend"><span class="l">■ SUM Linear</span><span style="color:#647175">■ Ничья</span><span class="s">■ Sisyphus</span></div>'''
    html+=head('Длина|Распределение|Исходы|Вес Linear|Вес Sisyphus|Разница весов|Разница, п. п.')
    for n in (600,1200,2400,4080):
        r=group(n=n)
        html+=line(n,paint(r),tri(r),f(r['mean_l']),f(r['mean_s']),f(r['diff'],2,True),f(r['delta_pp'],3,True))
    html+=end+'''<p class="note">В таблице приведены средние лучших весов по 30 парным стартам для каждой длины. Из веса Sisyphus вычтен вес SUM Linear. Положительное число означает преимущество Linear. В столбце исходов слева направо указаны победы Linear, ничьи и победы Sisyphus.</p>
    <h2>Время до общего целевого веса</h2>
    <p>Для каждой матрицы порог назначен заранее по старым результатам на двух других матрицах того же размера. Если метод не достиг порога, в среднее время засчитаны все 5 секунд.</p>'''
    html+=head('Длина|Успехи Linear|Успехи Sisyphus|Linear, с|Sisyphus, с|Первым Linear|Первым Sisyphus')
    for r in [r for r in tim if r['series']=='main'][1:]+[total]:
        html+=line(r['n'] if r['n']!='0' else 'Все',r['l_hits']+'/'+r['count'],r['s_hits']+'/'+r['count'],f(r['l_sec'],3),f(r['s_sec'],3),r['l_first'],r['s_first'])
    html+=end+f'''<p class="note">Разница среднего времени Sisyphus минус Linear равна {f(float(total['s_sec'])-float(total['l_sec']),3)} с. 95%-й интервал от {f(total['time_lo'],3)} до {f(total['time_hi'],3)} с. Оба метода достигли порога в {total['both']} парах. Средние времена ограничены бюджетом в 5 с.</p>
    <h2>Абсолютные веса по размерности</h2><p>Для каждой комбинации длины n и размерности k приведено среднее по шести запускам на трёх матрицах. Раскройте строку, чтобы увидеть траектории отдельных запусков. График начинается с момента, когда оба метода уже выдали слово, но не раньше 0,1 с. У каждой пары своя шкала.</p>'''
    for r in [v for v in cells if v['series']=='main' and v['t']=='5']:
        n,k=int(r['n']),int(r['k'])
        html+=f'''<details><summary>n = {n}　 k = {k}　 R = {Fraction(k,n)}　 ·　 <span class="l">{f(r['mean_l'])}</span> против <span class="s">{f(r['mean_s'])}</span>　 ·　 {tri(r)}</summary><div class="grid">'''
        for j in range(3):
            for seed in SEEDS:
                name=f'area26-{n}-{k}-{j:02}_{seed}_'
                a,b=[read(Path('results',name+m+'.json.gz'))['events'] for m in ['Linear','Sisyphus']]
                html+=f'''<div><small>МАТРИЦА {j:02}　/　СТАРТ {seed}</small><br><b class="l">Linear　{a[-1][1]}</b>　 <b class="s">Sisyphus　{b[-1][1]}</b>{spark(a,b)}</div>'''
        html+='</div></details>'
    html+='''<h2>Первые секунды и повторный запуск</h2>
    <p>В первых двух парах SUM Linear предъявил первое слово через 1,56 и 1,66 с. В основной серии все запуски сохранены. Для проверки влияния задержки повторили всю первую группу после прогрева обеих программ. В таблице указаны только пары, где оба метода успели выдать ответ к срезу.</p>'''
    html+=head('Серия|Время|Пар|Исходы|Linear, % длины|Sisyphus, % длины|Разница, п. п.')
    for t in [1,2,5]:
        for mode,label in [('main','Основная'),('warm','С повтором первой группы')]:
            r=group(mode,0,t)
            html+=line(label,str(t)+' с',r['count'],tri(r),f(r['l_pct'],3),f(r['s_pct'],3),f(r['delta_pp'],3,True))
    html+=end
    html+='''<h2>Исходный SUM и Sisyphus до 600 секунд</h2>
    <p>Отдельный серверный эксперимент на тех же матрицах. Здесь использовался исходный SUM с прямой таблицей. Эти данные не дают оценки выигрыша Linear на длинном интервале. В каждой строке 120 пар.</p>'''
    html+=head('Время|Распределение|Исходы|SUM, % длины|Sisyphus, % длины|Разница, п. п.')
    for t in [1,2,5,10,20,60,120,300,600]:
        r=group('historical',0,t)
        html+=line(str(t)+' с',paint(r),tri(r),f(r['l_pct'],3),f(r['s_pct'],3),f(r['delta_pp'],3,True))
    trials=[v for v in table('trials') if v['series']=='main']
    skew=max(abs(float(trials[i]['started'])-float(trials[i+1]['started'])) for i in range(0,len(trials),2))
    html+=end+f'''<h2>Как проводилось сравнение</h2>
    <p>Полноранговые плотные двоичные матрицы из серии area26. По три матрицы для каждой пары n, k. Начальные числа генератора 151226091 и 151226127. Две пары одновременно, один рабочий поток на запуск. Максимальный разрыв старта программ внутри пары составил {f(skew*1000,2)} мс. Процессы не закреплялись за ядрами.</p>
    <p>SUM Linear запущен с параметрами linear-0-15-4. Sisyphus Compact 0.2.1 работал с одним работником, партиями по 8 млн испытаний, с прежним измерителем времени. Импорт и компиляция Numba прошли до измерений. Чтение матрицы и подготовка учтены. Для C++ учитывается также запуск процесса. Время фиксировалось при появлении слова. Поздние слова исключены. У Sisyphus штатный запас до 0,03 с до лимита.</p>
    <p>Для каждого из {sum(int(r['events']) for r in trials)} улучшений в основном эксперименте проверены ненулевой вес, координаты и равенство Hx = 0 над двоичным полем. Найденное слово даёт верхнюю границу минимального расстояния. Минимальность не доказана.</p>
    <p>Главная метрика равна среднему значению 100 × (вес Sisyphus − вес Linear) / n на пятой секунде. Интервал получен по 20 000 перевыборок матриц с возвращением в каждом из 20 сочетаний n, k. Оба старта одной матрицы всегда оставались вместе. Оценка относится к этой подборке и условиям запуска. Время до порога и отдельные размеры служат дополнительными показателями. Порог равен округлённой вверх медиане восьми весов через 2 с в прежних серверных запусках на двух других матрицах той же размерности.</p>
    </main></html>'''
    Path('comparison.html').write_text(html)
if __name__=='__main__':render()
