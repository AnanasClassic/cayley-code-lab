"""Build the PDF, PNG and workbook from the checked parameter statistics."""
from pathlib import Path
import collections, csv, math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter as col
from openpyxl.worksheet.dimensions import ColumnDimension
from openpyxl.worksheet.properties import PageSetupProperties
from openpyxl.worksheet.page import PageMargins
from openpyxl.worksheet.table import Table, TableStyleInfo
from openpyxl.worksheet.filters import AutoFilter
D=Path(__file__).resolve().parent;O=D/'tables'
def read(f):
 with (O/(f+'.csv')).open(encoding='utf-8-sig') as src:return list(csv.DictReader(src))
names={'tensor':'Произведение','sum':'Прямая сумма','plotkin':'Плоткин','bch_rule':'BCH · правило','bch_ready':'BCH · архив','source':'Каталог S'}
methods=['sum','tensor','plotkin','bch_rule']; allm=['source','sum','tensor','plotkin','bch_ready']
def nfmt(x):return f'{int(x):,}'.replace(',',' ')
def pct(z):return ('%.2f'%(100*z)).replace('.',',')+'%'
S={(r['method'],r['scope']):{k:int(v) for k,v in r.items() if k not in ('method','scope')} for r in read('summary')}
Q={(r['method'],r['scope'],r['feature']):[float(r[z]) for z in ('min','p10','p50','p90','max')] for r in read('quantiles')}
pts={m:{} for m in methods}
for r in read('window_nd'):pts[r['method']][int(r['n']),int(r['d'])]=int(r['different_k'])
U=sorted(set().union(*pts.values()));joint=set(pts['sum'])|set(pts['bch_rule']); assert len(joint)==5851 and len(U)==5984
ndq={};only={};large={}
for m in methods:
 t=pts[m];assert len(t)==S[m,'window']['nd'] and sum(t.values())==S[m,'window']['nkd']
 only[m]=len(set(t).difference(*(set(v) for k,v in pts.items() if k!=m)))
 large[m]=sum(d*10>=n for n,d in t)
 for key,data in [('d',[d for n,d in t]),('n',[n for n,d in t]),('delta',[d/n for n,d in t])]:
  x=sorted(data);ndq[m,key]=[x[max(0,math.ceil(a*len(x)/10)-1)] for a in [0,1,5,9,10]]
with (O/'window_pairs_summary.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['method','nd','exclusive_nd','nd_delta_ge_10pct','median_d','p10_delta','p50_delta','p90_delta'])
 for m in methods:w.writerow([m,len(pts[m]),only[m],large[m],ndq[m,'d'][2],*ndq[m,'delta'][1:4]])
ink='#172F46'; muted='#40586F';accent='#047568';line='#D4DFE4';cream='#F3F7F9';colours={'sum':'#00796B','tensor':'#245AAF','plotkin':'#7841A6','bch_rule':'#BC5214'}
mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':ink,'pdf.fonttype':42,'axes.labelcolor':ink,'axes.edgecolor':line,'xtick.color':muted,'ytick.color':muted,'axes.spines.top':False,'axes.spines.right':False})
def page():return plt.figure(figsize=(12.8,9.3),dpi=110,facecolor='white')
def txt(x,y,text,size=10,color=ink,bold=False,how='left'):
 return fig.text(x,y,text,fontsize=size,fontweight='bold' if bold else 'normal',ha=how,va='center',color=color)
def box(x,y,w,h,c):fig.add_artist(Rectangle((x,y),w,h,facecolor=c,edgecolor='none',transform=fig.transFigure,zorder=-2))
def header(i,title,sub):
 txt(.05,.957,'ЛИНЕЙНЫЕ КОДЫ    /    ПАРАМЕТРЫ КОНСТРУКЦИЙ',10,accent,True);txt(.95,.957,f'22.12.2026      •      {i} / 2',10,muted,False,'right');box(.05,.931,.9,.0015,line)
 txt(.05,.884,title,21,ink,True);txt(.05,.836,sub,11,muted)
def tab(y,heads,data,xs,dy=.047):
 box(.05,y-dy*.48,.90,dy,ink)
 for j,h in enumerate(heads):txt(xs[j],y,h,9.5,'white',True,'right' if j else 'left')
 for i,row in enumerate(data):
  yy=y-(i+1)*dy
  if i%2==0:box(.05,yy-dy*.48,.9,dy,cream)
  for j,value in enumerate(row):txt(xs[j],yy,value,10,ink,j==0,'right' if j else 'left')
 box(.05,y-(len(data)+.5)*dy,.9,.0015,line)
with PdfPages(D/'diversity.pdf',metadata={'Title':'Какие длины и расстояния дают разные конструкции','Author':'Проект «Линейные коды»'}) as pdf:
 fig=page();header(1,'Длина и расстояние: какие пары встречаются вместе','Общий диапазон: 128 ≤ n ≤ 512 и 25% ≤ k/n ≤ 75%. Каждая точка — одна пара (n, d), независимо от числа размерностей k.')
 # Four panels use identical axes. The base-two y axis separates the small d values.
 for i,m in enumerate(methods):
  x=.091+.478*(i%2);y=.573-.29*(i//2);ax=fig.add_axes([x,y,.376,.194]);a,b=zip(*pts[m]);c=colours[m]
  ax.set_yscale('log',base=2);ax.set_ylim(1.7,76);ax.set_xlim(123,517);ax.set_xticks([128,192,256,320,384,448,512]);ax.set_yticks([2,4,8,16,32,64],labels=['2','4','8','16','32','64']);ax.tick_params(length=0,pad=5,labelsize=9);ax.grid(color='#DCE5EB',lw=.55);ax.set_axisbelow(True)
  ax.scatter(a,b,color=c,s=2.1,marker='o',alpha=.9,edgecolors='none');ax.set_ylabel('Расстояние d',labelpad=7,fontsize=9.5)
  if i>=2:ax.set_xlabel('Длина n',fontsize=9.5,labelpad=5)
  txt(x-.002,y+.219,names[m],12.5,c,True);txt(x+.376,y+.219,'Пар: '+nfmt(len(a))+'   ·   разных d: '+str(len(set(b))),10,muted,False,'right')
 box(.05,.114,.90,.09,'#E7F5F0');txt(.068,.176,'Число пар у прямой суммы и BCH вместе: 5 851 из 5 984 (97,8%).',13,accent,True)
 txt(.068,.141,'Только у прямой суммы: 3 676 пар. Только у BCH: 480. Только у произведения: 100. Только у Плоткина: 22.',10.6)
 txt(.05,.080,'При n = 256 у суммы 16 разных расстояний, у произведения — 2, у Плоткина — 3, у BCH — 2. Ось d — логарифмическая.',9.7,muted)
 txt(.05,.050,'BCH: только правило проекта, а не все коды семейства. Диапазон выбран для сравнения, распределения n и k внутри него не уравнены.',9.3,muted)
 pdf.savefig(fig);fig.savefig(D/'length_distance.png',dpi=150);plt.close(fig)
 fig=page();header(2,'Число пар и типичное расстояние — разные показатели','По одной записи на каждую пару (n, d) в общем диапазоне. Последний столбец — доля пар, а не доля матриц.')
 data=[]
 for m in methods:
  t=S[m,'window'];data.append([names[m],nfmt(t['n']),nfmt(t['d']),nfmt(t['nd']),nfmt(t['nkd']),nfmt(ndq[m,'d'][2]),pct(ndq[m,'delta'][2]),pct(large[m]/t['nd'])])
 tab(.775,['Конструкция','Разных n','Разных d','Пар (n, d)','Троек (n, k, d)','Мед. d','Мед. d/n','d/n ≥ 10%'],data,[.064,.303,.402,.509,.633,.719,.83,.936],.043)
 txt(.05,.543,'Все длины каталога и результаты одного шага',15,ink,True)
 txt(.05,.503,'Здесь каждую тройку (n, k, d) считаем один раз. В последней строке — только 275 готовых матриц, не предел BCH.',10.4,muted)
 data=[]
 for m in allm:
  t=S[m,'all'];n,k,d,r,u=[Q[m,'all',j] for j in ['n','k','d','R','delta']];data.append([names[m],nfmt(n[0])+'–'+nfmt(n[-1]),nfmt(t['nd']),nfmt(t['nkd']),nfmt(n[2]),nfmt(d[2]),pct(r[2]),pct(u[2])])
 tab(.448,['Источник','Диапазон n','Пар (n, d)','Троек (n, k, d)','Мед. n','Мед. d','Мед. k/n','Мед. d/n'],data,[.064,.327,.452,.595,.69,.76,.849,.936],.039)
 txt(.05,.186,'Как читать результаты',12,accent,True)
 for j,s in enumerate([
 'S — 21 697 разных троек из 1 743 274 записей с подтверждённым d. Для суммы и произведения разобраны все пары с повторением;',
 'для Плоткина — все упорядоченные пары одной длины. Это расчёт параметров, а не создание всех матриц или испытание методов.',
 'Если k > 1 у обоих компонентов, число пар (n, d) у произведения — 480 587, у суммы — 33 126, у Плоткина — 2 024.',
 'Одинаковые параметры не означают одинаковый код. Медианы по парам и по тройкам различаются из-за разного веса размерностей.'
 ]):txt(.05,.15-.031*j,s,9.45,muted)
 pdf.savefig(fig);plt.close(fig)
# Workbook with static numbers for compatibility on Excel / Numbers.
wb=Workbook();wb.remove(wb.active);wb.properties.title='Разнообразие параметров линейных кодов'
num='#,##0';pr='0.00%';pr4='0.0000%';sheetno=0
font0=Font(name='Calibri',size=11,color='19344A');titlefont=Font(name='Calibri',bold=True,color='FFFFFF',size=15); hf=Font(name='Calibri',size=11,bold=True,color='FFFFFF');note=Font(name='Calibri',size=11,color='395367');bg=PatternFill('solid',fgColor='18364D');hg=PatternFill('solid',fgColor='047568');nt=PatternFill('solid',fgColor='EEF5F8');alt=PatternFill('solid',fgColor='F0F6F8');ac=Alignment(vertical='center',wrap_text=True);cent=Alignment(vertical='center',horizontal='center',wrap_text=True)
def sheet(name,title,subtitle,heads,sizes,data,formats=None,freeze='B5',rowh=19):
 global sheetno
 sheetno+=1;ws=wb.create_sheet(name);ws.sheet_view.showGridLines=False;ws.sheet_view.zoomScale=90;ws.sheet_properties.pageSetUpPr=PageSetupProperties(fitToPage=True);ws.page_setup.orientation='landscape';ws.page_setup.paperSize=ws.PAPERSIZE_A4;ws.page_setup.fitToWidth=1;ws.page_setup.fitToHeight=0;ws.print_title_rows='1:4';ws.sheet_properties.tabColor='047568' if sheetno<=3 else '326487'
 for i,size in enumerate(sizes,1):ws.column_dimensions[col(i)].width=size
 for r,text,style,fill,h in [(1,title,titlefont,bg,33),(2,subtitle,note,nt,44)]:
  ws.merge_cells(start_row=r,start_column=1,end_row=r,end_column=len(heads));cell=ws.cell(r,1,text);cell.font=style;cell.fill=fill;cell.alignment=ac;ws.row_dimensions[r].height=h
 ws.row_dimensions[3].height=5;ws.row_dimensions[4].height=34
 for j,s in enumerate(heads,1):
  c=ws.cell(4,j,s);c.font=hf;c.fill=hg;c.alignment=cent
 for r,vals in enumerate(data,5):
  assert len(vals)==len(heads)
  for j,val in enumerate(vals,1):
   if val is None:continue
   c=ws.cell(r,j,val);c.font=font0
   if r%2==1:c.fill=alt
   if formats and j in formats:c.number_format=formats[j]
   if isinstance(val,str):c.alignment=ac
  if rowh:ws.row_dimensions[r].height=rowh
 ws.freeze_panes=freeze;ws.auto_filter.ref=f'A4:{col(len(heads))}{ws.max_row}';return ws
sheet('Сравнение','01     Длины и расстояния в общем диапазоне','128 ≤ n ≤ 512 и 0,25 ≤ k/n ≤ 0,75. Единица для медиан — пара (n, d). «Только здесь» — пара недоступна трём другим способам в том же диапазоне.',['Способ','Длин n','Значений d','Пар (n, d)','Только здесь','Троек (n, k, d)','Медиана d','Медиана d/n','Пар с d/n ≥ 10%','Их доля'],[23,11,14,13,14,16,13,14,15,12],[[names[m],S[m,'window']['n'],S[m,'window']['d'],len(pts[m]),only[m],sum(pts[m].values()),ndq[m,'d'][2],ndq[m,'delta'][2],large[m],large[m]/len(pts[m])] for m in methods],{4:num,5:num,6:num,8:pr,9:num,10:pr},rowh=26)
w=wb.worksheets[0];w.auto_filter.ref='A4:J8'
for j,(h,t) in enumerate([('Всего','5 984 пары (n, d) у четырёх способов. Из них 5 851 (97,8%) есть у прямой суммы или у BCH. Повторы между способами учтены один раз.'),('Две единицы','На этом листе вес каждой пары (n, d) равен единице. На листах «Параметры» и «Квантили» вес каждой тройки (n, k, d) равен единице.'),('Где смотреть','Лист «Пары» позволяет выбрать длину и увидеть все доступные d. Числа в четырёх столбцах — количество подходящих размерностей k.'),('BCH','Правило BCH проверено на всех 275 примерах из архива. В общем диапазоне применено теоретически, без создания новых матриц.'),('Границы вывода','Размер набора параметров не говорит, насколько трудны задачи. Измеряем разнообразие, не получаем рейтинг алгоритмов.')],11):
 w.cell(j,1,h).font=Font(name='Calibri',bold=True,color='047568');w.merge_cells(start_row=j,start_column=2,end_row=j,end_column=10);a=w.cell(j,2,t);a.font=font0;a.alignment=ac;w.row_dimensions[j].height=34
scopes={'all':'Все','window':'Общий диапазон','no_rep':'Без kᵢ = 1'};order=[(m,s) for s in scopes for m in (allm if s=='all' else methods+['source'] if s=='window' else allm[:-1])]
qnames={'n':'Длина n','k':'Размерность k','r':'Избыточность n−k','d':'Расстояние d','R':'Скорость k/n','delta':'Отн. расстояние d/n'}
sheet('Параметры','02     Сколько разных значений и сочетаний','Все — вся база или один шаг, у BCH только готовый архив. Общий диапазон — как на первом листе. Последний срез исключает компоненты с k = 1.',['Срез','Источник','Троек (n, k, d)','Пар (n, k)','Пар (n, d)','Разных n','Разных k','Разных n−k','Разных d','Доля троек с d/n ≥ 10%'],[23,21,17,15,14,12,12,14,12,17],[[scopes[s],names[m],*[S[m,s][x] for x in ('nkd','nk','nd','n','k','r','d')],1-S[m,s]['delta_lt_10pct']/S[m,s]['nkd']] for m,s in order],{**{j:num for j in range(3,10)},10:pr},'C5')
w=sheet('Квантили','03     Разброс признаков по уникальным тройкам','Квантили по тройкам (n, k, d), по одному голосу на тройку. P10, P50 и P90 — значения на 10%, 50% и 90% накопленной доли, без интерполяции.',['Срез','Способ','Параметр','Мин.','P10','Медиана','P90','Макс.'],[23,23,26,15,15,15,15,15],[[scopes[s],names[m],v,*Q[m,s,k]] for m,s in order for k,v in qnames.items()],freeze='D5')
for j in range(5,w.max_row+1):
 for k in range(4,9):w.cell(j,k).number_format=pr4 if (j-5)%6>=4 else num
sheet('Пары','04     Доступные пары (n, d) по способам','Для каждой пары: число разных k в диапазоне от 25 до 75% длины. Пустая ячейка означает, что такой пары у способа нет. Показаны все 5 984 пары.',['Длина n','Расстояние d','d/n','Способов',*[names[m] for m in methods]],[13,16,14,14,20,20,17,19],([n,d,d/n,sum((n,d) in pts[m] for m in methods),*[pts[m].get((n,d)) for m in methods]]for n,d in U),{3:pr},'D5',None)
sheet('Длины','05     Разнообразие расстояний при каждом n','Показаны только доступные длины. Медиана d рассчитана по разным значениям d при этом n, без учёта числа возможных k.',['Срез','Способ','Длина n','Троек','Разных d','Мин. d','Медиана d','Макс. d'],[23,24,16,16,15,15,16,16],([scopes[r['scope']],names[r['method']],*[int(r[j]) for j in ('n','triples','n_d','d_min','d_med','d_max')]] for r in read('by_length')),{i:num for i in range(3,9)},'D5',None)
sheet('Пересечения','06     Какие пары совпали у разных способов','Строка — точная комбинация способов, которым доступна пара (n, d). В срезах вне общего диапазона BCH не участвует. Итог по срезу можно суммировать.',['Срез','Произведение','Прямая сумма','Плоткин','BCH · правило','Пар (n, d)'],[24,21,21,18,21,18],[[scopes[r['scope']],*[{'0':'Нет','1':'Да','':'Не участвует'}[r[m]] for m in ['tensor','sum','plotkin','bch_rule']],int(r['nd'])]for r in read('nd_intersections')],{6:num})
notes=[('Источник','Каталог S: 1 743 274 аттестованных в проекте записи Duplichan, 21 697 разных троек. Источники: strict_database.csv и strict_examples.csv.'),('Шаг','Использованы все пары исходных троек, в том числе две одинаковые. Один шаг: полученные коды заново не комбинируются.'),('Произведение','n = n₁n₂, k = k₁k₂, d = d₁d₂. Для коммутативной операции учтены 235 390 753 неупорядоченные пары с повторениями.'),('Прямая сумма','n = n₁ + n₂, k = k₁ + k₂, d = min(d₁, d₂). Те же 235 390 753 пары, результаты дедуплицированы внутри метода.'),('Плоткин','n = 2n₁ при n₁ = n₂, k = k₁ + k₂, d = min(2d₁, d₂). Учтены 10 190 605 упорядоченных пар.'),('BCH · архив','Это только существующие 275 матриц G из controls_275.zip, отобранные ранее по парам (n, k). Не считать их всем семейством BCH.'),('BCH · правило','Для заданных n, k берётся наибольшее D = 2^s при 2 ≤ s < m и n − 1 − m(D/2 − 1) ≥ k; m = ⌈log₂ n⌉. Это достаточное условие из раздела 4 theory/distance_bounds.md, а не перечисление всех BCH.'),('Общий диапазон','128 ≤ n ≤ 512; 1/4 ≤ k/n ≤ 3/4. Это иллюстративные границы для сопоставления. Внутренние распределения параметров не выровнены. Строка S — справочно, не пятый способ в пересечениях.'),('Без kᵢ = 1','Удаляются коды повторения из каталога компонентов. Если тройка достижима и с ними, и без них, она остаётся. Это не удаление всех тривиальных структур.'),('Что не посчитано','Все числа вне архива относятся к параметрам. Здесь нет ни числа неэквивалентных кодов, ни распределения случайно взятых матриц, ни оценок качества или скорости методов.'),('Контроль','Пары (n, d) проверены независимо по множествам расстояний. В общем диапазоне второй подсчёт распределений использует двоичные маски размерностей. Дополнительно сверены 24 среза по длине.')]
sheet('Как считали','07     Условия и источники','Срезы и операции пересекаются. Число различных троек внутри каждого способа — не число матриц и не количество независимых наблюдений.',['Понятие','Описание'],[26,107],notes,freeze='B5',rowh=46)
wb.save(D/'diversity.xlsx');print('Created',len(wb.worksheets),'sheets, PDF and chart',flush=True)
