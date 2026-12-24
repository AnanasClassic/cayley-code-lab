"""Inventory of declared parameters, keeping the logical object in every row.
No external data required: uses the audited exports. See also data/README.md.
"""
from shared import *
from collections import Counter
import sys
out=Path(sys.argv[1]) if len(sys.argv)>1 else D
sources={r['id']:r for r in read(ROOT/'literature/sources.csv')}; src=[];par=[]
def entry(key,refs,name,unit,families,fmt,origin,evidence,proof,logs,limitations,path,records):
 c=Counter();spaces=set();shape=set();nf=0
 for n,k,role,d,u,m,v,ident in records:
  n,k,d,u,m,v=map(int,[n,k,d or 0,u or 0,m,v]); assert 0<k<=n and 0<=d<=n and 0<=u<=n and 0<=v<=m and (not v or d)
  c[n,k,role,d,u]+=m;c[n,k,role,d,u,'A']+=v
  if ident:spaces.add(ident)
  if m:shape.add((n,k));nf+=m
 # Count separately: blank is neither zero nor an implicit minimum.
 rows=[]
 for l in sorted(x for x in c if len(x)==5):
  n,k,role,d,u=l;rows.append(dict(source=key,n=n,k=k,meaning=role,value=d or '',second_endpoint=u or '',records=c[l],verified_exact_subset=c[l+('A',)]))
 if key not in ('frame','open_v1','Random24','controls'):par.extend(rows)
 def rg(field):
  v=[r[field]for r in rows if r[field]];return (min(v),max(v)) if v else ('','')
 labels=set((r['n'],r['k'],r['value'])for r in rows if r['value']);kind='; '.join(sorted(set(r['meaning']for r in rows)))
 assert nf==sum(r['records']for r in rows)
 R=refs.split(); lic=' | '.join(dict.fromkeys(sources[r]['license']for r in R)) if R else ('По согласованию с проектом; не для открытой выкладки' if key!='controls' else 'Новый результат проекта. Решение о публикации за авторами проекта')
 n1,n2=rg('n');k1,k2=rg('k');d1,d2=rg('value');a1,a2=rg('second_endpoint')
 src.append(dict(source=key,collection=name,record_unit=unit,records=nf,unique_nk=len(shape),fixed_spaces=len(spaces)or '',distinct_nkv= len(labels),n_min=n1,n_max=n2,k_min=k1,k_max=k2,meaning=kind,value_min=d1,value_max=d2,second_min=a1,second_max=a2,with_value=sum(r['records']for r in rows if r['value']),verified_exact_subset=sum(r['verified_exact_subset']for r in rows),families=families,format=fmt,matrix_origin=origin,value_origin=evidence,check_or_certificate=proof,logs=logs,limits=limitations,export=path,source_keys=refs,access=' | '.join(sources[r]['url']for r in R)if R else 'локальная коллекция',rights=lic))
C=read(D/'catalog_final.csv');q=read(D/'strict_database.csv'); mask=(D/'strict_mask.bin').read_bytes();old=read(D/'duplichan_v102_crosswalk.csv')
assert len(mask)*8==15019032
assert sum(x.bit_count()for x in mask)==1743274
s={(r['n'],r['k'],r['d']):int(r['verified'])for r in q}
assert sum(s.values())==1743274 and len(s)==57451
# In D102 we only count certificates in the explicitly repeated small spectrum, not other proofs from the project.
small={t['id']for t in read(D/'small_spectra.csv')if t['source']=='D102'}
entry('D102','Z102','Duplichan 2.102','полином в файле','1: циклические','TXT n k d g8 D','сдвиги g, коэффициенты из восьмеричной строки','заявленное точное вычисление, B1','полные спектры k≤10 (только этот слой в счётчике); отдельно 39 входов ШАД; все строки связаны с D20','журналы партий и примеров, не индивидуальные нижние сертификаты','пороговый выбор; не полный набор длин и классов; зависит от D20 при повторном использовании','duplichan_v102_crosswalk.csv',[(a['n'],a['k'],'reported_d',a['d'],'',1,int(a['row102']in small),'')for a in old])
for subset in [False,True]:
 entry('S'if subset else'D20','D20','Проверяемая часть D20'if subset else'Duplichan 20.12.26','полином в файле','1: циклические','TXT в ZIP, n k d g8 D','сдвиги g в F₂[x]/(xⁿ−1)','B1 по автору; часть имеет независимые выводы','кратные корни, элементарные границы и спектры; независимый повтор двух реализаций. Счётчик = S','coverage.txt, GUAVA 2000, журналы Z114; не все индивидуальные доказательства','не складывать с D102, S или проверкой GUAVA. Классы по множителям, не все перестановки','strict_database.csv + strict_mask.bin',[(r['n'],r['k'],'exact_d'if subset else'reported_d',r['d'],'',r['verified'if subset else'total'],r['verified'],'')for r in q if not subset or int(r['verified'])])
for nm,ref in [('102','Z102'),('114','Z114')]:
 r=[a for a in read(D/'construction_bounds.csv')if a['release']==nm]
 entry('R'+nm,ref,'Duplichan: улучшения '+nm,'итоговая ячейка','4 типа корней: input, X, XX, Y1','GAP, Magma, журналы','цепочки изменений параметров и сборок','нижняя гарантия на конструкцию → нижняя граница оптимума','проверены цепочки и размеры, но не все предпосылки о d и не верхние границы','construct.g/.mag, печатные итоги','не d результата; общие корни; счёт улучшений относительно конкретной версии','construction_graph.csv + construction_bounds.csv',[(t['n'],t['k'],'lower_optimum',t['published_bound'],'',1,0,'') for t in r])
entry('CT29','CT29 CT','CodeTables / grasslTable.txt','пара параметров','не определено: нет выборки матриц','TXT, таблица','не приложены к снимку','границы на оптимум всех линейных кодов','равенство на 7037 парах по таблице; не присваивать любой матрице','не вложены для всех ячеек','удалённый сайт может обновиться; все данные привязаны к снимку','grassl_snapshot.csv',[(r['n'],r['k'],'optimum_interval',r['L'],r['U'],1,0,'')for r in read(D/'grassl_snapshot.csv')])
entry('GUAVA','GUAVAdata','GUAVA: статический codes2.g','ключ в файле','не число семейств: 9 типов исполнимого выражения','GAP','188 выражений, 862 false','справочная метка ключа','проверен текст, не расчёты','нет трассы по экземплярам','не вся база и не выборка 1050 готовых матриц','guava_static.csv',[(r['n'],r['k'],'key',r['listed'],'',1,0,'')for r in read(D/'guava_static.csv')])
entry('GUAVAsample','Z114 D20','Контроль Duplichan через GUAVA','выбранная запись D20','1: циклические','4 журнала','подмножество 7…127 нечётных','d из D20, 1957 оконченных сверок','сверен отбор и результаты, 35 попали в S','доступны, 43 остановки','включено в D20, не дополнительное независимое множество','guava_logs.csv',[(r['n'],r['k'],'reported_d',r['d'],'',1,r['verified_in_strict_mask'],'')for r in read(D/'guava_logs.csv')])
for key in ['Webster1','Webster2','ACM994','CAT']:
 g=[r for r in C if key=='CAT' or r['source']==key]; web=key.startswith('Webster')
 entry('H10'if key=='ACM994'else key,'Wdata'if web else'CALGO994'if key=='ACM994'else'Wdata CALGO994',{'Webster1':'Webster, табл. 4–5','Webster2':'Webster, табл. 6–7','ACM994':'Hernando, десять из mat_perf','CAT':'Каталог проекта'}[key],'матрица','; '.join([str(len({r['family']for r in g}))+' рубрик(и)']+sorted(set(r['family']for r in g))),'G,H; XLSX для серий W','W: таблицы и протографы; H: файлы CALGO, привязка всех матриц','Magma completed / слово для W, статья и CALGO для H','для части независимые конечные доказательства; см. catalog_final','у W: Excel, часть журналов обрезана; у H: таблицы, не полные трассы','три поднабора уже входят в CAT. Дистанции выбранных построений, не оптимумы','catalog_final.csv',[(r['n'],r['k'],'upper_word'if r['role']=='word only'else'reported_d',r['declared'],'',1,int(r['final']=='A2'),r['space']) for r in g])
add=read(D/'additional_collections.csv')
for key in sorted({r['collection']for r in add}):
 web=key.startswith('web');g=[r for r in add if r['collection']==key]
 entry(key,'Wdata'if web else'CALGO'+key[3:],key+' · входные файлы','блок файла'if web else'файл .in','не установлено, смешанный набор','G','выгрузка CodeTables из examples' if web else 'архив исполняемых примеров и тестов','метка из ключа/имени, не автоматически точное d','только полные ранги с меткой при k≤10 в счётчике','логов для каждой метки нет','пересечения между файлами; k по заголовку. Для фактического ранга смотреть rank, есть и 0; нулевые метки не использовать','additional_collections.csv',[(r['n'],r['k'],'file_label' if r['role']!='missing'else'missing',r['d_in_file']if r['role']!='missing'else'', '',1,int(r['audit']=='small match'),r['G_space'])for r in g])
rptu=read(D/'rptu_tables.csv')
entry('RPTUbin','RPTU','RPTU ML: 8 таблиц с двоичными длинами','строка веб-таблицы','8 разделов, не классы эквивалентности','ссылки на alist и txt','разные стандарты, статьи и примеры','только ячейки dmin, параметр t оставлен в отдельном файле','текстовая сверка. Матрицы только в RPTU2','симуляции канала не удостоверяют минимум','без NB-LDPC и символьных RS. Нужна проверка каждого кода','rptu_tables.csv',[(a['N'],a['K'],'reported_d' if a['column']=='dmin'and a['value'] else 'missing',a['value'] if a['column']=='dmin' else '', '',1,0,'') for a in rptu if a['units']=='binary'])
entry('RPTU2','RPTU RT RMK Mac','RPTU / MacKay: два проверенных объекта','матрица H','1 широкая: LDPC','alist','две матрицы сайта, не весь архив','столбец dmin таблицы LDPC на RPTU, не файлы симуляции','сверены H, слова весов 20 и 8 и связь с другими входами; обе минимальности здесь условны','публичные итоги, не полные сертификаты','Tanner и MacKay уже в проекте, не два новых объекта','catalog_final.csv + legacy31.csv',[(155,64,'reported_d',20,'',1,0,'T'),(204,102,'reported_d',8,'',1,0,'M')])
entry('frame','','ШАД 16.12','строка с отсечкой','52 ярлыка','H, журналы','сводка и входы','только доказанные здесь или заявленные из D102','56 автономных сертификатов; остальные интервальны при строгом фильтре','сверены три основные серии','не выборка независимых кодов','evidence_status.csv + verified_intervals.csv',[(r['n'],r['k'],'exact_d' if r['exact']else'reported_d'if r['label']else'missing',r['label'],'',1,int(bool(r['exact'])),r['space'])for r in read(D/'evidence_status.csv')])
entry('open_v1','','ШАД v1 открытые','вход','4 панели; ярлыки не являются классификацией','H','open.zip','исходные ориентиры и независимые проверки A2 у PAPER140 и COMMON48','38 + 17 независимо проверенных (17 без исходной метки, отражены в frame, здесь также указаны)','PAPER140 и др. панели','SEALED не вскрывались и не включались; 192 COMMON48 повторяются','v1_final.csv',[(r['n'],r['k'],'exact_d'if r['audited']=='A2'else'legacy_target'if r['target']else'missing',r['proved_L'] if r['audited']=='A2'else r['target'],'',1,int(r['audited']=='A2'),r['space'])for r in read(D/'v1_final.csv')if r['in_open_zip']=='1'])
entry('Random24','','ШАД 02.12','вход','1: плотные','H, базы','локальная серия','пять флагов exact, 19 слов','слова, базисы, счётчики проверены. Запуски не повторялись','есть, не полное доказательство','5 также EXTRA31','random24.csv',[(200,100,'local_claim' if r['status']=='exact'else'upper_word',r['U_verified'],'',1,0,r['space'])for r in read(D/'random24.csv')])
entry('controls','','ШАД синтетическая проверка','новый код','1: подкоды BCH','G','детерминированная сборка','доказательство на поле и известный носитель','проверка каждой матрицы в ZIP без генератора','сводный акт и валидатор','не переносить метки','controls.csv',[(r['n'],r['k'],'exact_d',r['d'],'',1,1,'')for r in read(D/'controls.csv')])
put(out/'source_catalog.csv',src);put(out/'published_parameters.csv',par)
assert len({r['source']for r in src})==len(src)
for r in src:print(*(r[k]for k in 'source records unique_nk distinct_nkv verified_exact_subset'.split()))
