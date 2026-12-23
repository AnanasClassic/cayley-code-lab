article_ids={i for i,z in ref.items() if 'QDistEvol' in z['paper']}
assert article_ids=={i for i,z in ref.items() if z['group']in ['CodeTables','LDPC']} and len(article_ids)==140
aa=[a for (i,j),a in hits.items() if i in article_ids and ref[i]['exact']]
assert len(aa)==390 and all(a['SUM']<a['QDistEvol'] for a in aa)
page('WEB171   /   Матрицы из статьи о QDistEvol','В WEB171 входят 140 матриц из двух таблиц статьи и 31 дополнительная матрица. Ниже приведены наши замеры на mipt-prep.')
fig.text(.04,.786,'Какие матрицы вошли в сравнение',size=16,weight='bold')
fig.text(.04,.735,'Таблица 5   ·   CodeTables. Для всех 121 матрицы известен минимум. Все вошли в сравнение по времени.',size=13)
fig.text(.04,.695,'Таблица 7   ·   LDPC. Из 19 матриц вошли 9 с доказанным минимумом. Для оставшихся 10 отдельно измерялось время до верхней границы.',size=12)
fig.text(.04,.611,'130 матриц × 3 старта   /   Прогретые процессы, лимит 1 с',size=16,weight='bold')
body=[]
with (out/'paper130.csv').open('w') as fh:
 w=csv.writer(fh);w.writerow(['method','median_ms','hits_10ms','hits_1s','SUM_faster','tie','SUM_slower'])
 for m in warm:
  times=[a[m] for a in aa];z=st.median(times)*1000;h10=sum(t<=.01 for t in times);h1=sum(t<=1 for t in times)
  triplet=[sum(a['SUM']<a[m] for a in aa),sum(a['SUM']==a[m] for a in aa),sum(a['SUM']>a[m] for a in aa)]if m!='SUM'else ['—']*3
  body.append([names[m],val(z),h10,h1,*triplet]);w.writerow([names[m],z,h10,h1,*triplet])
grid(['Метод','Медиана\nмс ↓','За 10 мс\nиз 390 ↑','За 1 с\nиз 390 ↑','SUM†\nбыстрее','Ничья','SUM†\nмедленнее'],body,{(0,1),(0,2),(1,2),(0,3),(1,3),(2,3),(4,3)},[.04,.24,.92,.344])
fig.text(.04,.184,'SUM† достиг минимума раньше QDistEvol во всех 390 парах. В 389 парах оба метода уложились в секунду.',size=13,weight='bold')
finish('web-paper','Источник матриц — Webster, Jacob и Higgott, Distance-Finding Algorithms for Quantum Codes and Circuits, arXiv 2603.22532v2, § 5.2.','Время до первого попадания измерено в нашем эксперименте. Протокол статьи отличается. Серый фон отмечает лучшие результаты в каждом столбце.')
