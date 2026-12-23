page('SCALE360   /   Как меняется отрыв SUM† от QDistEvol','По вертикали — средний вес QDistEvol минус средний вес SUM†, в битах. Выше нуля выигрывает SUM†. Убывание линии означает сокращение отрыва.')
axes=fig.subplots(2,3,sharey=True)
fig.subplots_adjust(left=.075,right=.965,top=.755,bottom=.18,hspace=.42,wspace=.13)
with (out/'scale-gap.csv').open('w') as store:
 writer=csv.writer(store);writer.writerow(['family','k/n','seconds','matrices','qdistevol_minus_sum'])
 for row,f in enumerate(['dense','regular']):
  for col,q in enumerate([1,2,3]):
   ax=axes[row,col]
   mask=[i.split('-')[1]==f and int(i.split('-')[3])*4==q*int(i.split('-')[2]) for i in ids]
   assert sum(mask)==60
   dz=(W['QDistEvol'][mask]-W['SUM'][mask]).mean(axis=0)
   for t,z in zip(ts,dz):writer.writerow([f,q/4,t,60,z])
   ax.set_title(['Плотные','Регулярные'][row]+'   ·   k/n = '+'¼½¾'[col],weight='bold',loc='left',pad=11)
   ax.set_xscale('log');ax.set_xlim(.1,120);ax.set_xticks([.1,1,10,120],['0,1 с','1 с','10 с','120 с']);ax.minorticks_off();ax.set_ylim(-1.6,21.4);ax.set_yticks([0,5,10,15,20]);ax.grid(alpha=.22)
   ax.axhline(0,lw=.9,color='#555');ax.plot(ts,dz,color=pal['SUM'],lw=2.4)
   ax.text(.95,.846,('К 120 с   '+f'{dz[-1]:+.2f}'.replace('+0.00','0.00')).replace('.',','),transform=ax.transAxes,ha='right',color=pal['SUM'],weight='bold',size=13)
finish('scale-gap','В каждой панели 60 матриц и один старт на метод. По горизонтали — время поиска в логарифмическом масштабе. Шкалы одинаковы во всех панелях.','На регулярных матрицах при k/n = ¾ оба метода достигли минимума во всех 60 запусках к 120 с. Эти кривые не позволяют судить о поведении за пределами 120 с.')
bigmeta={r['id']:r for r in json.load(open('rc14/larger.json'))}
big=c.defaultdict(dict)
with tarfile.open('../tmp/update14.tgz')as tf:
 for item in tf:
  if not item.name.startswith('data/large-'):continue
  a=json.load(tf.extractfile(item));i=a['id'];m=a['m'];assert a['sec']==120 and a['events'] and m not in big[i]
  verify(bigmeta[i],Path('rc14/largeH',i+'.txt').read_bytes(),a['events'],a['wall'])
  big[i][m]=min(w for t,w,_ in a['events'] if t<=120)
complete=[i for i in sorted(bigmeta) if set(big[i])==set(warm)]
print('COMPLETE',len(complete))
with (out/'n960.csv').open('w')as h:
 w=csv.writer(h);w.writerow(['id','complete',*warm])
 for i in sorted(bigmeta):w.writerow([i,int(i in complete),*[big[i].get(m,'') for m in warm]])
page('Длина 960   /   Вес найденного слова через 120 секунд',f'{len(complete)} из 18 матриц × 1 старт. Левее — меньше вес. Прочерк — ещё нет результатов всех пяти методов.')
legend(warm,True)
axes=fig.subplots(1,3,sharey=True)
fig.subplots_adjust(left=.165,right=.965,top=.75,bottom=.18,wspace=.17)
for col,q in enumerate([1,2,3]):
 ax=axes[col];ax.set_title('k/n = '+'¼½¾'[col],weight='bold',pad=15,size=15)
 ordered=[f'large-{f}-960-{q*240}-{j:02d}' for f in ['dense','regular','irregular'] for j in range(2)]
 ax.set_ylim(5.55,-.55);ax.set_yticks(range(6),[f'{u}   {j}'for u in ['Плотная','Регулярная','Нерегулярная']for j in [1,2]])
 ax.axhspan(1.5,3.5,color='#f4f4f4',lw=0);ax.grid(axis='x',alpha=.25);ax.set_xlabel('Вес, бит',labelpad=10)
 for j,i in enumerate(ordered):
  if i not in complete:ax.text(.5,j,'—',transform=ax.get_yaxis_transform(),ha='center',va='center',size=18,color='#777');continue
  for u,m in enumerate(warm):ax.scatter(big[i][m],j+(u-2)*.132,color=pal[m],s=40)
 ax.set_xlim(left=0,right=max([max(big[i].values()) for i in ordered if i in complete]+[10])*1.10)
finish('length-960','Одна строка в каждой панели — одна матрица. Точки смещены по вертикали в порядке легенды. Шкалы веса различаются между панелями.','В регулярных матрицах три единицы в столбце. В нерегулярных — две, три или четыре. Истинный минимум не установлен. Выборка мала для выводов о масштабировании.')
