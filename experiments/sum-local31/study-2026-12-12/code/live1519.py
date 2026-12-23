from full14 import *
def get(l):
 z={};routes=[];different=[]
 for f in sorted(P('../tmp/live1519/results',l).glob('*.json.gz')):
  x=json.load(gzip.open(f));i=x['name'];assert i not in z
  a={r['method']:r['events'] for r in x['rows']};z[i]=[a]
  def route(m):return [t[2]for r in x['rows'] if r['method']==m for t in r['counts'].get('trace',[])if t[:2]==['F','route']]
  if route('part')!=route('local'):routes.append(i)
  if best(a,'part')!=best(a,'local'):different.append((i,best(a,'local'),best(a,'part')))
 if l=="common48":print("split",[(len(q),compare("part",q))for q in [{i:r for i,r in z.items()if (i in routes)==b}for b in [True,False]]])
 print(l,len(z),len(routes),different[:8],Counter(i.split('-')[1]for i in z if '-'in i))
 for m in ['part','support','QDistEvol','QDistRndMW','rwAuto','Sisyphus','MLP','SUM','BP-OSD']:
  print(m,compare(m,z))
 return z
S=get('scale360');C=get('common48')
for g in ['dense','regular']:
 print(g,[compare(m,{i:a for i,a in S.items() if g in i}) for m in ['rwAuto','Sisyphus','part']])
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
fig,axs=p.subplots(1,2,figsize=(13,5.8))
fig.subplots_adjust(left=.13,right=.97,top=.76,bottom=.19,wspace=.43)
fig.text(.04,.915,'local31   /   Средний выигрыш по весу к 120 секундам, бит',fontsize=20,weight='bold')
fig.text(.04,.84,'14 декабря, 15:19 мск   •   По одному старту на матрицу   •   Справа от каждого столбца — победы / ничьи / поражения')
with (out/'live1519.csv').open('w')as f:
 w=csv.writer(f);w.writerow(['dataset','id','method','best120'])
 for ax,z,title in zip(axs,[S,C],['SCALE360   ·   304 матрицы','COMMON48   ·   32 матрицы']):
  for i,arr in z.items():
   for m in arr[0]:w.writerow([title.split()[0],i,m,best(arr[0],m)])
  ax.set_title(title,loc='left',weight='bold')
  for j,m in enumerate(['QDistRndMW','QDistEvol','rwAuto','Sisyphus','MLP','SUM','part','support']):
   a,b,c,d=compare(m,z);v=-d
   ax.barh(j,v,color='#ba551e'if m=='part'else '#127e78',height=.61)
   ax.text(v+.014*(6 if z==S else 18),j,f'{v:.3f}   ({a}/{b}/{c})',va='center',fontsize=9)
  ax.set_yticks(range(8),['QDistRndMW','QDistEvol','m4riRW Auto','Sisyphus','MLP','SUM','prior22','support'])
  ax.invert_yaxis();ax.set_xlim(0,9 if z==S else 28);ax.spines[:].set_visible(False);ax.set_xticks([]);ax.tick_params(length=0)
fig.text(.04,.077,'Шкалы разные. Учтены только полностью завершённые блоки. Оба набора открытые, результаты предварительные.',size=10)
for ext in ['png','pdf']:fig.savefig(out/('live1519.'+ext),dpi=140)
