from pathlib import Path
import collections, csv, io, zipfile, math
import pymupdf,openpyxl
from PIL import Image
D=Path(__file__).resolve().parent
with zipfile.ZipFile(D/'diversity.xlsx') as z:assert z.testzip() is None
w=openpyxl.load_workbook(D/'diversity.xlsx',read_only=True,data_only=True)
assert len(w.sheetnames)==7
print({n:w[n].max_row for n in w.sheetnames})
def data(f):
 with (D/'tables'/f).open(encoding='utf-8-sig') as file: return list(csv.DictReader(file))
methods=['sum','tensor','plotkin','bch_rule'];names={'tensor':'Произведение','sum':'Прямая сумма','plotkin':'Плоткин','bch_rule':'BCH · правило','bch_ready':'BCH · архив','source':'Каталог S'};rev={v:k for k,v in names.items()};scope={'Все':'all','Общий диапазон':'window','Без kᵢ = 1':'no_rep'}
T=collections.defaultdict(dict)
for r in data('window_nd.csv'):T[int(r['n']),int(r['d'])][r['method']]=int(r['different_k'])
assert len(T)==5984 and sum('sum' in t or 'bch_rule' in t for t in T.values())==5851
assert w['Пары'].max_row==len(T)+4
for i,row in enumerate(w['Пары'].iter_rows(min_row=5,values_only=True)):
 n,d,r,j,*v=row;assert math.isclose(r,d/n) and 128<=n<=512 and (n,d) in T
 t=T.pop((n,d));assert len(t)==j and v==[t.get(m) for m in methods]
assert not T
sums={(r['method'],r['scope']):r for r in data('summary.csv')}
for row in w['Параметры'].iter_rows(min_row=5,values_only=True):
 s,m,*vs=row;r=sums[rev[m],scope[s]]; assert vs[:-1]==[int(r[x]) for x in ('nkd','nk','nd','n','k','r','d')];assert math.isclose(vs[-1],1-int(r['delta_lt_10pct'])/int(r['nkd']),abs_tol=1e-14)
q={(r['method'],r['scope'],r['feature']):r for r in data('quantiles.csv')}
for i,t in enumerate(w['Квантили'].iter_rows(min_row=5,values_only=True)):
 s,m,f,*v=t;r=q[rev[m],scope[s],['n','k','r','d','R','delta'][i%6]];assert all(math.isclose(float(r[k]),z) for k,z in zip(['min','p10','p50','p90','max'],v))
lengths=data('by_length.csv');assert w['Длины'].max_row==len(lengths)+4
for row,r in zip(w['Длины'].iter_rows(min_row=5,values_only=True),lengths):
 s,m,*v=row;assert rev[m]==r['method'] and scope[s]==r['scope'] and v==[int(r[k]) for k in ('n','triples','n_d','d_min','d_med','d_max')]
for row,r in zip(w['Сравнение'].iter_rows(min_row=5,max_row=8,values_only=True),data('window_pairs_summary.csv')):
 m,l,g,np,ex,tr,d,rate,b,c=row;assert rev[m]==r['method'];a=sums[rev[m],'window'];assert [l,g,np,tr]==[int(a[k]) for k in ['n','d','nd','nkd']];assert [ex,d,b]==[int(r[k]) for k in ['exclusive_nd','median_d','nd_delta_ge_10pct']] and math.isclose(rate,float(r['p50_delta'])) and math.isclose(c,b/np)
for row,r in zip(w['Пересечения'].iter_rows(min_row=5,values_only=True),data('nd_intersections.csv')):
 s,*a,num=row;assert scope[s]==r['scope'] and num==int(r['nd']) and a==[{'1':'Да','0':'Нет','':'Не участвует'}[r[m]] for m in ('tensor','sum','plotkin','bch_rule')]
w.close();print('Workbook checked; all 5984 n,d rows, full length table, summary, quantiles and intersections OK')
doc=pymupdf.open(D/'diversity.pdf');assert len(doc)==2
for p in doc:
 spans=[s for b in p.get_text('dict')['blocks'] if 'lines' in b for l in b['lines'] for s in l['spans']]
 for i,s in enumerate(spans):
  box=pymupdf.Rect(s['bbox']);assert box.x0>12 and box.y0>12 and box.x1<p.rect.width-12 and box.y1<p.rect.height-12
  assert not any((box&pymupdf.Rect(b['bbox'])).get_area()>1 for b in spans[i+1:])
 assert p.get_pixmap().width>900 and '\ufffd' not in p.get_text()
 print('PDF page',p.number+1,'text blocks checked',len(spans))
full=''.join(''.join(p.get_text().split())for p in doc)
for n in (5984,5851,5354,804,972,1158,77290849,624136,56803,21697): assert str(n) in full,n
with Image.open(D/'length_distance.png') as im:print('chart',im.size);im.verify()
print('PASS')
