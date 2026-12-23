"""Check the metadata and the actually stored log tails, keeping the authors' flags."""
from shared import *
import openpyxl
R=read(D/'webster_trace.csv'); C={r['id']:r for r in read(D/'catalog_final.csv')};X=[]
for j in ('1','2'):
 b=openpyxl.load_workbook(CACHE/('web'+j+'.xlsx'),read_only=True,data_only=True); mg=list(b['magma'].values); an=list(b['analysis'].values)
 for r in R:
  if j!=r['workbook']: continue
  n,k,d=map(int,(r['n'],r['k'],r['d_in_key'])); m=mg[int(r['magma_row'])-1];a=an[int(r['analysis_row'])-1]; assert a[0]==m[0] and int(r['completed_AQ'])==a[42];s=m[8].replace('\\n','\n');ok1=('\n'+str(d)+'\n\nTotal time:') in s; ok2=f'Final Results: lower = {d}, upper = {d},'in s;assert int(ok2)==int(r['log_final']); assert ok1 or r['log_last_255']=='1'; assert not ok1 or a[42]
  c=C[r['id']];assert int(c['k'])==k and int(c['n'])==n
  X.append(dict(id=r['id'],book=j,n=n,k=k,d=d,selection_rate_1over3_2over3=int(n<=3*k<=2*n)if j=='1'else '',AQ=int(a[42]),printed_return_d=int(ok1),printed_both_bounds=int(ok2),truncated_255=int(r['log_last_255']),has_magma_version=(s.split('Magma ')[1].split()[0]if'Magma V'in s else ''),magma_sha256=sha(m[8].encode())))
put(D/'magma_journals.csv',X)
def msg(X):
 return dict(rows=len(X),outside_band=sum(r['selection_rate_1over3_2over3']==0 for r in X),ct_below=sum(r['book']=='1'and 3*r['k']<r['n']for r in X),completed=sum(r['AQ']for r in X),eq_bounds=sum(r['printed_both_bounds'] for r in X),final_int=sum(r['printed_return_d']for r in X),version=collections.Counter(r['has_magma_version']for r in X),truncated_completed=[r['id']for r in X if r['AQ']and r['truncated_255']])
res={'all':msg(X),'CT':msg(X[:121]),'CT_table4':msg([r for r in X if r['book']=='1'and r['n']<=100]),'LP':msg(X[121:])}; assert len([r for r in X if r['book']=='1'])==121 and X[120]['book']=='1';print(res);dump(V/'magma_journals.json',res)
