from qpanel import *
d,pl,H=getplan('scale360')
for i in ['scale1-dense-488-244-00','scale1-regular-488-244-00','scale1-dense-732-549-01','scale1-regular-732-549-07']:
 path=P('scaleH',i+'.txt')
 for m in ['MLP','SUM']:
  os.environ['ROUNDS']='75'
  def test(bin):
   cmd=[bin+'/modelwide',str(path),pl['methods'][m][1],'36122101','60','0']
   r=subprocess.run(cmd,text=True,capture_output=True,check=True)
   e=[[float(p[1]),int(p[2]),list(map(int,p[3:]))] for p in map(str.split,r.stdout.splitlines()) if p and p[0]=='W']
   verify(H[i],path.read_bytes(),e,61);assert e
   return [v[1:] for v in e]
  x=test('ext')
  if H[i]['k']<=512:assert x==test('build')
  print(i,m,len(x),'OK')
