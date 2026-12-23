from pathlib import Path
import json,sys,statistics as st,collections
def summary(label):
    m=collections.defaultdict(list)
    for path in Path('results',label).glob('*.json'):
        d=json.loads(path.read_text());a=d['cmd'];v=d['output'].splitlines()[-1].split()
        assert v[0]=="EXCLUDED" and v[1]==a[3] and v[4]==a[4]
        m[int(a[3]),int(a[4])].append(d['wall']*int(a[-2])/3600)
    for w in sorted(set(k[0]for k in m)):
        print(w,'mean(sd) CPUh/root',' '.join('%s=%.4g(%.2g)'%(k[1],st.mean(y),st.pstdev(y))for k,y in sorted(m.items(),key=lambda z:st.mean(z[1]))if k[0]==w))
if __name__=="__main__":
    for name in sys.argv[1:]:summary(name)
