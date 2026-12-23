"""Algebraic checks of published *bounds*. Distances of ingredients are premises."""
from shared import *
from database import grassl,pat
from collections import Counter,defaultdict
import lzma

def triples(t):return [tuple(map(int,m))for m in re.findall(r'\[(\d+), (\d+), (\d+)\]',t)]
def mul_eq(n,g,h):
 for u in range(1,n):
  if math.gcd(n,u)==1 and rem(sum(1<<((u*i)%n)for i in range(g.bit_length())if g>>i&1),h)==0:return u
 raise AssertionError((n,g,h))
def gcd(a,b):
 while b:a,b=b,rem(a,b)
 return a
def input_data():
 x=(CACHE/'construct.log').read_bytes();log1=re.findall(rb'^R\d+ .+',x,re.M);del x
 z=zipfile.ZipFile(CACHE/'114/runs-2026-12-20.zip');raw=lzma.decompress(z.read(next(i for i in z.namelist()if '1_full_dec20/construct.log.xz'in i)))
 log2=re.findall(rb'^R\d+ .+',raw,re.M);del raw
 oldmap={int(r['row102']):int(r['row20dec']or 0)for r in read(D/'duplichan_v102_crosswalk.csv')}
 fetch={int(j) for s in log2 for j in re.findall(rb'line (\d+)',s)}|{oldmap[int(j)]for s in log1 for j in re.findall(rb'line (\d+)',s)}
 assert 0 not in fetch
 z=zipfile.ZipFile(CACHE/'15m/cyclicCodeDatabase-2026-12-20.zip');db={}
 with z.open('cyclicCodeDatabase.txt')as f:
  for i,s in enumerate(f,1):
   if i in fetch:
    n,k,d,p,_=pat.fullmatch(s.rstrip()).groups();db[i]=(int(n),int(k),int(d),int(p,8))
    if len(db)==len(fetch):break
 return {102:log1,114:log2},oldmap,db

def run():
 logs,omap,db=input_data();mask=(D/'strict_mask.bin').read_bytes();grass=grassl();results=[];comp=[];summary={};bycell=defaultdict(dict)
 for rev,lg in logs.items():
  headers={s.split()[0].decode():s.decode()for s in lg};mag=(CACHE/('114/'if rev==114 else '')/'construct.mag').read_text();target={r['result']:tuple(int(r[c])for c in ('n','k','published_bound'))for r in read(D/'construction_bounds.csv') if int(r['release'])==rev}
  defs=re.findall(r'^// (\[\d+, \d+, \d+\]): (R\d+) (.+)\n\2 := ([^;]+);',mag,re.M);assert len(defs)==mag.count('assert Length(R')
  nodes={};auxset=set();Y=Counter();Ydiff=Counter();roots={};ident=set();multipliers=Counter();compcount=Counter();out=Counter();follow=Counter();cond=Counter();uses=Counter();ancestors=defaultdict(set)
  for pars,id,h,oper in defs:
   assert id not in nodes;P=triples(pars)[0];n,k,d=P;op=h.split()[0];prev='';Nshort='';extra='';AUX=''
   assert f'assert Length({id}) eq {n} and Dimension({id}) eq {k};'in mag
   if id in headers:
    s=headers[id];assert triples(s)[0]==P;kind=s.split(': ')[1].split()[0];op=kind;rt=id;depth=0
    data=re.findall(r'line (\d+)[^)]{0,35}\)? poly=([0-7]+)',s);assert len(data)==s.count('poly='),(id,s)
    polys=[];base=[];deps=[]
    for ordinal,(j,g) in enumerate(data):
     j=int(j);g=int(g,8);v=omap[j]if rev==102 else j;nn,kk,dd,p=db[v];deps.append(v);base.append((nn,kk,dd));polys.append(g)
     assert g.bit_length()==nn-kk+1 and not rem((1<<nn)+1,g)
     assert (nn,kk,dd)==triples(s)[ordinal+int(kind!='input')],s
     u=mul_eq(nn,p,g);multipliers[u]+=1;ident.add(v);verified=mask[(v-1)//8]>>((v-1)%8)&1
     comp.append(dict(release=rev,root=id,component=ordinal+1,source_row=j,D20_row=v,n=nn,k=kk,d_premise=dd,multiplier=u,verified_D20=verified,poly=oct(g)[2:]))
    expected=list(zip([t[0]for t in base],polys))[:3];assert expected==[(int(b),int(g,8))for b,g in re.findall(r'Cyc\((\d+), "([0-7]+)"\)',oper)]
    isA=all((mask[(v-1)//8]>>((v-1)%8)&1)for v in deps);N,K,dd=base[0]
    if kind=='input':assert P==(N,K,dd)
    elif kind=='Y1':
     m=int(s.split('set=')[1],8);assert int(re.search('OctalSet\\("([0-7]+)"',oper)[1],8)==m;assert oper.endswith(f', {k})')
     assert m<(1<<N)and m.bit_count()==N-n
     rank=len(rref(((polys[0]<<i)&m for i in range(K)),N));Nshort=K-rank;extra=Nshort-k
     assert Nshort>=k and d<=dd
     declared=int(re.search(r'(\d+) independent dual',s)[1])if ' independent dual'in s else 1
     assert N-n-rank>=declared;Y[declared]+=1;Ydiff[extra]+=1
    else:
     assert kind in ('X','XX');assert len(base)==(2 if kind=='X' else 4) and all(t[0]==N for t in base)
     aux=triples(s)[1+len(base):];assert len(aux)==(1 if kind=='X'else 2)
     assert list(x[:2]for x in aux)==[tuple(map(int,w))for w in re.findall(r'BestKnownLinearCode\(F, (\d+), (\d+)\)',oper)]
     for i,(l,m,w)in enumerate(aux,1):
      assert not rem(polys[i],polys[0]);assert m==K-base[i][1]and w<=grass[l,m][0];auxset.add((l,m,w))
     assert k==K and N+sum(x[0]for x in aux)==n;AUX=';'.join(','.join(map(str,y))for y in aux)
     if kind=='X':assert d<=min(base[1][2],dd+aux[0][2])
     else:
      assert all(rem(polys[3],g)==0 for g in polys[1:3]);assert polys[3].bit_length()==polys[1].bit_length()+polys[2].bit_length()-gcd(*polys[1:3]).bit_length()
      a,b=[t[2]for t in aux];assert d<=min(base[3][2],base[1][2]+b,base[2][2]+a,dd+a+b)
    roots[id]=(kind,tuple(sorted(deps)));compcount[kind]+=1
   else:
    prev=re.search(r'\((R\d+)\)',h)[1];old,rt,kind,depth,deps,isA=nodes[prev];depth+=1;assert old==triples(h)[0];x,y,z=old
    rule={'shortened':(x-1,y-1,z,f'Trim(ShortenCode({prev}, Length({prev})), {y-1})'),'punctured':(x-1,y,z-1,f'PunctureCode({prev}, Length({prev}))'),'extended':(x+1,y,z+z%2,f'ExtendCode({prev})'),'padded':(x+1,y,z,f'PadCode({prev}, 1)'),'subcode':(x,y-1,z,f'Trim({prev}, {y-1})')}
    assert (*P,oper)==rule[op],(id,op,rule[op],P,oper)
   nodes[id]=P,rt,kind,depth,deps,isA;published=id in target
   if published:
    assert target[id]==P;out[rt]+=1;follow[kind]+=1;uses.update(set(deps));cond[int(isA)]+=1;bycell[rev][n,k]=roots[rt]
    for index in deps:ancestors[index].add(rt)
   results.append(dict(release=rev,node=id,n=n,k=k,d_lower=d,final=int(published),previous=prev,operation=op,root=rt,root_type=kind,depth=depth,D20_rows=';'.join(map(str,deps)),all_cyclic_premises_A=int(isA),short_dimension=Nshort,trim=extra,aux_bound=AUX))
  assert not target.keys()-nodes.keys();assert headers.keys()==roots.keys()
  components=[];remaining=set(out)
  while remaining:
   group={remaining.pop()}
   while add:={y for rt in group for base in roots[rt][1]for y in ancestors[base]}-group:group.update(add)
   remaining-=group;components.append(sum(out[p]for p in group))
  summary[rev]=dict(total=len(nodes),final=sum(out.values()),roots=len(roots),roots_by_kind=dict(compcount),roots_used=len(out),final_by_kind=dict(follow),largest_roots=dict(out.most_common(5)),n_unique_aux=len(auxset),aux=sorted(auxset),Y=dict(Y),Y_extra=dict(Ydiff),component_mentions=sum(multipliers.values()),equivalences_other_than_identity=sum(multipliers.values())-multipliers[1],unique_cyclic=len(ident),cyclic_reaching_final=len(uses),top_cyclic_uses=dict(uses.most_common(5)),cyclic_premises_all_A=dict(cond),groups_joined_by_component=len(components),largest_groups=sorted(components,reverse=True)[:6])
  print(rev,{s:y for s,y in summary[rev].items()if s!='aux'})
 diff=Counter('same_root_type_and_component_set'if r==bycell[114][j]else 'only_same_type'if r[0]==bycell[114][j][0]else 'different_type'for j,r in bycell[102].items());print(diff)
 put(D/'construction_graph.csv',results);put(D/'construction_inputs.csv',comp);dump(V/'construction_graph.json',dict(v102=summary[102],v114=summary[114],overlap=dict(diff)))
if __name__=='__main__':run()
