from pathlib import Path as P
s=P('modelwide.cpp').read_text()
for a,b in [('if(x.k>512)throw runtime_error("packed ids require k<=512");',''),('else memset(slot,0,buckets*sizeof(U));','else {memset(slot,0,buckets*sizeof(U));memset(ids,0,buckets*sizeof(int));}'),('}else slot[key]=(s&~U(65535))|U((i<<8)|j);','}else {slot[key]=(s&~U(65535))|U((i<<8)|j)&65535;ids[key]=(i<<10)|j;}'),('int id=idx(packed);','int id=ids[key];'),('int i=id>>8,j=id&255;', 'int i=id>>10,j=id&1023;'),('ids[pos++]=(i<<8)|j','ids[pos++]=(i<<10)|j'),('quad(id>>8,id&255,b,c)','quad(id>>10,id&1023,b,c)')]:
 assert s.count(a)==1,a
 s=s.replace(a,b)
P('modelwide_ext.cpp').write_text(s)
s=P('labqueue.py').read_text().replace('v=run(path,meta[i],seed,m,pl,root)',"""ext=m in ('SUM','MLP') and meta[i]['k']>512
    v=run(path,meta[i],seed,m,pl,P('ext').absolute() if ext else root)
    if ext:v['extended_model_sha256']=digest(P('ext/modelwide').read_bytes())""")
s=s.replace("print('FAIL',label,cpu,j,i,m,traceback.format_exc())\n    return","print('FAIL',label,cpu,j,i,m,traceback.format_exc())\n    break\n  if len(rows)!=len(order):continue")
P('labqueue2.py').write_text(s)
