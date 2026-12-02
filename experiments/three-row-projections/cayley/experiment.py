"""Public CayleyPy search with indexed completions and a tabular multi-step Q policy."""
import argparse
import ctypes
import functools
import json
import random
import sys
import time
from pathlib import Path
import numpy as np
import torch

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(HERE/'upstream'))
sys.path.insert(0,str(BASE))
from cayleypy import CayleyGraphDef,CayleyGraph,Predictor
from cayleypy.algo import BeamSearchAlgorithm
from inputs import get_input

CFG=json.loads((BASE/'protocol.json').read_text())['cayley']
CASE=json.loads((BASE/'case.json').read_text())
RESULT=BASE/'results'
torch.set_num_threads(2)
torch.use_deterministic_algorithms(True)
LIB=ctypes.CDLL(str(HERE/'projection.so'))
ptr=ctypes.c_void_p
LIB.create_index.argtypes=[ptr,ctypes.c_int];LIB.create_index.restype=ptr
LIB.drop_index.argtypes=[ptr];LIB.drop_index.restype=None
LIB.evaluate.argtypes=[ptr,ptr,ctypes.c_int,ctypes.c_int,ctypes.c_int,ptr,ptr,ptr]
LIB.evaluate.restype=ctypes.c_longlong
LIB.safe_guard.argtypes=[ptr,ptr,ctypes.c_int,ctypes.c_int,ptr,ptr]
LIB.safe_guard.restype=ctypes.c_longlong

@functools.lru_cache(maxsize=2)
def form(seed):
    rows,perm,data=get_input(CASE,'permuted',seed)
    free=[int(s,16) for s in data.splitlines()[1:]]
    return rows,perm,[1<<i for i in range(100)]+free

def encode(s):
    return [v for i in range(100) for v in ((s>>i)&1,1-((s>>i)&1))]

def make_graph(cols,anchor):
    moves=[i for i in range(200) if i!=anchor]
    permutations=[[j^((cols[i]>>(j//2))&1) for j in range(200)] for i in moves]
    gd=CayleyGraphDef.create(permutations,central_state=encode(0),name='QR200')
    graph=CayleyGraph(gd,device='cpu',random_seed=2741,bit_encoding_width=None)
    return graph,moves

class Index:
    def __init__(self,cols,anchor):
        array=np.array([(c&((1<<64)-1),c>>64) for c in cols[100:]],dtype=np.uint64)
        self.pointer=LIB.create_index(array.ctypes.data,anchor-100)
    def score(self,states,q,offset=0):
        out,best,weight=[np.empty(len(states),np.int16) for _ in range(3)]
        n=LIB.evaluate(self.pointer,states.ctypes.data,len(states),q,offset,out.ctypes.data,best.ctypes.data,weight.ctypes.data)
        return out,best,weight,n
    def close(self):
        LIB.drop_index(self.pointer)

def packed(states):
    bits=np.packbits(states[:,::2].numpy().astype(np.uint8),axis=1,bitorder='little')
    return np.pad(bits,((0,0),(0,3))).view(np.uint64)

class Finished(Exception):
    def __init__(self,indices):self.indices=indices

def choose(name,state,table,rng,mix):
    if name in ('train','rl'):
        if name=='train' and rng.random()<0.45:return rng.randrange(5)
        return int(np.argmax(table[state]))
    if name=='random':return rng.choices(range(5),weights=mix[state[0]])[0]
    if name in ('hamming','fullguard1','safe1'):return 0 if name=='hamming' else 1
    if name=='shift2':return 2
    return int(name[1:])

@torch.inference_mode()
def run(ctx,seed,anchor,start,budget,name,table,rng,mix=None):
    rows,perm,cols,graph,moves=ctx
    begin=time.perf_counter_ns()
    index=Index(cols,anchor)
    first=encode(start)
    hashes=[graph.hasher.make_hashes(graph.encode_states(first))]
    move_number={j:k for k,j in enumerate(moves)}
    trace=[];slack=0
    def score(states):
        nonlocal slack
        layer=len(trace)+1
        state=(layer-1,slack)
        q=choose(name,state,table,rng,mix)
        p=packed(states)
        b,j,wt,n=index.score(p,q,0x2d if name=='shift2' else 0)
        guard,finish=b,j
        if name=='fullguard1':
            guard,finish,_,extra=index.score(p,0)
            n+=extra
        if name=='safe1':
            guard=np.empty(len(p),np.int16);finish=np.empty_like(guard)
            n+=LIB.safe_guard(index.pointer,p.ctypes.data,len(p),budget-layer,guard.ctypes.data,finish.ctypes.data)
        win=int(np.argmin(guard));gap=int(guard[win])+layer-budget
        trace.append((state,q,n))
        if gap<=0:
            s=int(p[win,0])|(int(p[win,1])<<64)
            prefix=graph.restore_path(hashes,states[win])
            col=int(finish[win])
            suffix=[]
            if col>=0:
                suffix.append(100+col);s^=cols[100+col]
            suffix.extend(i for i in range(100) if (s>>i)&1)
            assert len(suffix)==int(guard[win])
            raise Finished(prefix+[move_number[i] for i in suffix])
        slack=int(gap>2)+int(gap>6)
        ranks=torch.from_numpy((wt if name=='hamming' else b).astype(np.int32))
        keep=torch.argsort(ranks)[:CFG['beam_width']]
        hashes.append(graph.hasher.make_hashes(graph.encode_states(states[keep])))
        return ranks
    try:
        try:
            answer=BeamSearchAlgorithm(graph).search(start_state=first,predictor=Predictor(graph,score),
                beam_width=CFG['beam_width'],max_steps=CFG['max_expanded_layers'],return_path=True)
            indices=answer.path if answer.path_found else None
        except Finished as hit:
            indices=hit.indices
    finally:
        index.close()
    word=None
    if indices is not None:
        assert len(indices)<=budget
        path=[moves[k] for k in indices];residual=start;mask=0 if anchor<0 else 1<<perm[anchor]
        for j in path:residual^=cols[j];mask^=1<<perm[j]
        assert residual==0
        if anchor>=0:
            assert mask.bit_count()==32 and mask>>perm[anchor]&1
            assert not any((h&mask).bit_count()%2 for h in rows)
        word=f'{mask:050x}'
    ns=time.perf_counter_ns()-begin
    return dict(seed=seed,anchor=anchor,method=name,word=word,ns=ns,
                trace=trace,checks=sum(t[2] for t in trace),budget=budget)

def update(table,episode):
    # One-step Q-learning on (layer, previous bound slack), with terminal payoff.
    trace=episode['trace']
    for i in reversed(range(len(trace))):
        state,action,n=trace[i]
        value=-0.0000005*n
        if i+1==len(trace):value+=int(episode['word'] is not None)
        else:value+=CFG['gamma']*max(table[trace[i+1][0]])
        table[state][action]+=CFG['alpha']*(value-table[state][action])

def episode_iterator(split,syndromes=False,epoch=0):
    if split=='followup':lo,hi=json.loads((BASE/'protocol.json').read_text())['followup']['graph_test_forms']
    else:lo,hi=CFG[split+'_forms']
    for seed in range(lo,hi+1):
        rows,perm,cols=form(seed)
        size=CFG['train_anchors_per_form'] if split=='train' else CFG['anchors_per_test_form']
        anchors=random.Random(seed*11+epoch).sample(range(100,200),size)
        if syndromes:
            graph,moves=make_graph(cols,-1)
        for k,a in enumerate(anchors):
            if syndromes:
                budget=(4,8)[k%2]
                support=random.Random(seed*1000+k).sample(range(200),budget)
                s=0;truth=0
                for j in support:s^=cols[j];truth|=1<<perm[j]
                yield (rows,perm,cols,graph,moves),seed,-1,s,budget,k,truth
            else:
                graph,moves=make_graph(cols,a)
                yield (rows,perm,cols,graph,moves),seed,a,cols[a],31,k,None

def log(file,rec):
    file.write(json.dumps(rec,separators=(',',':'))+'\n')

def train():
    table=np.zeros((3,3,5));rng=random.Random(CFG['seeds'])
    with (RESULT/'train.jsonl').open('w') as stream:
        for epoch in range(CFG['training_epochs']):
            for ctx,seed,a,s,budget,k,_ in episode_iterator('train',epoch=epoch):
                rec=run(ctx,seed,a,s,budget,'train',table,rng)
                update(table,rec);log(stream,rec)
    (RESULT/'q.json').write_text(json.dumps(table.tolist()))
    mix=np.ones((3,5)); scores={f'p{q}':[0,0] for q in range(5)}
    with (RESULT/'validation.jsonl').open('w') as stream:
        for ctx,seed,a,s,budget,k,_ in episode_iterator('validation'):
            for method in [*scores,'rl']:
                rec=run(ctx,seed,a,s,budget,method,table,rng);log(stream,rec)
                if method=='rl':
                    for st,q,n in rec['trace']:mix[st[0],q]+=1
                else:
                    scores[method][0]+=int(bool(rec['word']));scores[method][1]-=rec['checks']
    best=max(scores,key=scores.get)
    (RESULT/'frozen.json').write_text(json.dumps(dict(best=best,mix=mix.tolist(),validation=scores,table=table.tolist()),indent=2))
    print('Frozen on validation',best,scores,flush=True)

def test(followup=False):
    saved=json.loads((RESULT/'frozen.json').read_text())
    table=np.array(saved['table']);mix=saved['mix']
    for syn in ((False,) if followup else (False,True)):
        name='syndrome' if syn else 'anchor'
        if followup:name='followup_anchor'
        with (RESULT/(name+'.jsonl')).open('w') as stream:
            for ctx,seed,a,s,budget,k,truth in episode_iterator('followup' if followup else 'test',syn):
                methods=['p0','p1','p2','p3','p4','rl','random','hamming','shift2','fullguard1']
                if followup:methods=['p0','p1','fullguard1','safe1','rl']
                random.Random(seed*101+k).shuffle(methods)
                for method in methods:
                    rec=run(ctx,seed,a,s,budget,method,table,random.Random(seed*103+k),mix)
                    rec['query']=k
                    if syn:
                        rec['planted']=f'{truth:050x}';rec['start_hex']=f'{s:025x}'
                        if rec['word']:assert int(rec['word'],16)==truth
                    log(stream,rec)
        print(name,'complete',flush=True)
if __name__=='__main__':
    args=argparse.ArgumentParser();args.add_argument('stage',choices=('train','test','followup'))
    stage=args.parse_args().stage
    if stage=='train':train()
    else:test(stage=='followup')
