"""Stock CayleyPy search with a verified direct completion and interchangeable scores."""
from common3 import *
import ctypes
import numpy as np
import torch
from torch import nn
from cayleypy import CayleyGraphDef,CayleyGraph,Predictor
from cayleypy.algo import BeamSearchAlgorithm
from cayleypy_pilgrim_model import Pilgrim

torch.set_num_threads(1)
SOURCES=['QR200','fresh00','fresh01']
TRANSFER=dict(QR200='fresh06',fresh00='fresh04',fresh01='fresh05')
SEEDS=[417,923]
TRAIN=[(n,s) for s in SEEDS for n in SOURCES]
CLOCK=time.monotonic

@lru_cache(None)
def basis(name):
    n,original=matrix(name)
    rows=original.copy()
    piv=[]
    for j in range(n):
        pos=len(piv)
        pivot=next((i for i in range(pos,len(rows)) if rows[i]>>j&1),None)
        if pivot is None:continue
        rows[pos],rows[pivot]=rows[pivot],rows[pos]
        for i in range(len(rows)):
            if i!=pos and rows[i]>>j&1:rows[i]^=rows[pos]
        piv.append(j)
    cols=[sum(((row>>i)&1)<<j for j,row in enumerate(rows)) for i in range(n)]
    free=[i for i in range(n) if i not in piv]
    assert len(piv)<=128 and all(cols[i]==1<<j for j,i in enumerate(piv))
    return cols,piv,free

def bits(x,r):
    return [(x>>i)&1 for i in range(r)]

def encode(x,r):
    return [v for bit in bits(x,r) for v in (bit,1-bit)]

def packed(values):
    return np.array([[x&((1<<64)-1),x>>64] for x in values],dtype=np.uint64)

def pack_tensor(x):
    a=np.packbits(x.cpu().numpy().astype(np.uint8),axis=1,bitorder='little')
    return np.pad(a,((0,0),(0,16-a.shape[1]))).view(np.uint64)

def integer(pair):
    return int(pair[0])+(int(pair[1])<<64)

@lru_cache(None)
def library():
    lib=ctypes.CDLL(str(ROOT/'lookahead.so'))
    ptr=ctypes.c_void_p
    lib.scores.argtypes=[ctypes.c_int,ptr,ctypes.c_int,ptr,ctypes.c_int,ptr]
    lib.scores.restype=None
    return lib

def lookup(x,legal,depth):
    result=np.empty((len(x),3),dtype=np.int32)
    assert x.flags.c_contiguous and legal.flags.c_contiguous
    library().scores(len(x),x.ctypes.data,len(legal),legal.ctypes.data,depth,result.ctypes.data)
    return result

def model(kind):
    if kind=='context':
        return nn.Sequential(nn.Linear(12,64),nn.SiLU(),nn.Linear(64,64),nn.SiLU(),nn.Linear(64,1),nn.Flatten(0))
    return Pilgrim(state_size=107,hd1=96,hd2=64,nrd=1,dropout_rate=0,num_classes=2)

def free_tensor(name,device):
    cols,piv,free=basis(name)
    assert len(piv)==len(free)==100
    return torch.tensor([bits(cols[i],100) for i in free],dtype=torch.float32,device=device)

def inputs(kind,x,a,free):
    if kind!='context':
        shifts=torch.arange(7,device=x.device)
        return torch.cat([x.long(),(a[:,None]>>shifts)&1],dim=1)
    # Features are invariant to row permutations and permutations of free moves.
    t=x.sum(1)
    distances=t[:,None]+free.sum(1)-2*(x@free.T)
    distances.scatter_(1,a[:,None],0)
    mean=distances.sum(1)/99
    std=((distances.square().sum(1)/99-mean.square()).clamp_min(0)).sqrt()
    distances.scatter_(1,a[:,None],200)
    nearest=distances.amin(1)
    features=[t/100,nearest/100,mean/100,std/20,(t-nearest)/100]
    features.extend((distances<=nearest[:,None]+v).float().sum(1)/99 for v in [0,1,2,4])
    features.extend((distances<=t[:,None]+v).float().sum(1)/99 for v in [-2,0,2])
    return torch.stack(features,1)

def predict(net,kind,x,a,free):
    return 32*net(inputs(kind,x,a,free))

def word_indices(mask):
    return [i+1 for i in range(mask.bit_length()) if mask>>i&1]

@torch.inference_mode()
def search(name,anchor_index,method,width,depth,net=None,collect=False,start=None):
    if start is None:start=CLOCK()
    cols,piv,free=basis(name)
    anchor=free[anchor_index]
    rank=len(piv)
    allowed=[i for i in range(len(cols)) if i!=anchor]
    extra=[i for i in free if i!=anchor]
    signatures=packed([cols[i] for i in extra])
    free_bits=free_tensor(name,'cpu') if net is not None else None
    events=[]
    direct=[]
    samples=[]
    def finish(mask,z,level,source):
        for j,i in enumerate(piv):
            if z>>j&1:mask^=1<<i
        ix=word_indices(mask)
        if not (mask>>anchor&1):raise ValueError('lost anchor')
        if source!='lookahead' and (not direct or len(ix)<len(direct[-1]['ix'])):
            verify(name,ix)
            direct.append(dict(t=CLOCK()-start,level=level,ix=ix,source=source))
        if not events or len(ix)<len(events[-1]['ix']):
            verify(name,ix)
            events.append(dict(t=CLOCK()-start,level=level,ix=ix,source=source))
    origin=cols[anchor]
    finish(1<<anchor,origin,0,'direct')
    perms=[[j^((cols[i]>>(j//2))&1) for j in range(2*rank)] for i in allowed]
    definition=CayleyGraphDef.create(perms,central_state=encode(0,rank),name=name)
    graph=CayleyGraph(definition,device='cpu',random_seed=2741,bit_encoding_width=None)
    previous={origin:1<<anchor}
    levels=0
    scored=0
    def parent_word(z):
        for i in allowed:
            parent=z^cols[i]
            if parent in previous:return previous[parent]^(1<<i)
        raise ValueError('unreachable candidate')
    def score(states):
        nonlocal previous,levels,scored
        levels+=1
        scored+=len(states)
        x=states[:,::2].float()
        packed_states=pack_tensor(x)
        stop=x.sum(1)
        shortest=int(stop.argmin())
        z=integer(packed_states[shortest])
        finish(parent_word(z),z,levels,'direct')
        if method in ('B1','B2'):
            values=lookup(packed_states,signatures,int(method[1]))
            scores=torch.from_numpy(values[:,0].copy()).float()
            i=int(scores.argmin())
            z=integer(packed_states[i])
            mask=parent_word(z)
            for j in values[i,1:]:
                if j>=0:
                    move=extra[j]
                    mask^=1<<move
                    z^=cols[move]
            finish(mask,z,levels,'lookahead')
        elif method=='B0':scores=stop
        else:
            anchors=torch.full((len(x),),anchor_index,dtype=torch.long)
            scores=predict(net,method,x,anchors,free_bits)
            if not torch.isfinite(scores).all():raise ValueError('nonfinite scores')
        # Mirror stock simple-mode selection solely to reconstruct witnesses.
        top=torch.argsort(scores)[:width].tolist()
        chosen=[integer(packed_states[i]) for i in top]
        previous={z:parent_word(z) for z in chosen}
        if collect:samples.append(x[top].byte())
        return scores
    result=BeamSearchAlgorithm(graph).search(start_state=encode(origin,rank),
        predictor=Predictor(graph,score),beam_width=width,max_steps=depth,return_path=True)
    path_word=None
    if result.path is not None:
        mask=1<<anchor
        for action in result.path:mask^=1<<allowed[action]
        path_word=word_indices(mask)
        verify(name,path_word)
        finish(mask,0,len(result.path),'path')
    return dict(name=name,anchor_index=anchor_index,anchor=anchor+1,events=events,direct=direct,
                path_word=path_word,seconds=CLOCK()-start,levels=levels,scored=scored),samples
