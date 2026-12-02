import ctypes
import torch
from common import *
from cayleypy_pilgrim_model import Pilgrim
def pack(states):return np.array([(s & ((1<<64)-1),s>>64) for s in states],dtype='<u8')
def unpack(p):
    return np.unpackbits(p.view(np.uint8),axis=1,bitorder='little')[:,:100]
def pack_tensor(x):
    b=np.packbits(x[:,::2].numpy().astype(np.uint8),axis=1,bitorder='little')
    return np.pad(b,((0,0),(0,3))).view('<u8')
def ptr(ar):return ar.ctypes.data_as(ctypes.c_void_p)
class Completion:
    def __init__(self,cols):
        self.free=pack(cols[100:]);self.lib=ctypes.CDLL(str(ROOT/'features.so'))
        self.lib.features.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p];self.lib.features.restype=None
    def __call__(self,p,a):
        assert p.dtype==np.uint64 and p.flags.c_contiguous
        out=np.empty((len(p),7),np.float32)
        self.lib.features(len(p),ptr(p),ptr(self.free),a-100,ptr(out));return out
class Ranker(torch.nn.Module):
    def __init__(self):
        super().__init__()
        self.layers=torch.nn.Sequential(torch.nn.Linear(7,32),torch.nn.ReLU(),torch.nn.Linear(32,16),torch.nn.ReLU(),torch.nn.Linear(16,1))
        torch.nn.init.zeros_(self.layers[-1].weight);torch.nn.init.zeros_(self.layers[-1].bias)
        self.register_buffer('mean',torch.tensor([40,33,34,2,4,8,31],dtype=torch.float32))
        self.register_buffer('scale',torch.tensor([12,10,10,3,6,12,10],dtype=torch.float32))
    def forward(self,x):return x[:,-1]+8*torch.tanh(self.layers((x-self.mean)/self.scale).flatten())
def raw_model():return Pilgrim(state_size=107,hd1=96,hd2=64,nrd=1,dropout_rate=0,num_classes=2)
def raw_features(p,a):
    context=np.broadcast_to([((a-100)>>j)&1 for j in range(7)],(len(p),7))
    return np.concatenate([unpack(p),context],axis=1).astype(np.uint8)
