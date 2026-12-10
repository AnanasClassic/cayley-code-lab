from common3 import *
import numpy as np
import torch
from torch.nn import functional as F
torch.set_num_threads(1)
torch.manual_seed(321)
data=torch.from_numpy(np.loadtxt('rankers/examples.txt',dtype=np.float32))
train=data[data[:,0]<1800]
validation=data[data[:,0]>=1800]
for rule in ['global','order','basic','basic-order']:
    target=4 if rule.endswith('order') else 3
    dims=2 if rule.startswith('basic') else 7
    model=torch.nn.Linear(dims,1)
    optimizer=torch.optim.AdamW(model.parameters(),lr=.01)
    for step in range(4000):
        batch=train[torch.randint(len(train),(512,))]
        logits=model(batch[:,5:5+dims]).flatten()
        loss=F.binary_cross_entropy_with_logits(logits,batch[:,target])
        optimizer.zero_grad()
        loss.backward()
        optimizer.step()
    with torch.no_grad():
        logits=model(validation[:,5:5+dims]).flatten()
        loss=F.binary_cross_entropy_with_logits(logits,validation[:,target])
        coef=model.weight.flatten().tolist()+[0.]*(7-dims)
    print(rule,'validation BCE',float(loss),'weights',coef,flush=True)
    Path('rankers',rule+'.txt').write_text(' '.join(map(str,coef)))
