"""Hold the allocation and random seed fixed, change only the learned weights."""
import json
import random
import statistics
import torch
from beam_policy import BASE,P,RESULT,case_generator,one,Policy
def main():
    conf=json.loads((BASE/'protocol.json').read_text())['mixed_ablation']
    torch.manual_seed(P['seed'])
    initial=Policy()
    learned=Policy();learned.load_state_dict(torch.load(RESULT/'beam_policy.pt',weights_only=True))
    with (RESULT/'mixed_ablation.jsonl').open('w') as stream:
        for ctx in case_generator(conf['test_forms'],conf['anchors_per_form']):
            seed,a=ctx[0],ctx[4];order=random.Random(seed*7+a);saved={}
            for rep in range(-1,conf['repeats']):
                methods=['mixed','mixed_initial','random'];order.shuffle(methods)
                for name in methods:
                    mode='mixed' if name=='mixed_initial' else name
                    policy=initial if name=='mixed_initial' else learned
                    rec,_=one(ctx,policy,mode,torch.Generator().manual_seed(seed*211+a))
                    rec['method']=name
                    if rep<0:saved[name]=dict(rec,times=[])
                    else:
                        assert saved[name]['word']==rec['word']
                        saved[name]['times'].append(rec['ns'])
            for rec in saved.values():
                rec['ns']=statistics.median(rec['times'])
                stream.write(json.dumps(rec,separators=(',',':'))+'\n')
if __name__=='__main__':main()
