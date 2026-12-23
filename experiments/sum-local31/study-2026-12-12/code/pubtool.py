from pathlib import Path
import hashlib,zipfile,ast,re,sys,stat,subprocess,os
root=Path("../../outputs")
paper=Path("../paper")
def digest(data):return hashlib.sha256(data).hexdigest()
def src(file,*names):
    s=Path(file+'.py').read_text()
    out=[]
    for name in names:
        f=next(v for v in ast.parse(s).body if getattr(v,'name',None)==name)
        out.append(ast.get_source_segment(s,f))
    return '\n'.join(out)+'\n'
class Kit:
    def __init__(self,name):
        self.name=name;self.data={};self.out=root/(name+'.zip')
    def put(self,name,data=None):
        name=str(name)
        if data==None:data=Path(name).read_bytes()
        if type(data)==str:data=data.encode()
        assert name not in self.data and data and not Path(name).is_absolute()and '..'not in Path(name).parts,name
        self.data[name]=data
    def add(self,globs):
        for p in globs.split():
            files=sorted(f for f in Path('.').glob(p)if f.is_file())
            assert files,p
            for f in files:
                if str(f)not in self.data:self.put(f)
    def cpplibs(self,sources):
        files=subprocess.check_output(['clang++','-std=c++17','-MM',*sources.split()]).decode().replace('\\\n','')
        v=set(os.path.normpath(t) for line in files.splitlines()for t in line.split()[1:])
        self.add(' '.join(sorted(v)))
    def defs(self,k,prefix,names):
        self.put(k+'.py',prefix+'\n'+src(k,*names.split()))
    def tex(self,title,srcs,pdf=None):
        self.put((pdf or self.name)+'.pdf',(paper/(title+'.pdf')).read_bytes())
        for s in ('style '+title+' '+srcs).split():self.put('tex/'+s+'.tex',(paper/(s+'.tex')).read_bytes())
    def save(self):
        self.put('SHA256SUMS',''.join(digest(z)+'  '+s+'\n'for s,z in sorted(self.data.items())))
        with zipfile.ZipFile(self.out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as f:
            for s,z in sorted(self.data.items()):
                info=zipfile.ZipInfo(self.name+'/'+s,date_time=(2026,12,13,0,0,0))
                info.external_attr=0o100644<<16
                f.writestr(info,z,compress_type=zipfile.ZIP_DEFLATED,compresslevel=7)
        with zipfile.ZipFile(self.out)as f:assert f.testzip()==None
        print(self.out,len(self.data),self.out.stat().st_size,digest(self.out.read_bytes()))
    def helpers(self):
        self.defs('analysis','import numpy as np,csv\nfrom pathlib import Path\nT=Path("tables");T.mkdir(exist_ok=True)','write')
        self.defs('prepare','import hashlib,random','digest canonical random_data')
        self.defs('calgo','','matrix')
        self.defs('panostats','import numpy as np\nfrom analysis import write','sign')
        self.defs('numstudy','from math import comb','d0')
        self.defs('gateholdstats','import csv\nfrom analysis import write','holm primary')
        self.defs('mergepanel','import json\nfrom pathlib import Path','fresh')
        self.add('panels.py coveraudit.py')
    def exact(self):
        self.helpers()
        self.defs('coverstats','from pathlib import Path\nimport math,csv,gzip,sys,json,collections,statistics,random\nimport numpy as np\nfrom prepare import random_data,digest,canonical\nimport coveraudit,directaudit,calgo,layeraudit\nfrom analysis import write','trial_data bootstrap paired_summary')
        for s in ['roofgen','twingen','bandgen','cyclegen']:
            z=Path(s+'.py').read_text()
            self.put(s+'.py',z[z.index('OPTIONS='if s=='roofgen'else 'MODES='):z.index('\ndef ')])
        self.add('exaudit.py layeraudit.py directaudit.py imageaudit.py quotient.py cutlib.py signed_hist.cpp gateverify.py gatemac.py cycleverify.py bandstats.py integeraudit.py arcverify.py integerverify.py')
        self.add('sweepplan.py joinpred.py')
        self.put('mergetest.py','from math import comb\nfrom sweepplan import counts\n'+src('joinprice','valid')+src('mergetest','trace'))
        self.put("bandaudit.py","from integeraudit import *\n")
        self.put("bandmac.py","from gatemac import *\n")
        self.put("arcaudit.py","from integeraudit import *\n")
        self.put("covergrid.py","import random,json\nfrom prepare import digest\nfrom pathlib import Path\nMETHODS=[]\n"+src("covergrid","save","setup"))
