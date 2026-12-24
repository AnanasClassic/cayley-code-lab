"""Document numerical inputs. Default verifies the frozen inventory without rewriting any files.
Run from the original directory layout. This is separate from verifying supplied copies in the bundle.
"""
from shared import *
import sys

def project():
 from benchmark import P,W,LONG,FRAME,spec
 F,C,plans,runs=spec(); files={}
 def add(group,*paths):
  for p in paths:
   assert p.is_file();key=p.relative_to(PROJ).as_posix(); assert not key.startswith('research_proven_distances/')
   if key not in files:files[key]=dict(path=key,role=group,bytes=p.stat().st_size,sha256=digest(p))
 add('previous catalog',*(PROJ/f for f in ('catalog.csv','coverage.csv','codes.zip')))
 add('background only',*(PROJ/f for f in ('README.md','check.py','Коды — обзор и произведения.pdf')))
 old=first('*14*/outputs/*/matrices-v1/open.zip');add('v1',old,old.with_name('manifest.csv'),first('*14*/outputs/*/pilot140-logs.zip'))
 add('external catalog matrices',first('*08*/Результаты/matrices.zip'))
 add('2 Dec audit',first('*12-02*/outputs/Linear*zip'),first('*12-02*/outputs/Random*zip'))
 add('original frame',FRAME,first('*16*Отч*/outputs/Linear-comparison.zip'))
 add('area26',LONG,*sorted((W.parent/'vs/previous').glob('*_SUM.json.gz')))
 add('plans',W/'all.json',P/'common48.json',P/'results/common48/plan.json',*(P/f'night15/{x}/plan.json'for x in plans))
 add('peer logs',W/'common-hist.tar',P/'classic15/common.tgz')
 for r in F:
  if r['panel']=='area26':continue
  tag=r['panel'].split('/')[-1];folder=P/'inputs' if tag=='common48'else P/'night15'/tag
  add('old H',folder/(r['id']+'.txt'));add('Linear logs',*(W/'R'/('%04d.json.gz'%t['num'])for t in runs[r['panel'],r['id']]))
 return [files[k]for k in sorted(files)]

def freeze():
 a=project();p=D/'project_files.csv';put(p,a);meta=collections.defaultdict(list)
 for r in a:meta[r['role']].append(r)
 s=read(D/'required_sources.csv');ex=next(r for r in read(ROOT/'literature/sources.csv')if r['id']=='RPTU')
 doc={'date_utc':'2026-12-22','snapshot':'SHAD/linear-by-matrix:2026-12-16','root':'..','read_only':True,
 'units':{'row':'1-based in 16 Dec Linear-by-matrix.csv (header excluded)','input':'sha256(raw LF text of parity checks)','space':'sha256(n as little-endian uint32 then unique RREF of parity row space in descending highest pivots, rows padded to ceil(n/8) bytes; low bit is leftmost coordinate)','parent':'documented and checked grouping of transformations, NOT full equivalence or independence','old_log':'row, seed, method; second area cutoff reuses trajectory','word':'1-based coordinates; compact GF(2) integers use bit 0 for coordinate 1','D102':'1-based source data line','D20':'1-based data line in the uncompressed 2026-12-20 file; strict_mask.bin uses low bit first'},
 'project_files':{'index':'project_files.csv','sha256':digest(p),'n':len(a),'groups':{k:{'files':len(v),'bytes':sum(r['bytes']for r in v)}for k,v in meta.items()}},
 'numerical_downloads':{'index':'required_sources.csv','sha256':digest(D/'required_sources.csv'),'n':len(s),'bytes':sum(int(r['bytes'])for r in s)},
 'additional_html_for_rptu_tables':{k:ex[k]for k in ('url','sha256','cache_file')},'bibliography':'../literature/sources.csv',
 'method':'archived public tables and existing local words, no performance reruns; all joins checked on actual objects where identity is claimed',
 'pipeline':{'minimal':'scripts/reproduce.py quick','derived':'scripts/reproduce.py tables','raw':'scripts/reproduce.py full','other':['scripts/rptu.py','scripts/inventory.py','scripts/provenance.py'],'guide':'verification/reproducibility.md'},
 'canonical':{'historical':'data/evidence_status.csv with data/final_intervals.csv by row; proved_lower and proved_upper final; scripts/final_bounds.py after full','hits':'data/outcomes.csv; analysis/impact_differences.csv with sources=all and explicit scope','published':'data/source_catalog.csv + data/published_parameters.csv by source and meaning','prior':'data/catalog_final.csv and data/v1_final.csv; do not use initial grades','masks':'data/strict_mask.bin and data/strict_database.csv','certificates':['data/original_exact.zip','data/controls_275.zip','data/controls.csv']},'protected':'SEALED not opened. Local use; no blanket right to redistribute. No overwrite of project files.'}
 dump(D/'provenance.json',doc);print(doc['project_files']);print(doc['numerical_downloads'])
def verify():
 r=json.loads((D/'provenance.json').read_bytes());p=D/'project_files.csv';assert digest(p)==r['project_files']['sha256']
 l=project();a=read(p);assert len(a)==len(l)==r['project_files']['n'];assert all({k:str(w)for k,w in v.items()}==u for u,v in zip(a,l))
 print('Project inputs verified:',len(a))
if __name__=='__main__':
 if not __debug__:sys.exit('Use standard Python without -O')
 if '--freeze'in sys.argv:freeze()
 else:verify()
