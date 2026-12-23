"""Clean room replay. All computation is local. Inputs in the parent project remain read-only.
To run a short self-contained audit: python scripts/reproduce.py quick
To run reductions from the saved evidence: ... tables
For the full archival audit, with local source material: ... full
Each mode writes only under .work/replay, then compares results, not timestamps.
"""
from pathlib import Path
import shutil, os, sys, json, hashlib, subprocess, csv, time
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'.work'/('replay' if 'full' in sys.argv else 'replay_tables' if 'tables' in sys.argv else 'replay_quick'); OUT=BASE/'rebuild'; LOG=BASE/'logs'
EARLY='database d257 benchmark controls verify_controls cyclic_cert old_audit peers legacy_extra repeated validate_layer class_counts orbit_check recipe_audit label_audit verify_originals journals guava even_upper'
REDUCE='coverage coverage_checks metrics sensitivity'
LAST='finite_limits impact estimands'
LATE='structure tensor_audit tensor_squares confirm_tensor tensor_blind blind_confirm direct_blocks plotkin_blocks confirm_blocks'
END='examples_math figures'
STAGES={'quick':'verify_originals verify_controls examples_math negative_tests','tables':' '.join((REDUCE,LAST,END)),'full':' '.join((EARLY,REDUCE,'external_words',LAST,LATE,'rptu inventory',END,'final_bounds negative_tests'))}
def dig(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def compare(x):
 y=ROOT/x.relative_to(OUT)
 if not y.is_file():return 'missing_reference'
 if dig(x)==dig(y):return 'same_bytes'
 if x.suffix=='.csv':
  a,b=read(x),read(y)
  if a==b:return 'same_table'
  if len(a)==len(b) and sorted(json.dumps(t,sort_keys=True) for t in a)==sorted(json.dumps(t,sort_keys=True)for t in b):return 'row_order'
 if x.suffix=='.json' and json.loads(x.read_bytes())==json.loads(y.read_bytes()):return 'same_json'
 return 'different'
def init(mode):
 LOG.mkdir(exist_ok=True,parents=True)
 if OUT.exists():raise SystemExit(f'Existing {OUT}; move {BASE} aside or use --resume STAGE.')
 for folder in ['scripts','analysis','data','verification','figures','literature','theory','.work/cache']:(OUT/folder).mkdir(parents=True,exist_ok=True)
 if mode=='full':
  for r in read(ROOT/'data/required_sources.csv'):
   name=r['key'];orig=ROOT/'.work/cache'/name;assert dig(orig)==r['sha256'],name
   target=OUT/'.work/cache'/name;target.parent.mkdir(exist_ok=True,parents=True);target.symlink_to(orig)
  b=ROOT/'literature/sources.csv';shutil.copyfile(b,OUT/'literature/sources.csv'); orig=ROOT/'.work/cache/mac_rpt';assert dig(orig)==next(r['sha256']for r in read(b) if r['id']=='RPTU');(OUT/'.work/cache/mac_rpt').symlink_to(orig)
  (BASE/'Материалы').symlink_to(ROOT.parent/'Материалы',target_is_directory=True)
 for file in ['catalog.csv','coverage.csv']+(['codes.zip'] if mode=='full' else []):
  if mode=='quick':continue
  orig=(ROOT.parent if mode=='full' else ROOT/'data/snapshots')/file
  assert orig.is_file();shutil.copyfile(orig,BASE/file)
 if mode=='quick':
  for name in ['controls.csv','controls_275.zip','original_exact.zip','benchmark.csv']:shutil.copyfile(ROOT/'data'/name,OUT/'data'/name)
 if mode=='tables':
  for name in ('catalog_final duplichan_parameters strict_examples evidence_status additional_collections v1_final small_spectra benchmark controls strict_database upper_witnesses other_witnesses').split():shutil.copyfile(ROOT/f'data/{name}.csv',OUT/f'data/{name}.csv')
  for name in ['upper_augmented.csv']:shutil.copyfile(ROOT/'analysis'/name,OUT/'analysis'/name)
  shutil.copyfile(ROOT/'verification/tensor_final.json',OUT/'verification/tensor_final.json')
 (BASE/'mode.txt').write_text(mode+'\n')
def run():
 assert __debug__ and sys.version_info>=(3,11)
 mode=sys.argv[1] if len(sys.argv)>1 else 'quick';st=STAGES[mode].split()
 if '--resume' not in sys.argv:init(mode)
 else:
  assert (BASE/'mode.txt').read_text().strip()==mode
  st=st[st.index(sys.argv[sys.argv.index('--resume')+1]):]
 for file in Path(__file__).parent.iterdir():
  if file.suffix in ('.py','.cpp'):shutil.copyfile(file,OUT/'scripts'/file.name)
 for stage in st:
  print('START',stage,flush=True);start=time.monotonic()
  with (LOG/(stage+'.log')).open('wb')as f:
   res=subprocess.run([sys.executable,'-Bu','scripts/'+stage+'.py'],cwd=OUT,env={**os.environ,'PYTHONHASHSEED':'0','MPLCONFIGDIR':str(OUT/'.work/mpl')},stdout=f,stderr=subprocess.STDOUT)
  if res.returncode:print((LOG/(stage+'.log')).read_text()[-1900:]);sys.exit(res.returncode)
  print('OK',stage,'%.1f'%(time.monotonic()-start),flush=True)
 directory=['data','verification','analysis','figures'];rows=[]
 for folder in directory:
  for x in sorted((OUT/folder).glob('*')):
   if x.is_file():rows.append(dict(path=x.relative_to(OUT).as_posix(),sha256=dig(x),comparison=compare(x)))
 with (BASE/'comparison.csv').open('w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
 issues=[r for r in rows if r['comparison']!='same_bytes'];print('outputs',len(rows),'non-identical',len(issues));print(issues)
 if any(r['comparison']in ('different','missing_reference') for r in rows):sys.exit(1)
if __name__=='__main__':run()
