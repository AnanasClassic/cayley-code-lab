"""Mechanical print preflight on delivered files, no rebuild; PyMuPDF and numpy.
Check outlines, external URLs, bounds, font programs and rendered A4 edges.
Compare the PDF drawing streams, not a shortened caption or a PNG proxy.
"""
from pathlib import Path
import hashlib, json, re, sys
import pymupdf as f
import numpy as np
R=Path(__file__).resolve().parents[1]
sha=lambda x: hashlib.sha256(x).hexdigest()
def preflight(name,n):
 md=(R/(name+'.md')).read_text();p=R/(name+'.pdf'); doc=f.open(p)
 assert len(doc)==n and doc.is_pdf and not doc.is_repaired and not doc.needs_pass
 assert doc.metadata['title']==md.splitlines()[0][2:]
 assert [(a,b)for _,a,b in doc.get_toc()]==list(zip(re.findall('<!-- page: (.+?) -->',md),range(1,n+1)))
 raw=re.findall(r'\]\((https?[^)]+|#page[0-9]+)\)',md); targets=[];figs=[];spans=[];glyphs=0;edg=[];fonts=set();height=[]
 for i,page in enumerate(doc):
  assert (round(page.rect.width),round(page.rect.height))==(595,842)
  text=page.get_text();assert len(text)>1200 and len(re.findall('[а-яА-Я]',text))>440 and not any(y in text for y in ('\ufffd','\x00','□','??','Overfull','[?]'))
  assert 'ШАД' in text and '22.12.2026' in text
  for l in page.get_links():
   assert page.rect.contains(l['from']); kind=l['kind']
   if kind==2: url=l['uri'];assert url.startswith('https://')
   else:
    assert 0<=l['page']<n;url='#page'+str(l['page']+1);assert l.get('nameddest',url[1:].replace('page','page:'))==url[1:].replace('page','page:')
   if not targets or url!=targets[-1]:targets.append(url)
  for item in page.get_fonts(full=1):fonts.add(item[0])
  for x,k,parent,bb in page.get_xobjects():
   if parent==0 and k.startswith('Im'):figs.append(sha(doc.xref_stream(x)))
  # The large blue cyclic pair set, and only that set, is rasterized twice.
  im=page.get_images()
  if im:
   assert n==26 and i==6 and len(im)==2
   ref=f.open(R/'figures/02_published_nk.pdf')
   assert [(a[2:5],sha(doc.xref_stream(a[0])),sha(doc.xref_stream(a[1]))) for a in im]==[(a[2:5],sha(ref.xref_stream(a[0])),sha(ref.xref_stream(a[1]))) for a in ref[0].get_images()]
   for im0 in page.get_image_info():
    box=f.Rect(im0['bbox']);assert min(im0['width']*72/box.width,im0['height']*72/box.height)>320
   assert 'Длина n' in text and 'Размерность k' in text
  words=page.get_text('words');assert words
  body=[a[3]for a in words if 50<a[1]<793];height.append(round(max(body),2));assert 520<max(body)<790
  for x,y,x2,y2,*_ in words:assert 50<x<=x2<545 and 26<y<=y2<815,(name,i,x,y)
  for block in page.get_text('dict')['blocks']:
   for line in block.get('lines',[]):
    for seg in line['spans']:
     if seg['text'].strip(): spans.append(seg['size']);glyphs+=len(seg['text'])
  # Include curves, fraction bars, accents and rules; 144 dpi, not just text boxes.
  pix=page.get_pixmap(matrix=f.Matrix(2,2),colorspace=f.csGRAY,alpha=False);pixels=np.frombuffer(pix.samples,dtype=np.uint8).reshape((pix.height,pix.width)); ys,xs=np.where(pixels<245)
  gap=min(xs.min(),ys.min(),pix.height-1-ys.max(),pix.width-1-xs.max())/2;edg.append(float(gap));assert gap>=22,(i,gap)
 assert targets==raw,(targets,raw)
 assert all(doc.extract_font(i)[-1] for i in fonts)
 find=re.findall(r'!\[Рис\. (\d+).*?\]\(figures/(.*?).png\)',md)
 assert [int(a)for a,b in find]==list(range(1,1+(13 if n>2 else 0)))
 originals=[];chart_min=1000
 for j,b in find:
  q=f.open(R/'figures'/(b+'.pdf'));assert len(q)==1
  a=q[0];originals.append(sha(a.read_contents())); assert j.zfill(2) in (w[4] for w in a.get_text('words') if w[1]<40)
  for x,y,x2,y2,txt,*_ in a.get_text('words'):
   chart_min=min(chart_min,x,y,a.rect.width-x2,a.rect.height-y2);assert chart_min>3,(j,txt)
   if b.startswith(('04_','05_'))and re.fullmatch(r'\d+,\d',txt) and 100<y<256:
    for bar in a.get_drawings():
     rc=bar['rect']
     if 12<rc.width<14 and rc.height>5:assert not rc.intersects(f.Rect(x,y,x2,y2)),(b,txt,rc)
 assert figs==originals
 # When the local LaTeX run is available, check it refers to these bytes and inspect its log.
 out=R/'.work/print'/(name+'.pdf');log=out.with_suffix('.log')
 if log.exists() and out.exists() and p.read_bytes()==out.read_bytes():
  s=log.read_text(errors='replace');assert not any(k in s for k in ('Missing character:', 'Overfull \\hbox','Overfull \\vbox','undefined references','LaTeX Warning: Label'))
 return dict(file=p.name,pages=n,sha256=sha(p.read_bytes()),toc=n,words_or_math_chars=glyphs,font_programs=len(fonts),embedded=True,links_external=sum(t.startswith('http')for t in raw),links_internal=sum(t.startswith('#')for t in raw),vector_streams_identical=len(figs),min_black_edge_pt=min(edg),max_body_pt=max(height),chart_min_text_inset_pt=round(chart_min,1) if find else 'n/a',minimum_including_subscripts_pt=round(min(spans),2))
if __name__=='__main__':
 if not __debug__:sys.exit('Disable -O')
 res=[preflight('RESEARCH_REPORT',26),preflight('MENTOR_BRIEF',2)]
 print(json.dumps(res,ensure_ascii=False,indent=2))
