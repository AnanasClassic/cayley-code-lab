"""Typeset the two supplied Markdown documents. Run from the project directory with Python >=3.10, LuaLaTeX (TeX Live 2026)."""
from pathlib import Path
import sys,subprocess,re,shutil,os
ROOT=Path(__file__).resolve().parents[1]
HEADER=r'''\documentclass[11pt,a4paper]{article}
\usepackage[paper=a4paper,top=23mm,bottom=22mm,left=20.5mm,right=20.5mm,headheight=23pt,headsep=13pt,footskip=28pt]{geometry}
\usepackage{fontspec,unicode-math}
\setmainfont{LibertinusSerif-Regular.otf}[ItalicFont=LibertinusSerif-Italic.otf,BoldFont=LibertinusSerif-Bold.otf,BoldItalicFont=LibertinusSerif-BoldItalic.otf,Numbers=Lining]
\setsansfont{FiraSans-Regular.otf}[ItalicFont=FiraSans-Italic.otf,BoldFont=FiraSans-Medium.otf,BoldItalicFont=FiraSans-MediumItalic.otf,Scale=0.93]
\newfontfamily\hero{FiraSans-SemiBold.otf}
\setmonofont{FiraMono-Regular.otf}[Scale=0.79,BoldFont=FiraMono-Medium.otf]
\setmathfont{LibertinusMath-Regular.otf}
\usepackage[english,russian]{babel}
\usepackage{array,tabularx,booktabs,graphicx,fancyhdr,microtype,ragged2e,amsmath}
\usepackage[table]{xcolor}
\definecolor{navy}{HTML}{142E47}\definecolor{sea}{HTML}{006F68}\definecolor{slate}{HTML}{485E73}\definecolor{pale}{HTML}{EAF5F4}\definecolor{cloud}{HTML}{EEF2F6}\definecolor{bright}{HTML}{095F91}
\usepackage{hyperref}\hypersetup{colorlinks=true,urlcolor=bright,linkcolor=bright,pdfdisplaydoctitle=true,unicode=true,bookmarksopen=true,bookmarksdepth=2}
\setlength{\parindent}{0pt}\setlength{\parskip}{5.2pt}
\setlength{\abovedisplayskip}{5pt}\setlength{\belowdisplayskip}{5pt}
\setlength{\abovedisplayshortskip}{2pt}\setlength{\belowdisplayshortskip}{2pt}
\renewcommand\arraystretch{1.24}\setlength\tabcolsep{5pt}
\emergencystretch=1.6em\tolerance=1800\hfuzz=0.25pt\frenchspacing
\pagestyle{fancy}\fancyhf{}\color{navy}
\renewcommand{\headrulewidth}{0.45pt}\renewcommand{\headrule}{\hbox to\headwidth{\color{sea}\rule{\headwidth}{.55pt}}}
\fancyhead[L]{\sffamily\bfseries\color{sea}\fontsize{9}{11}\selectfont ШАД\quad /\quad ТЕОРИЯ КОДИРОВАНИЯ}
\fancyhead[R]{\sffamily\color{slate}\fontsize{9.5}{11}\selectfont \doctype}
\fancyfoot[L]{\sffamily\color{slate}\fontsize{9.3}{11}\selectfont 22.12.2026\quad\textcolor{sea}{/}\quad\pagename}
\fancyfoot[R]{\sffamily\bfseries\color{sea}\fontsize{10.5}{12}\selectfont \thepage\quad/\quad\ntotal}
\newcommand{\pagename}{}
\newcommand{\headmain}[1]{\par{\hero\color{navy}\fontsize{22.3}{24.7}\selectfont\raggedright\hyphenpenalty=10000 #1\par}\vspace{2pt}}
\newcommand{\headtwo}[1]{\par\addvspace{8pt}{\sffamily\bfseries\fontsize{14}{16.3}\selectfont\color{sea}\raggedright\hyphenpenalty=10000 #1\par}\nobreak\vspace{-2pt}}
\newcommand{\lead}[1]{\par\begingroup\setlength{\fboxsep}{10pt}\noindent\colorbox{pale}{\parbox{\dimexpr\linewidth-20pt\relax}{\color{navy}\sffamily\fontsize{11.3}{14.6}\selectfont\RaggedRight #1}}\par\endgroup}
\newcommand{\note}[1]{\par{\sffamily\color{slate}\fontsize{9.7}{12.2}\selectfont\raggedright\hyphenpenalty=10000 #1\par}}
\newcommand{\source}[1]{\par\vfill{\sffamily\color{slate}\fontsize{9.4}{11.7}\selectfont\RaggedRight\rule{\linewidth}{0.25pt}\par\vspace{-1pt}#1\par}}
\newcommand{\fig}[2]{\par\vspace{2pt}\noindent\makebox[\linewidth][c]{\includegraphics[width=\linewidth]{#1}}\par\vspace{-4pt}{\sffamily\fontsize{9.3}{11.3}\selectfont\RaggedRight\color{slate}#2\par}}
\newcommand{\file}[1]{{\ttfamily\color{slate}#1}}
\newcommand{\tbl}[3]{\par\vspace{2pt}\begingroup\sffamily\fontsize{#1}{#2}\selectfont\tabcolsep=4.8pt\arrayrulecolor{white}\rowcolors{2}{cloud}{white}#3\par\endgroup\vspace{1pt}}
\newcommand{\pl}[2]{{\sffamily\fontsize{10.4}{12.6}\selectfont\hyperlink{page:#1}{#2\nobreak\hfill #1}}}
'''

def fmt(s):
 parts=re.split(r'(\$[^$]+\$|\*\*[^*]+?\*\*|`[^`]+?`|\[[^\]]+\]\([^\)]*\))',s); z=[]
 for i,a in enumerate(parts):
  if i%2:
   if a[0]=='$':v=a
   elif a[0]=='*':v='\\textbf{'+fmt(a[2:-2])+'}'
   elif a[0]=='`':v=r'\file{'+re.sub(r'([/_\-])',r'\1\\allowbreak{}',fmt(a[1:-1]))+'}'
   elif a[0]=='[':
    title,url=a[1:-1].split('](')
    if url.startswith('http'):v=r'\href{'+url.replace('%',r'\%').replace('#',r'\#')+'}{'+fmt(title)+'}'
    elif url.startswith('#page'):v=r'\hyperlink{page:'+url[5:]+'}{'+fmt(title)+'}'
    else:
     assert (ROOT/url).exists(),url
     v=fmt(title)
  else:
   v=re.sub(r'([_%&#{}])',r'\\\1',a).replace('\u202f',r'\,').replace('\u00a0','~')
   v=re.sub(r'\b([АаВвИиКкОоСсУуЯя]|на|по|не|за|до|из|от|со|во|при|но) ',r'\1~',v)
   v=re.sub(r'(\d) (из|млн|пар|бит|строк|п\.п\.|минут|часов)(\b|\s)',r'\1~\2\3',v)
  z.append(v)
 return ''.join(z)

def tab(n,rows,weights,fs):
 items=[[i.strip() for i in row.strip('|').split('|')]for row in rows];r=items.pop(1)
 assert len(r)==len(weights) and sum(weights)==100, (n,r,weights)
 assert all(len(s)==len(r) for s in items),(n,items)
 col=''.join('>{\\'+('raggedleft' if t.endswith(':')else 'raggedright')+r'\arraybackslash}p{\dimexpr'+str(v)+r'\linewidth/100-2\tabcolsep\relax}' for t,v in zip(r,weights))
 # Multiply by a fraction *before* rounding so TeX dimensions never exceed the limit.
 col=re.sub(r'(\d+)\\linewidth/100',lambda t:f'{int(t[1])/100:.2f}'+r'\linewidth',col)
 lines=['\\tbl{'+str(fs)+'}{'+str(round(fs*1.22,2))+'}{\\begin{tabular}{'+col+'}',r'\rowcolor{navy}']
 for j,row in enumerate(items):
  cells=[fmt(t) for t in row]
  if j==0:cells=[r'\color{white}\bfseries '+t for t in cells]
  lines.append(' & '.join(cells)+r' \\')
 return '\n'.join(lines)+r'\end{tabular}}'

def build(name):
 brief=name.startswith('MENTOR');doc=(ROOT/(name+'.md')).read_text().splitlines();title=doc[0][2:];num=sum(s.startswith('<!-- page:') for s in doc)
 out=[HEADER, r'\newcommand{\ntotal}{'+str(num)+'}',r'\newcommand{\doctype}{'+('ЗАПИСКА ДЛЯ ОБСУЖДЕНИЯ' if brief else 'МИНИМАЛЬНОЕ РАССТОЯНИЕ / АУДИТ ДАННЫХ')+'}',r'\hypersetup{pdftitle={'+title+'},pdfauthor={Исследование проекта ШАД},pdfsubject={Двоичные линейные коды}}',r'\begin{document}\color{navy}\raggedbottom']
 pn=0;rows=[];ww=[];fs=10.4;links=[];hf=True;idx=0
 for s in doc[1:]+['']:
  if s.startswith('|'):rows.append(s);continue
  if rows:out.append(tab(pn,rows,ww,fs));rows=[];ww=[];fs=10.4
  if not s or s.startswith('<a id="page'):continue
  if s.startswith('<!-- page:'):
   if pn:out.append(r'\clearpage')
   pn+=1;msg=s[10:-3].strip();hf=True;idx=0;out.append(r'\renewcommand{\pagename}{'+fmt(msg)+'}'+r'\hypertarget{page:'+str(pn)+r'}{}\pdfbookmark[1]{'+msg+'}{sec-'+str(pn)+'}')
   out.append(r'\fontsize{11.75}{14.65}\selectfont'+r'\setlength{\parskip}{5.3pt}\setlength{\abovedisplayskip}{5pt}\setlength{\belowdisplayskip}{5pt}');continue
  if s.startswith('<!-- widths:'):
   ww=list(map(int,s.split(':')[1].split('--')[0].strip().split()));continue
  if s.startswith('<!-- table-size:'):fs=float(s.split(':')[1].split('--')[0]);continue
  if s.startswith('<!-- text-size:'):
   a,b,c=s[15:-3].strip().split();out.append('\\fontsize{'+a+'}{'+b+'}\\selectfont\\setlength{\\parskip}{'+c+'pt}');continue
  if s.startswith('<!-- fill'):out.append(r'\vfill');continue
  if s.startswith('<!--'):raise ValueError(s)
  if s.startswith('## '):
   text=s[3:];key=r'\headmain' if hf else r'\headtwo';hf=False
   if pn==1:
    out.append(r'{\hero\color{navy}\fontsize{'+('24.6}{27' if brief else '27}{29.7')+r'}\selectfont\raggedright\hyphenpenalty=10000 '+fmt(title)+r'\par}')
    out.append(r'\headtwo{'+fmt(text)+'}')
   else:out.append(key+'{'+fmt(text)+'}')
  elif s.startswith('### '):out.append(r'\headtwo{'+fmt(s[4:])+'}')
  elif s.startswith('> '):out.append(r'\lead{'+fmt(s[2:])+'}')
  elif s.startswith('_')and s.endswith('_'):out.append((r'\source'if s.startswith('_Проверка:') else r'\note')+'{'+fmt(s[1:-1])+'}')
  elif s.startswith('!['):
   alt,path=s[2:-1].split('](');assert (ROOT/path).exists();pdf=path.rsplit('.',1)[0]+'.pdf';assert (ROOT/pdf).exists();out.append('\\fig{'+pdf+'}{'+fmt(alt)+'}')
  elif s.startswith('$$'):assert s.endswith('$$');out.append(r'\['+s[2:-2]+r'\]')
  elif s.startswith('- '):out.append(r'\noindent\hangindent=1.25em\hangafter=1\makebox[1.25em][l]{\textcolor{sea}{\textbullet}}'+fmt(s[2:])+r'\par')
  else:out.append(fmt(s)+r'\par')
 out.append(r'\end{document}')
 dest=ROOT/'.work/print';dest.mkdir(parents=True,exist_ok=True);target=dest/(name+'.tex');target.write_text('\n'.join(out))
 env={**os.environ,'SOURCE_DATE_EPOCH':'1797897600','FORCE_SOURCE_DATE':'1','TZ':'UTC'}
 for ix in range(2):
  res=subprocess.run(['lualatex','-halt-on-error','-interaction=nonstopmode','-output-directory=.work/print',str(target.relative_to(ROOT))],cwd=ROOT,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
  txt=res.stdout.decode('utf8','replace');(dest/(name+'.output')).write_text(txt)
  if res.returncode:print(txt[-2700:]);raise SystemExit(res.returncode)
 print(name,'expected',num);print('\n'.join(x for x in txt.splitlines() if any(y in x for y in ['issing character','verfull','Output written','warning:','Warning:','nderfull'] ))[:2500]);shutil.copyfile(dest/(name+'.pdf'),ROOT/(name+'.pdf'))
if __name__=='__main__':
 for s in sys.argv[1:]or ['RESEARCH_REPORT','MENTOR_BRIEF']:build(s)
