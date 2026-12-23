from pathlib import Path
import math,csv
def chart():
    H=[r for r in csv.DictReader(open('tables/rankhold-delta.csv')) if r['method']=='jointFree' and r['control']=='joint3']
    active=set(r['name'] for r in csv.DictReader(open('tables/rankhold-optimum.csv'))if r['method']=='jointFree')
    assert len(H)==336 and len(active)==186
    s=[r'\begin{figure}[H]',r'\centering',r'\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\footnotesize]']
    def x(v):return 13*math.log(v/2,3600)
    def y(v):return 4.85*math.log(v/.84,1.46/.84)
    s+=[r'\fill[paleblue,opacity=.19](0,0)rectangle(13,4.85);']
    for v in (3,10,30,100,300,1000,3000,6000):
        s+=[rf'\draw[line,thin] ({x(v):.3f},0) -- ++(0,4.85);',rf'\node[anchor=north,text=muted] at ({x(v):.3f},-.03) {{{v}}};']
    for v in (.9,1.,1.1,1.2,1.3,1.4):
        color='ink,semithick' if v==1 else 'line,thin'
        s+=[rf'\draw[{color}] (0,{y(v):.3f}) -- ++(13,0);',rf'\node[anchor=east,text=muted] at (-.04,{y(v):.3f}) {{{v:.1f}}};']
    for r in sorted(H,key=lambda f: f['name']in active):
        a,b=float(r['seconds']),float(r['control_s']);z=b/a
        u,w=x(math.sqrt(a*b)*1000),y(z)
        assert 0<u<13 and 0<w<4.85
        color='deep' if r['name']in active else 'rust'
        shape='circle[radius=1.38pt]' if color=='deep' else '++(-.039,-.039) rectangle ++(.078,.078)'
        s+=[rf'\fill[{color},opacity=.65] ({u:.4f},{w:.4f}) {shape};']
    s+=[r'\node[anchor=south west,text=ink,font=\sffamily\small\bfseries] at (-.55,5.08){Time with three ranks divided by time with free ranks};',
        r'\node[anchor=north,text=ink] at (6.5,-.51){Geometric mean of the two capped matrix times (ms)};',
        r'\fill[deep] (.55,4.45) circle[radius=1.45pt];',
        r'\node[anchor=west,text=ink] at (.7,4.45){Eligible layer completed \ (\(186\))};',
        r'\fill[rust] (.51,3.98) rectangle ++(.08,.08);',
        r'\node[anchor=west,text=ink] at (.7,4.02){No eligible layer completed \ (\(150\))};',
        r'\end{tikzpicture}',
        r'\caption{A point represents one matrix in the first comparison of Table~\ref{tab:rankhold}. Both axes are logarithmic. Each time is averaged over three starts before forming the ratio. Points above one favor the free schedule. The two highest ratios come from shortened BCH codes. Eligibility is a post hoc diagnostic using the free run.}',
        r'\label{fig:rankfull}',r'\end{figure}']
    assert [z['family']for z in sorted(H,key=lambda w:float(w['control_s'])/float(w['seconds']))[-2:]]==['BCH-short']*2
    Path('../paper/rank-figure.tex').write_text('\n'.join(s)+'\n')
if __name__=='__main__':chart()
