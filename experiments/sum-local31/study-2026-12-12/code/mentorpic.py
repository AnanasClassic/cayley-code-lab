from mentor1838 import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
from matplotlib.lines import Line2D
ink='#132f46';gray='#435e72';green='#007e69';blue='#3e56be'
mpl.rcParams.update({'pdf.fonttype':42,'font.size':11,'text.color':ink,'xtick.color':gray,'ytick.color':ink,'axes.edgecolor':'#c5d3da','axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=p.subplots(1,2,figsize=(14,7),gridspec_kw={'width_ratios':[1.14,1]})
fig.subplots_adjust(left=.05,right=.96,top=.735,bottom=.22,wspace=.2)
fig.text(.045,.91,'SUM находит слова меньшего веса, чем QDistEvol, на 138 из 360 матриц',fontsize=19,weight='bold')
fig.text(.045,.848,'SCALE360    /    180 плотных и 180 регулярных матриц    /    один старт на метод    /    120 с на одном vCPU',fontsize=13,color=gray)
a.set_title('Итог через 120 с',loc='left',pad=16,weight='bold')
a.axis('off');a.set_xlim(0,6.25);a.set_ylim(7.55,-.75)
for x,s in zip([.03,2.38,3.49,4.58,5.77],['Соперник','Победы','Ничьи','Пораж.','Δ, бит']):
 a.text(x,0,s,ha='left'if x<1 else 'center',va='center',weight='bold')
for j,(m,name) in enumerate(zip(['QDistEvol','QDistRndMW','rwAuto','Sisyphus','MLP','local','BP-OSD'],['QDistEvol','QDistRndMW','m4riRW Auto','Sisyphus','MLP','local31','BP-OSD*']),1):
 v=cmp(S,'SUM',m)
 a.axhspan(j-.455,j+.455,color='#def3ed'if j==1 else '#eff4f7'if j%2==0 else '#fafbfc')
 for x,s in zip([.03,2.38,3.49,4.58,5.77],[name,*v[:3],f'{v[-1]:+.3f}'.replace('.',',')]):
  a.text(x,j,s,ha='left'if x<1 else 'center',va='center',weight='bold' if j==1 or x>5 else 'normal')
b.set_title('Средний выигрыш SUM, бит',loc='left',pad=16,weight='bold')
for m,n,c in [('QDistEvol','QDistEvol',green),('rwAuto','m4riRW Auto',blue),('Sisyphus','Sisyphus','#c36b16'),('local','local31','#a33259')]:
 delta=defaultdict(float)
 for events in S.values():
  for k,sign in [(m,1),('SUM',-1)]:
   prev=best(events,k,.1);assert prev
   delta[.1]+=sign*prev
   for t,w,_ in events[k]:
    if .1<t<=120:delta[t]+=sign*(w-prev);prev=w
 delta[120]+=0;x=sorted(delta);y=np.cumsum([delta[t]for t in x])/360
 assert abs(y[-1]-cmp(S,'SUM',m)[-1])<.001
 b.step(x,y,where='post',lw=2.2,color=c,label=n)
b.set_xscale('log');b.set_xlim(.1,120);b.set_xticks([.1,.3,1,3,10,30,120],['0,1 с','0,3 с','1 с','3 с','10 с','30 с','120 с']);b.minorticks_off();b.axhline(0,color=gray,lw=.7);b.grid(alpha=.18);b.legend(frameon=False,ncol=2,loc='upper right',fontsize=10)
fig.text(.05,.126,'Δ = средний вес соперника минус средний вес SUM. Выше нуля — лучше SUM. Сравниваем найденные веса без знания минимума.',fontsize=11)
fig.text(.05,.074,'* Для BP-OSD учтены 350 полных пар. В 10 запусках к сроку не было ответа. Данные предварительные, 14 декабря 2026 г.',color=gray,fontsize=10)
for ext in ['png','pdf']:fig.savefig(out/('mentor-sum.'+ext),dpi=155)
