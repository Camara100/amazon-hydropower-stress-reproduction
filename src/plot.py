from pathlib import Path
import csv,sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(sys.argv[1])
models=['E4SA_NOD','F1698','F1829','F1807']
data=[];cis=[]
with (root/'core.csv').open() as f:
 for i,c,d,h,n,x,y in list(csv.reader(f))[1:]:
  if i in models and d in ('D03','D12') and c in ('T01','T02','N01','N02','C11','C22'):
   data.append(['','',i,'',c,d,int(h),n,float(x),float(y)])
data.sort(key=lambda x:x[6])
with (root/'delta.csv').open() as f:
 for i,b,c,d,h,t,x,l,u,n,bad,s,p,q,r,*rest in csv.reader(f):
  if i in models and [b,c,d,h]==['HAC4','C22','D03','3']:
   cis.append(['','',i,c,d,h,t,b,*map(float,[x,l,u,p,q,r])])
assert len(data)==192 and len(cis)==8
(root/'graficos').mkdir()
ref={i:'Rows • '+label+'''
Columns • 3 months active, monthly | 3 months active, cumulative | 12 months active, monthly | 12 months active, cumulative
Axes • Response horizon (months) | Adjusted generation response (%)
SA primary (91 months)  •  SA comparator (59 months)
BM primary (59 months)  •  BM level alternative (59 months)''' for i,label in [(67,'+1 °C | +2 °C | −10% natural flow | −20% natural flow'),(74,'+1 °C and −10% natural flow | +2 °C and −20% natural flow')]}
mpl.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8d9ba2','axes.linewidth':.65,'xtick.color':'#23394a','ytick.color':'#23394a','text.color':'#183547','svg.fonttype':'none','svg.hashsalt':'D09'})
models=['E4SA_NOD','F1698','F1829','F1807']
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'path','pdf.compression':6})
def put(fig,k):
 fig.canvas.draw()
 n=0
 for i,ax in enumerate(fig.axes):
  ax.text(-.019 if k==3 else .024,1.055 if k==3 else .945,chr(97+i),transform=ax.transAxes,weight='bold',ha='left',va='center',fontsize=9.5,color='#192e40')
  for label in ax.texts:
   if k==3 and label.get_text().endswith('%') and label.get_position()[0] > -10:label.set_x(label.get_position()[0]-2.6)
  if k<3:
   for m,line in enumerate(ax.lines[1:]):
    vv=[v for v in data if v[2]==models[m] and v[4]==sce[i//4] and v[5]==['D03','D12'][(i%4)//2]]
    assert list(line.get_xdata())==[float(v[6]) for v in vv] and list(line.get_ydata())==[float(v[8+i%2]) for v in vv];n+=len(vv)
  else:
   for j,line in enumerate(ax.lines[1:]):
    v=next(r for r in cis if r[2]==models[j//2] and r[6]=='IA'[i])
    ends=ax.collections[2*j].get_segments()[0][:,0]
    assert list(ends)==[float(v[c]) for c in ((9,10) if j%2==0 else (11,13))] and line.get_xdata()[0]==float(v[8 if j%2==0 else 12]);n+=3
 assert n==[256,128,48][k-1]
 for label in fig.findobj(mpl.text.Text):
  if label.get_text():label.set_fontsize(max(label.get_fontsize(),9.45))
 fig.canvas.draw()
 for label in fig.findobj(mpl.text.Text):
  if label.get_visible() and label.get_text():
   bb=label.get_window_extent()
   assert bb.x0>=-1 and bb.y0>=-1 and bb.x1<=fig.bbox.width+1 and bb.y1<=fig.bbox.height+1,(k,label.get_text(),bb)
 name=str(root/'graficos'/('Fig%d'%k))
 fig.savefig(name+'.svg',metadata={'Date':None});fig.savefig(name+'.pdf',metadata={'CreationDate':None})
 assert '<image' not in Path(name+'.svg').read_text()
 print(k,n,'campos, PDF vetorial e SVG em curvas')

 plt.close(fig)
for k,n,sce in [(1,67,['T01','T02','N01','N02']),(2,74,['C11','C22'])]:
 nr=len(sce);height=nr*1.77+1.53
 fig,axes=plt.subplots(nr,4,figsize=(7.65,height))
 fig.subplots_adjust(left=.153,right=.99,bottom=1.12/height,top=1-.45/height,hspace=.12,wspace=.095)
 lab=ref[n].splitlines()
 def labels(j):return lab[j].split(' • ')[1].split(' | ')
 mlabels=[q.strip() for line in lab[3:] for q in line.split('•')]
 sym=['o','+','s','x'];col=['#095c92','#102835','#b74607','#087764'];ms=[6,5.5,4.2,5.3]
 for i,scenario in enumerate(sce):
  for j in range(4):
   ax=axes[i,j];ax.set_xlim(.27,12.73);ax.set_ylim(*((-62,32) if k==1 else (-84,16)));ax.set_xticks([1,3,6,12]);ax.set_yticks([-60,-40,-20,0,20] if k==1 else [-80,-60,-40,-20,0]);ax.tick_params(axis='both',labelsize=8.8,length=2,pad=2,labelbottom=i==nr-1,labelleft=j==0)
   ax.grid(axis='y',color='#dae2e4',lw=.5);ax.axhline(0,color='#637984',lw=.8)
   if i==0:ax.set_title(labels(1)[j].replace(', ', ',\n'),fontsize=9.1,fontweight='bold',pad=6)
   if not j:
    row=labels(0)[i].replace(' and ',' and\n').replace('% natural flow','% natural flow' if k==2 else '%\nnatural flow')
    ax.set_ylabel(row,fontsize=8.7,weight='bold',labelpad=5)
    ax.yaxis.set_label_coords(-.355,.5)
   for m,model in enumerate(models):
    z0=[v for v in data if v[2]==model and v[4]==scenario and v[5]==['D03','D12'][j//2]]
    assert len(z0)==4 and all(ax.get_ylim()[0]<float(v[8+j%2])<ax.get_ylim()[1] and .27<float(v[6])<12.73 for v in z0)
    ax.plot([float(v[6]) for v in z0],[float(v[8+j%2]) for v in z0],linestyle='none',marker=sym[m],mec=col[m],mfc='none',ms=ms[m],mew=1.04,label=mlabels[m])
 fig.text(.015,.535,'Adjusted generation response (%)',va='center',ha='center',rotation=90,fontsize=9.5)
 fig.text(.57,.736/height,'Response horizon (months)',ha='center',fontsize=9.6)
 fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.52,0),ncol=2,fontsize=9.4,frameon=False,handletextpad=.15,columnspacing=2)
 put(fig,k)
fig,axs=plt.subplots(1,2,figsize=(7.65,4.35));fig.subplots_adjust(left=.224,right=.977,top=.897,bottom=.25,wspace=.107)
for j,ax in enumerate(axs):
 ax.set_xlim(-91.2,6.25);ax.set_ylim(-.55,3.55);ax.set_yticks([3,2,1,0],['SA primary','SA comparator','BM primary','BM level alternative']);ax.set_xticks([-80,-60,-40,-20,0]);ax.tick_params(axis='y',labelleft=j==0,length=0,pad=5,labelsize=9.3);ax.tick_params(axis='x',length=3)
 ax.set_title(['Month 3 (%)','Months 1–3 combined (%)'][j],weight='bold',fontsize=10.6,pad=8)
 ax.axvline(0,color='#2f3e49',lw=.85);ax.grid(axis='x',lw=.5,color='#bac7ce')
 for m,model in enumerate(models):
  t=next(v for v in cis if v[2]==model and v[6]=='IA'[j])
  if m%2==0:ax.axhspan(3-m-.5,3-m+.5,color='#edf2f5',zorder=-1)
  for q,(mid,lo,hi,color,mark) in enumerate([(8,9,10,'#095c92','o'),(12,11,13,'#ad4007','D')]):
   y=3-m+(.155 if not q else -.155);x0,x1=map(float,[t[lo],t[hi]])
   assert -91.2<x0<float(t[mid])<x1<6.25
   ax.hlines(y,x0,x1,color=color,lw=1.35,linestyle='dashed' if q else 'solid')
   ax.vlines([x0,x1],y-.063,y+.063,color=color,lw=1.15)
   ax.plot(float(t[mid]),y,marker=mark,ms=5.7,mec=color,mfc='white' if q else color,mew=1.2)
   if m==1 and j==0 or (m==2 and q):
    label=(f'{x1:+.2f}%').replace('-', '−')
    if m==1:ax.text(-29,y,label,ha='right',va='center',color=color,fontsize=9.2,weight='bold')
    else:ax.text(x1-1,y-.105,label,ha='right',va='top',color=color,fontsize=9.2,weight='bold')
fig.legend([Line2D([0],[0],color='#095c92',marker='o'),Line2D([0],[0],color='#ad4007',ls='--',marker='D',mfc='white')],['Delta-t: point estimate and 95% interval','Parametric Monte Carlo: median and 2.5th–97.5th percentiles'],loc='lower center',fontsize=9.3,frameon=False)
put(fig,3)
