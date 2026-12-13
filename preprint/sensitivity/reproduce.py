from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)
raw=pd.concat([read(r+'_disjoint_cassette.tsv.gz') for r in read('visual_cortex_raw_prefix_sources.tsv').run])
g=raw.query("corrected in ['ai','bi','as','bs']").copy()
assert not g.duplicated(['read','anchor','gene']).any()
g['mouse']=g.library.str.extract('^(P[0-9]+_SC_M[0-9]+)');g['arm']=g.corrected.str[0];g['call']=g.corrected.str[1]
r=[]
for threshold in [3,5,7,10]:
 g['vote']=np.select([g.margin.ge(threshold)&g.orientation.notna(),g.margin.le(-threshold)&g.orientation.notna()],['incl','skip'],'uncertain')
 r.append(g.groupby(['gene','anchor','mouse','arm','call','vote']).size().unstack(fill_value=0).reset_index().assign(threshold=threshold))
z=pd.concat(r);save(z,'04_phase')
print(z.query('threshold==5').groupby(['gene','anchor','call'])[['incl','skip','uncertain']].sum())
print(z.query('gene=="Mia2" and call=="i"').groupby(['threshold','anchor'])[['incl','skip','uncertain']].sum())

from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['What the original sequence supports','Mia2 across four mice'],[[.03,.15,.438,.625],[.6,.20,.36,.57]])
g=file('04_phase').query('threshold==5 and anchor==36')
z=g.groupby(['gene','call'])[['incl','skip','uncertain']].sum()
a1.set(xlim=(0,4.95),ylim=(-.65,6.65));a1.axis('off')
for j,lab in enumerate(['Corrected call','Include','Skip','Unclear']):
 a1.text([0,2.33,3.35,4.38][j],6.1,lab,ha='center' if j else 'left',weight='bold',size=8.1)
for i,(gene,call) in enumerate(product(['Mia2','Asph','Pantr1'],['i','s'])):
 y=5.23-i*1.03
 a1.text(0,y,gene+'  '+('incl.' if call=='i' else 'skip'),va='center',size=8.3)
 vals=z.loc[gene,call]
 for j,n in enumerate(vals):
    c=gray if j==2 else (teal if j==(call=='s') else coral)
    a1.add_patch(Rectangle((1.84+j*1.025,y-.48),.98,.96,facecolor=c,alpha=.065+.92*n/vals.sum()))
    a1.text(2.33+j*1.025,y,str(n),ha='center',va='center',weight='bold',color='white' if n/vals.sum()>.48 else navy)
a1.text(0,-1.02,'Counts for 36-base flanks, margin ≥5',size=8,color=gray)
t=g.query('call=="i" and gene=="Mia2"').groupby(['mouse','arm'])[['incl','skip','uncertain']].sum()
sub(a2,'Corrected inclusions by first arm')
a2.grid(False);a2.spines['left'].set_visible(False);a2.tick_params(axis='y',length=0)
for i,(_,row) in enumerate(t.iterrows()):
 left=0
 for j,(n,c) in enumerate(zip(row,[teal,coral,light])):
    w=n/row.sum()*100
    a2.barh(6-i,w,.76,left=left,color=c,label=['Include','Skip','Unclear'][j] if not i else None)
    if n:a2.text(left+w/2,6-i,str(n),ha='center',va='center',color=navy if j==2 else 'white',weight='bold',size=7.6)
    left+=w
a2.set(ylim=(-.61,7.85),yticks=range(7),yticklabels=[m[-2:]+'  '+arm.upper() for m,arm in reversed(t.index)],xticks=[0,25,50,75,100],xlim=(0,100),xlabel='Share of corrected inclusions (%)')
a2.legend(ncol=3,loc='upper left',borderaxespad=.1)
end(4)

