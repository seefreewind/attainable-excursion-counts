from pathlib import Path
import csv, numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import Rectangle
from fractions import Fraction as F
for n in ('Arial','Arial Bold'):
    f=Path('/System/Library/Fonts/Supplemental/'+n+'.ttf')
    if f.exists():fm.fontManager.addfont(f)
fm.findfont('Arial',fallback_to_default=False)
ink='#223747';gray='#516676';teal='#08786E';blue='#456D99';pale='#E1E9ED';mist='#F3F6F7'
mpl.rcParams.update({'font.family':'Arial','font.size':9,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#97A8AF','axes.linewidth':.65,'xtick.color':gray,'ytick.color':gray,'xtick.major.size':3,'ytick.major.size':3,'lines.linewidth':1.5,'svg.fonttype':'none','svg.hashsalt':'amc','pdf.fonttype':42,'ps.fonttype':42,'axes.unicode_minus':False})
out=Path('figures');out.mkdir(exist_ok=True)
def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def init(h):
    global fig
    fig=plt.figure(figsize=(7.2,h),facecolor='white')
def txt(x,y,s,c=ink,z=9,b=False,ha='left'):
    fig.text(x,y,s,ha=ha,va='center',color=c,fontsize=z,weight='bold' if b else 'normal')
def title(x,y,letter,name):
    txt(x,y,letter,ink,12,True);txt(x+.039,y,name,ink,10.5,True)
def rect(x,y,w,h,c):
    fig.add_artist(Rectangle((x,y),w,h,fc=c,ec='none',transform=fig.transFigure,zorder=-1))
def save(i):
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for t in fig.texts:
        box=t.get_window_extent(renderer)
        assert box.x0>=0 and box.y0>=0 and box.x1<=fig.bbox.width and box.y1<=fig.bbox.height,(i,t.get_text())
    for ext in ['svg','eps','png','pdf']:
        fig.savefig(out/f'Fig{i}.{ext}',dpi=600,metadata={'Date':None} if ext=='svg' else None)
    fig.savefig('tmp/f%d.png'%i,dpi=105)
    plt.close(fig)
C=rows('controls');A=rows('anchors')
def group(data,b,mode,g=''):
    return [r for r in data if int(r['b'])==b and r['mode']==mode and r['case'].startswith(g)]
def num(rs,k):
    return sum(r[k+'min']==r[k+'max'] for r in rs)
def get(data,b,mode,k='D',g=''):return num(group(data,b,mode,g),k)
def one(data,b,mode,name):return next(r for r in group(data,b,mode) if r['case']==name)
def dot(x,y,v,c=teal,shape='o',fill=True,size=7):
    from matplotlib.lines import Line2D
    fig.add_artist(Line2D([x],[y],transform=fig.transFigure,marker=shape,ms=size,mec=c,mfc=c if fill else 'white',mew=1,ls='none'))
    txt(x+.019,y,v,c,9,True)
init(3.65)
title(.022,.94,'a','Can the same samples admit different counts?')
ax=fig.add_axes([.087,.545,.38,.29])
ax.plot([0,.5,1],[1,-1.4,1],color=teal);ax.plot([0,1],[1,1],color=blue)
ax.scatter([0,1],[1,1],color=ink,zorder=3,s=21)
ax.axhline(-1,color=gray,ls='--',lw=.8);ax.set(yticks=[-1,0,1],xticks=[0,.5,1],ylim=(-1.65,1.45),xlabel='Normalized time',ylabel='Signal')
txt(.535,.80,'Same endpoints, two paths',ink,10,True)
txt(.535,.722,'One visit along the chord',blue,9.5,True)
txt(.535,.652,'Two visits after a strict reset',teal,9.5,True)
txt(.535,.566,'High at 1 or above. Reset below –1.',gray)
title(.022,.375,'b','From a numerical record to a count range')
for j,(t,s) in enumerate([('48 tube records','32 cells per run'),('Two rate bounds','Rise and fall separately'),('38 of 48 unique','Fine forecast endpoints')]):
    x=.026+.33*j
    rect(x,.131,.285,.167,mist);rect(x,.293,.285,.008,teal if j==2 else blue)
    txt(x+.012,.239,t,teal if j==2 else ink,10,True);txt(x+.012,.17,s,gray,8.6)
    if j<2:txt(x+.306,.219,'→',gray,13,True,'center')
txt(.5,.055,'One possible count gives a unique answer. More than one signals ambiguity.',ink,9.2,True,'center')
save(1)
init(3.82)
title(.02,.94,'a','Endpoint forecasts')
title(.515,.94,'b','With midpoint bounds')
for j,m in enumerate(['base','full']):
    ax=fig.add_axes([.086+j*.495,.19,.315,.655])
    ax.set(xlim=(-.07,1.07),ylim=(-.6,8.6),xticks=[0,.5,1],xticklabels=['0%','50%','100%'],yticks=[8,7,6,5,3,2,1,0],yticklabels=['R','P','L','All']*2)
    ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=5)
    for t in (0,.5,1):ax.axvline(t,color=pale,lw=.8,zorder=-3)
    ax.axhline(4,c=pale,lw=.9)
    for bi,b in enumerate([12,10]):
        for i,g in enumerate(['R','P','L','']):
            y=8-i-bi*5
            rs=group(C,b,m,g);n=len(rs)
            v,w=[num(rs,k)/n for k in 'SD']
            ax.plot([v,w],[y,y],lw=2.4,c='#B5C8CC')
            ax.plot(v,y,'s',mfc='white',mec=blue,ms=7,mew=1.35)
            ax.plot(w,y,'o',color=teal,ms=4.5 if v==w else 7)
            ax.text(1.13,y,'+'+str(num(rs,'D')-num(rs,'S')) if w>v else '0',color=teal if w>v else gray,va='center',weight='bold' if w>v else 'normal')
    ax.text(1.13,8.98,'Gain',size=8.5,color=gray)
    for y,t in [(6.5,'Fine'),(1.5,'Coarse')]:ax.text(-.29,y,t,rotation=90,ha='center',va='center',weight='bold')
dot(.107,.055,'Symmetric',blue,'s',False);dot(.373,.055,'Directional',teal)
txt(.62,.055,'Gain = extra records resolved',gray)
save(2)
init(3.9)
title(.02,.95,'a','Which coarse records have a unique count?')
ax=fig.add_axes([.24,.56,.73,.302])
for i,(d,m,k) in enumerate([(C,'base','D'),(C,'full','D'),(A,'base','D'),(A,'full','D'),(A,'full','replay_')]):
    rs=group(d,10,m);ok=np.array([r[k+'min']==r[k+'max'] for r in rs])
    ax.scatter(np.arange(48),np.full(48,i),c=np.where(ok,teal,pale),marker='s',s=31,lw=0)
    ax.text(48.1,i,str(ok.sum()),va='center',color=teal,weight='bold')
ax.set(xlim=(-1,50),ylim=(4.6,-.6),yticks=range(5),yticklabels=['Forecast','Forecast + midpoint','Refreshed','Refreshed + midpoint','Point replay'],xticks=[11.5,27.5,39.5],xticklabels=['R  (24)','P  (8)','L  (16)'])
for x in (23.5,31.5):ax.axvline(x,color='white',lw=1.7)
ax.tick_params(length=0);ax.spines[:].set_visible(False)
title(.02,.402,'b','L16   /   maximum count with midpoints')
ax=fig.add_axes([.155,.109,.79,.21])
v=[int(one(d,10,'full','L16')[k]) for d,k in [(C,'Dmax'),(A,'Dmax'),(A,'replay_max')]]
ax.set(yscale='log',ylim=(1,40000),xticks=range(3),xticklabels=['Forecast','Refreshed','Point replay'],yticks=[1,100,10000],yticklabels=['1','100','10,000'],xlim=(-.22,2.22))
ax.vlines(range(3),1,v,color='#A8C8C4',lw=3);ax.plot(v,'o',color=teal,ms=6)
for j,z in enumerate(v):ax.annotate(f'{z:,}',(j,z),xytext=(0,5),textcoords='offset points',ha='center',weight='bold')
save(3)
init(4.05)
title(.02,.95,'a','Limiting threshold for at least m visits')
for j,h in enumerate(['Forecast','Refreshed','Point replay']):txt(.307+.25*j,.85,h,gray,9,True)
for i,(c,m) in enumerate([('L15',2),('L15',3),('L16',3),('L16',4),('L16',5)]):
    y=.78-.074*i
    if i%2==0:rect(.02,y-.033,.96,.066,mist)
    txt(.036,y,f'{c}    m = {m}',ink,9,True)
    for j,model in enumerate(['forecast','refreshed','point']):
        r=next(t for t in rows('interval') if t['case']==c and int(t['target'])==m and t['model']==model)
        v=float(F(r['supremum']))
        dot(.287+.25*j,y,f'{v:.6f}',teal if v>=.005 else gray,['s','D','o'][j],r['closed']=='1',4+4*v/.014)
title(.02,.365,'b','L16   /   three visits fit between nearly coincident limits')
r=[F(t['supremum']) for t in rows('interval') if t['case']=='L16' and t['model']=='point']
a,b=r[1],r[0]
ax=fig.add_axes([.096,.153,.817,.10])
ax.set(xlim=(-.45,1.45),ylim=(0,1));ax.axis('off')
for i,(l,h) in enumerate([(-.45,0),(0,1),(1,1.45)]):
    ax.plot([l,h],[.24,.24],lw=3,c=[blue,teal,gray][i],solid_capstyle='butt')
    ax.text((l+h)/2,.69,['4 visits','3 visits','2 visits'][i],ha='center',weight='bold')
for i,t in enumerate([a,b]):
    ax.plot(i,.24,'o',color=[blue,teal][i]);ax.text(i,-.47,f'{float(t):.16f}',ha='center',fontsize=8.7)
txt(.5,.043,'Threshold separation = %.4f × 10'%float((b-a)*10**14),gray,9,False,'center')
txt(.637,.052,'–14',gray,6.7)
save(4)
init(4.25)
title(.02,.945,'a','How many counts remain possible?')
ax=fig.add_axes([.24,.64,.72,.205])
vals=[]
for d,key in [(C,'D'),(A,'D'),(A,'replay_')]:
    rs=group(d,10,'full')[24:]
    vals.append([int(z[key+'max'])-int(z[key+'min'])+1 for z in rs])
from matplotlib.colors import ListedColormap,BoundaryNorm
colors=['#e8edef','#accdc9','#68a6a0','#206d68']
ax.pcolormesh(np.arange(25)-.5,np.arange(4)-.5,vals,cmap=ListedColormap(colors),norm=BoundaryNorm([1,2,11,101,10000],4))
ax.set(ylim=(2.5,-.5),xticks=[0,4,8,15,23],xticklabels=['P1','P5','L1','L8','L16'],yticks=[0,1,2],yticklabels=['Forecast','Refreshed','Point replay'])
ax.set_xticks(np.arange(.5,23.5,1),minor=True);ax.grid(which='minor',axis='x',color='white',lw=.8);ax.hlines([.5,1.5],-.5,23.5,colors='white',lw=1);ax.axvline(7.5,lw=2,color='white')
ax.tick_params(which='both',length=0);ax.spines[:].set_visible(False)
for j,v in enumerate(['1','2–10','11–100','>100']):
    rect(.245+.176*j,.505,.025,.031,colors[j]);txt(.278+.176*j,.521,v)
title(.02,.425,'b','L16   /   one hidden peak per modified half step')
with np.load('samples.npz') as data:x,y,p,q=data['L16']
for j,r in enumerate([z for z in rows('turns') if z['case']=='L16' and z['count']=='4']):
    i=int(r['gap']);t=float(F(r['time']));h=float(F(r['value']))
    ax=fig.add_axes([.09+j*.316,.115,.245,.208])
    ax.axhline(5,color=gray,ls='--',lw=.85)
    ax.plot([0,1],np.array([x[i],y[i]])*1000,color=blue,ls='--')
    ax.plot([0,t,1],np.array([x[i],h,y[i]])*1000,color=teal)
    ax.scatter([0,1],np.array([x[i],y[i]])*1000,c=ink,s=12,zorder=5)
    ax.set(xticks=[0,1],yticks=[0,5],ylim=(0,5.8),xlim=(-.05,1.05))
    ax.set_title(f'Gap {i:,}    ·    peak {1000*h:.4f}',size=9,pad=3)
txt(.5,.028,'Within-gap time (0 to 1)   ·   Vertical scale: signal × 1,000',gray,9,False,'center')
save(5)
init(3.8)
title(.02,.93,'a','What can be inferred from a record?')
for j,(name,label) in enumerate([('Question',.032),('Calculation',.348),('Output',.692)]):txt(label,.81,name,gray,9,True)
for i,(l,m,r) in enumerate([('How few visits?','Clamp between envelopes','Minimum count'),('How many visits?','Alternate highs and resets','Maximum count'),('Which counts fit?','Remove one visit at a time','All integers in range'),('Which thresholds fit?','Relax, then test strictly','Limit and inclusion')]):
    y=.723-i*.095
    if not i%2:rect(.02,y-.043,.96,.086,mist)
    txt(.032,y,l);txt(.348,y,m);txt(.692,y,r,teal,9,True)
title(.02,.318,'b','Independent two-gap checks')
s={r['metric']:int(r['total']) for r in rows('stress')}
left=.026
for j,k in enumerate(['empty','open','closed']):
    w=.947*s[k]/(s['feasible']*4)
    rect(left,.155,w-.004,.083,[gray,blue,teal][j])
    txt(left+w/2,.197,f'{s[k]:,}','white',10,True,'center')
    txt(left+w/2,.093,['Empty set','Open limit','Closed limit'][j],ink,9,False,'center')
    left+=w
save(6)
