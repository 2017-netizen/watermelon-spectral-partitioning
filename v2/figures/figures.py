"""L600 revised figure set. The MATLAB exports in data/ are the sole numerical inputs."""
from pathlib import Path
import os,sys,csv
root=Path(__file__).resolve().parent
os.chdir(root)
os.environ.setdefault('MPLCONFIGDIR',str(root/'.mplconfig'))
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch,Rectangle
from matplotlib.colors import BoundaryNorm,ListedColormap
from PIL import Image
import numpy as np
out=Path('out');qa=Path('qa');data=Path('data')
for p in [out,qa,out/'Figures',out/'Vector']:p.mkdir(exist_ok=True,parents=True)
mpl.rcParams.update({'font.family':['Times New Roman'],'mathtext.fontset':'stix','font.size':9,'axes.labelsize':9,'axes.titlesize':9.5,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.linewidth':2,'xtick.major.width':2,'ytick.major.width':2,'xtick.major.size':2.8,'ytick.major.size':2.8,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'svg.fonttype':'path','pdf.fonttype':42,'savefig.facecolor':'white','figure.facecolor':'white','lines.linewidth':2,'lines.markeredgewidth':2})
def read(k):return np.loadtxt(data/(k+'.csv'),delimiter=',')
gray,teal,red,blue,rust,green,purple,gold='#535f70','#138b8b','#d96b4d','#3f6f8f','#bb6038','#338060','#786198','#b2772c'
tcols=[gray,teal,red];tname=['Original peel','1 mm','5 mm'];bc=['#79828f','#457aa6','#8260a1',green,gold]
b=[650,691,723,753,825,950];ranges=['Full','S1','S2','S3','S4','S5']
spec=read('spectra');c=read('curves');wl=c[:,0];seg=read('intervals')
r2=r'$R^2_{\mathrm{CV}}$';rmse=r'$\mathrm{RMSE}_{\mathrm{CV}}$ (°Brix)'
assert spec.shape==(402,152) and np.allclose(seg[:,0],[650,692,724,754,826])
def fig(h):return plt.figure(figsize=(180/25.4,h/25.4))
def panel(ax,t,x=-.137,y=1.055):ax.text(x,y,t.upper(),transform=ax.transAxes,fontsize=11,weight='bold',ha='left',va='center')
def zones(ax,top=False):
 ax.set_xlim(650,950);ax.set_xticks(np.arange(650,951,50))
 for j,(lo,hi) in enumerate(zip(b,b[1:])):
  ax.axvspan(lo,hi,color=bc[j],lw=0,alpha=.062,zorder=-5)
  if j:ax.axvline(lo,ls='--',color='#9399a0',lw=2,alpha=.38,zorder=-3)
  if top:ax.text((lo+hi)/2,.96,'S'+str(j+1),transform=ax.get_xaxis_transform(),color=bc[j],ha='center',va='top',weight='bold',size=8.5)
def twin(ax,col,label):
 a=ax.twinx();a.spines['right'].set_visible(True);a.spines['right'].set_color(col);a.tick_params(axis='y',colors=col);a.set_ylabel(label,color=col);return a
def save(f,i):
 key='Figure_'+str(i)
 import re
 f.set_dpi(150);f.canvas.draw();rend=f.canvas.get_renderer()
 for tx in f.findobj(mpl.text.Text):
  if tx.get_visible() and tx.get_text() and tx.get_text().strip():
   bd=tx.get_window_extent(rend)
   if bd.width and (bd.x0<-1 or bd.y0<-1 or bd.x1>f.bbox.width+1 or bd.y1>f.bbox.height+1):print('CHECK',i,tx.get_text(),bd.bounds)
 f.savefig(qa/(key+'.png'),dpi=150)
 if i!=1:f.savefig(qa/f'embed{i}.png',dpi=312)
 from io import BytesIO
 with BytesIO() as bf:
  f.savefig(bf,dpi=600,format="png")
  bf.seek(0)
  Image.open(bf).convert("RGB").save(out/"Figures"/(key+".tiff"),dpi=(600,600),compression="tiff_lzw")
 if i==1:
  with Image.open(out/"Figures"/"Figure_1.tiff") as first:
   first.thumbnail((2130,2600),Image.Resampling.LANCZOS)
   first.save(qa/"embed1.png")
 with mpl.rc_context({"svg.fonttype":"path"}):
  f.savefig(out/"Vector"/(key+".svg"),dpi=600)
  f.savefig(out/"Vector"/(key+".pdf"),dpi=600)
 plt.close(f)
def f1():
 f=fig(85)
 im=Image.open(data/'scheme_EN.tiff').convert('RGB')
 ax=f.add_axes([0,1-739/2600*180/85,1,739/2600*180/85]);ax.imshow(im,interpolation='none');ax.set_axis_off()
 a=f.add_axes([0,0,1,.39]);a.set(xlim=(0,180),ylim=(0,33));a.axis('off')
 a.plot([5,175],[32,32],lw=2,alpha=.5,color='#b1b6bd')
 a.text(5,25,'C',weight='bold',size=11);a.text(13,25,'Peel and flesh combinations per batch',weight='bold',size=10)
 a.text(13,17,'3 donor peels × 3 flesh supports',size=9.5)
 a.text(13,10,'9 combinations per nominal thickness',size=9.5)
 for k,lab in enumerate(['5 mm','1 mm']):
  x=98+43*k;a.text(x+14,28,lab,ha='center',size=9.5,weight='bold')
  for j in range(3):
   a.text(x+5+j*9,22.6,'F'+str(j+1),ha='center',size=8);a.text(x-2,18-j*6,'P'+str(j+1),va='center',ha='right',size=8)
   for l in range(3):
    a.add_patch(Rectangle((x+1+9*j,15.5-6*l),8,5,facecolor=['#e9f3ec','#f2f7e9'][k],lw=2,edgecolor='#648d77'))
    a.plot(x+5+9*j,18-6*l,'o',ms=3.1,color='#357150')
 save(f,1)
def f2():
 f=fig(42);a=f.add_axes([0,0,1,1]);a.axis('off');a.set(xlim=(0,180),ylim=(0,42))
 def box(x,y,w,lab,col,h=15):
  a.add_patch(FancyBboxPatch((x,y-h/2),w,h,boxstyle='round,pad=.09,rounding_size=1.4',lw=2,edgecolor='#50595e',fc=col))
  a.text(x+w/2,y,lab,ha='center',va='center',size=8.25,linespacing=1.18)
 def line(x,y,u,v):a.plot([x,u],[y,v],lw=2,c='#4c555a',solid_capstyle='round')
 def arrow(x,y,u,v):
  a.annotate('',xy=(u,v),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',color='#4c555a',lw=2,shrinkA=0,shrinkB=0,mutation_scale=8))
 c1,c2,c3,c4='#edf3f9','#fcf3e9','#e7f2ea','#f1f3f7'
 box(1,31,38,'Slice spectra\n36 fruits, 402 spectra',c1)
 box(44,31,40,'PCA and segmentation\nBoundaries of S1–S5',c1)
 box(1,11,38,'Intact spectra and SSC\n95 fruits, 359 spectra',c2)
 box(44,11,40,'Match spectra to SSC\nGroup by fruit\nEqual fruit weights',c2)
 box(93,21,36,'Full range and S1–S5\n288 combinations',c3,17)
 box(138,31,41,'Compare predictions\nRidge and 3 other models',c4)
 box(138,11,41,'Sensitivity and timing\nBoundaries and thickness',c4)
 for y,to in [(31,25),(11,17)]:
  arrow(39.2,y,43.8,y)
  line(84.2,y,88.1,y);line(88.1,y,88.1,to);arrow(88.1,to,92.75,to)
  line(129.25,to,133.0,to);line(133.0,to,133.0,y);arrow(133.0,y,137.75,y)
 save(f,2)
def f3():
 f=fig(162);axs=f.subplots(4,1,sharex=True,gridspec_kw={'height_ratios':[1.24,1.15,.83,1]});f.subplots_adjust(left=.114,right=.978,bottom=.082,top=.967,hspace=.235)
 for j,a in enumerate(axs):zones(a,j==0);panel(a,'ABCD'[j],-.11,1.025)
 a,q,e,r=axs
 for j,col in enumerate(tcols):
  v=spec[spec[:,0]==j+1,1:];a.plot(wl,v.T,c=col,alpha=.022,lw=2)
  y,sd=c[:,1+j],c[:,4+j];q.fill_between(wl,y-sd,y+sd,color=col,alpha=.13,lw=0);q.plot(wl,y,c=col,label=tname[j]+' (n = '+str(len(v))+')')
 a.set(ylabel='Absorbance',ylim=(-.29,2.66));q.set(ylabel='Mean absorbance',ylim=(-.29,2.15))
 q.legend(loc='upper center',frameon=True,edgecolor='none',facecolor='white',framealpha=.92,ncol=3,handlelength=1.7,columnspacing=1.25)
 e.axhline(0,lw=2,alpha=.65,color='#808891',label='Zero difference');e.plot(wl,c[:,7],color=teal);e.set(ylabel='Absorbance difference',ylim=(-.047,.34));e.legend(loc='upper right',borderaxespad=.55,handlelength=2.6,handletextpad=.55,fontsize=8.6)
 r.plot(wl,c[:,8],color=purple);r.fill_between(wl,c[:,8],color=purple,alpha=.11,lw=0);r.set(ylim=(0,1.88),ylabel='Standardized response, E',xlabel='Wavelength (nm)')
 pk=c[:,8].argmax();r.plot(wl[pk],c[pk,8],'o',ms=3,color=purple);r.text(728,1.56,'704 nm',color=purple,va='bottom',size=8.5)
 save(f,3)
def f4():
 f=fig(145);a,q,e,r=f.subplots(2,2).flat;f.subplots_adjust(left=.091,right=.906,bottom=.09,top=.949,wspace=.46,hspace=.45)
 for j,x in enumerate([a,q,e,r]):panel(x,'ABCD'[j],-.225,1.07)
 p=read('pca');v=read('pcvar')
 a.axvline(0,c='#dcdcdc',lw=2);a.axhline(0,c='#dcdcdc',lw=2)
 for j,col in enumerate(tcols):
  t=p[p[:,0]==j+1,1:3];a.scatter(*t.T,s=6,c=col,lw=0,alpha=.28,label=tname[j]);a.scatter(*t.mean(0),s=25,c=col,marker='x',lw=2)
 a.set(xlim=(-26,25),ylim=(-21,19.5),xlabel=f'PC1 ({v[0]:.2f}%)',ylabel=f'PC2 ({v[1]:.2f}%)')
 leg=a.legend(loc='upper center',ncol=3,columnspacing=.95,handletextpad=.15,markerscale=1.5)
 for h in leg.legend_handles:h.set_alpha(1)
 zones(q);t=twin(q,purple,'Weighted contribution')
 lines=[q.plot(wl,c[:,11+j],c=co,label=['PC1','PC2'][j],lw=2)[0] for j,co in enumerate([gray,teal])]
 lines+=t.plot(wl,c[:,14],c=purple,label='Weighted PC1–3',lw=2)
 q.legend(handles=lines,frameon=True,edgecolor='none',facecolor='white',framealpha=.92,ncol=2,loc='upper left',columnspacing=.8,handlelength=1.3,handletextpad=.4)
 q.set(ylabel='PC loading',xlabel='Wavelength (nm)',ylim=(-.128,.257));t.set(ylim=(0,1.45),yticks=[0,.25,.5,.75,1])
 z=read('segmentation');x=z[:,0];t=twin(e,rust,'OOB RMSE')
 e.axvline(5,ymax=.79,c=green,lw=2,ls='--');h=e.plot(x,z[:,1],c=purple,marker='o',ms=3,label='BIC')
 for j,(col,s,lab) in enumerate([(rust,'s','OOB RMSE')]):
  h.append(t.errorbar(x,z[:,2+2*j],z[:,3+2*j],c=col,marker=s,ms=3,lw=2,capsize=1.8,label=lab))
 e.set(xticks=x,xlim=(1.65,8.35),xlabel='Number of intervals',ylabel='BIC',ylim=(-730,-220),yticks=[-700,-600,-500,-400,-300]);e.tick_params(axis='y',colors=purple);e.yaxis.label.set_color(purple)
 t.set(ylim=(.06,.46),yticks=[.1,.2,.3,.4])
 e.legend(handles=h,loc='upper right',ncol=2,columnspacing=.85,handlelength=1.4,handletextpad=.42,fontsize=8)
 zones(r,True);r.plot(wl,c[:,9],color=purple,lw=2);r.set(xlabel='Wavelength (nm)',ylabel='Normalized response, R',ylim=(-.035,1.51),yticks=[0,.25,.50,.75,1])
 for x,lo,hi in read('cuts'):
  r.plot([lo,hi],[1.145]*2,c='#333',lw=2);r.plot([lo,hi],[1.145]*2,'|',c='#333',ms=4,mew=2);r.plot(x,1.145,'o',ms=2.8,c='#333')
  r.text(x,1.19,str(int(x)),ha='center',size=8,bbox=dict(fc='white',alpha=.92,ec='none',pad=.6))
 save(f,4)

def f5():
 rows=list(csv.DictReader(open('data/grid.csv',encoding='utf-8-sig')))
 assert len(rows)==len(set(r['Key'] for r in rows))==288
 A=np.full((2,16,18),np.nan);passed=np.zeros((16,18),bool)
 for row in rows:
  i,j,k,l=[int(z[1:])-1 for z in row['Key'].split('_')];y=k*4+l;x=i*3+j
  A[:,y,x]=float(row['R2CV']),float(row['RMSE']);passed[y,x]=bool(int(row['Pass']))
 assert passed.sum()==147 and np.isfinite(A).all()
 f=fig(198)
 for j,(name,lev) in enumerate([('viridis',[-3,-1,-.5,0,.1,.2,.3,.4,.5,.6,.65,.7,.75]),('magma_r',[.78,.82,.86,.90,1,1.1,1.2,1.3,1.4,1.5,1.6,2,3.1])]):
  bot=.615-.483*j;a=f.add_axes([.162,bot,.816,.288]);panel(a,'AB'[j],-.178,1.16)
  cm=ListedColormap(mpl.colormaps[name](np.linspace(0,1,len(lev)-1)));norm=BoundaryNorm(lev,cm.N)
  assert A[j].min()>=lev[0] and A[j].max()<lev[-1]
  h=a.imshow(A[j],aspect='auto',interpolation='nearest',cmap=cm,norm=norm)
  for y,x in zip(*np.where(passed)):
   co=cm(norm(A[j,y,x]));light=np.dot(co[:3],[.213,.715,.072])
   a.plot(x,y,'o',mfc='none',mec='#171717' if light>.48 else 'white',ms=4.9,mew=2)
  for x in np.arange(2.5,17,3):a.axvline(x,c='white',lw=2)
  a.spines[:].set_visible(False);a.tick_params(length=0,pad=2)
  a.set_yticks(range(16),[pre+'–'+ty for pre in ['All','CARS','SPA','RFrog'] for ty in ['PLSR','Ridge','SVR','RF']],fontsize=8)
  a.set_xticks(range(18),['airPLS–MSC–D1','SNV–D1','MSC–SG']*6,rotation=47,rotation_mode='anchor',ha='right',size=8)
  for i,txt in enumerate(ranges):
   a.text((i+.5)/6,-.339,txt,transform=a.transAxes,ha='center',va='center',weight='bold')
  cb=f.colorbar(h,cax=f.add_axes([.195,bot+.31,.75,.016]),orientation='horizontal',ticks=lev,spacing='uniform')
  cb.set_ticklabels([str(z).replace('-','−') for z in lev]);cb.ax.tick_params(labelsize=8,pad=1.3,length=2);cb.ax.xaxis.set_ticks_position('top')
  f.text(.57,bot+.357,[r2,rmse][j],size=9.5,ha='center')
 save(f,5)

regs=['Full','S1','S2','S3','S4','S5']
edges=['S4','Expand4','Shrink4','Expand10','Shrink10','Two']
def rows(name):
 with open(data/(name+'.csv'),encoding='utf-8-sig') as fp:return list(csv.DictReader(fp))
cmp={('Ridge',r['Range1'],r['Range2']):[float(r[k]) for k in ['RMSE_diff','Lower95','Upper95']] for r in rows('ridge_pairs')}
oof=sorted(rows('ridge_predictions'),key=lambda x:(int(x['Repeat']),int(x['Record'])))
assert len(oof)==5*359
actual=np.array([float(x['SSC']) for x in oof[:359]])
w=np.array([float(x['Weight']) for x in oof[:359]]);w/=w.sum()
sd=np.sqrt(w@((actual-w@actual)**2));pred={};stats={}
for row in rows('ridge_metrics'):
 a=row['Range']
 p=np.array([float(r['Ridge_'+a]) for r in oof]).reshape(5,359)
 e=(p-actual);rm=np.sqrt(e**2@w);r2cv=1-(rm/sd)**2
 stats['Ridge',a]=[r2cv.mean(),r2cv.std(ddof=1),rm.mean(),rm.std(ddof=1)]
 assert np.allclose([r2cv.mean(),rm.mean(),rm.std(ddof=1),abs(e).mean(0)@w],[float(row[k]) for k in ['R2','RMSE','RMSE_SD','MAE']],atol=1e-8)
 pred['Ridge',a]=p.mean(0)

def f6():
 f=fig(118)
 x=np.arange(6)
 a,q=[f.add_axes([.094+.495*j,.57,.394,.355]) for j in range(2)]
 for j,ax in enumerate((a,q)):
  panel(ax,'AB'[j],-.18,1.094)
  v=np.array([stats['Ridge',k] for k in regs])
  ax.bar(x,v[:,2*j],width=.62,color=[gray,*bc],alpha=.88)
  ax.errorbar(x,v[:,2*j],v[:,2*j+1],ls='none',lw=2,capsize=2,color='#282d33')
  ax.set(xticks=x,xticklabels=ranges,ylabel=[r2,rmse][j],ylim=[(-2.48,1.0),(0,3.1)][j])
  if j==0:ax.axhline(0,c='#5f666f',lw=2)

 ax=f.add_axes([.166,.115,.792,.306]);panel(ax,'C',-.14,1.074)
 ax.axvline(0,c=gray,ls='--',lw=2,zorder=0)
 for j,(m,n,col) in enumerate([('S4','S5',green),('S4','Full',teal),('S5','Full',gold)]):
  v,lo,hi=cmp['Ridge',m,n][:3]
  ax.errorbar([v],[2-j],xerr=[[v-lo],[hi-v]],color=col,marker='o',ms=4.15,lw=2,capsize=3)
  ax.text(v,2-j+.185,('%.4f [%.4f, %.4f]'%(v,lo,hi)).replace('-','−'),va='bottom',ha='center',size=8.6,bbox=dict(fc='white',ec='none',pad=.42))
 ax.set(yticks=[0,1,2],yticklabels=['S5 − Full','S4 − Full','S4 − S5'],xlabel='Paired difference in RMSE (°Brix)',xlim=(-.10,.10),ylim=(-.37,2.84),xticks=np.arange(-4,5)*.025)
 from matplotlib.ticker import FuncFormatter
 ax.xaxis.set_major_formatter(FuncFormatter(lambda x,i: ('%.3f'%x).replace('-','−') if abs(x)>.0001 else '0'))
 save(f,6)
def f7():
 f=fig(70)
 for j,(m,col,lab) in enumerate(zip(['Full','S4','S5'],[gray,green,gold],['Full','S4 (754–824 nm)','S5 (826–950 nm)'])):
  ax=f.add_axes([.077+.319*j,.199,.266,.683]);panel(ax,'ABC'[j],-.205,1.092)
  ax.plot([7.45,15.55],[7.45,15.55],lw=2,alpha=.53,c=gray,ls='--')
  ax.scatter(actual,pred['Ridge',m],s=7,c=col,alpha=.47,linewidths=0)
  ax.set(xticks=[8,10,12,14],yticks=[8,10,12,14],xlabel='Reference SSC (°Brix)',xlim=(7.45,15.55),ylim=(7.45,15.55))
  if not j:ax.set_ylabel('Mean out-of-fold SSC (°Brix)')
  ax.set_title(lab,size=9.2)
  v=stats['Ridge',m]
  ax.text(.035,.974,r2+f' = {v[0]:.4f}\nRMSE = {v[2]:.4f}',transform=ax.transAxes,ha='left',va='top',size=8)
 save(f,7)
def f8():
 f=fig(150);x=np.arange(5)
 for j in range(2):
  a=f.add_axes([.096+.49*j,.633,.391,.282]);panel(a,'AB'[j],-.202,1.073)
  z=np.array([stats['Ridge',e] for e in edges[:5]])
  a.errorbar(x,z[:,2*j],z[:,2*j+1],color=[blue,rust][j],marker=['o','s'][j],ms=4.2,lw=2,capsize=2.3)
  a.set(ylabel=[r2,rmse][j],xticks=x,xticklabels=['S4','Expand\n4 nm','Narrow\n4 nm','Expand\n10 nm','Narrow\n10 nm'],xlim=(-.32,4.32),ylim=[(.61,.76),(.78,.977)][j])
 z=read('frequency')
 for j,(lab,col) in enumerate([('CARS',red),('SPA',purple),('Random Frog',green)]):
  a=f.add_axes([.135,.378-.152*j,.842,.133]);zones(a,j==0)
  if j==0:panel(a,'C',-.141,1.19)
  a.set_xlim(648,952);h=z[:,1+j]*100;v=h>0
  a.vlines(wl[v],0,h[v],color=col,linewidth=2);a.plot(wl[v],h[v],'o',c=col,ms=2.65)
  a.set(ylim=(0,132 if not j else 108),yticks=[0,50,100]);a.set_xticks(np.arange(650,951,20));a.tick_params(axis='x',labelbottom=j==2)
  a.axhline(50,c='#a2a7ab',ls=':',lw=2,alpha=.55,zorder=-2)
  a.text(-.058,.49,lab.replace(' ','\n'),transform=a.transAxes,va='center',ha='right',size=8.5,color=col,weight='bold')
  if j==2:a.set_xlabel('Wavelength (nm)')
 f.text(.55,.534,'Selection frequency across 25 outer training folds (%)',ha='center',size=9.5)
 save(f,8)

if __name__=='__main__':
 for k in (list(map(int,[x for x in sys.argv[1:] if x.isdigit()])) or range(1,9)):globals()['f'+str(k)]()
