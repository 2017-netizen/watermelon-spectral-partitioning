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

m,g,t=[read('S1_'+x) for x in ('means','group_wl','slope_wl')]
x=m[:,0]
assert np.allclose(g[:,1],m[:,3])
fig,axs=plt.subplots(2,3,figsize=(10,5.48))
fig.subplots_adjust(left=.074,right=.986,bottom=.105,top=.935,wspace=.305,hspace=.41)
for k,ax in enumerate(axs.flat):
 zoom=k>=4
 ax.text(-.205,1.062,'ABCDEF'[k],transform=ax.transAxes,weight='bold',fontsize=12)
 for j,(a,z) in enumerate(zip(b,b[1:])):
  if zoom and j<3:continue
  ax.axvspan(a,z,color=bc[j],lw=0,alpha=.07,zorder=-5)
  if j and (not zoom or j==4):ax.axvline(a,ls='--',color='#9399a0',lw=2,alpha=.38,zorder=-3)
  ax.text((a+z)/2,.977,'S'+str(j+1),transform=ax.get_xaxis_transform(),color=bc[j],ha='center',va='top',weight='bold',size=8.7)
 ax.set_xlim(754 if zoom else 650,950)
 ax.set_xticks([754,780,800,825,850,875,900,925,950] if zoom else np.arange(650,951,50))
 ax.set_xlabel('Wavelength (nm)',labelpad=2)
 ax.axhline(0,lw=2,alpha=.52,color='#92989f',zorder=-1)
 ax.set_ylim([(-.28,2.23),(-.045,.166),(-.014,.096),(-.105,.407),(-.027,.039),(-.007,.033)][k])
 ax.set_ylabel(['Mean absorbance','Absorbance difference','Slope (mm$^{-1}$)','Partial correlation','Absorbance difference','Slope (mm$^{-1}$)'][k],labelpad=3)
 if k==0:
  ax.plot(x,m[:,1],color=blue,label='Thinner peel');ax.plot(x,m[:,2],color=rust,ls='--',label='Thicker peel')
  ax.legend(loc='upper center',bbox_to_anchor=(.635,.83),handlelength=2)
 elif k==3:ax.plot(x,t[:,6],color=blue)
 else:
  a=g if k in [1,4] else t
  ax.plot(x,a[:,1],ls='--',color=gray,label='Unadjusted')
  ax.plot(x,a[:,3],color=teal,label='Adjusted')
  if k<4:ax.legend(loc='upper right',bbox_to_anchor=(1,.85),handlelength=1.5,fontsize=8)
  else:ax.legend(loc='upper left',bbox_to_anchor=(0,.87),handlelength=1.5,fontsize=8)
for fmt in ('pdf','svg'):fig.savefig(out/'Vector'/('Figure_S1.'+fmt))
fig.savefig(out/'Figures/Figure_S1.png',dpi=330)
fig.savefig(Path('qa/print.png'),dpi=600)
Image.open(Path('qa/print.png')).convert('RGB').save(out/'Figures/Figure_S1.tiff',compression='tiff_lzw',dpi=(600,600))
