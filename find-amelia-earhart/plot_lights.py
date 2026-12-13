"""Draw spherical bearings on a local equirectangular chart."""
from ships import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
mpl.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'july5','font.family':'DejaVu Sans'})
fig,ax=plt.subplots(figsize=(10,5.8))
fig.subplots_adjust(left=.09,right=.96,top=.8,bottom=.17)
ink='#173347'
teal='#007369'
red='#ad3d25'
def xy(p):return R*cos(rad(I[0]))*rad(p[1]-I[1]),R*rad(p[0]-I[0])
def ray(p,b,L):return [xy(ll(along(p,b,j*L/R/50))) for j in range(51)]
for p,a,err,L,color in [(I,75,5,510,teal),(W,180,10,160,red)]:
    ax.add_patch(Polygon(ray(p,a-err,L)+ray(p,a+err,L)[::-1],facecolor=color,alpha=.10))
    ax.plot(*zip(*ray(p,a,L)),color=color,lw=2.4)
    ax.scatter(*xy(p),s=75,color=color,edgecolor='white',zorder=4)
n=normal(I,75)
raw=tuple(x-dot(n,point(W))*k for x,k in zip(point(W),n))
f=ll(tuple(t/size(raw) for t in raw))
ax.plot(*zip(xy(W),xy(f)),ls='--',lw=1.5,color=ink)
ax.scatter(*xy(f),s=28,color=ink,zorder=4)
ax.text(354,52,'81.6 km',fontsize=11,color=ink)
ax.text(-5,-18,'Itasca  08:35',fontsize=12,weight='bold',color=teal,va='top')
ax.text(371,10,'Swan  08:32',fontsize=12,weight='bold',color=red,va='center')
ax.text(130,66,'75° true',color=teal,rotation=15,fontsize=11)
ax.text(382,-66,'180° true',color=red,fontsize=11)
ax.set_xlim(-25,498)
ax.set_ylim(-100,150)
ax.set_aspect('equal')
ax.set_xticks(range(0,501,100))
ax.set_yticks(range(-100,151,50))
ax.set_ylabel('North of Itasca (km)',color=ink)
ax.set_xlabel('East of Itasca (km)',color=ink)
ax.set_axisbelow(True)
ax.grid(color='#d9e2e5',lw=.7)
ax.tick_params(colors=ink,length=0,pad=6)
for spine in ax.spines.values():spine.set_visible(False)
fig.text(.09,.915,'The two ships looked in different directions',fontsize=19,weight='bold',color=ink)
fig.text(.09,.858,'6 July 1937 GMT   /   Shading shows ±5° for Itasca and ±10° for Swan at fixed positions.',fontsize=11,color=ink)
fig.text(.09,.036,'Dashed line shows the nominal gap. Positions from Jacobson. Bearings from Thompson, page 78.',fontsize=10,color=ink)
fig.savefig('lights.svg',metadata={'Date':None})
if __name__=='__main__':fig.savefig('lights.png',dpi=105)

