"""Get small 20CRv3 subsets from NOAA PSL, spaced requests, no credentials.
The flight is synthetic. Pressure-height mapping follows the standard
atmosphere approximation used in Pink's Wonder R87 crossing.py.
"""
import hashlib
from pathlib import Path
import io, subprocess, time
import h5py, numpy as np
class Remote(io.RawIOBase):
    def __init__(self,name,spread):
        self.url='https://downloads.psl.noaa.gov/Datasets/20thC_ReanV3/'+('spreads/' if spread else '')+'prsSI/'+name+'.1937.nc'
        self.pos=0
        self.blocks={}
        self.size=None
        self.size=int.from_bytes(self.read(48)[40:48],'little')
        assert 1e8<self.size<3e10
    def tell(self):return self.pos
    def seek(self,n,w=0):
        self.pos=[0,self.pos,self.size][w]+n
        return self.pos
    def readinto(self,b):
        n=len(b)
        for start,buf in self.blocks.items():
            if start<=self.pos and self.pos+n<=start+len(buf):break
        else:
            start=max(0,self.pos-2**21) if self.pos>1e9 else self.pos
            count=max(n+self.pos-start,2**20 if start<1e9 else 2**22)
            assert len(self.blocks)<35 and count<100e6
            print(self.url,start,count,flush=True)
            time.sleep(3)
            buf=subprocess.check_output(['curl','-fsSL','--retry','2','--retry-delay','10','--max-time','100','--range',f'{start}-{start+count-1}','--max-filesize',str(count),self.url])
            assert len(buf)>=n+self.pos-start
            self.blocks[start]=buf
        b[:]=buf[self.pos-start:self.pos-start+n]
        self.pos+=n
        return n
import hashlib
from scipy.interpolate import RegularGridInterpolator
from pyproj import Geod

H=(-176.617361,.807176)
G=(-174.5441,-4.6595)
geo=Geod(ellps='WGS84')
def get(name,spread):
    tag='spread' if spread else 'mean'
    path=Path(tag+'_'+name+'.npz')
    if not path.exists():
        with h5py.File(Remote(name,spread),'r') as f:
            assert f[name].attrs['units']==b'm/s'
            assert f['time'].attrs['units'].startswith(b'hours since 1800-1-1')
            j=182*8+5  # 2 July 15 GMT in a non-leap year
            t=f['time'][j:j+4].astype(float)
            t-=int((np.datetime64('1937-07-02T00')-np.datetime64('1800-01-01T00'))/np.timedelta64(1,'h'))


            p=f['level'][:9].astype(float)
            y=f['lat'][82:99].astype(float)
            x=f['lon'][174:192].astype(float)
            a=f[name][j:j+4,:9,82:99,174:192].astype(float)
            np.savez(path,t=t,p=p,y=y,x=x,a=a)
    with np.load(path,allow_pickle=False) as f:
        t,p,y,x,a=[f[key] for key in ('t','p','y','x','a')]
        assert np.array_equal(p,[1000,975,950,925,900,850,800,750,700])
        assert y[0]==-8 and x[0]==174
        assert np.array_equal(t,[15,18,21,24]) and np.max(abs(a))<150
        assert np.all(np.diff(x)==1) and np.all(np.diff(y)==1) and np.all(np.diff(p)<0)
        h=hashlib.sha256()
        for value in (t,p,y,x,a): h.update(value.astype('<f8').tobytes())
        print(path,h.hexdigest(),flush=True)
        return (t,np.log(p),y,x),a*3600/1852

def model():
    fields=[]
    for spread in [False,True]:
        for name in ['uwnd','vwnd']:
            axes,data=get(name,spread)
            if fields: assert all(np.array_equal(a,b) for a,b in zip(prev,axes))
            prev=axes
            fields.append(data)
    return RegularGridInterpolator(axes,np.stack(fields,axis=-1))

def wind(m,t,x,y,ft):
    pressure=np.log(1013.25)+5.2561*np.log1p(-6.87535e-6*np.asarray(ft))
    return m(tuple(np.broadcast_arrays(t,pressure,y,np.asarray(x)%360)))

if __name__=='__main__':
    m=model()
    for t in (18,19+28/60,20+13/60,21+54/60):
        for ft in (1000,3000,8000):
            print(t,ft,'E N sdE sdN at H and G',
                  wind(m,t,[H[0],G[0]],[H[1],G[1]],ft).round(2))


