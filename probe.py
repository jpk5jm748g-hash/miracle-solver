import h5py,numpy as np,json,zipfile,urllib.request,io
print(open('README.txt').read()[:9000])
h=h5py.File('reg.h5');print(dict(h.attrs))
def v(n,o): print(n,getattr(o,'shape',''),dict(o.attrs))
h.visititems(v)
from pyproj import Transformer
A=dict(h.attrs);t=Transformer.from_crs('EPSG:4326',A['crs'].decode() if isinstance(A['crs'],bytes) else A['crs'],always_xy=True);e,n=t.transform(-120.374,35.815);az=np.radians(A['y_azimuth']);dx,dy=e-A['origin_x'],n-A['origin_y'];x=dx*np.cos(az)-dy*np.sin(az);y=dx*np.sin(az)+dy*np.cos(az);print('epicentre in model',x,y,'dims',A.get('dim_x'),A.get('dim_y'))
u=urllib.request.urlopen('https://strike.scec.org/cvws/download/tpv35_parkfield_data_ma_et_al.zip').read();z=zipfile.ZipFile(io.BytesIO(u));f=[q for q in z.namelist() if not q.endswith('/')];print(z.read(f[3]).decode()[:1200])
u=urllib.request.urlopen('https://strike.scec.org/cvws/download/tpv35_parkfield_data_nga_west_2.zip').read();z=zipfile.ZipFile(io.BytesIO(u));f=[q for q in z.namelist() if not q.endswith('/')];print(z.read(f[3]).decode()[:1200])
