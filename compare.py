from functools import lru_cache
from geo import gotthard
import numpy as np
import pandas as pd
from pyproj import Transformer, Proj
from geo import xyz, bowring, polar, cart, enu, datum, grid, inverse, project, check, G

MODES = ['Geodetik ↔ ECEF','Polar geosentrik ↔ ECEF','ECEF ↔ Toposentrik','Datum 3D','Proyeksi & zona']
LLH = ('Lintang','Bujur','h')
XYZ = ('X','Y','Z')
POL = ('Radius','Lintang geosentrik','Bujur')
ENU = ('East','North','Up')
MAP = ('Easting','Northing','h')
ANG = ('Lintang','Lintang geosentrik','Bujur')
T = (-141.9994,281.3968,-51.0293)
ROT = (1.2227,.7556,-1.0247)
ITB = (-1835067.698,6062310.355,-753742.067)
PIPE = lru_cache(128)(Transformer.from_pipeline)


@lru_cache(128)
def projection(zone):
    c,k,e,n = grid(zone)
    return Proj(proj='tmerc',lon_0=c,k=k,x_0=e,y_0=n,ellps='WGS84')


def calculate(v,m,rev=False,origin=G,t=T,rot=ROT,ppm=.0031042,pivot=(0.,0.,0.),
              frame=False,mb=False,src='',dst='',local=False):
    check(np.isfinite(v).all(),'Masukkan tiga angka berhingga.')
    a,b,c = v
    direction = 'INVERSE' if rev else 'FORWARD'
    if m in (0,1):
        fn = ((xyz,bowring),(cart,polar))[m][rev]
        out = fn(*v)
        if m==0:
            lon,lat,h = PIPE('+proj=cart +ellps=WGS84').transform(
                *(v if rev else (b,a,c)),direction=direction,errcheck=True)
            ref = (lat,lon,h) if rev else (lon,lat,h)
        elif rev:
            r = np.linalg.norm(v)
            lon,lat,_ = PIPE('+proj=cart +R=1').transform(*(v/r),direction=direction,errcheck=True)
            ref = r,lat,lon
        else:
            ref = a*np.array(PIPE('+proj=cart +R=1').transform(c,b,0,errcheck=True))
    elif m==2:
        out = enu(v,origin,rev)
        p,l,h = origin
        ref = PIPE(f'+proj=topocentric +ellps=WGS84 +lat_0={p} +lon_0={l} +h_0={h}').transform(
            *v,direction=direction,errcheck=True)
    elif m==3:
        if not mb:
            pivot = (0.,0.,0.)
        out = datum(v,t,rot,ppm,pivot,frame,rev)
        op = 'molobadekas' if mb else 'helmert'
        conv = 'coordinate_frame' if frame else 'position_vector'
        args = dict(zip(('x','y','z','rx','ry','rz','s'),(*t,*rot,ppm)))
        if mb:
            args.update(zip(('px','py','pz'),pivot))
        spec = f'+proj={op} +convention={conv} '+' '.join(f'+{k}={x}' for k,x in args.items())
        ref = PIPE(spec).transform(*v,direction=direction,errcheck=True)
    else:
        geo = inverse(v,src) if src else v
        out = project(geo,dst) if dst else geo
        if local:
            out = gotthard(v,src,dst)
        lon,lat = projection(src)(a,b,inverse=True,errcheck=True) if src else (b,a)
        ref = (*projection(dst)(lon,lat,errcheck=True),c) if dst else (lat,lon,c)
    check(np.isfinite([out,ref]).all(),'Hasil tidak berhingga.')
    return np.array(out),np.array(ref)


def compare(points,fields,labels,opts):
    rows,errors = [],[]
    for i,v in enumerate(points,1):
        try:
            v = tuple(map(float,v))
            out,ref = calculate(v,**opts)
            for name,x,y in zip(labels,out,ref):
                d = x-y
                if name=='Bujur' and abs(d)>180:
                    d = (d+180)%360-180
                angular = name in ANG
                rows.append({'Titik':i,**dict(zip(['Awal '+k for k in fields],v)),
                             'Komponen':name,'Satuan':'°' if angular else 'm',
                             'Kalkulator':x,'PROJ':y,'Δ':d*3600 if angular else d,
                             'Unit Δ':'″' if angular else 'm'})
        except (ValueError,TypeError,ArithmeticError,RuntimeError) as exc:
            errors.append(f'Titik {i} · {exc}')
    return pd.DataFrame(rows),errors


def summary(df):
    return df.groupby(['Komponen','Unit Δ'],sort=False)['Δ'].agg(
        Bias='mean',RMSE=lambda d: np.sqrt(np.mean(d*d)),Maksimum=lambda d:d.abs().max()).reset_index()
