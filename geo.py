from math import (sin, cos, atan2, radians, degrees, sqrt, hypot, tan, asinh,
                  atanh, sinh, isfinite)
import cmath
import numpy as np

A = 6378137.
F = 1/298.257223563
B = A*(1-F)
E2 = F*(2-F)
G = (-7.2756,112.7944,25.)
SLIDE = (-2678478.1137,5706097.7083,-971323.2515)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def angles(lat,lon):
    check(abs(lat)<=90 and abs(lon)<=180,'Lintang harus ±90° dan bujur ±180° atau di antaranya.')
    return radians(lat),radians(lon)


def xyz(lat,lon,h):
    p,l = angles(lat,lon)
    n = A/sqrt(1-E2*sin(p)**2)
    return ((n+h)*cos(p)*cos(l),(n+h)*cos(p)*sin(l),(n*(1-E2)+h)*sin(p))


def bowring(x,y,z):
    r = hypot(x,y)
    check(hypot(r,z)>43000,'Terlalu dekat pusat Bumi untuk invers geodetik.')
    t = atan2(z*A,r*B)
    p = atan2(z+E2/(1-E2)*B*sin(t)**3,r-E2*A*cos(t)**3)
    for _ in range(2):
        p = atan2(z+E2*A*sin(p)/sqrt(1-E2*sin(p)**2),r)
    h = r*cos(p)+z*sin(p)-A*sqrt(1-E2*sin(p)**2)
    return degrees(p),degrees(atan2(y,x)),h


def polar(x,y,z):
    r = hypot(x,y,z)
    check(r>0,'Sudut di pusat Bumi tidak terdefinisi.')
    return r,degrees(atan2(z,hypot(x,y))),degrees(atan2(y,x))


def cart(r,lat,lon):
    check(r>0,'Radius harus positif.')
    p,l = angles(lat,lon)
    return r*cos(p)*cos(l),r*cos(p)*sin(l),r*sin(p)


def enu(v,origin,reverse=False):
    p,l = angles(*origin[:2])
    o = np.array(xyz(*origin))
    m = np.array([[-sin(l),cos(l),0],[-sin(p)*cos(l),-sin(p)*sin(l),cos(p)],
                  [cos(p)*cos(l),cos(p)*sin(l),sin(p)]])
    return o+m.T@v if reverse else m@(v-o)


def datum(v,t,rot,ppm,pivot,frame=False,reverse=False):
    x,y,z = np.radians(np.array(rot)/3600)*(-1 if frame else 1)
    check(ppm > -1e6,'Faktor skala harus positif.')
    m = (1+ppm*1e-6)*np.array([[1,-z,y],[z,1,-x],[-y,x,1]])
    d = np.subtract(v,pivot)
    return pivot+np.linalg.solve(m,d-t) if reverse else pivot+m@d+t


def grid(zone):
    if zone.endswith(('S','N')):
        k = int(zone[:-1])
        check(1<=k<=60,'Zona UTM 1–60.')
        return 6*k-183,.9996,500000,10000000 if zone.endswith('S') else 0
    k,half = map(int,zone.split('.'))
    check(1<=k<=60 and half in (1,2),'Zona TM-3 tidak valid.')
    return 6*k-183+(-1.5 if half==1 else 1.5),.9999,200000,1500000


# Deret Krüger pada bidang kompleks, orde empat.
n = F/(2-F)
R = A/(1+n)*(1+n*n/4+n**4/64)
alpha = (n/2-2*n*n/3+5*n**3/16+41*n**4/180,
         13*n*n/48-3*n**3/5+557*n**4/1440,
         61*n**3/240-103*n**4/140,49561*n**4/161280)


def series(w):
    return w+sum(a*cmath.sin(2*j*w) for j,a in enumerate(alpha,1))


def project(v,zone):
    lat,lon,h = v
    p,_ = angles(lat,lon)
    c,k,e,north = grid(zone)
    dl = (lon-c+180)%360-180
    check(-80<=lat<=84 and abs(dl)<=12,'Batas hitung −80° hingga 84° dan ±12° dari meridian tengah.')
    check(not zone.endswith(('S','N')) or lat==0 or (lat<0)==zone.endswith('S'),'Belahan UTM tidak cocok dengan lintang.')
    l = radians(dl)
    u = sinh(asinh(tan(p))-sqrt(E2)*atanh(sqrt(E2)*sin(p)))
    w = complex(atan2(u,cos(l)),asinh(sin(l)/hypot(u,cos(l))))
    z = k*R*series(w)
    return e+z.imag,north+z.real,h


def inverse(v,zone):
    x,y,h = v
    c,k,e,north = grid(zone)
    z = complex(y-north,x-e)/(k*R)
    check(abs(z.real)<1.5 and abs(z.imag)<.25,'Koordinat di luar batas proyeksi.')
    w = z
    for _ in range(6):
        w += z-series(w)
    a,b = w.real,w.imag
    l = atan2(sinh(b),cos(a))
    q = asinh(sin(a)/hypot(sinh(b),cos(a)))
    p = 0
    for _ in range(7):
        p = atan2(sinh(q+sqrt(E2)*atanh(sqrt(E2)*sin(p))),1)
    g = (round(degrees(p),12),(c+degrees(l)+180)%360-180,h)
    check(hypot(*np.subtract(project(g,zone)[:2],v[:2]))<.001,'Zona tidak cocok.')
    return g


def adjacent(src,dst):
    if not src or not dst:
        return False
    c,k,_,n0 = grid(src)
    d,k2,_,n1 = grid(dst)
    return k==k2 and n0==n1 and abs(c-d)==(6 if k==.9996 else 3)


def gotthard(v,src,dst):
    """Polinom kompleks kubik dengan koefisien lokal numerik."""
    check(adjacent(src,dst),'Diperlukan zona bertetangga pada belahan yang sama.')
    c,k,_,north = grid(src)
    p = (v[1]-north)/(A*.9983243*k)
    lon = (c+grid(dst)[0])/2
    check(abs(degrees(p))<79,'Gunakan balik–maju untuk lintang tinggi.')

    def pair(lat,l):
        def coord(zone):
            x,y,_ = project((degrees(lat),l,0),zone)
            return complex(x,y)
        return coord(src),coord(dst)

    z0,w0 = pair(p,lon)
    dz = complex(*v[:2])-z0
    check(abs(dz)<700000,'Titik terlalu jauh dari batas zona.')
    # Sampel proyeksi maju pada kedua zona. Skala lokal menjaga kondisi matriks.
    step = .002
    if src.endswith(('N','S')):
        step = min(step,abs(p)*.45)
    if step<.0003:
        # Di ekuator, ambil sampel sepanjang paralel agar tidak lintas belahan.
        samples = [pair(p,lon+i*.05) for i in (-4,-3,-2,-1,1,2,3,4)]
    else:
        samples = [pair(p+step*sin(t),lon+degrees(step*cos(t)/cos(p)))
                   for t in np.arange(12)*np.pi/6]
    z,w = np.array(samples).T
    scale = max(abs(z-z0))
    co = np.polynomial.polynomial.polyfit((z-z0)/scale,(w-w0)-(z-z0),5)
    k5,k3,k1 = (co[i]/scale**i for i in (1,2,3))
    result = w0+dz*(1+k5+dz*(k3+dz*k1))
    return result.real,result.imag,v[2]
