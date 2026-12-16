import streamlit as st
import pandas as pd
from compare import (MODES, LLH, XYZ, POL, ENU, MAP, ANG, T, ROT, ITB,
                     G, xyz, polar, project, inverse, grid, compare, summary)
from geo import SLIDE, adjacent

st.set_page_config(page_title='Geo3D · SKPP',page_icon='🌐',layout='wide')
st.html("""
<style>
.stMainBlockContainer{max-width:1160px;padding-top:3.5rem}
[data-testid=stSidebar]{background:#102f40}
[data-testid=stSidebar] *{color:#e6f6f7}
[data-testid=stSidebar] label{padding:8px 0}
.hero{background:repeating-radial-gradient(ellipse at 96% 120%,transparent 0 20px,#ffffff1a 21px 22px),linear-gradient(110deg,#113749,#087b76);border-radius:20px;padding:26px 32px;color:white;margin-bottom:8px}
.hero small{letter-spacing:3px;color:#97e9d7;font-weight:700}
.hero h1{color:white;font-size:clamp(25px,3vw,35px);padding:10px 0 0}
[data-testid=stMetric]{background:#e6f6f2;color:#0b514f;border-radius:13px;padding:16px}
[data-testid=stMetricValue]{font-size:clamp(16px,1.7vw,25px);font-variant-numeric:tabular-nums}
</style>""")
with st.sidebar:
    st.markdown('## ◉  Geo3D')
    st.caption('SKPP   /   TUBES EAS')
    st.divider()
    m = MODES.index(st.radio('Modul transformasi',MODES))
    st.divider()
    st.caption('Sudut dalam derajat desimal. Gunakan nilai negatif untuk lintang selatan dan bujur barat. Tinggi h mengacu ke elipsoid.')
st.html(f'<div class="hero"><small>TRANSFORMASI KOORDINAT 3D　 /　0{m+1}</small><h1>{MODES[m]}</h1></div>')


def triple(labels,values,key,unit=None):
    return tuple(col.number_input(f'{name} ({unit or ("°" if name in ANG else "m")})',
                                  value=float(x),format='%.10f',key=f'{key}{i}')
                 for i,(col,name,x) in enumerate(zip(st.columns(3),labels,values)))


def zone(col,title,default):
    typ = col.selectbox(title,['Geodetik','UTM','TM-3'],index=default)
    if typ=='Geodetik':
        return ''
    num = col.number_input('Nomor zona · '+title,1,60,49)
    part = col.radio('Belahan · '+title,['S','N'],horizontal=True) if typ=='UTM' else col.radio(
        'Subzona · '+title,['.1','.2'],index=1,horizontal=True)
    return str(num)+part


opts = dict(m=m)
info = 'WGS 84'
with st.container(border=True):
    st.subheader('01　Pengaturan')
    if m==4:
        left,right = st.columns(2)
        src,dst = zone(left,'Sumber',0),zone(right,'Tujuan',1)
        opts.update(src=src,dst=dst)
        if src==dst:
            st.info('Pilih sistem atau zona tujuan yang berbeda.')
            st.stop()
        fields,labels = MAP if src else LLH,MAP if dst else LLH
        example = project((-7.2756 if not src.endswith('N') else 7.2756,grid(src)[0]+.25,25.),src) if src else G
        info += f' · {src or "Geodetik"} → {dst or "Geodetik"}'
        for z in filter(bool,[src,dst]):
            c,k,e,n = grid(z)
            st.caption(f'{z}　·　λ₀ {c}°　·　k₀ {k}　·　E₀ {e} m　·　N₀ {n} m')
        steps = 'Invers deret Krüger untuk sumber datar → lintang dan bujur → proyeksi maju untuk tujuan datar. Tinggi h tetap.'
        if adjacent(src,dst):
            method = st.radio('Metode',['Balik–maju','Gotthard · koefisien numerik'],horizontal=True)
            info += ' · '+method
            if method.startswith('Gotthard'):
                opts['local'] = True
                steps = 'Taksir lintang titik sekutu dari northing tanpa offset dan A₀ = 0,9983243. Proyeksikan titik batas pada kedua zona. Estimasi koefisien dari sampel lokal dan evaluasi polinom kompleks kubik terhadap selisih posisi.'
                st.warning('Pendekatan numerik dekat batas zona. Galat meningkat dengan jarak dari batas. PROJ memakai balik–maju.')
        elif src and dst:
            st.caption('Balik–maju melalui geodetik. Gotthard tersedia untuk zona bertetangga dalam sistem dan belahan yang sama.')
    else:
        pair = [('Geodetik','ECEF'),('Polar geosentrik','ECEF'),('ECEF','ENU'),('Datum A','Datum B')][m]
        directions = [' → '.join(pair),' → '.join(pair[::-1])]
        rev = st.radio('Arah operasi',directions,horizontal=True)==directions[1]
        opts.update(rev=rev)
        fields,labels = [(LLH,XYZ),(POL,XYZ),(XYZ,ENU),(XYZ,XYZ)][m]
        if rev:
            fields,labels = labels,fields
        example = [(G,SLIDE),(polar(*SLIDE),SLIDE),(xyz(*G),(250,120,35)),(ITB,(-1835237.060,6062578.186,-753835.756))][m][rev]
        info += ' · '+directions[rev]
        steps = [
            'Bowring memakai jarak horizontal dan sudut bantu untuk menaksir lintang. Dua iterasi memperhalus lintang sebelum menghitung tinggi.' if rev else 'Hitung jari-jari kelengkungan N lalu uraikan N dan h ke sumbu X, Y, Z.',
            'Radius adalah panjang vektor ECEF. Lintang geosentrik diukur dari bidang ekuator dan bujur dari sumbu X.',
            'Rotasi balik dengan matriks transpos lalu tambahkan ECEF origin.' if rev else 'Kurangi ECEF origin lalu rotasikan selisih ke arah timur, utara dan atas.',
            'Gunakan M = (1 + ppm × 10⁻⁶) R dengan rotasi sudut kecil. B = P + T + M(A − P). Untuk arah balik, selesaikan sistem linear dengan M.'][m]
        if m==2:
            st.markdown('**Origin geodetik · WGS 84**')
            opts['origin'] = triple(LLH,(-7.28,112.79,10),'origin')
            info += f' · Origin {opts["origin"]}'
        if m==3:
            a,b = st.columns(2)
            model = a.selectbox('Operasi',['Bursa-Wolf','Molodensky-Badekas'])
            conv = b.selectbox('Konvensi',['Coordinate frame','Position vector'])
            A = a.text_input('Datum A','A latihan')
            B = b.text_input('Datum B','B latihan')
            epoch = st.text_input('Epoch (opsional, hanya catatan)')
            st.caption('Parameter selalu A → B. Nilai awal dibulatkan dari latihan Bursa-Wolf. Sesuaikan seluruh parameter saat mengganti operasi.')
            t = triple(('ΔX','ΔY','ΔZ'),T,'t')
            rot = triple(('Rx','Ry','Rz'),ROT,'rot','″')
            ppm = st.number_input('Skala (ppm)',value=.0031042,format='%.9f')
            mb = model.startswith('M')
            pivot = triple(('Px','Py','Pz'),ITB,'pivot') if mb else (0.,)*3
            opts.update(t=t,rot=rot,ppm=ppm,frame=conv.startswith('C'),mb=mb,pivot=pivot)
            info = f'{model} · {B if rev else A} → {A if rev else B} · {conv} · {epoch} · T {t} m · R {rot} ″ · {ppm} ppm · P {pivot} m'

with st.container(border=True):
    st.subheader('02　Koordinat masukan')
    batch = st.radio('Mode',['Satu titik','Unggah CSV'],horizontal=True,label_visibility='collapsed')=='Unggah CSV'
    if batch:
        st.download_button('Unduh contoh CSV',pd.DataFrame([example],columns=fields).to_csv(index=False),'contoh.csv')
        file = st.file_uploader('CSV dengan pemisah koma dan desimal titik',type='csv')
        if not file:
            st.stop()
        try:
            points = pd.read_csv(file,usecols=list(fields))[list(fields)].to_numpy()
        except (ValueError,UnicodeError) as exc:
            st.error(f'Periksa kolom {fields}. {exc}')
            st.stop()
    else:
        points = [triple(fields,example,str((m,fields,opts.get('src'),opts.get('rev'))))]
    st.caption('Hasil diperbarui otomatis setelah perubahan dikonfirmasi dengan Enter atau klik di luar kolom.')

df,errors = compare(points,fields,labels,opts)
for error in errors[:10]:
    st.error(error)
if df.empty:
    st.stop()
st.subheader('03　Hasil transformasi')
st.caption(info)
if not batch:
    for col,(_,row) in zip(st.columns(3),df.iterrows()):
        digits = 9 if row.Satuan=='°' else 4
        col.metric(f'{row.Komponen} ({row.Satuan})',f'{row.Kalkulator:.{digits}f}')
else:
    st.write(f'{len(df)//3} titik berhasil · {len(errors)} gagal')
    st.dataframe(df.pivot(index='Titik',columns='Komponen',values='Kalkulator')[list(labels)])
with st.expander('Langkah perhitungan'):
    st.write(steps)
    if m==2:
        st.write('ECEF origin (m)',xyz(*opts['origin']))
    if m==4 and src:
        st.write('Geodetik titik valid pertama',inverse(tuple(map(float,points[int(df.iloc[0].Titik)-1])),src))
st.markdown('#### Perbandingan dengan PROJ')
st.caption('Δ = kalkulator − PROJ. Selisih sudut dalam detik busur dan jarak dalam meter. Maksimum memakai nilai absolut.')
detail,stats = st.tabs(['Per komponen','Bias & RMSE'])
detail.dataframe(df.style.format({'Kalkulator':'{:.10f}','PROJ':'{:.10f}','Δ':'{:.4e}'}),hide_index=True)
stats.dataframe(summary(df).style.format({k:'{:.4e}' for k in ['Bias','RMSE','Maksimum']}),hide_index=True)
st.download_button('Unduh hasil & selisih',df.assign(Operasi=info).to_csv(index=False).encode('utf-8-sig'),'geo3d.csv',type='primary')
