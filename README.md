# Geo3D · SKPP

Klik dua kali Jalankan.bat dari folder Tubes. Jika server sudah berjalan, buka http://localhost:8501. Gunakan Ctrl+C di terminal server untuk berhenti.

Untuk instalasi baru dengan Python 3.11 gunakan perintah berikut di folder proyek.

```
python -m pip install -r requirements.txt
python -m streamlit run app.py
python validasi.py
```

Pada komputer ini pustaka tersimpan di .deps. Untuk menjalankan ulang validasi di PowerShell gunakan `$env:PYTHONPATH='.deps'` sebelum `python validasi.py`. Untuk Streamlit Community Cloud gunakan app.py sebagai titik masuk, sertakan geo.py, compare.py, requirements.txt dan .streamlit/config.toml. Jangan unggah .deps.

## Penggunaan

Pilih modul dan arah. CSV mengikuti nama kolom contoh unduhan untuk arah aktif. Gunakan derajat desimal, meter, dan titik desimal. Tiap baris menggunakan parameter yang sama. Pilih zona manual berdasarkan meridian tengah. Perpindahan lintas zona bisa menghasilkan koordinat di luar rentang zona normal. Perhitungan TM-3 memakai elipsoid WGS 84 tanpa perubahan datum. Konfigurasi contoh 49.2 sesuai parameter proyeksi [EPSG 23836](https://epsg.io/23836).

Gotthard muncul untuk dua zona bersebelahan seperti UTM 49S dan 50S atau TM-3 49.1 dan 49.2. Implementasi mengikuti titik sekutu dan struktur polinom [materi minggu 15](https://drive.google.com/file/d/1zdeo6pFTGL85IFWMPITrc525BLnqX1-H/view). Koefisien kompleks dihitung secara numerik dari sampel proyeksi maju karena rumus halaman 11 tidak terbaca dalam ekstraksi teks. Gunakan dekat batas. Hasil pada jarak lain perlu diuji tersendiri.

## Interpretasi validasi

validasi.py menghasilkan validasi.csv dan ringkasan.csv. Angka memakai parameter pada compare.py dan validasi.py. Titik latihan Bowring dan ITB-52 diambil dari tugas SKPP. Parameter Bursa-Wolf dibulatkan dari latihan. Kasus Molodensky-Badekas memakai pivot ITB-52 untuk pengujian sintetis. Nama datum dan epoch hanya metadata. Tidak ada koreksi kecepatan.

Pada 24 skenario, selisih absolut terbesar terhadap PROJ 3,82 × 10⁻⁴ m terjadi pada invers Bursa-Wolf. Kalkulator menyelesaikan sistem linear secara langsung. Invers pendekatan sudut kecil dapat berbeda pada orde kedua rotasi. Uji balik internal ECEF dan datum memenuhi toleransi 10⁻⁷ m. Selisih sudut maksimum 1,03 × 10⁻¹⁰ detik busur setelah pembulatan ke atas. Kasus Gotthard diuji 0,01° dari batas pada lintang −7,2°. Selisih kecil menunjukkan kesesuaian perhitungan untuk konfigurasi uji saja. Ketelitian pengukuran dan kebenaran parameter datum memerlukan kontrol lapangan. Bila hanya satu titik, RMSE sama dengan nilai absolut selisih tiap komponen.
