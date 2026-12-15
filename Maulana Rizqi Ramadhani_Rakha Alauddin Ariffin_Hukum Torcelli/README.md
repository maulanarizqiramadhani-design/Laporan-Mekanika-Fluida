# Laporan Fisika Terapan: Analisis Pengosongan Tangki (Hukum Torricelli)

Penulis (kelompok):
- Maulana Rizqi Ramadhani (NRP 2042261078)
- Rakha Alauddin Arifin (NRP 2042261122)

Institusi: Institut Teknologi Sepuluh Nopember
Mata kuliah: Fisika Terapan

Proyek ini berisi sumber LaTeX laporan, kode analisis Python, kode analisis MATLAB, skrip Gnuplot, data hasil analisis, dan gambar. Seluruhnya siap diunggah ke Overleaf.

## Cara memakai di Overleaf

1. Buka Overleaf, pilih **New Project** lalu **Upload Project**.
2. Unggah file `.zip` ini. `main.tex` berada di akar zip, jadi tidak perlu diatur ulang.
3. Pastikan pengaturan berikut (menu **Menu** di kiri atas):
   - **Main document**: `main.tex`
   - **Compiler**: `pdfLaTeX`
   - **TeX Live version**: 2022 atau lebih baru
4. Klik **Recompile**. Daftar pustaka memakai `thebibliography`, jadi tidak perlu BibTeX atau Biber.

Jika kompilasi pertama menampilkan tanda tanya pada rujukan silang, klik **Recompile** sekali lagi.

## Struktur berkas

```
main.tex            Dokumen utama laporan
README.md           Berkas ini
analisis.py         Analisis Python (analitik, Euler, RK4, verifikasi)
analisis.m          Analisis MATLAB + perbandingan dengan hasil Python
plot.gp             Skrip Gnuplot untuk membuat gambar
data/               Keluaran analisis (.dat) dan results_table.tex
figures/            Tujuh gambar PDF vektor hasil Gnuplot (+ fig8 dari MATLAB)
```

`main.tex` membaca `data/results_table.tex`, sehingga angka utama di abstrak, hasil, dan kesimpulan (waktu pengosongan, galat RK4, orde konvergensi, dan seterusnya) selalu sama dengan keluaran analisis. Kode pada Lampiran A, B, dan C dimuat langsung dari `analisis.py`, `plot.gp`, dan `analisis.m`.

## Mengubah identitas penulis

Buka `main.tex` dan cari blok `\author{...}` di sekitar baris 70. Ubah nama, NRP anggota kelompok, departemen, atau nama mata kuliah di sana. Tanggal memakai `\date{\today}` dan terisi otomatis saat kompilasi.

Catatan: nama departemen ("Departemen Teknik Instrumentasi") dibawa dari laporan asli. Sesuaikan jika departemenmu berbeda.

## Menjalankan ulang analisis (opsional, di komputer sendiri)

Kebutuhan: Python 3 dengan NumPy, dan Gnuplot.

```bash
python3 analisis.py                 # parameter bawaan
python3 analisis.py --D 0.5 --Cd 0.6 --h0 1.0 --d 0.01 --dt 1.0
python3 analisis.py --help          # daftar argumen

mkdir -p figures
gnuplot plot.gp                     # membuat figures/fig1..fig7 (PDF)
```

Urutan kerjanya: `analisis.py` menulis berkas `.dat` dan `results_table.tex` ke folder `data/`, lalu `plot.gp` membaca berkas itu dan menulis gambar ke `figures/`. Setelah itu unggah ulang `data/` dan `figures/` ke Overleaf dan kompilasi lagi.

Parameter bawaan: `D = 0,5 m`, `Cd = 0,6`, `h0 = 1 m`, `d = 1 cm`, `dt = 1 s`, variasi `d = 0,5; 1; 2 cm` dan `h0 = 0,5; 1; 1,5 m`.

## Analisis MATLAB dan perbandingan dengan Python

`analisis.m` mengulang seluruh analisis (analitik, Euler, RK4, konvergensi, grid 3x3, Torricelli vs Bernoulli lengkap) dan membandingkannya dengan keluaran Python.

1. Jalankan Python lebih dulu: `python3 analisis.py` (membuat `data/*.dat`).
2. Buka MATLAB (R2020a atau lebih baru) pada folder proyek, lalu jalankan `analisis` di Command Window.
3. Hasilnya: `data/matlab_*.dat`, `data/matlab_compare.tex`, dan `figures/fig8_matlab_vs_python.pdf`.
4. Unggah ulang `data/` dan `figures/` ke Overleaf, lalu kompilasi. Tabel 3 dan Gambar 9 (Sub-bab 4.6) terisi otomatis. Sebelum `analisis.m` dijalankan, tabel menampilkan tanda "--" dan gambar diganti kotak penanda.

## Pemetaan gambar

| Gambar di laporan | Berkas |
|---|---|
| Gambar 1 (skema tangki) | digambar dengan TikZ di `main.tex` |
| Gambar 2 (kasus dasar) | `figures/fig1_baseline.pdf` |
| Gambar 3 (galat mutlak) | `figures/fig2_error.pdf` |
| Gambar 4 (konvergensi) | `figures/fig5_convergence.pdf` |
| Gambar 5 (variasi diameter) | `figures/fig3_vary_d.pdf` |
| Gambar 6 (variasi tinggi awal) | `figures/fig4_vary_h0.pdf` |
| Gambar 7 (waktu pengosongan) | `figures/fig7_tempty.pdf` |
| Gambar 8 (keabsahan Torricelli) | `figures/fig6_validity.pdf` |
| Gambar 9 (MATLAB vs Python) | `figures/fig8_matlab_vs_python.pdf` (dibuat `analisis.m`) |

## Daftar pustaka (format IEEE, urut kemunculan)

1. M. E. Saleta, D. Tobia, and S. Gil, "Experimental study of Bernoulli's equation with losses," *Am. J. Phys.*, vol. 73, no. 7, pp. 598-602, Jul. 2005.
2. S. D'Alessio, "Torricelli's law revisited," *Eur. J. Phys.*, vol. 42, no. 6, Art. no. 065808, 2021.
3. R. D. Driver, "Torricelli's law: An ideal example of an elementary ODE," *Am. Math. Monthly*, vol. 105, pp. 453-455, 1998.
4. D. D. Joye and B. C. Barrett, "The tank drainage problem revisited: Do these equations actually work?" *Can. J. Chem. Eng.*, vol. 81, no. 5, pp. 1052-1057, Oct. 2003.
5. A. Wadhwa, "Study of coefficient of discharge through orifices," *Eur. J. Phys.*, vol. 43, no. 1, Art. no. 015702, 2022.
6. M. Blasone et al., "Discharge time of a cylindrical leaking bucket," *Eur. J. Phys.*, vol. 36, no. 3, Art. no. 035017, 2015.
7. L. Pavesi, "Investigating Torricelli's law (and more) with a 19th-century bottle," *Phys. Teach.*, vol. 57, pp. 106-108, 2019.
8. H. Williams, "Vessel drainage under the influence of gravity," *Phys. Teach.*, vol. 59, pp. 629-631, 2021.
9. D. Ivanov, S. Nikolov, and H. Petrova, "Testing Bernoulli's law," *Phys. Educ.*, vol. 49, p. 436, 2014.
10. D. J. Keffer, "Computer modeling in the undergraduate unit operations laboratory," *Chem. Eng. Educ.*, vol. 35, pp. 116-119, 2001.

**Penting: periksa sendiri sebelum dikumpulkan.** Judul, penulis, nama jurnal, volume, dan halaman diambil dari daftar pustaka makalah yang dapat dibuka secara daring, tetapi nomor edisi dan tahun terbit sebagian belum diverifikasi ke halaman penerbit. Cari tiap judul di Google Scholar atau situs penerbit, lalu cocokkan volume, halaman, dan tahun, serta tambahkan DOI bila dosenmu memintanya. Sebagai contoh, artikel Wadhwa terbit daring pada 2021 tetapi tercatat pada volume 43 (2022); pilih tahun yang sesuai dengan data penerbit.

Daftar pustaka ada di bagian `thebibliography` pada `main.tex`. Untuk menambah rujukan, tambahkan `\bibitem{kunci}` pada posisi yang sesuai urutan kemunculan, lalu panggil dengan `\cite{kunci}`.

## Catatan teknis

- Bahasa dokumen: Indonesia (`babel` opsi `indonesian`), dengan koma sebagai pemisah desimal (`siunitx`).
- Pada Overleaf, paket yang dipakai (`siunitx`, `tikz`, `listings`, `babel`, dan lainnya) sudah tersedia.
- Hasil analisis pada laporan memakai `Cd = 0,6` sebagai nilai tipikal lubang tepi tajam. Nilai sebenarnya perlu dikalibrasi dari pengukuran waktu pengosongan.
