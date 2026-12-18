# Program Pengolahan Citra: Perataan & Spesifikasi Histogram

Program Python dinamis untuk melakukan **Perataan Histogram (*Histogram Equalization*)** dan **Spesifikasi Histogram (*Histogram Specification / Matching*)** berdasarkan input data frekuensi piksel ($n_k$) maupun probabilitas target ($`P_z(z_k)`$).

## Fitur Utama

1. **Input Dinamis Bit Depth ($p$)**
   * Mendukung nilai $p$ dari $1$ hingga $12$, dengan jumlah derajat keabuan otomatis $L = 2^p$ dan rentang indeks $k = 0, 1, \dots, 2^p - 1$.
2. **Bagian (a) — Perataan Histogram (1 Citra)**
   * Menampilkan histogram citra semula sebelum perataan ($'P_r(r_k)'$).
   * Menampilkan proses perhitungan $s_k = T(r_k)$ beserta pembulatan ke $r_k$ terdekat.
   * Menampilkan ringkasan notasi ulang ($s_0, s_1, \dots$) dan histogram hasil perataan ($'P_s(s_k)'$).
3. **Bagian (b) — Spesifikasi Histogram (2 Citra)**
   * Mendukung **2 format input** untuk Citra ke-2 (target/diinginkan):
     * Jumlah piksel ($n_k$)
     * Probabilitas langsung ($'P_z(z_k)'$)
   * Menampilkan histogram citra ke-1 semula, histogram citra ke-2 target, proses perataan keduanya ($'s_k'$ dan $'v_k = G(z_k)'$), tabel pemetaan invers ($'z = G^{-1}(s)'$), serta histogram hasil spesifikasi.
4. **Navigasi Back & Cancel di Setiap Langkah**
   * Di hampir semua input, pengguna bisa mengetik:
     * `b` / `back` / `kembali` — kembali ke langkah sebelumnya (termasuk mundur 1 indeks saat input satu per satu).
     * `c` / `cancel` / `batal` — membatalkan proses saat ini dan langsung kembali ke menu utama.
5. **Visualisasi Lengkap**
   * Tabel perhitungan terstruktur, statistik citra (*mean*, standar deviasi/kontras, rentang keabuan), dan histogram ASCII di terminal.
   * Grafik visual menggunakan `matplotlib` dengan opsi simpan ke file PNG.
6. **Loop Pilihan Akhir**
   * Setiap kali output selesai ditampilkan, program akan menampilkan pilihan untuk **meminta data input baru** atau **mengakhiri program**.

## Persyaratan & Instalasi

* Python 3.8 atau lebih baru.
* Library opsional `matplotlib` untuk menampilkan dan menyimpan grafik visual:

```bash
pip install matplotlib
```

*(Jika `matplotlib` tidak terinstal, program tetap berjalan normal menggunakan tabel dan histogram ASCII di terminal.)*

## Cara Menjalankan

```bash
python histogram_citra.py
```

### Menu Program

1. **Bagian (a) - Perataan Histogram (1 Citra)**: Input data $p$ dan $n_k$ secara manual.
2. **Bagian (b) - Spesifikasi Histogram (2 Citra)**: Input data $p$, $n_k$ untuk citra ke-1, lalu pilih input $n_k$ atau $P_z(z_k)$ untuk citra ke-2.
3. **Demo Cepat Perataan Histogram**: Uji coba langsung dengan data contoh ($p = 3$, $L = 8$, $n = 4096$).
4. **Demo Cepat Spesifikasi Histogram**: Uji coba langsung dengan data contoh ($p = 3$, $L = 8$, citra ke-2 berbasis probabilitas).
5. **Program Selesai**: Keluar dari program.

## Panduan & Contoh Penggunaan

### 1. Contoh Perataan Histogram (Bagian a — Input Manual)

1. Pilih menu `1`.
2. Masukkan bit depth `p = 3` (sehingga $L = 2^3 = 8$, indeks $k = 0 \dots 7$).
3. Pilih metode input `2` (input sekaligus).
4. Masukkan 8 nilai $n_k$ dipisah spasi:

```text
790 1023 850 656 329 245 122 81
```

5. Program akan menampilkan:
   * Tabel citra semula, statistik, dan histogram ASCII (**a.i**).
   * Tabel proses $s_k = T(r_k)$, ringkasan notasi ulang $s_0 \dots s_4$, distribusi hasil, statistik, dan histogram ASCII (**a.ii**).
   * Opsi menyimpan grafik PNG dan jendela grafik perbandingan 2 panel.
   * Menu akhir: `1. Minta data input baru` atau `2. Program selesai`.

### 2. Contoh Spesifikasi Histogram (Bagian b — Target Probabilitas $P_z$)

1. Pilih menu `2`.
2. Masukkan bit depth `p = 3`.
3. Untuk Citra ke-1, pilih metode `2` lalu masukkan:

```text
790 1023 850 656 329 245 122 81
```

4. Saat diminta format input Citra ke-2, pilih `2` (Probabilitas $'P_z(z_k)'$).
5. Pilih metode `2` (input sekaligus) lalu masukkan:

```text
0 0 0 0.15 0.20 0.30 0.20 0.15
```

*(Anda juga bisa memakai koma desimal dipisah titik koma, misalnya: `0; 0; 0; 0,15; 0,20; 0,30; 0,20; 0,15`.)*

6. Program akan menampilkan:
   * Histogram citra ke-1 (**b.i**) dan histogram citra ke-2 (**b.ii**).
   * Langkah perataan citra ke-1 ($s_k$), perataan target ($'v_k = G(z_k)'$), tabel invers ($'z = G^{-1}(s)'$), dan pemetaan langsung $r_k \to s_k \to z_j$.
   * Histogram hasil spesifikasi (**b.iii**) dan grafik perbandingan 4 panel.

### 3. Contoh Menggunakan Fitur Back (`b`) & Cancel (`c`)

* **Salah ketik saat input satu per satu (`n_3`):** ketik `b` pada prompt `n_4`, maka program akan mundur kembali ke `n_3` untuk mengedit nilainya.
* **Salah pilih metode input (ingin ganti dari 1-per-1 ke sekaligus):** ketik `b` pada prompt `n_0`, maka program kembali ke menu pemilihan metode input.
* **Ingin batal dan ganti mode (misal dari Bagian b ke Bagian a):** ketik `c` kapan saja saat input, maka program langsung kembali ke menu utama.

## Daftar Simbol & Rumus

| Simbol | Keterangan | Rumus |
| :--- | :--- | :--- |
| $p$ | Bit depth citra | Input pengguna ($1 \le p \le 12$) |
| $L$ | Jumlah derajat keabuan | $L = 2^p$ |
| $k$ | Indeks derajat keabuan | $0, 1, 2, \dots, L-1$ |
| $n_k$ | Jumlah piksel pada keabuan $k$ | Input pengguna |
| $n$ | Total seluruh piksel | $\sum_{k=0}^{L-1} n_k$ |
| $r_k$ | Derajat keabuan citra semula (ternormalisasi) | $r_k = \frac{k}{L-1}$ |
| $P_r(r_k)$ | Probabilitas citra semula | $P_r(r_k) = \frac{n_k}{n}$ |
| $s_k$ | Transformasi perataan (CDF) | $s_k = T(r_k) = \sum_{j=0}^{k} P_r(r_j)$ |
| $P_s(s_k)$ | Probabilitas hasil perataan | $P_s(s_k) = \frac{n_k}{n}$ (setelah digabung) |
| $z_k$ | Derajat keabuan target (ternormalisasi) | $z_k = \frac{k}{L-1}$ |
| $P_z(z_k)$ | Probabilitas histogram target | Input langsung atau $\frac{n_k}{n_2}$ |
| $v_k$ | Transformasi perataan target (CDF) | $v_k = G(z_k) = \sum_{j=0}^{k} P_z(z_j)$ |
| $G^{-1}(s_k)$ | Pemetaan invers spesifikasi | Cari $z_j$ dengan $v_j$ terdekat ke $s_k$ |