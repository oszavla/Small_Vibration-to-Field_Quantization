# Dari Getaran Kecil hingga Kuantisasi Medan (Quarto Website & LaTeX)

Proyek ini berisi monograf fisika teoretis tentang transisi dari mekanika analitik klasik menuju mekanika kuantum, teori medan fonon skalar $(1+1)$-dimensi, dan termodinamika Debye dalam dua format:

- **PDF $\LaTeX$:** `Small_Vibration-to-Field_Quantization_ID.tex` & `Small_Vibration-to-Field_Quantization_ID.pdf`
- **Website Quarto:** `_quarto.yml`, `index.qmd`, `01_taylor_kesetimbangan.qmd` s.d. `06_statistik_debye.qmd`, serta ilustrasi vektor SVG di `assets/figures/`.

---

## 1. Cara Publikasi Mandiri di GitHub (`github.com/oszavla`)

Workflow GitHub Actions sudah disiapkan di `.github/workflows/publish.yml` sehingga **Quarto otomatis dibangun oleh server GitHub** setiap kali Anda melakukan `git push` ke branch `main`.

1. Buat repositori baru di GitHub: `https://github.com/oszavla/Small_Vibration-to-Field_Quantization` (kosong, tanpa README).
2. Hubungkan dan *push* repositori lokal ini:
   ```bash
   git remote add origin https://github.com/oszavla/Small_Vibration-to-Field_Quantization.git
   git push -u origin main
   ```
3. Di GitHub, buka **Settings → Pages → Build and deployment → Source**, lalu pilih **GitHub Actions**.
4. Setelah workflow **Quarto Publish** selesai berjalan, website dapat diakses di:
   `https://oszavla.github.io/Small_Vibration-to-Field_Quantization/`

---

## 2. Cara Merge ke Website `imaj1n/QFT` di Akhir

Struktur proyek ini dirancang agar **modular dan terisolasi** (*self-contained*):
- Seluruh persamaan di file `.qmd` menggunakan sintaks MathJax standar tanpa makro kustom, sehingga pasti kompatibel dengan konfigurasi Quarto mana pun.
- Seluruh gambar berada di `assets/figures/*.svg` dengan *path* relatif.

Saat catatan Anda sudah final dan siap digabungkan ke repositori `imaj1n/QFT`:
1. Salin folder proyek ini sebagai subdirektori baru di dalam repo `QFT` (sejajar dengan `dua_jalur_operator_tangga/`), misalnya `small_vibration_to_field_quantization/`.
2. Tidak ada satu baris pun dari file milik teman Anda yang perlu diubah—cukup render subdirektori ini secara mandiri atau tautkan dari halaman indeks utama `QFT`.
