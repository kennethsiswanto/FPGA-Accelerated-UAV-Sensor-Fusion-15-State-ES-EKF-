# docs/ — indeks dokumentasi System 4
| Dokumen | Isi |
|---|---|
| [SYSTEM_4_PREBUILD.md](SYSTEM_4_PREBUILD.md) | ruang lingkup, arsitektur, modul, status, kriteria penerimaan |
| [FIXED_POINT_THEORY.md](FIXED_POINT_THEORY.md) | Q-format, two's complement, rounding, saturasi, bit growth |
| [Q_FORMAT_ANALYSIS.md](Q_FORMAT_ANALYSIS.md) | analisis bit-width, range terukur, ablation, rekomendasi |
| [NUMERICAL_ERROR_ANALYSIS.md](NUMERICAL_ERROR_ANALYSIS.md) | metrik, metodologi, hasil, keterbatasan |
| [ROLE4_AUDIT_PRE_RTL.md](ROLE4_AUDIT_PRE_RTL.md) | audit pre-RTL: kode tim dengan tipe ap_fixed, 5 item Role 4, usulan tipe |
| [FIXED_POINT_STANDARD.md](FIXED_POINT_STANDARD.md) | standar resmi tipe `ap_fixed` & `EKF_SCALE_LOG2` Pre-HLS (acuan Role 1–5) |
| [INTERFACE_CONTRACT.md](INTERFACE_CONTRACT.md) | header, format data, adapter, kontrak per anggota, template DUT |
Diagram arsitektur hardware: [hardware/](hardware/hardware_architecture.png).
Header utama kode: `../include/system4.h`. Bukti konfigurasi terbaik: `../results/proof/best_config_proof.md`.
