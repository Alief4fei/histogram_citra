import math
from datetime import datetime

try:
    import matplotlib.pyplot as plt
    MATPLOTLIB_TERSEDIA = True
except ImportError:
    MATPLOTLIB_TERSEDIA = False


# ============================================================
# 0. KONTROL NAVIGASI (BACK / CANCEL)
# ============================================================

class UserBack(Exception):
    """Dipicu saat user mengetik 'b' atau 'back' untuk kembali ke langkah sebelumnya."""


class UserCancel(Exception):
    """Dipicu saat user mengetik 'c' atau 'cancel' untuk membatalkan ke menu utama."""


def cek_navigasi(teks, allow_back=True):
    """Memeriksa apakah input user adalah perintah navigasi back/cancel."""
    cmd = teks.strip().lower()
    if cmd in ("c", "cancel", "batal"):
        raise UserCancel()
    if allow_back and cmd in ("b", "back", "kembali"):
        raise UserBack()


def prompt_input(pesan, allow_back=True):
    """Membaca input user dan otomatis menangani perintah back/cancel."""
    raw = input(pesan)
    cek_navigasi(raw, allow_back=allow_back)
    return raw.strip()


def info_navigasi():
    print("  [Navigasi] Ketik 'b' untuk kembali (back), 'c' untuk batal ke menu utama (cancel).")


# ============================================================
# 1. FUNGSI BANTU & PERHITUNGAN INTI
# ============================================================

def round_half_up_div(numerator, denominator):
    """Pembulatan half-up eksak untuk numerator / denominator (bilangan >= 0)."""
    return (2 * numerator + denominator) // (2 * denominator)


def format_pecahan(k, l_min_1):
    """Format derajat keabuan ternormalisasi sebagai pecahan k/(L-1)."""
    return f"{k}/{l_min_1}"


def label_tick(k, l_min_1):
    """Label sumbu X grafik dalam bentuk pecahan (0, 1/7, ..., 1)."""
    if k == 0:
        return "0"
    if k == l_min_1:
        return "1"
    return f"{k}/{l_min_1}"


def hitung_statistik_prob(prob_list, n_total=None):
    """Menghitung statistik dasar dari distribusi probabilitas P(k)."""
    jumlah_level = len(prob_list)
    l_min_1 = jumlah_level - 1
    total_p = sum(prob_list)

    mean_k = sum(k * p for k, p in enumerate(prob_list)) / total_p
    var_k = sum(p * ((k - mean_k) ** 2) for k, p in enumerate(prob_list)) / total_p
    std_k = math.sqrt(var_k)

    aktif = [k for k, p in enumerate(prob_list) if p > 0]
    k_min, k_max = aktif[0], aktif[-1]

    return {
        "n_total": n_total,
        "total_p": total_p,
        "mean_k": mean_k,
        "mean_norm": mean_k / l_min_1,
        "std_k": std_k,
        "std_norm": std_k / l_min_1,
        "min_k": k_min,
        "max_k": k_max,
        "rentang_k": k_max - k_min,
    }


def hitung_perataan(n_list, jumlah_level):
    """
    Perataan Histogram (Histogram Equalization):
      1. P_r(r_k) = n_k / n  dengan  r_k = k / (L - 1)
      2. s_k = T(r_k) = sum_{j=0..k} P_r(r_j)
      3. Bulatkan s_k ke r_j = j / (L - 1) terdekat
      4. Gabungkan n_k untuk s_k yang sama, hitung P_s(s_k) = n_k / n
    """
    n_total = sum(n_list)
    l_min_1 = jumlah_level - 1

    tabel_proses = []
    n_eq = [0] * jumlah_level
    peta_idx_s = [0] * jumlah_level
    grup_k = [[] for _ in range(jumlah_level)]

    cum_n = 0
    for k in range(jumlah_level):
        n_k = n_list[k]
        cum_n += n_k

        r_k = k / l_min_1
        p_r = n_k / n_total
        s_raw = cum_n / n_total

        idx_s = round_half_up_div(l_min_1 * cum_n, n_total)
        s_bulat = idx_s / l_min_1

        peta_idx_s[k] = idx_s
        n_eq[idx_s] += n_k
        grup_k[idx_s].append(k)

        tabel_proses.append({
            "k": k,
            "r_k": r_k,
            "n_k": n_k,
            "p_r": p_r,
            "s_raw": s_raw,
            "idx_s": idx_s,
            "s_bulat": s_bulat,
        })

    tabel_ringkas = []
    idx_baru = 0
    for j in range(jumlah_level):
        if n_eq[j] > 0:
            tabel_ringkas.append({
                "idx_baru": idx_baru,
                "idx_level": j,
                "s_val": j / l_min_1,
                "daftar_k": grup_k[j],
                "n_k": n_eq[j],
                "p_s": n_eq[j] / n_total,
            })
            idx_baru += 1

    p_eq = [nk / n_total for nk in n_eq]
    return tabel_proses, n_eq, p_eq, tabel_ringkas, peta_idx_s


def hitung_spesifikasi(n1_list, p_z_target, jumlah_level):
    """
    Spesifikasi Histogram (Histogram Specification / Matching):
      1. Perataan citra semula -> s_k (dibulatkan ke pecahan j/(L-1))
      2. Perataan histogram target -> v_k = G(z_k) = sum_{j=0..k} P_z(z_j)
      3. Transformasi invers z = G^-1(s): cari v_j (dengan P_z(z_j) > 0)
         yang nilainya paling dekat ke s_k
      4. Petakan langsung r_k -> s_k -> z_j dan gabungkan n_k
    """
    l_min_1 = jumlah_level - 1
    n1_total = sum(n1_list)

    tabel_r, n_eq1, p_eq1, tabel_ringkas_s, peta_idx_s = hitung_perataan(n1_list, jumlah_level)

    tabel_target = []
    v_list = []
    cum_p = 0.0
    for k in range(jumlah_level):
        p_zk = p_z_target[k]
        cum_p += p_zk
        v_list.append(cum_p)
        tabel_target.append({
            "k": k,
            "z_k": k / l_min_1,
            "p_z": p_zk,
            "v_k": cum_p,
        })

    kandidat_j = [j for j, p in enumerate(p_z_target) if p > 0]

    def cari_z_terdekat(s_val):
        best_j = kandidat_j[0]
        min_diff = abs(v_list[best_j] - s_val)
        for j in kandidat_j[1:]:
            diff = abs(v_list[j] - s_val)
            if diff < min_diff - 1e-12:
                min_diff = diff
                best_j = j
        return best_j, min_diff

    tabel_invers = []
    map_s_ke_z = {}
    for row in tabel_ringkas_s:
        s_val = row["s_val"]
        best_j, min_diff = cari_z_terdekat(s_val)
        map_s_ke_z[row["idx_level"]] = best_j
        tabel_invers.append({
            "idx_baru": row["idx_baru"],
            "idx_s": row["idx_level"],
            "s_val": s_val,
            "z_idx": best_j,
            "v_z": v_list[best_j],
            "selisih": min_diff,
            "n_k": row["n_k"],
        })

    for idx_s in set(peta_idx_s):
        if idx_s not in map_s_ke_z:
            best_j, _ = cari_z_terdekat(idx_s / l_min_1)
            map_s_ke_z[idx_s] = best_j

    tabel_langsung = []
    n_hasil = [0] * jumlah_level
    for k in range(jumlah_level):
        idx_s = peta_idx_s[k]
        z_idx = map_s_ke_z[idx_s]
        n_hasil[z_idx] += n1_list[k]
        tabel_langsung.append({
            "k": k,
            "idx_s": idx_s,
            "z_idx": z_idx,
            "n1": n1_list[k],
        })

    p_hasil = [nk / n1_total for nk in n_hasil]

    return {
        "tabel_r": tabel_r,
        "n_eq1": n_eq1,
        "p_eq1": p_eq1,
        "tabel_ringkas_s": tabel_ringkas_s,
        "tabel_target": tabel_target,
        "tabel_invers": tabel_invers,
        "tabel_langsung": tabel_langsung,
        "n_hasil": n_hasil,
        "p_hasil": p_hasil,
    }


# ============================================================
# 2. FUNGSI OUTPUT TABEL, STATISTIK, ASCII, & GRAFIK
# ============================================================

def cetak_garis(panjang=74, char="="):
    print(char * panjang)


def cetak_statistik(judul, prob_list, n_total=None):
    st = hitung_statistik_prob(prob_list, n_total)
    print(f"\nStatistik {judul}:")
    if st["n_total"] is not None:
        print(f"  Total piksel (n)     : {st['n_total']}")
    else:
        print("  Total piksel (n)     : - (input berbasis probabilitas)")
    print(f"  Total probabilitas   : {st['total_p']:.4f}")
    print(f"  Rata-rata (Mean)     : {st['mean_k']:.4f}  (normalisasi: {st['mean_norm']:.4f})")
    print(f"  Std. Deviasi/Kontras : {st['std_k']:.4f}  (normalisasi: {st['std_norm']:.4f})")
    print(f"  Rentang Keabuan (k)  : {st['min_k']} - {st['max_k']} (Lebar = {st['rentang_k']})")


def cetak_tabel_distribusi(judul, prob_list, simbol_var="r", simbol_p="P_r", n_list=None):
    jumlah_level = len(prob_list)
    l_min_1 = jumlah_level - 1
    ringkas = jumlah_level > 32

    print(f"\n>>> {judul}")
    if ringkas:
        print("    (Catatan: L > 32, hanya menampilkan derajat keabuan dengan nilai > 0)")

    col_var = f"{simbol_var}_k = k/{l_min_1}"
    col_p = f"{simbol_p}({simbol_var}_k)"
    header = f"{'k':>5} | {col_var:>12} | {'Desimal':>7} | {'n_k':>10} | {col_p:>11}"
    print(header)
    print("-" * len(header))

    for k in range(jumlah_level):
        p_val = prob_list[k]
        if ringkas and p_val == 0:
            continue
        str_n = f"{n_list[k]:>10}" if n_list is not None else f"{'-':>10}"
        print(
            f"{k:>5} | {format_pecahan(k, l_min_1):>12} | "
            f"{k / l_min_1:>7.4f} | {str_n} | {p_val:>11.4f}"
        )

    print("-" * len(header))
    str_tot_n = f"{sum(n_list):>10}" if n_list is not None else f"{'-':>10}"
    print(f"{'Total':>5} | {'':>12} | {'':>7} | {str_tot_n} | {sum(prob_list):>11.4f}")


def cetak_tabel_proses_perataan(judul, tabel_proses, jumlah_level):
    l_min_1 = jumlah_level - 1
    ringkas = jumlah_level > 32

    print(f"\n>>> {judul}")
    if ringkas:
        print("    (Catatan: L > 32, hanya menampilkan k dengan n_k > 0)")

    header = (
        f"{'k':>5} | {'r_k':>9} | {'n_k':>8} | {'P_r(r_k)':>9} | "
        f"{'s_k=T(r_k)':>10} | {'s_k bulat':>10} | {'Desimal':>7}"
    )
    print(header)
    print("-" * len(header))

    for row in tabel_proses:
        if ringkas and row["n_k"] == 0:
            continue
        print(
            f"{row['k']:>5} | {format_pecahan(row['k'], l_min_1):>9} | "
            f"{row['n_k']:>8} | {row['p_r']:>9.4f} | "
            f"{row['s_raw']:>10.4f} | {format_pecahan(row['idx_s'], l_min_1):>10} | "
            f"{row['s_bulat']:>7.4f}"
        )
    print("-" * len(header))


def cetak_tabel_ringkas_s(judul, tabel_ringkas, jumlah_level):
    l_min_1 = jumlah_level - 1
    print(f"\n>>> {judul}")
    header = f"{'Notasi':>7} | {'Asal r_k':>20} | {'s_k':>9} | {'Desimal':>7} | {'n_k':>9} | {'P_s(s_k)':>9}"
    print(header)
    print("-" * len(header))

    total_n = 0
    for row in tabel_ringkas:
        total_n += row["n_k"]
        if len(row["daftar_k"]) <= 4:
            asal = ",".join(f"r{k}" for k in row["daftar_k"])
        else:
            asal = f"r{row['daftar_k'][0]}..r{row['daftar_k'][-1]} ({len(row['daftar_k'])})"
        print(
            f"{'s' + str(row['idx_baru']):>7} | {asal:>20} | "
            f"{format_pecahan(row['idx_level'], l_min_1):>9} | "
            f"{row['s_val']:>7.4f} | {row['n_k']:>9} | {row['p_s']:>9.4f}"
        )
    print("-" * len(header))
    print(f"Total piksel (n) = {total_n} | Jumlah level terisi = {len(tabel_ringkas)} dari {jumlah_level}")


def cetak_tabel_target_v(tabel_target, jumlah_level, n2_list=None):
    l_min_1 = jumlah_level - 1
    ringkas = jumlah_level > 32

    print("\n>>> Langkah 2: Perataan Histogram yang Diinginkan -> v_k = G(z_k)")
    if ringkas:
        print("    (Catatan: L > 32, hanya menampilkan k dengan P_z(z_k) > 0)")

    header = f"{'k':>5} | {'z_k':>9} | {'n_k':>9} | {'P_z(z_k)':>9} | {'v_k=G(z_k)':>10}"
    print(header)
    print("-" * len(header))

    for row in tabel_target:
        if ringkas and row["p_z"] == 0:
            continue
        str_n = f"{n2_list[row['k']]:>9}" if n2_list is not None else f"{'-':>9}"
        print(
            f"{row['k']:>5} | {format_pecahan(row['k'], l_min_1):>9} | "
            f"{str_n} | {row['p_z']:>9.4f} | {row['v_k']:>10.4f}"
        )
    print("-" * len(header))


def cetak_tabel_invers(tabel_invers, jumlah_level):
    l_min_1 = jumlah_level - 1
    print("\n>>> Langkah 3: Transformasi Invers z = G^-1(s) (cari v_j terdekat ke s_k)")
    header = (
        f"{'Notasi':>7} | {'s_k':>16} | {'v_j terdekat':>12} | "
        f"{'|v_j-s_k|':>9} | {'z_j':>12} | {'n_k':>8}"
    )
    print(header)
    print("-" * len(header))

    for row in tabel_invers:
        s_txt = f"{format_pecahan(row['idx_s'], l_min_1)} ({row['s_val']:.2f})"
        z_txt = f"z{row['z_idx']}={format_pecahan(row['z_idx'], l_min_1)}"
        print(
            f"{'s' + str(row['idx_baru']):>7} | {s_txt:>16} | "
            f"{row['v_z']:>12.4f} | {row['selisih']:>9.4f} | "
            f"{z_txt:>12} | {row['n_k']:>8}"
        )
    print("-" * len(header))


def cetak_tabel_pemetaan_langsung(tabel_langsung, jumlah_level):
    l_min_1 = jumlah_level - 1
    ringkas = jumlah_level > 32

    print("\n>>> Pemetaan Langsung: r_k -> s_k -> z_j")
    if ringkas:
        print("    (Catatan: L > 32, hanya menampilkan k dengan n_1(k) > 0)")

    header = f"{'r_k':>11} | {'s_k (bulat)':>11} | {'-> z_j':>12} | {'n_k':>9}"
    print(header)
    print("-" * len(header))

    for row in tabel_langsung:
        if ringkas and row["n1"] == 0:
            continue
        r_txt = f"r{row['k']}={format_pecahan(row['k'], l_min_1)}"
        s_txt = format_pecahan(row["idx_s"], l_min_1)
        z_txt = f"z{row['z_idx']}={format_pecahan(row['z_idx'], l_min_1)}"
        print(f"{r_txt:>11} | {s_txt:>11} | {z_txt:>12} | {row['n1']:>9}")
    print("-" * len(header))


def cetak_ascii_histogram(judul, prob_list, n_list=None, lebar_maks=36):
    jumlah_level = len(prob_list)
    l_min_1 = jumlah_level - 1
    ringkas = jumlah_level > 32
    max_p = max(prob_list)

    print(f"\n[Histogram ASCII] {judul}")
    if ringkas:
        print("  (L > 32, hanya menampilkan batang dengan P > 0)")

    for k, p_val in enumerate(prob_list):
        if ringkas and p_val == 0:
            continue
        if p_val == 0:
            bar = ""
        else:
            panjang = int(round((p_val / max_p) * lebar_maks))
            bar = "#" * max(1, panjang)
        extra = f" | n={n_list[k]}" if n_list is not None else ""
        print(f"  {format_pecahan(k, l_min_1):>9} | {bar:<{lebar_maks}} P={p_val:.4f}{extra}")


def _gambar_panel_prob(ax, prob_list, judul, xlabel, ylabel, warna, n_list=None):
    jumlah_level = len(prob_list)
    l_min_1 = jumlah_level - 1
    x = list(range(jumlah_level))

    if jumlah_level <= 16:
        lebar = 0.16
    elif jumlah_level <= 32:
        lebar = 0.45
    else:
        lebar = 1.0

    bars = ax.bar(x, prob_list, width=lebar, color=warna, edgecolor=warna, alpha=0.92)
    ax.set_title(judul, fontsize=11, fontweight="bold")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    max_p = max(prob_list) if prob_list else 1.0
    ax.set_ylim(0, max_p * 1.25)

    if jumlah_level <= 16:
        ax.set_xticks(x)
        ax.set_xticklabels([label_tick(k, l_min_1) for k in x], fontsize=9)
    elif jumlah_level <= 32:
        step = 4
        ticks = list(range(0, jumlah_level, step))
        if l_min_1 not in ticks:
            ticks.append(l_min_1)
        ax.set_xticks(ticks)
        ax.set_xticklabels([label_tick(k, l_min_1) for k in ticks], fontsize=8)
    else:
        ticks = [0, l_min_1 // 4, l_min_1 // 2, (3 * l_min_1) // 4, l_min_1]
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{k / l_min_1:.2f}" for k in ticks], fontsize=8)

    if jumlah_level <= 16:
        for bar, val, n_val in zip(bars, prob_list, n_list if n_list is not None else [None] * jumlah_level):
            if val > 0:
                if jumlah_level <= 10 and n_val is not None:
                    teks = f"{val:.2f}\n({n_val})"
                else:
                    teks = f"{val:.2f}"
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    bar.get_height() + max_p * 0.025,
                    teks,
                    ha="center",
                    va="bottom",
                    fontsize=7.5,
                )


def _tanya_simpan_grafik(fig, prefix):
    try:
        while True:
            pilih = prompt_input("\nSimpan grafik ke file PNG? (y/n, 'b'/'c' untuk lewati): ").lower()
            if pilih in ("y", "n"):
                break
            print("  [!] Masukkan 'y', 'n', 'b', atau 'c'.")

        if pilih == "y":
            ts = datetime.now().strftime("%Y%m%d_%H%M%S")
            default_name = f"{prefix}_{ts}.png"
            nama = prompt_input(f"Nama file [Enter untuk '{default_name}', 'b'/'c' untuk batal simpan]: ")
            if not nama:
                nama = default_name
            elif not nama.lower().endswith(".png"):
                nama += ".png"
            try:
                fig.savefig(nama, dpi=150, bbox_inches="tight")
                print(f"Grafik berhasil disimpan ke: {nama}")
            except OSError as err:
                print(f"Gagal menyimpan file: {err}")
    except (UserBack, UserCancel):
        print("  [Info] Penyimpanan grafik dibatalkan.")


def tampilkan_grafik_perataan(p_awal, n_awal, p_hasil, n_hasil, p_bit):
    if not MATPLOTLIB_TERSEDIA:
        print("\n[Info] Matplotlib belum terinstal. Hanya menampilkan tabel & histogram ASCII.")
        print("       Jalankan 'pip install matplotlib' jika ingin grafik visual.")
        return

    jumlah_level = len(p_awal)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0))
    fig.suptitle(
        f"Perataan Histogram (p = {p_bit}, L = {jumlah_level} Level Keabuan)",
        fontsize=13,
        fontweight="bold",
    )

    _gambar_panel_prob(axes[0], p_awal, "a.i. Histogram Citra Semula", "r_k", "P_r(r_k)", "steelblue", n_awal)
    _gambar_panel_prob(axes[1], p_hasil, "a.ii. Histogram Setelah Perataan", "s_k", "P_s(s_k)", "seagreen", n_hasil)

    plt.tight_layout(rect=[0, 0, 1, 0.92])
    _tanya_simpan_grafik(fig, f"perataan_p{p_bit}")
    print("\n(Menampilkan grafik... tutup jendela grafik untuk melanjutkan)")
    plt.show()
    plt.close(fig)


def tampilkan_grafik_spesifikasi(p_awal, n1, p_target, n2, p_hasil, n_hasil, p_bit):
    if not MATPLOTLIB_TERSEDIA:
        print("\n[Info] Matplotlib belum terinstal. Hanya menampilkan tabel & histogram ASCII.")
        print("       Jalankan 'pip install matplotlib' jika ingin grafik visual.")
        return

    jumlah_level = len(p_awal)
    l_min_1 = jumlah_level - 1
    x = list(range(jumlah_level))

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4))
    fig.suptitle(
        f"Spesifikasi Histogram (p = {p_bit}, L = {jumlah_level} Level Keabuan)",
        fontsize=13,
        fontweight="bold",
    )

    _gambar_panel_prob(axes[0, 0], p_awal, "b.i. Histogram Citra ke-1 (Semula)", "r_k", "P_r(r_k)", "steelblue", n1)
    _gambar_panel_prob(axes[0, 1], p_target, "b.ii. Histogram Citra ke-2 (Diinginkan)", "z_k", "P_z(z_k)", "darkorange", n2)
    _gambar_panel_prob(axes[1, 0], p_hasil, "b.iii. Hasil Spesifikasi Citra ke-1", "z_k", "P_z(z_k) Hasil", "seagreen", n_hasil)

    ax_cmp = axes[1, 1]
    if jumlah_level <= 32:
        w = 0.28 if jumlah_level <= 16 else 0.38
        ax_cmp.bar([v - w / 2 for v in x], p_target, width=w, color="darkorange", alpha=0.88, label="Target P_z(z_k)")
        ax_cmp.bar([v + w / 2 for v in x], p_hasil, width=w, color="seagreen", alpha=0.88, label="Hasil Spesifikasi")
        if jumlah_level <= 16:
            ax_cmp.set_xticks(x)
            ax_cmp.set_xticklabels([label_tick(k, l_min_1) for k in x], fontsize=9)
        else:
            ticks = list(range(0, jumlah_level, 4))
            if l_min_1 not in ticks:
                ticks.append(l_min_1)
            ax_cmp.set_xticks(ticks)
            ax_cmp.set_xticklabels([label_tick(k, l_min_1) for k in ticks], fontsize=8)
    else:
        ax_cmp.plot(x, p_target, color="darkorange", linewidth=1.6, label="Target P_z(z_k)")
        ax_cmp.plot(x, p_hasil, color="seagreen", linewidth=1.3, alpha=0.9, label="Hasil Spesifikasi")
        ticks = [0, l_min_1 // 4, l_min_1 // 2, (3 * l_min_1) // 4, l_min_1]
        ax_cmp.set_xticks(ticks)
        ax_cmp.set_xticklabels([f"{k / l_min_1:.2f}" for k in ticks], fontsize=8)

    ax_cmp.set_title("Perbandingan Target P_z(z_k) vs Hasil", fontsize=11, fontweight="bold")
    ax_cmp.set_xlabel("z_k")
    ax_cmp.set_ylabel("Probabilitas")
    ax_cmp.grid(axis="y", linestyle="--", alpha=0.4)
    ax_cmp.legend()

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    _tanya_simpan_grafik(fig, f"spesifikasi_p{p_bit}")
    print("\n(Menampilkan grafik... tutup jendela grafik untuk melanjutkan)")
    plt.show()
    plt.close(fig)


# ============================================================
# 3. FUNGSI INPUT & VALIDASI (DENGAN BACK & CANCEL)
# ============================================================

def input_bit_depth():
    while True:
        raw = prompt_input("Masukkan nilai p (bit depth, misal 3 untuk L=2^3=8) [1-12]: ")
        if not (raw.isascii() and raw.isdigit()):
            print("  [!] Masukkan bilangan bulat positif (atau 'b'/'c' untuk kembali/batal).")
            continue
        p = int(raw)
        if 1 <= p <= 12:
            return p
        print("  [!] Nilai p harus antara 1 sampai 12.")


def input_non_negatif(prompt):
    while True:
        raw = prompt_input(prompt)
        if raw.isascii() and raw.isdigit():
            return int(raw)
        print("  [!] Masukkan bilangan bulat >= 0 (atau 'b'/'c' untuk kembali/batal).")


def input_prob_satuan(prompt):
    while True:
        raw = prompt_input(prompt).replace(",", ".")
        try:
            val = float(raw)
        except ValueError:
            print("  [!] Masukkan angka desimal yang valid (contoh: 0.15 atau 0,15).")
            continue
        if not math.isfinite(val) or val < 0.0 or val > 1.0:
            print("  [!] Nilai probabilitas harus di antara 0 dan 1.")
            continue
        return val


def parse_batch_prob(raw, jumlah_level):
    """Mem-parsing batch probabilitas dengan dukungan titik/koma desimal."""
    teks = raw.strip()
    if ";" in teks:
        tokens = [t.strip().replace(",", ".") for t in teks.split(";") if t.strip()]
    elif "," in teks and "." in teks:
        tokens = teks.replace(",", " ").split()
    elif "," in teks:
        by_space = teks.split()
        by_comma = [t.strip() for t in teks.split(",") if t.strip()]
        if len(by_space) == jumlah_level:
            tokens = [t.replace(",", ".") for t in by_space]
        elif len(by_comma) == jumlah_level:
            tokens = by_comma
        else:
            return None, "Format tidak dikenali. Pisahkan nilai dengan spasi atau titik koma ';'."
    else:
        tokens = teks.split()

    if len(tokens) != jumlah_level:
        return None, f"Ditemukan {len(tokens)} angka, seharusnya {jumlah_level} angka."

    hasil = []
    for t in tokens:
        try:
            val = float(t)
        except ValueError:
            return None, f"Nilai '{t}' bukan angka desimal yang valid."
        if not math.isfinite(val) or val < 0.0 or val > 1.0:
            return None, f"Nilai {val} di luar rentang [0, 1]."
        hasil.append(val)

    return hasil, None


def input_histogram_n(label, jumlah_level):
    while True:
        print(f"\n--- Input Jumlah Piksel (n_k) {label} (k = 0 s/d {jumlah_level - 1}) ---")
        print("  1. Input satu per satu (per nilai k)")
        print("  2. Input sekaligus (dipisah spasi / koma / titik koma)")
        print("  b. Kembali ke langkah sebelumnya")
        print("  c. Batal ke menu utama")

        metode = prompt_input("Pilih metode input [1/2/b/c]: ").lower()
        if metode not in ("1", "2"):
            print("  [!] Masukkan 1, 2, 'b', atau 'c'.")
            continue

        try:
            while True:
                if metode == "1":
                    hist = []
                    k = 0
                    while k < jumlah_level:
                        try:
                            val = input_non_negatif(f"  n_{k} (r_{k}={format_pecahan(k, jumlah_level - 1)}) = ")
                            hist.append(val)
                            k += 1
                        except UserBack:
                            if k > 0:
                                k -= 1
                                hist.pop()
                                print(f"  [<-] Kembali mengedit n_{k}.")
                            else:
                                raise
                else:
                    raw = prompt_input(f"Masukkan tepat {jumlah_level} nilai n_k ('b'/'c' untuk kembali/batal):\n> ")
                    token = raw.replace(",", " ").replace(";", " ").split()
                    if len(token) != jumlah_level:
                        print(f"  [!] Ditemukan {len(token)} angka, seharusnya {jumlah_level} angka. Ulangi.")
                        continue
                    if not all(t.isascii() and t.isdigit() for t in token):
                        print("  [!] Semua input harus bilangan bulat >= 0. Ulangi.")
                        continue
                    hist = [int(t) for t in token]

                if sum(hist) == 0:
                    print("  [!] Total piksel (n) tidak boleh 0. Ulangi.")
                    continue
                return hist
        except UserBack:
            print("  [<-] Kembali ke pilihan metode input.")
            continue


def input_histogram_prob(label, jumlah_level):
    while True:
        print(f"\n--- Input Probabilitas P_z(z_k) {label} (k = 0 s/d {jumlah_level - 1}) ---")
        print("  1. Input satu per satu (per nilai k)")
        print("  2. Input sekaligus (contoh: 0 0 0 0.15 0.20 0.30 0.20 0.15)")
        print("  b. Kembali ke langkah sebelumnya")
        print("  c. Batal ke menu utama")

        metode = prompt_input("Pilih metode input [1/2/b/c]: ").lower()
        if metode not in ("1", "2"):
            print("  [!] Masukkan 1, 2, 'b', atau 'c'.")
            continue

        try:
            while True:
                if metode == "1":
                    probs = []
                    k = 0
                    while k < jumlah_level:
                        try:
                            val = input_prob_satuan(f"  P_z(z_{k}={format_pecahan(k, jumlah_level - 1)}) = ")
                            probs.append(val)
                            k += 1
                        except UserBack:
                            if k > 0:
                                k -= 1
                                probs.pop()
                                print(f"  [<-] Kembali mengedit P_z(z_{k}).")
                            else:
                                raise
                else:
                    raw = prompt_input(f"Masukkan tepat {jumlah_level} nilai P_z(z_k) (pisah spasi atau ';', 'b'/'c' untuk kembali/batal):\n> ")
                    probs, err = parse_batch_prob(raw, jumlah_level)
                    if err:
                        print(f"  [!] {err} Ulangi.")
                        continue

                total_p = sum(probs)
                if total_p == 0:
                    print("  [!] Total probabilitas tidak boleh 0. Ulangi.")
                    continue

                selisih = abs(total_p - 1.0)
                if selisih > 0.01:
                    print(f"  [!] Total P_z(z_k) = {total_p:.6f} (seharusnya mendekati 1.0000).")
                    print("      1. Normalisasi otomatis agar total = 1.0")
                    print("      2. Input ulang data")
                    print("      b. Kembali ke pilihan metode")
                    print("      c. Batal ke menu utama")
                    while True:
                        opsi = prompt_input("      Pilih [1/2/b/c]: ").lower()
                        if opsi == "1":
                            probs = [p / total_p for p in probs]
                            print("      [Info] Data berhasil dinormalisasi (total = 1.0000).")
                            return probs
                        if opsi == "2":
                            break
                        print("      [!] Masukkan 1, 2, 'b', atau 'c'.")
                    continue

                if selisih > 1e-6:
                    print(f"  [Info] Total P_z(z_k) = {total_p:.6f} (selisih pembulatan kecil, tetap diterima).")
                return probs
        except UserBack:
            print("  [<-] Kembali ke pilihan metode input.")
            continue


# ============================================================
# 4. ALUR BAGIAN (a) DAN BAGIAN (b)
# ============================================================

def jalankan_bagian_a(gunakan_preset=False):
    cetak_garis()
    print("MODE A: PERATAAN HISTOGRAM (HISTOGRAM EQUALIZATION)")
    cetak_garis()

    if gunakan_preset:
        p = 3
        jumlah_level = 2 ** p
        n_awal = [790, 1023, 850, 656, 329, 245, 122, 81]
        print(f"Menggunakan data contoh (p={p}, L={jumlah_level}, n={sum(n_awal)}): {n_awal}")
    else:
        info_navigasi()
        step = 0
        p = None
        jumlah_level = None
        n_awal = None

        while step < 2:
            if step == 0:
                p = input_bit_depth()
                jumlah_level = 2 ** p
                print(f"Jumlah derajat keabuan L = 2^{p} = {jumlah_level} (k = 0 .. {jumlah_level - 1})")
                step = 1
            elif step == 1:
                try:
                    n_awal = input_histogram_n("Citra Semula", jumlah_level)
                    step = 2
                except UserBack:
                    print("  [<-] Kembali ke input bit depth (p).")
                    step = 0

    n_total = sum(n_awal)
    p_awal = [nk / n_total for nk in n_awal]
    tabel_proses, n_hasil, p_hasil, tabel_ringkas, _ = hitung_perataan(n_awal, jumlah_level)

    print("\n" + "=" * 74)
    print("OUTPUT BAGIAN (a.i): HISTOGRAM CITRA SEMULA (SEBELUM PERATAAN)")
    print("=" * 74)
    cetak_tabel_distribusi("Tabel Citra Asal", p_awal, simbol_var="r", simbol_p="P_r", n_list=n_awal)
    cetak_statistik("Citra Semula", p_awal, n_total)
    cetak_ascii_histogram("Citra Semula", p_awal, n_awal)

    print("\n" + "=" * 74)
    print("OUTPUT BAGIAN (a.ii): HISTOGRAM CITRA SETELAH PERATAAN")
    print("=" * 74)
    cetak_tabel_proses_perataan("Proses s_k = T(r_k) dan Pembulatan ke r_k Terdekat", tabel_proses, jumlah_level)
    cetak_tabel_ringkas_s("Ringkasan Notasi Ulang Hasil Transformasi", tabel_ringkas, jumlah_level)
    cetak_tabel_distribusi("Distribusi Lengkap Hasil Perataan (Semua Level)", p_hasil, simbol_var="s", simbol_p="P_s", n_list=n_hasil)
    cetak_statistik("Citra Setelah Perataan", p_hasil, n_total)
    cetak_ascii_histogram("Citra Setelah Perataan", p_hasil, n_hasil)

    tampilkan_grafik_perataan(p_awal, n_awal, p_hasil, n_hasil, p)


def jalankan_bagian_b(gunakan_preset=False):
    cetak_garis()
    print("MODE B: SPESIFIKASI HISTOGRAM (HISTOGRAM SPECIFICATION)")
    cetak_garis()

    if gunakan_preset:
        p = 3
        jumlah_level = 2 ** p
        n1 = [790, 1023, 850, 656, 329, 245, 122, 81]
        n2 = None
        p_target = [0.00, 0.00, 0.00, 0.15, 0.20, 0.30, 0.20, 0.15]
        print(f"Menggunakan data contoh (p={p}, L={jumlah_level}):")
        print(f"  Citra ke-1 n_k      : {n1}  (n={sum(n1)})")
        print(f"  Citra ke-2 P_z(z_k) : {p_target}  (probabilitas)")
    else:
        info_navigasi()
        step = 0
        p = None
        jumlah_level = None
        n1 = None
        n2 = None
        p_target = None
        jenis = None

        while step < 4:
            if step == 0:
                p = input_bit_depth()
                jumlah_level = 2 ** p
                print(f"Jumlah derajat keabuan L = 2^{p} = {jumlah_level} (k = 0 .. {jumlah_level - 1})")
                step = 1
            elif step == 1:
                try:
                    n1 = input_histogram_n("Citra ke-1 (Semula)", jumlah_level)
                    step = 2
                except UserBack:
                    print("  [<-] Kembali ke input bit depth (p).")
                    step = 0
            elif step == 2:
                try:
                    print("\nFormat input Histogram Citra ke-2 (yang diinginkan / target):")
                    print("  1. Jumlah piksel (n_k)")
                    print("  2. Probabilitas P_z(z_k)")
                    print("  b. Kembali ke input Citra ke-1")
                    print("  c. Batal ke menu utama")
                    while True:
                        jenis = prompt_input("Pilih format input Citra ke-2 [1/2/b/c]: ").lower()
                        if jenis in ("1", "2"):
                            break
                        print("  [!] Masukkan 1, 2, 'b', atau 'c'.")
                    step = 3
                except UserBack:
                    print("  [<-] Kembali ke input Citra ke-1.")
                    step = 1
            elif step == 3:
                try:
                    if jenis == "1":
                        n2 = input_histogram_n("Citra ke-2 (Target / Diinginkan)", jumlah_level)
                        n2_total = sum(n2)
                        p_target = [nk / n2_total for nk in n2]
                    else:
                        n2 = None
                        p_target = input_histogram_prob("Citra ke-2 (Target / Diinginkan)", jumlah_level)
                    step = 4
                except UserBack:
                    print("  [<-] Kembali ke pilihan format input Citra ke-2.")
                    step = 2

    n1_total = sum(n1)
    p1 = [nk / n1_total for nk in n1]
    n2_total = sum(n2) if n2 is not None else None
    hasil = hitung_spesifikasi(n1, p_target, jumlah_level)

    print("\n" + "=" * 74)
    print("OUTPUT BAGIAN (b.i): HISTOGRAM CITRA KE-1 (SEBELUM PERATAAN)")
    print("=" * 74)
    cetak_tabel_distribusi("Tabel Citra ke-1 (Semula)", p1, simbol_var="r", simbol_p="P_r", n_list=n1)
    cetak_statistik("Citra ke-1 (Semula)", p1, n1_total)
    cetak_ascii_histogram("Citra ke-1 (Semula)", p1, n1)

    print("\n" + "=" * 74)
    print("OUTPUT BAGIAN (b.ii): HISTOGRAM CITRA KE-2 (DIINGINKAN / TARGET)")
    print("=" * 74)
    cetak_tabel_distribusi("Tabel Citra ke-2 (Target)", p_target, simbol_var="z", simbol_p="P_z", n_list=n2)
    cetak_statistik("Citra ke-2 (Target)", p_target, n2_total)
    cetak_ascii_histogram("Citra ke-2 (Target)", p_target, n2)

    print("\n" + "=" * 74)
    print("PROSES SPESIFIKASI HISTOGRAM (LANGKAH 1, 2, DAN 3)")
    print("=" * 74)
    cetak_tabel_proses_perataan("Langkah 1a: Perataan Citra ke-1 -> s_k = T(r_k)", hasil["tabel_r"], jumlah_level)
    cetak_tabel_ringkas_s("Langkah 1b: Ringkasan Hasil Perataan Citra ke-1", hasil["tabel_ringkas_s"], jumlah_level)
    cetak_tabel_target_v(hasil["tabel_target"], jumlah_level, n2_list=n2)
    cetak_tabel_invers(hasil["tabel_invers"], jumlah_level)
    cetak_tabel_pemetaan_langsung(hasil["tabel_langsung"], jumlah_level)

    print("\n" + "=" * 74)
    print("OUTPUT BAGIAN (b.iii): HISTOGRAM CITRA KE-1 HASIL SPESIFIKASI")
    print("=" * 74)
    cetak_tabel_distribusi(
        "Tabel Hasil Spesifikasi (Menyerupai Citra ke-2)",
        hasil["p_hasil"],
        simbol_var="z",
        simbol_p="P_z",
        n_list=hasil["n_hasil"],
    )
    cetak_statistik("Hasil Spesifikasi", hasil["p_hasil"], n1_total)
    cetak_ascii_histogram("Hasil Spesifikasi", hasil["p_hasil"], hasil["n_hasil"])

    tampilkan_grafik_spesifikasi(p1, n1, p_target, n2, hasil["p_hasil"], hasil["n_hasil"], p)


# ============================================================
# 5. MENU UTAMA & LOOP INPUT BARU / SELESAI
# ============================================================

def main():
    while True:
        print()
        cetak_garis()
        print("   PROGRAM PENGOLAHAN CITRA: PERATAAN & SPESIFIKASI HISTOGRAM")
        cetak_garis()
        print("  1. Bagian (a) - Perataan Histogram (1 Citra)")
        print("  2. Bagian (b) - Spesifikasi Histogram (2 Citra: n_k atau P_z)")
        print("  3. Demo Cepat - Perataan Histogram (p=3)")
        print("  4. Demo Cepat - Spesifikasi Histogram dgn P_z (p=3)")
        print("  5. Program Selesai")

        pilihan = input("Pilih menu [1-5]: ").strip()

        try:
            if pilihan == "1":
                jalankan_bagian_a(gunakan_preset=False)
            elif pilihan == "2":
                jalankan_bagian_b(gunakan_preset=False)
            elif pilihan == "3":
                jalankan_bagian_a(gunakan_preset=True)
            elif pilihan == "4":
                jalankan_bagian_b(gunakan_preset=True)
            elif pilihan == "5":
                print("\nProgram selesai. Terima kasih!")
                break
            else:
                print("  [!] Pilihan tidak valid, masukkan angka 1 sampai 5.")
                continue
        except (UserCancel, UserBack):
            print("\n  [Info] Operasi dibatalkan. Kembali ke menu utama.")
            continue

        while True:
            print("\n" + "-" * 74)
            print("Output telah ditampilkan secara lengkap. Apa langkah selanjutnya?")
            print("  1. Minta data input baru")
            print("  2. Program selesai")
            lanjut = input("Pilih [1/2]: ").strip()

            if lanjut == "1":
                break
            if lanjut == "2":
                print("\nProgram selesai. Terima kasih!")
                return
            print("  [!] Masukkan angka 1 atau 2.")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n\nProgram dihentikan oleh pengguna. Sampai jumpa!")