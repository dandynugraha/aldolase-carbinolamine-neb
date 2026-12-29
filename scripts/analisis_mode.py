# Analisis mode imajiner dari berkas .hess ORCA.
# Untuk tiap mode imajiner: atom yang paling banyak bergerak, apakah atom
# jangkar ikut bergerak, dan seberapa besar mode itu mengubah jarak ikatan
# penting (NZ-C2, C2-O2, H*-NZ, H*-O2).
# Pakai: python analisis_mode.py berkas.hess  (indeks atom 0-based ORCA)
import sys
import numpy as np

JANGKAR = {0, 1, 7, 8, 17, 18, 33, 34, 39, 40, 45, 46, 64, 80}
NAMA = {22: "NZ", 31: "HZ1", 32: "H*", 73: "C2", 74: "O2"}
PASANGAN = [(22, 73, "NZ-C2"), (73, 74, "C2-O2"), (32, 22, "H*-NZ"), (32, 74, "H*-O2")]


def baca_blok(baris, kunci):
    for i, b in enumerate(baris):
        if b.strip() == kunci:
            return i + 1
    raise KeyError(kunci)


def main(path):
    baris = open(path).read().splitlines()
    # frekuensi
    i = baca_blok(baris, "$vibrational_frequencies")
    n = int(baris[i])
    frek = np.array([float(baris[i + 1 + k].split()[1]) for k in range(n)])
    # atom
    i = baca_blok(baris, "$atoms")
    na = int(baris[i])
    unsur, xyz = [], []
    for k in range(na):
        p = baris[i + 1 + k].split()
        unsur.append(p[0])
        xyz.append([float(x) for x in p[2:5]])
    xyz = np.array(xyz)
    # mode normal (blok kolom 5-an)
    i = baca_blok(baris, "$normal_modes")
    nr, nc = map(int, baris[i].split())
    M = np.zeros((nr, nc))
    j = i + 1
    while j < len(baris) and baris[j].strip() and not baris[j].startswith("$"):
        kol = [int(x) for x in baris[j].split()]
        for r in range(nr):
            p = baris[j + 1 + r].split()
            for c, v in zip(kol, p[1:]):
                M[r, c] = float(v)
        j += 1 + nr
    imaj = [k for k in range(n) if frek[k] < -1e-3]
    print(f"Jumlah mode imajiner: {len(imaj)}")
    for k in imaj:
        v = M[:, k].reshape(na, 3)
        amp = np.linalg.norm(v, axis=1)
        frac = amp**2 / (amp**2).sum()
        top = np.argsort(-frac)[:6]
        f_jangkar = frac[list(JANGKAR)].sum()
        print(f"\nMode {k}: {frek[k]:.2f} cm-1 | porsi gerak atom jangkar = {f_jangkar*100:.0f}%")
        print("  Atom paling bergerak: " + ", ".join(
            f"{a}{unsur[a]}{'('+NAMA[a]+')' if a in NAMA else ''}{'[J]' if a in JANGKAR else ''} {frac[a]*100:.0f}%"
            for a in top))
        teks = []
        for a, b, nm in PASANGAN:
            e = xyz[a] - xyz[b]
            e /= np.linalg.norm(e)
            teks.append(f"{nm} {np.dot(v[a]-v[b], e):+.3f}")
        print("  Perubahan jarak (per satuan mode): " + ", ".join(teks))


if __name__ == "__main__":
    main(sys.argv[1])
