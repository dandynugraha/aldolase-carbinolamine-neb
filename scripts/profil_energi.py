# Profil energi K10 (tahap terpisah): R -> TS a -> Z -> TS b -> I2
# Energi GFN2-xTB ALPB(water), Hartree, dari keluaran ORCA. Relatif ke R (kcal/mol).
# Pakai: python profil_energi.py keluaran.png
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HARTREE_KE_KCAL = 627.509
E = {  # Hartree
    "R": -162.096970793,
    "TS a": -162.095234105,
    "Z": -162.118834492,
    "TS b": -162.086543726,
    "I": -162.134276983,
}
KET = {
    "R": "R\n(Lys229 + C2=O)",
    "TS a": "TS a\n(NZ menyerang C2)",
    "Z": "Z\n(NZ+–C2, O2−)",
    "TS b": "TS b\n(H pindah NZ→O2)",
    "I": "I\n(karbinolamina)",
}
urut = list(E)
rel = {k: (E[k] - E["R"]) * HARTREE_KE_KCAL for k in urut}

warna = "#2a6fb0"
teks = "#222222"
abu = "#9a9a9a"
fig, ax = plt.subplots(figsize=(8.5, 4.8), dpi=200)
lebar = 0.6
for i, k in enumerate(urut):
    y = rel[k]
    ts = k.startswith("TS")
    ax.plot([i - lebar / 2, i + lebar / 2], [y, y], color=warna, lw=2.5,
            solid_capstyle="round", ls=(0, (4, 2)) if ts else "-")
    ax.text(i, y + 1.2, f"{y:+.1f}", ha="center", va="bottom", fontsize=10, color=teks)
    if i:
        yp = rel[urut[i - 1]]
        ax.plot([i - 1 + lebar / 2, i - lebar / 2], [yp, y], color=abu, lw=1, ls=":")

ax.set_xticks(range(len(urut)))
ax.set_xticklabels([KET[k] for k in urut], fontsize=9, color=teks)
ax.set_ylabel("Energi relatif terhadap R (kcal/mol)", fontsize=10, color=teks)
ax.axhline(0, color="#dddddd", lw=0.8, zorder=0)
ax.set_xlim(-0.6, len(urut) - 0.4)
ax.set_ylim(min(rel.values()) - 6, max(rel.values()) + 7)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color("#bbbbbb")
ax.tick_params(colors="#555555")
ax.set_title("K10: profil energi pembentukan karbinolamina (GFN2-xTB, ALPB air, klaster 95 atom)",
             fontsize=10, color=teks, loc="left")
ax.text(0.0, -0.30, "Garis putus-putus = keadaan transisi (NEB-TS). Energi elektronik saja, tanpa koreksi ZPE/termal.",
        transform=ax.transAxes, fontsize=8, color="#555555")
fig.tight_layout()
fig.savefig(sys.argv[1], bbox_inches="tight")
for k in urut:
    print(f"{k:5s} {E[k]:.9f} Eh  {rel[k]:+7.2f} kcal/mol")
