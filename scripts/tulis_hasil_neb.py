"""Tulis 04_ORCA/03_NEB/HASIL_NEB.txt dari neb.out + jalur terakhir."""
import subprocess, re, sys, datetime
d="04_ORCA/03_NEB/"
out=open(d+"neb.out",encoding="utf-8",errors="ignore").read()
it=[l for l in out.splitlines() if re.match(r"\s+(LBFGS|FIRE)\s+\d+",l)]
selesai="ORCA TERMINATED NORMALLY" in out
konv=bool(re.search(r"\*{3}.*CONVERGED.*\*{3}",out))
mep = d+("neb_MEP_trj.xyz")
tab=subprocess.run([sys.executable,"scripts/cek_jalur_neb.py",mep],capture_output=True,text=True).stdout
s=f"""HASIL NEB K10 (R -> I), GFN2-xTB ALPB(water), Q=-4, M=1, 8 image + 2 ujung
Ujung: 01_opt_R/opt_R.xyz dan 02_opt_I/opt_I.xyz (lingkungan sama, lihat README)
Ditulis: {datetime.datetime.now():%d %b %Y %H:%M}
Status: iterasi terakhir = {it[-1].split()[1] if it else '-'}; ORCA selesai = {selesai}; konvergen = {konv}
Baris terakhir: {it[-1].strip() if it else '-'}
  (kolom: optimizer, iterasi, image tertinggi, E(HEI)-E(0) [Eh], max|F|, RMS F, panjang jalur)

Jalur (H* = H yang berpindah dari NZ ke O2):
{tab}
Cara membaca (bahasa sederhana):
- image 0-3 : Lys229-NH2 berputar/bergeser supaya salah satu H-nya mengarah
              ke O2 (H*-O2 3,9 -> 2,2 A), NZ-C2 masih sekitar 2,9 A.
- image 4-7 : NZ mendekati C2 (2,7 -> 1,7 A), C2=O2 memanjang (1,22 -> 1,30 A).
- image 8   : H* sudah pindah ke O2 (H*-O2 sekitar 1,0 A) -> karbinolamina.
- image 9   : I teroptimasi (lingkungan ikut santai -> energi turun jauh).
Puncak NEB hanyalah perkiraan penghalang di sepanjang jalur ini, bukan laju
reaksi enzim (panduan dosen). Langkah ini menggabungkan dua perubahan (adisi
N->C2 dan pindah proton N->O2 lewat cincin 4), jadi menurut panduan sebaiknya
dipisah atau dilanjutkan ke NEB-TS dan frekuensi untuk memastikan.
"""
open(d+"HASIL_NEB.txt","w",encoding="utf-8").write(s); print(s)
