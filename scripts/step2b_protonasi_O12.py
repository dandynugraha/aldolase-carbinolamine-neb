"""Langkah 2b: protonasi O12 (fosfat P1) -> fosfat P1 bermuatan -1, Q total = -3.
Alasan: pada percobaan 2, O12 fosfat dianion menyerang C2 (artefak karena NH
tulang punggung pengikat fosfat tidak ikut dalam klaster). H baru (HO12)
ditambahkan di akhir 2FP agar indeks atom lain tidak berubah."""
import sys; sys.path.insert(0,"scripts")
from pdbtools import *
R=read_pdb("02_Minggu2_Struktur/klaster_R0_awal.pdb")
X=read_xyz("02_Minggu2_Struktur/penataan_pose_R/R0_relaks_7.2A.xyz")
for a,c in zip(R,X): a["xyz"]=c
p1=R[find(R,700,"P1")]["xyz"]; o12=R[find(R,700,"O12")]["xyz"]; c2=R[find(R,700,"C2")]["xyz"]
# arah H: menjauhi P1, sedikit menjauhi C2
d=norm(add(norm(sub(o12,p1)),mul(norm(sub(o12,c2)),0.7)))
h=dict(R[find(R,700,"O12")]); h.update(name="HO12",el="H",xyz=add(o12,mul(d,0.97)))
R.append(h)
write_pdb(R,"02_Minggu2_Struktur/klaster_R0_awal_Qmin3.pdb","K10 klaster awal (direlaksasi pada NZ-C2 7,2 A) + H pada O12 fosfat P1; Q=-3")
write_xyz(R,"02_Minggu2_Struktur/penataan_pose_R/R0_Qmin3.xyz","R0 Q=-3")
print(len(R),"atom; HO12 indeks",len(R)-1)
