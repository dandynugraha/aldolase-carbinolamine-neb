"""Langkah 3: ambil geometri pose R (hasil scan, NZ-C2 ~3 A) -> R.pdb.
Lalu salin R menjadi I awal: H pada NZ yang paling dekat O2 dipindah ke O2
(O-H 0,97 A, arah menjauhi C2). Ikatan NZ-C2 dibentuk lewat optimasi
terkendala (NZ-C2 = 1,48 A) di ORCA. Nama atom & urutan dipertahankan."""
import sys, math; sys.path.insert(0,"scripts")
from pdbtools import *
src=sys.argv[1]            # xyz pose R terpilih
R=read_pdb("02_Minggu2_Struktur/klaster_R0_awal_Qmin3.pdb")
xyz=read_xyz(src)
assert len(xyz)==len(R)
for a,c in zip(R,xyz): a["xyz"]=c
iNZ=find(R,229,"NZ"); iC2=find(R,700,"C2"); iO2=find(R,700,"O2")
print("R: NZ-C2 = %.3f  C2-O2 = %.3f" % (dist(R[iNZ]["xyz"],R[iC2]["xyz"]), dist(R[iC2]["xyz"],R[iO2]["xyz"])))
write_pdb(R,"02_Minggu2_Struktur/R.pdb","K10 R: FBP rantai terbuka (C2=O2) + Lys229-NH2 netral, pose ditata (6ALD/K146A)")
I=[dict(a, xyz=list(a["xyz"])) for a in R]
hz=[find(I,229,n) for n in ("HZ1","HZ2")]
hsel=min(hz,key=lambda i: dist(I[i]["xyz"],I[iO2]["xyz"]))
print("H yang dipindah ke O2:", I[hsel]["name"], "jarak awal ke O2 %.2f" % dist(I[hsel]["xyz"],I[iO2]["xyz"]))
o2=I[iO2]["xyz"]; c2=I[iC2]["xyz"]; nz=I[iNZ]["xyz"]
d=norm(add(norm(sub(o2,c2)), mul(norm(sub(nz,o2)),0.5)))
I[hsel]["xyz"]=add(o2,mul(d,0.97))
write_pdb(I,"02_Minggu2_Struktur/I_awal_sebelum_ikatan.pdb","K10 I awal: H NZ dipindah ke O2, ikatan NZ-C2 belum dibentuk")
write_xyz(I,"02_Minggu2_Struktur/pembentukan_I/I_awal.xyz","I awal")
print("indeks ORCA: NZ",iNZ,"C2",iC2,"O2",iO2,"H pindah",hsel)
