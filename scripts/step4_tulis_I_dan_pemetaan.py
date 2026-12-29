"""Langkah 4: geometri I hasil pembentukan terkendala -> I.pdb.
H yang pindah (semula LYS229 HZ2) diberi identitas baru 2FP700 HO2 di I.pdb
(posisi baris sama). Lalu siapkan folder pemetaan: R.pdb + P.pdb (= I)."""
import sys, shutil, os; sys.path.insert(0,"scripts")
from pdbtools import *
I=read_pdb("02_Minggu2_Struktur/I_awal_sebelum_ikatan.pdb")
X=read_xyz(sys.argv[1]); assert len(X)==len(I)
for a,c in zip(I,X): a["xyz"]=c
h=find(I,229,"HZ2"); I[h].update(name="HO2",resn="2FP",resi=700,rec="HETATM")
write_pdb(I,"02_Minggu2_Struktur/I.pdb","K10 I: karbinolamina (NZ-C2 tunggal, O2-H), dibangun dari salinan R")
d="03_Pemetaan"
shutil.copy("02_Minggu2_Struktur/R.pdb",d+"/R.pdb")
shutil.copy("02_Minggu2_Struktur/I.pdb",d+"/P.pdb")   # skrip dosen wajib nama P.pdb; isinya = I
print("baris H pindah:",h,"(indeks ORCA)")
