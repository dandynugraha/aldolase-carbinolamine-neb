"""V2: geometri R hasil scan (NZ-C2 = 3,0 A) -> R.pdb; I.pdb disalin.
Lalu siapkan folder 03_Pemetaan: R.pdb dan P.pdb (= I; nama P wajib untuk skrip dosen)."""
import sys, shutil; sys.path.insert(0,"scripts")
from pdbtools import *
R=read_pdb("02_Minggu2_Struktur/R_awal_template.pdb")
X=read_xyz(sys.argv[1]); assert len(X)==len(R)
for a,c in zip(R,X): a["xyz"]=c
write_pdb(R,"02_Minggu2_Struktur/R.pdb","K10 R: FBP rantai terbuka (C2=O2) + Lys229-NH2 netral, pose templat 1ZAI")
shutil.copy(sys.argv[2],"02_Minggu2_Struktur/I.pdb")
shutil.copy("02_Minggu2_Struktur/R.pdb","03_Pemetaan/R.pdb")
shutil.copy("02_Minggu2_Struktur/I.pdb","03_Pemetaan/P.pdb")
print("ok")
