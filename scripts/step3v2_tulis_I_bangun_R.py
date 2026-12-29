"""V2: geometri I hasil relaksasi -> I.pdb. R awal = salinan I dengan H pada O2
dikembalikan ke NZ (nama di R: LYS229 HZ2, baris sama). Ikatan NZ-C2 lalu
diputus bertahap lewat scan terkendala (pembuatan_R/scan_R.inp)."""
import sys; sys.path.insert(0,"scripts")
from pdbtools import *
I=read_pdb("02_Minggu2_Struktur/I0_awal_templat1ZAI.pdb"); OUT_I=sys.argv[2]
X=read_xyz(sys.argv[1]); assert len(X)==len(I)
for a,c in zip(I,X): a["xyz"]=c
write_pdb(I,OUT_I,"K10 I (karbinolamina): "+sys.argv[1])
R=[dict(a,xyz=list(a["xyz"])) for a in I]
h=find(R,700,"HO2"); nz=R[find(R,229,"NZ")]["xyz"]
u=lambda n: norm(sub(R[find(R,*n)]["xyz"],nz))
d=norm(mul(add(add(u((229,"CE")),u((700,"C2"))),u((229,"HZ1"))),-1))
R[h].update(name="HZ2",resn="LYS",resi=229,rec="ATOM  ",xyz=add(nz,mul(d,1.01)))
write_xyz(R,"02_Minggu2_Struktur/pembuatan_R/R_awal.xyz","R awal: H O2 -> NZ, NZ-C2 masih terikat")
write_pdb(R,"02_Minggu2_Struktur/R_awal_template.pdb","K10 R awal (nama atom R)")
print("baris H yang berpindah (HZ2 di R / HO2 di I):",h)
