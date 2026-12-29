"""Membuat semua input ORCA K10 dari satu sumber (indeks dibaca dari PDB, bukan diketik manual)."""
import sys; sys.path.insert(0,"scripts")
from pdbtools import *
P=read_pdb(sys.argv[1]); Q=int(sys.argv[2])
anch=[]
for r in (33,187,229,271,300,303): anch+= [find(P,r,"HB1"),find(P,r,"CB")]
anch+=[find(P,700,"P6"),find(P,700,"P1")]
NZ,C2=find(P,229,"NZ"),find(P,700,"C2")
cons="  Constraints\n    "+" ".join("{ C %d C }"%i for i in anch)+"\n"
def geom(extra=""):
    return "%geom\n  MaxIter 500\n"+cons+extra+"  end\nend\n"
hdr=f"# Q = {Q}, M = 1. Jangkar (indeks ORCA, mulai 0): {anch}  [HB1+CB Asp33,Glu187,Lys229,Ser271,Ser300,Arg303; P6; P1]\n# NZ Lys229 = {NZ}, C2 2FP = {C2}\n"
files={
 "02_Minggu2_Struktur/relaksasi_I/relaks_I0.inp": hdr+"! Native-GFN2-xTB ALPB(water) LooseOpt\n"+geom()+f"* xyzfile {Q} 1 I0.xyz\n",
 "02_Minggu2_Struktur/pembuatan_R/scan_R.inp": hdr+"# Putus NZ-C2 bertahap 1,6 -> 3,0 A (H sudah dikembalikan dari O2 ke NZ)\n! Native-GFN2-xTB ALPB(water) LooseOpt\n"+geom(f"    end\n  Scan B {NZ} {C2} = 1.6, 3.0, 5 end\n  Constraints\n").replace("  Constraints\n  end\nend","end") + f"* xyzfile {Q} 1 R_awal.xyz\n",
 "04_ORCA/00_SP/SP_R.inp": hdr+f"! Native-GFN2-xTB ALPB(water) SP\n* xyzfile {Q} 1 K10_R.xyz\n",
 "04_ORCA/00_SP/SP_I.inp": hdr+f"! Native-GFN2-xTB ALPB(water) SP\n* xyzfile {Q} 1 K10_I.xyz\n",
 "04_ORCA/01_opt_R/opt_R.inp": hdr+"! Native-GFN2-xTB ALPB(water) Opt\n"+geom()+f"* xyzfile {Q} 1 K10_R.xyz\n",
 "04_ORCA/02_opt_I/opt_I.inp": hdr+"! Native-GFN2-xTB ALPB(water) Opt\n"+geom()+f"* xyzfile {Q} 1 K10_I.xyz\n",
 "04_ORCA/03_NEB/neb.inp": hdr+"! Native-GFN2-xTB ALPB(water) NEB\n%neb\n  NEB_END_XYZFILE \"opt_I.xyz\"\n  NImages 8\nend\n"+geom()+f"* xyzfile {Q} 1 opt_R.xyz\n",
}
import os
for f,t in files.items():
    os.makedirs(os.path.dirname(f),exist_ok=True); open(f,"w",newline="\n").write(t)
print(hdr)
