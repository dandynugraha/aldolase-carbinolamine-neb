"""Ringkas jalur NEB: energi relatif dan jarak kunci tiap image. Argumen: berkas *_MEP_trj.xyz"""
import sys; sys.path.insert(0,"scripts")
from pdbtools import dist
L=open(sys.argv[1]).read().splitlines(); n=int(L[0]); k=0; im=0; E0=None
print("image  dE(kcal/mol)  NZ-C2  C2-O2  H*-NZ  H*-O2")
while k<len(L) and L[k].strip():
    c=[list(map(float,l.split()[1:4])) for l in L[k+2:k+2+n]]; e=float(L[k+1].split()[-1]); E0=E0 if E0 is not None else e
    print("%3d %12.1f %8.2f %6.2f %6.2f %6.2f"%(im,(e-E0)*627.5095,dist(c[22],c[73]),dist(c[73],c[74]),dist(c[32],c[22]),dist(c[32],c[74])))
    k+=n+2; im+=1
