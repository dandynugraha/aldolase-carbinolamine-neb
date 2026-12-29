"""Cek geometri: bandingkan ikatan (berdasarkan jarak) sebuah XYZ terhadap
topologi acuan dari PDB, laporkan ikatan baru/putus, dan jarak diagnostik K10.
Pemakaian: python cek_geometri.py acuan.pdb file.xyz [file2.xyz ...]"""
import sys, os; sys.path.insert(0,os.path.dirname(__file__))
from pdbtools import *
COV={"H":0.32,"C":0.76,"N":0.71,"O":0.66,"P":1.07}
def bonds(atoms,X):
    B=set()
    for i in range(len(X)):
        for j in range(i+1,len(X)):
            if dist(X[i],X[j])<1.2*(COV[atoms[i]["el"]]+COV[atoms[j]["el"]]): B.add((i,j))
    return B
ref=read_pdb(sys.argv[1]); X0=[a["xyz"] for a in ref]; B0=bonds(ref,X0)
lab=lambda i:f"{ref[i]['resn']}{ref[i]['resi']}:{ref[i]['name']}"
ix=lambda r,n: find(ref,r,n)
for f in sys.argv[2:]:
    X=read_xyz(f); B=bonds(ref,X)
    print("==",os.path.basename(f))
    for i,j in sorted(B-B0): print("   IKATAN BARU :",lab(i),"-",lab(j),"%.2f"%dist(X[i],X[j]))
    for i,j in sorted(B0-B): print("   IKATAN PUTUS:",lab(i),"-",lab(j),"%.2f"%dist(X[i],X[j]))
    NZ,C2,O2,C1,C3=ix(229,"NZ"),ix(700,"C2"),ix(700,"O2"),ix(700,"C1"),ix(700,"C3")
    nb=[lab(k) for k in range(len(X)) if k!=C2 and ((min(k,C2),max(k,C2)) in B)]
    print("   NZ-C2 %.3f | C2-O2 %.3f | sudut NZ-C2-O2 %.1f | tetangga C2 (%d): %s" % (
        dist(X[NZ],X[C2]),dist(X[C2],X[O2]),angle(X[NZ],X[C2],X[O2]),len(nb),", ".join(nb)))
    s=angle(X[C1],X[C2],X[C3])+angle(X[C1],X[C2],X[O2])+angle(X[C3],X[C2],X[O2])
    print("   jumlah sudut C1-C2-C3/C1-C2-O2/C3-C2-O2 = %.1f (360=datar, ~328=tetrahedral)" % s)
