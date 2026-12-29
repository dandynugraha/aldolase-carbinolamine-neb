"""Alat bantu kecil untuk membaca/menulis PDB klaster K10 (urutan atom dijaga)."""
import math
def read_pdb(path):
    atoms=[]
    for l in open(path, encoding="utf-8-sig"):
        if l.startswith(("ATOM  ","HETATM")):
            atoms.append(dict(rec=l[:6], name=l[12:16].strip(), resn=l[17:20].strip(),
                chain=l[21], resi=int(l[22:26]), xyz=[float(l[30:38]),float(l[38:46]),float(l[46:54])],
                el=l[76:78].strip()))
    return atoms
def fmt_name(n, el):
    return (" "+n).ljust(4) if len(el)==1 and len(n)<4 else n.ljust(4)
def write_pdb(atoms, path, remark=None):
    with open(path,"w",encoding="ascii",newline="\n") as f:
        if remark:
            for r in remark.splitlines(): f.write(("REMARK   "+r)[:80]+"\n")
        for i,a in enumerate(atoms,1):
            x,y,z=a["xyz"]
            f.write("%-6s%5d %4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n" %
                (a["rec"],i,fmt_name(a["name"],a["el"]),a["resn"],a["chain"],a["resi"],x,y,z,1.0,0.0,a["el"].upper().rjust(2)))
        f.write("END\n")
def find(atoms,resi,name):
    for i,a in enumerate(atoms):
        if a["resi"]==resi and a["name"]==name: return i
    raise KeyError((resi,name))
def sub(a,b): return [a[i]-b[i] for i in range(3)]
def add(a,b): return [a[i]+b[i] for i in range(3)]
def mul(a,s): return [x*s for x in a]
def norm(a): n=math.sqrt(sum(x*x for x in a)); return [x/n for x in a]
def dist(a,b): return math.dist(a,b)
def angle(a,b,c):
    u=norm(sub(a,b)); v=norm(sub(c,b)); return math.degrees(math.acos(max(-1,min(1,sum(p*q for p,q in zip(u,v))))))
def read_xyz(path):
    L=open(path).read().split("\n"); n=int(L[0])
    return [[float(t) for t in L[2+i].split()[1:4]] for i in range(n)]
def write_xyz(atoms,path,comment=""):
    with open(path,"w",newline="\n") as f:
        f.write(f"{len(atoms)}\n{comment}\n")
        for a in atoms:
            x,y,z=a["xyz"]; f.write(f"{a['el'].capitalize():2} {x:12.6f} {y:12.6f} {z:12.6f}\n")
