"""Langkah 2: potong rantai di Ca-Cb, tutup Cb dengan H (arah bekas Ca),
atur protonasi: Lys229 -NH2 netral, Glu187 COOH (H ke arah substrat),
Asp33 COO-, Arg303 +1, 2FP dua fosfat -2. Simpan klaster awal (R0)."""
import sys; sys.path.insert(0,"scripts")
from pdbtools import *
atoms=read_pdb("02_Minggu2_Struktur/klaster_6ALD_addh.pdb")
BB={"N","C","O","H","HA"}
out=[]
for a in atoms:
    if a["resn"]!="2FP" and a["name"] in BB: continue
    if a["resn"]!="2FP" and a["name"]=="CA":
        cb=[b for b in atoms if b["resi"]==a["resi"] and b["name"]=="CB"][0]
        h=dict(a); h["name"]="HB1"; h["el"]="H"
        h["xyz"]=add(cb["xyz"],mul(norm(sub(a["xyz"],cb["xyz"])),1.09))
        out.append(h); continue
    out.append(dict(a))
# Lys229: NH3+ -> NH2 (buang HZ3)
out=[a for a in out if not (a["resi"]==229 and a["name"]=="HZ3")]
# Glu187: tambah HE2 pada OE2 (sisi yang menghadap substrat), O-H 0.98 A
cd=out[find(out,187,"CD")]["xyz"]; oe2=out[find(out,187,"OE2")]["xyz"]; oe1=out[find(out,187,"OE1")]["xyz"]
c2=out[find(out,700,"C2")]["xyz"]
# arah syn: dari OE2 menjauhi CD, sedikit ke arah C2
d=norm(add(norm(sub(oe2,cd)),mul(norm(sub(c2,oe2)),0.6)))
h=dict(out[find(out,187,"OE2")]); h.update(name="HE2",el="H",xyz=add(oe2,mul(d,0.98)))
i=find(out,187,"OE2"); out.insert(i+1,h)
# urutkan per residu (tetap) & beri rec
for a in out: a["rec"]="HETATM" if a["resn"]=="2FP" else "ATOM  "
write_pdb(out,"02_Minggu2_Struktur/klaster_R0_awal.pdb",
  "K10 klaster awal dari 6ALD rantai A (K146A), belum ditata posenya")
q={"ASP":-1,"ARG":+1}
print("jumlah atom:",len(out))
from collections import Counter
print(Counter(a["el"] for a in out))
for i,a in enumerate(out): print(i,a["resn"],a["resi"],a["name"],a["el"])
