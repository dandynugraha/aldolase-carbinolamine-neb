"""V2 (templat pose 1ZAI). Bangun I0 = karbinolamina dari klaster hibrida:
- potong Ca-Cb, tutup Cb dengan HB1 (arah bekas Ca)
- 2FP 3001 (pose 1ZAI) diberi nomor 700 (identitas substrat 6ALD)
- tambah O2 pada C2 (tetrahedral, C2-O2 1,42 A) + HO2 (O-H 0,97 A)
- NZ Lys229 diberi 1 H (HZ1)  [di R nanti: HZ1 + HZ2]
- Glu187 COO- (akseptor ikatan H dari O4-H); fosfat P1 diberi 1 H pada
  O non-jembatan yang paling dekat C2 (cegah serangan fosfat ke C2, lihat arsip)
Urutan atom: HO2 diletakkan pada baris yang di R menjadi HZ2."""
import sys; sys.path.insert(0,"scripts")
from pdbtools import *
A=read_pdb("02_Minggu2_Struktur/klaster_hibrida_addh.pdb")
BB={"N","C","O","H","HA"}
out=[]
for a in A:
    if a["resn"]!="2FP" and a["name"] in BB: continue
    if a["resn"]!="2FP" and a["name"]=="CA":
        cb=[b for b in A if b["resi"]==a["resi"] and b["name"]=="CB"][0]
        h=dict(a); h.update(name="HB1",el="H",xyz=add(cb["xyz"],mul(norm(sub(a["xyz"],cb["xyz"])),1.09)))
        out.append(h); continue
    b=dict(a)
    if b["resn"]=="2FP": b["resi"]=700
    out.append(b)
order=["ASP","GLU","LYS","SER","ARG","2FP"]
out.sort(key=lambda a:(order.index(a["resn"]),a["resi"]))
P=lambda r,n: out[find(out,r,n)]["xyz"]
c2,c1,c3,nz,ce=P(700,"C2"),P(700,"C1"),P(700,"C3"),P(229,"NZ"),P(229,"CE")
u=lambda p: norm(sub(p,c2))
# C2 di 1ZAI datar (sp2): arah O2 = normal bidang C1-C3-NZ (sisi Glu187) + sedikit
# menjauhi rata-rata ketiga tetangga -> geometri tetrahedral
def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
nrm=norm(cross(sub(c1,c2),sub(c3,c2)))
glu=[a["xyz"] for a in out if a["resi"]==187 and a["name"] in ("OE1","OE2")]
gc=mul(add(glu[0],glu[1]),0.5)
if sum(x*y for x,y in zip(nrm,sub(gc,c2)))<0: nrm=mul(nrm,-1)
# Sisi menghadap Glu187 terhalang O4-H (O4...O2 1,99 A) -> pakai sisi sebaliknya (kosong)
nrm=mul(nrm,-1)
back=norm(mul(add(add(u(c1),u(c3)),u(nz)),-1)) if dist(add(add(u(c1),u(c3)),u(nz)),[0,0,0])>0.05 else [0,0,0]
dO=norm(add(nrm,mul(back,0.33)))
o2=add(c2,mul(dO,1.42))
# HO2: tetrahedral pada O2, menjauhi NZ
w=norm(sub(o2,c2)); away=norm(sub(o2,nz))
dH=norm(add(mul(w,0.33),mul(norm(sub(away,mul(w,sum(x*y for x,y in zip(away,w))))),0.94)))
ho2=add(o2,mul(dH,0.97))
# HZ1 pada NZ (bidang CE-NZ-C2, arah berlawanan)
dN=norm(mul(add(norm(sub(ce,nz)),norm(sub(c2,nz))),-1))
hz1=add(nz,mul(dN,1.01))
ref=out[find(out,700,"C2")]
def mk(name,resn,resi,el,xyz,rec): return dict(rec=rec,name=name,resn=resn,chain="A",resi=resi,xyz=xyz,el=el)
# sisipkan: setelah HE3 Lys229 -> HZ1 lalu baris "HZ2/HO2"
iLys=max(i for i,a in enumerate(out) if a["resi"]==229)
out.insert(iLys+1,mk("HZ1","LYS",229,"H",hz1,"ATOM  "))
out.insert(iLys+2,mk("HO2","2FP",700,"H",ho2,"HETATM"))   # di R: LYS229 HZ2
iC2=find(out,700,"C2"); out.insert(iC2+1,mk("O2","2FP",700,"O",o2,"HETATM"))
# Glu187 dibiarkan COO- (-1): pada pose 1ZAI Glu187 menerima ikatan H dari O4-H
# (St-Jean 2005), sedangkan O2 berada di sisi lain C2 (M-CSA step 1: Glu187 hanya
# ikatan H/elektrostatik). Versi COOH memberi bentrok H...H dengan HO4 (1,56 A).
oe="(tidak diprotonasi)"
# fosfat P1: H pada O non-jembatan terdekat C2
p1=P(700,"P1"); oP=min(["O11","O12","O13"],key=lambda n: dist(P(700,n),c2))
po=P(700,oP); dP=norm(add(norm(sub(po,p1)),mul(norm(sub(po,c2)),0.7)))
out.append(mk("H"+oP,"2FP",700,"H",add(po,mul(dP,0.97)),"HETATM"))
for a in out: a["chain"]="A"
for a in out: a["rec"]="HETATM" if a["resn"]=="2FP" else "ATOM  "
write_pdb(out,"02_Minggu2_Struktur/I0_awal_templat1ZAI.pdb","K10 I0 awal: karbinolamina dari templat pose 1ZAI (O2 ditambahkan), sebelum relaksasi")
write_xyz(out,"02_Minggu2_Struktur/relaksasi_I/I0.xyz","I0")
print(len(out),"atom; Glu187 H pada",oe,"; fosfat P1 H pada",oP)
for i,a in enumerate(out):
    if a["name"] in ("HB1","CB","P1","P6","NZ","C2","O2","HO2","HZ1") : print(i,a["resn"],a["resi"],a["name"])
# cek benturan atom berat antar residu
heavy=[i for i,a in enumerate(out) if a["el"]!="H"]
for x in range(len(heavy)):
    for y in range(x+1,len(heavy)):
        i,j=heavy[x],heavy[y]
        if out[i]["resi"]!=out[j]["resi"] and dist(out[i]["xyz"],out[j]["xyz"])<2.6 and not {out[i]["name"],out[j]["name"]}=={"NZ","C2"}:
            print("  kontak dekat:",out[i]["resn"],out[i]["resi"],out[i]["name"],"-",out[j]["resn"],out[j]["resi"],out[j]["name"],"%.2f"%dist(out[i]["xyz"],out[j]["xyz"]))
