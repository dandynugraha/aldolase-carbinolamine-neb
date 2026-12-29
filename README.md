# Aldolase: Lys229 attack on FBP (cluster model, xTB NEB-TS)

**3D viewer:** https://dandynugraha.github.io/aldolase-carbinolamine-neb/

This is our group project (K10) for *BIF2212 Fundamentals of Molecular Mechanisms* at IPB University, 2026. We modelled the first step of class I aldolase catalysis: NZ of Lys229 attacks C2 of open-chain fructose-1,6-bisphosphate, and one proton then moves from NZ to O2, giving a carbinolamine.

- **Structures:** rabbit muscle aldolase, [6ALD](https://www.rcsb.org/structure/6ALD) as the protein, with the substrate and Lys229 pose taken from [1ZAI](https://www.rcsb.org/structure/1ZAI)
- **Model:** a 95-atom cluster (Asp33, Glu187, Lys229, Ser271, Ser300, Arg303 and the substrate). Total charge −4, singlet, 14 anchored atoms
- **Method:** ORCA 6.1.1, GFN2-xTB with ALPB(water). Optimisation, NEB-TS and numerical frequencies

## Result

| State | E vs R (kcal/mol) | NZ–C2 (Å) | Note |
|---|---|---|---|
| R | 0.0 | 2.92 | carbonyl, no bond yet |
| TS a | +1.1 | 2.42 | imaginary mode −107 cm⁻¹ (NZ → C2) |
| Z | −13.7 | 1.59 | zwitterion NZ⁺–C2, O2⁻ |
| TS b | +6.5 | 1.51 | imaginary mode −1521 cm⁻¹ (H moves) |
| I | −23.4 | 1.45 | carbinolamine |

A direct R → I NEB did not converge after 242 iterations, so we split the reaction into two steps. In this model the proton transfer (step b, 20.3 kcal/mol from Z) is the slow step.

**Limits:** xTB energies are only qualitative. The model has no explicit water, so a water-assisted proton relay was not tested. 6ALD is the K146A mutant. Small imaginary modes (below 52 cm⁻¹) remain at the cut ends of the cluster.

## Files

```
index.html               3D viewer (3Dmol.js), served by GitHub Pages
structures/pdb/          6ALD.cif, 1ZAI.cif
structures/cluster/      R, TS_a, Z, TS_b, I (.xyz) and both NEB-TS paths (multi-frame .xyz)
orca/                    ORCA inputs: opt Z, opt I, NEB-TS a/b, freq TS a/b
scripts/                 cluster building, input writing, geometry and NEB checks, energy profile
figures/                 energy profile, R vs I
poster/                  poster (PDF and JPG)
```

## Team

Firman Jun Fachri, Muhammad Dandy Nugraha, Husna Sofia, Renata Keyla M. N.
Supervisor: Dr. Luthfan Irfana.
