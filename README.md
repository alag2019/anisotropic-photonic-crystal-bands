# Bands of anisotropic photonic crystals

Compute bands of 2D crystals whose rods or background are birefringent, with any in-plane axis direction.

![Output of the example](example.png)

## Background

Filling the holes of a silicon crystal with liquid crystal allows tuning: turning the molecules with a voltage shifts the band edges. The plane-wave method is extended to a permittivity tensor.

## Requirements

- Tested with MATLAB R2024b (24.2) on Windows 11. No toolbox is needed.
- Everything else is in this repository.

## How to run

1. Download this repository and open it as the current folder in MATLAB.
2. Type:

```matlab
test_tool      % checks the installation, prints PASS
run_example    % runs the example and draws the figure
```

Give the principal indices and the angle for rods and background. The example rotates the liquid crystal and tracks the gap.

## Files

| File | Content |
|---|---|
| `bands_anisotropic.m` | 2D photonic crystal whose rods or background are anisotropic. |
| `example.png` | figure made by the example |
| `run_example.m` | example |
| `test_tool.m` | automatic checks |

## Functions: inputs and outputs

```text
[w,kx,ticks] = bands_anisotropic(p)
  BANDS_ANISOTROPIC  2D photonic crystal whose rods or background are anisotropic.
     One principal axis is along the rods (z), so the two polarisations decouple:
     'H' (H parallel to rods) sees the in-plane tensor, 'E' sees only eps_z.
     p.lattice 'square'|'hex', p.r radius/a, p.pol 'H'|'E'
     p.n_rod, p.n_bg  principal indices [nx ny nz] (a scalar means isotropic)
     p.angle_rod, p.angle_bg  in-plane rotation of the principal axes (degrees, 0)
     p.N plane waves with |G| <= N in 2*pi/a (5), p.nbands (6), p.nk per edge (10), p.k optional k list (units 2*pi/a)
     The path only covers one wedge of the zone; anisotropy lowers the symmetry, so
     use p.k to look at the other wedges before claiming a complete gap.
```

## Checks

Exact wave surface of a uniform tilted crystal; isotropic limit; result unchanged when crystal and wave vector turn together.

## Limits

Axes lie in the plane, one uniform direction per material, no loss.

## Origin

- Author: G. Alagappan
- Original codes: 2007-03-20
- Rewritten, documented and tested as a stand-alone tool in December 2026.

## Authors and dates

Author: G. Alagappan. Original codes 2007-03-20; rewritten or packaged in December 2026.

## Please cite

If you use this code in your work, please cite:

- G. Alagappan, X. W. Sun, M. B. Yu, and P. Shum, "Engineering the Band Gap of Two-Dimensional Anisotropic Photonic Crystal", J. Opt. Soc. Am. B 23, 1478 (2006). https://doi.org/10.1364/JOSAB.23.001478
- G. Alagappan, X. W. Sun, M. B. Yu, and P. Shum, "Symmetry Properties of Two-Dimensional Anisotropic Photonic Crystal", J. Opt. Soc. Am. A 23, 2002 (2006). https://doi.org/10.1364/JOSAA.23.002002
- G. Alagappan, X. W. Sun, and H. D. Sun, "Symmetry of the Eigenstates in an Anisotropic Photonic Crystal", Phys. Rev. B 77, 195117 (2008). https://doi.org/10.1103/PhysRevB.77.195117

## Licence

No licence has been chosen yet. Please ask the author before you reuse or redistribute this code.
