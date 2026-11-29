# Aerodynamics Project

MATLAB implementation of the Discrete Vortex Method (DVM) for standard and reflexed NACA five-digit mean lines with an optional flap and tab.

## Run in MATLAB

From the project directory, run these commands in a shell.

```sh
/Applications/MATLAB_R2026a.app/bin/matlab -batch "main"
/Applications/MATLAB_R2026a.app/bin/matlab -batch "apartado1_convergencia"
```

- `main.m` runs the NACA 230 mean line at 4° with 64 panels, a 25%-chord flap deflected 10°, and no tab. It prints the loads and saves `main_geometria.png` and `main_distribuciones.png` in `resultados/`.
- `apartado1_convergencia.m` compares the clean NACA 230 mean line at 4° with thin-airfoil theory and a 2048-panel DVM reference. It saves `apartado1_convergencia.png` and `apartado1_convergencia.csv` in `resultados/`.
- `naca5_linea_media.m` supplies the mean-line geometry and slope. The reflex constants come from [NASA TM-4741](https://ntrs.nasa.gov/api/citations/19970008124/downloads/19970008124.pdf).

## Solver

```matlab
[CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, M, cf_c, eta_f_deg, ct_c, eta_t_deg);
```

Use the three-digit mean-line prefix `LPQ`, such as `230` for NACA 23012. Standard lines use `Q=0` and `P=1…5`. Reflexed lines use `Q=1` and `P=2…5`. Angles are in degrees, with positive deflection moving the trailing edge down. Chord fractions are in `[0,1]`. Optional arguments default to zero, and the tab chord must be at most the flap chord when both are active.

`M` is the total panel count, with at least one panel per segment. Each active hinge is a node, and each segment uses cosine spacing. The tab hinge moves with the flap.

`CL` is the lift coefficient. `CMLE` is the pitching moment coefficient about the leading edge. `CH` and `geo.CH_tab` are hinge moment coefficients normalized by the square of their respective chord fractions. Moments are positive nose-up, with lever arms projected along the freestream. `geo` also contains the mesh, circulation, and pressure jump.
