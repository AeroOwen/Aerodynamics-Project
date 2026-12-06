# Aerodynamics Project

MATLAB implementation of the Discrete Vortex Method (DVM) for standard and reflexed NACA five-digit mean lines with an optional plain flap and balance tab.

## Run in MATLAB

Run these scripts from the project directory. Output files go in `resultados/`.

| Script | Analysis | Output files |
| --- | --- | --- |
| `main.m` | Example with a 10° flap deflection | `main_geometria.png`, `main_distribuciones.png` |
| `apartado1_convergencia.m` | Clean NACA 23012 at 4°, compared with thin-airfoil theory and a 2048-panel DVM reference | `apartado1_convergencia.png`, `apartado1_convergencia.csv` |
| `apartado1_Analisis_N.m` | Mesh selection by stall-speed and hinge-moment sensitivity, flap hinge moment versus theory, and comparison with experiment | `N_elegido.mat`, `apartado1b_eleccion_N.png`, `apartado1b_charnela.png`, `apartado1b_charnela.csv`, `apartado1b_experimental.csv` |
| `apartado2_helio.m` | Tab effects on lift and hinge loads at fixed angle of attack and in level flight | PNG and CSV files for each of `apartado2_coeficientes`, `apartado2_diferencias`, `apartado2_momento_alfa`, and `apartado2_momento_nivel` |

Part 2 uses the mesh saved by `apartado1_Analisis_N.m` or defaults to 64 panels with a warning. The Helio H-295 model uses NACA 23012 along the span, 1542 kgf at maximum takeoff weight, a 21.5 m² wing, and ISA sea-level density (1.225 kg/m³). The published span is 39 ft (11.89 m), giving a mean chord of about 1.81 m from `c = S/b`. The flap and tab are 25% and 5% of that chord. With the spring law `eta_t = -0.5*eta_f`, the tab moves from 0° to −10° as the flap moves from 0° to 20°. The level-flight calculation uses section lift as wing lift, solves the trim angle with `fzero` on the DVM at 90–120 km/h, and flags trim angles outside the estimated 8–16° range. [Helio HT-295 owner’s manual](https://www.manualslib.com/manual/827192/Helio-Ht-295.html?page=4)

## Solver

```matlab
[CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, N, xh_c, eta_f_deg, xt_c, eta_t_deg);
```

Use the three-digit mean-line prefix `LPQ`, such as `230` for NACA 23012. Standard lines use `Q=0` and `P=1…5`. Reflexed lines use `Q=1` and `P=2…5`. The constants in `naca5_linea_media.m` come from [NASA TM-4741](https://ntrs.nasa.gov/api/citations/19970008124/downloads/19970008124.pdf).

`xh_c` and `xt_c` are hinge positions in `[0,1]`, measured from the leading edge. Both default to 1 (inactive). If both hinges are active, require `xh_c < xt_c`. Angles are in degrees. Deflections default to zero, and positive deflection moves the trailing edge down. The tab hinge moves with the flap. `N` is the total panel count, with cosine spacing and at least one panel per segment.

`CL` is the lift coefficient and `CMLE` is the pitching moment coefficient about the leading edge. `CH` and `geo.CH_tab` reference the square of the corresponding flap or tab chord. Moments are positive nose-up, with lever arms projected along the freestream. `geo` includes the mesh, circulation, pressure jump, and per-panel lift coefficient `geo.dCL`.
