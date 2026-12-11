# Actividad Evaluable 1 · Aerodinámica (Grupo 21, GrEVA)

Código MATLAB del Método de Torbellinos Discretos (DVM) para líneas medias NACA de 5 dígitos con flap simple y tab de compensación. Con estos scripts se generan todas las tablas y figuras del informe.

El informe está en la carpeta [`informe/`](informe/):

- `HW1_Bescós_Castillo_Igual_Owen_Riu__8pag_con_apendice_recortado.docx`: versión entregada (8 páginas, apéndice recortado).
- `HW1_Bescós_Castillo_Igual_Owen_Riu_apendice_completo.docx`: la misma versión con el código completo en el apéndice.

## Requisitos

- MATLAB R2020a o posterior. Solo se usan funciones básicas (`integral`, `fzero`, `writetable`, `exportgraphics`, `tiledlayout`), sin toolboxes.
- No funciona en GNU Octave, que no tiene `exportgraphics`, `tiledlayout` ni `writetable`.

## Cómo ejecutarlo

1. Descargue el repositorio: botón verde **Code → Download ZIP** en GitHub, y descomprímalo.
2. En MATLAB, elija como *Current Folder* la carpeta descomprimida, la que contiene `dvm.m`. Los scripts llaman a `dvm.m` y `naca5_linea_media.m` desde esa carpeta y guardan los resultados en `resultados/`, que se crea automáticamente.
3. Ejecute los scripts **en este orden**:

```matlab
apartado1_convergencia   % Apartado 1.1
apartado1_Analisis_N     % Apartados 1.2–1.4; guarda resultados/N_elegido.mat
apartado2_helio          % Apartado 2; lee N_elegido.mat
```

El orden importa: `apartado2_helio.m` toma el número de paneles de `resultados/N_elegido.mat`, que crea `apartado1_Analisis_N.m`. Si ese archivo no existe, usa N = 64 (el valor elegido en el informe) y muestra un aviso.

Cada script empieza con `clear` y `close all`, y muestra sus resultados en la ventana de comandos y en figuras. Además, guarda las figuras (PNG) y las tablas (CSV) en `resultados/`.

## Qué reproduce cada script

| Script | Apartado del informe | Archivos en `resultados/` |
| --- | --- | --- |
| `apartado1_convergencia.m` | 1.1 Convergencia de malla y validación frente a la TAT (NACA 23012, α = 4º, N = 8–256 y referencia N = 2048): Tabla 1 y Figura 1 | `apartado1_convergencia.png`, `apartado1_convergencia.csv` |
| `apartado1_Analisis_N.m` | 1.2 Elección del número de paneles (Figura 2) · 1.3 Ch frente a ηf, DVM y TAT (Figura 3) · 1.4 Comparación con datos experimentales (Tabla 2) | `apartado1b_eleccion_N.png`, `N_elegido.mat`, `apartado1b_charnela.png`, `apartado1b_charnela.csv`, `apartado1b_experimental.csv` |
| `apartado2_helio.m` | 2. Sistema de compensación del flap del Helio 295: Cl y Ch con y sin tab (Figura 4), efecto del tab (Figura 5, Tablas 3 y 4) | `apartado2_coeficientes`, `apartado2_diferencias`, `apartado2_momento_alfa`, `apartado2_momento_nivel` (`.png` y `.csv` de cada uno) |
| `main.m` | No forma parte del informe: ejemplo de uso del solver con el flap deflectado 10º | `main_geometria.png`, `main_distribuciones.png` |

`apartado2_helio.m` también calcula el ángulo de ataque de vuelo horizontal a 90–120 km/h (`apartado2_momento_nivel`). Esto apoya el párrafo «Validez» del apartado 2.3.

## Datos usados

- **Perfil:** NACA 23012, línea media 230 (m = 0.2025, k1 = 15.957, NASA TM-4741).
- **Helio 295:** W = 1542 kgf, S = 21.5 m², b = 11.89 m, c = S/b = 1.81 m, nivel del mar (ρ = 1.225 kg/m³), V = 90–120 km/h.
- **Flap y tab:** cf/c = 0.25 (charnela en x/c = 0.75), ct/c = 0.05 (charnela en x/c = 0.95).
- **Ley del tab:** ηt = −ηf/2. α = 8–16º y ηf = 5, 10, 15 y 20º.

Las fuentes están en la bibliografía del informe.

## Archivos

| Archivo | Contenido |
| --- | --- |
| `dvm.m` | Solver DVM: discretización, deflexión de flap y tab, sistema de ecuaciones y cargas |
| `naca5_linea_media.m` | Línea media NACA de 5 dígitos, z(x) y dz/dx, series estándar y reflex |
| `apartado1_convergencia.m`, `apartado1_Analisis_N.m`, `apartado2_helio.m` | Scripts de cada apartado (ver tabla anterior) |
| `main.m` | Ejemplo de uso |
| `informe/` | Informe en Word |

## Uso del solver

```matlab
[CL, CMLE, CH, geo] = dvm(designacio, alfa_deg, N, xh_c, eta_f_deg, xt_c, eta_t_deg);

% Ejemplo: NACA 23012, α = 12º, 64 paneles, flap al 25 % deflectado 20º, tab al 5 % a −10º
[CL, CMLE, CH] = dvm(230, 12, 64, 0.75, 20, 0.95, -10);
```

- **`designacio`:** los tres primeros dígitos (LPQ) del perfil, por ejemplo `230` para el NACA 23012. La serie estándar usa Q = 0 y P = 1…5; la reflex, Q = 1 y P = 2…5.
- **`xh_c`, `xt_c`:** **posiciones de las charnelas** del flap y del tab (x/c desde el borde de ataque), no cuerdas. Por defecto valen 1 (sin flap / sin tab). Si las dos están activas, debe cumplirse `xh_c < xt_c`.
- **Ángulos:** en grados. Las deflexiones son positivas con el borde de salida hacia abajo, y la charnela del tab gira con el flap.
- **`N`:** número total de paneles. Usa distribución coseno, con al menos un panel por tramo.
- **Salidas:**
  - `CL` es el coeficiente de sustentación y `CMLE` el de momento respecto al borde de ataque (positivo encabritado).
  - `CH` es el momento de charnela del flap, referido a cf². `geo.CH_tab` es el del tab, referido a ct².
  - `geo` contiene la malla, las circulaciones, el salto de presión y el Cl de cada panel (`geo.dCL`).
