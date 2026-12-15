# D2B_Analysis

Análisis y reporte de screenings de **Petasis borono-Mannich** en placa:
un azúcar constante × N aminas × N reactivos de boro.

El pipeline va del Excel de diseño al informe HTML sin pasos manuales.

## Uso

```bash
.venv/Scripts/python.exe scripts/01_prepare.py                      # Excel -> tablas + productos esperados
.venv/Scripts/python.exe scripts/02_analyze.py --simulate           # prueba con datos sintéticos
.venv/Scripts/python.exe scripts/02_analyze.py --peaks data/lcms/P001_peaks.csv
```

El informe queda en `reports/informe.html` y las figuras sueltas en
`reports/figuras/`.

## Qué hace cada paso

**`01_prepare.py`** lee el Excel de diseño y produce:

| Fichero | Contenido |
|---|---|
| `data/processed/reagents.csv` | reactivos + descriptores RDKit (clogP, TPSA, clase de amina, clase del grupo migrante, sustitución orto, recuento EWG/EDG, cromóforo UV) |
| `data/processed/plate_map_long.csv` | un **componente** por fila: `plate, well, reaction, role, reagent` |
| `data/processed/wells.csv` | un pocillo por fila: precipitado, borde, cuadrante |
| `data/processed/reactions.csv` | producto esperado por pocillo: SMILES, fórmula, MW y m/z candidatos |
| `data/lcms/TEMPLATE_peaks.csv` | plantilla vacía para volcar los picos del LC-MS |

El producto se construye con RDKit uniendo fragmentos (no con SMARTS de
reacción), de modo que funciona igual con ácidos borónicos y con ésteres
de pinacol, donde el boro forma parte de un ciclo. Se calculan además las
masas de las variantes `-H2O` y `-2H2O` por si el aducto cicla sobre el
azúcar.

**`02_analyze.py`** asigna cada pico a una especie por masa, etiqueta los
dos diastereómeros por orden de tiempo de retención, normaliza, ajusta el
modelo aditivo, corre el QC y genera las figuras y el informe.

## El esquema que hay que rellenar

Lo único que hay que producir desde el software del LC-MS es un CSV con
**una fila por pico**:

```
plate_id, well, reaction_id, peak_id, rt_min, area_uv, wavelength_nm, mz_observed
```

- `reaction_id` es opcional (por defecto `R1`). Al meter varias reacciones
  por pocillo, basta con rellenarlo: nada aguas abajo cambia.
- `mz_observed` es opcional; sin él no hay asignación automática por masa.
- Los dos diastereómeros son dos filas con la misma especie asignada.

Cuando tengas el export real del equipo, lo único que hay que escribir es
una función que lo traduzca a estas columnas.

## Sobre el readout UV

El azúcar no es UV-activo, así que el `%área` **no es balance de materia**:
descansa en el cromóforo que aporta el reactivo de boro.

- Comparar pocillos de **la misma columna** (mismo borónico) es sólido.
- Comparar **entre** borónicos distintos arrastra el coeficiente de
  extinción de cada uno.
- En los alquenilborónicos (`B01`, `B03`, `B10`) el cromóforo *cambia* al
  reaccionar, porque se pierde la conjugación B–C=C. El informe los marca.
- La **dr** es la magnitud más fiable de todo el análisis: los dos
  diastereómeros comparten cromóforo y coeficiente de extinción, así que
  el cociente de áreas es un cociente molar real.

## Crecer a más pocillos y más reacciones por pocillo

Está contemplado desde el diseño:

- `plates.py` conoce 6, 24, 48, 96, 384 y 1536 pocillos y deduce el
  formato de los identificadores. Nada más del código hardcodea 8×12.
- `plate_map_long.csv` guarda **un componente por fila**, no una matriz,
  así que un pocillo puede tener 2 o 7 componentes y varias reacciones.
- `reaction_id` separa reacciones dentro de un mismo pocillo en todo el
  recorrido: enumeración, asignación de picos, resultados y figuras.
- Los roles salen de los títulos del Excel (`ROLE_PATTERNS` en
  `layout.py`): añadir un bloque `Catalyst` o `Additive` no requiere tocar
  el parser.

## Limitación del diseño actual

Fila = amina y columna = borónico, sin aleatorizar y sin controles. Una
deriva posicional es por tanto **indistinguible** de un efecto real del
reactivo. Para placas futuras: aleatorizar las posiciones, o repetir unas
pocas combinaciones en sitios distintos como réplicas internas. En 384
pocillos cabe de sobra.

## Entorno

```bash
py -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
```
