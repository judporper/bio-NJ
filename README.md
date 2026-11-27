# Práctica A: reconstrucción filogenética con Neighbor-Joining

Árbol filogenético del gen mitocondrial **COX1** de cinco primates (humano, chimpancé, gorila, orangután y gibón) construido con una implementación propia de **Neighbor-Joining (NJ)** y comparado con el árbol **UPGMA** del código proporcionado.

## Estructura

| Ruta | Origen | Qué hace |
|---|---|---|
| `proporcionado/procesar_datos.py` | Proporcionado | Extrae y valida COX1 de los GenBank, alinea, calcula distancias p y construye UPGMA |
| `proporcionado/generar_animacion.py` | Proporcionado | Genera el GIF y la imagen del árbol UPGMA en `proporcionado/imagenes/` |
| `proporcionado/genbank/` | Proporcionado | Los cinco registros GenBank de entrada |
| `nj/neighbor_joining.py` | **Propio** | Lectura y validación de la matriz y algoritmo NJ |
| `ejecutar_nj.py` | **Propio** | Aplica NJ a `distancias.csv` y exporta Newick, registro de iteraciones y figura |
| `comparar.py` | **Propio** | Contrasta con Biopython (`DistanceTreeConstructor.nj`) y compara con UPGMA |
| `tests/test_neighbor_joining.py` | **Propio** | Pruebas con matrices de resultado conocido y casos de matriz no válida |
| `resultados/` | Generado | Salidas de los scripts propios |

## Instalación

```bash
pip install -r requirements.txt
```

Probado con Python 3.13 (Linux) y Python 3.14 (Windows), Biopython 1.88, matplotlib 3.11, NumPy 2.5, Pillow 12.3 y pytest 9.

## Uso

Ejecutar en este orden **desde la raíz del proyecto** (la carpeta que contiene este README). Si se ejecuta desde otra carpeta, Python no encuentra el paquete `nj`:

```bash
# 1. Código proporcionado: genera distancias.csv, arbol-upgma.nwk y resultados.json
python proporcionado/procesar_datos.py
python proporcionado/generar_animacion.py      # opcional: GIF de UPGMA

# 2. NJ propio sobre la matriz de distancias p
python ejecutar_nj.py                          # o: python ejecutar_nj.py otra_matriz.csv

# 3. Verificación y comparación
python -m pytest -v
python comparar.py
```

> **Windows:** si `python` responde *"Python was not found"*, ese comando está abriendo el atajo de la Microsoft Store. Usa `py` en su lugar (por ejemplo, `py -m pip install -r requirements.txt` y `py ejecutar_nj.py`), o desactiva los alias `python.exe` y `python3.exe` en *Configuración → Aplicaciones → Configuración avanzada de aplicaciones → Alias de ejecución de aplicaciones*.

`ejecutar_nj.py` usa por defecto `proporcionado/distancias.csv`. Acepta cualquier CSV con el mismo formato: primera fila y primera columna con los nombres de los taxones.

## Qué hace la implementación NJ

En cada iteración, con *n* nodos activos:

1. Calcula *r(i)*, la suma de distancias de cada nodo a los demás.
2. Construye la matriz **Q(i,j) = (n − 2)·d(i,j) − r(i) − r(j)** y elige el par con Q mínimo. Si hay empate, dentro de una tolerancia de 1e-9, elige el primer par en orden alfabético, para que el resultado sea reproducible.
3. Calcula las dos ramas nuevas: **L(i,U) = d(i,j)/2 + [r(i) − r(j)] / [2(n − 2)]** y **L(j,U) = d(i,j) − L(i,U)**.
4. Actualiza las distancias al nuevo nodo: **d(U,k) = [d(i,k) + d(j,k) − d(i,j)] / 2**.
5. Cuando quedan tres nodos, los une a un nodo central (unión final).

Antes de empezar, comprueba que la matriz es cuadrada, simétrica, con diagonal nula y sin distancias negativas, con una tolerancia de 1e-9. Si falla alguna condición, lanza `MatrizNoValida` indicando la celda.

El resultado es un **árbol no enraizado**. NJ no da raíz por sí solo; para dibujarlo se parte del nodo central.

## Salidas (`resultados/`)

| Archivo | Contenido |
|---|---|
| `arbol-nj.nwk` | Árbol NJ en formato Newick |
| `iteraciones-nj.txt` | Registro completo: matriz de distancias, r(i), matriz Q, par elegido, empates, ramas y distancias nuevas de cada paso, y ajuste final |
| `iteraciones-nj.csv` | Resumen de cada iteración |
| `resultados-nj.json` | Todo lo anterior en JSON |
| `arbol-nj.png` | Figura del árbol NJ |
| `comparacion.txt` | Resumen del contraste con Biopython y de la comparación con UPGMA |
| `comparacion-biopython.csv` | Ramas propias frente a las de Biopython |
| `comparacion-upgma.csv` | Distancias en cada árbol frente a la distancia p, y ramas de UPGMA y NJ |
| `nj-vs-upgma.png` | Los dos árboles lado a lado |
| `pruebas.txt` | Salida de `pytest -v` |

## Bibliotecas

- **Biopython**: lectura de GenBank y alineamiento (código proporcionado), lectura y dibujo de árboles (`Bio.Phylo`) y árbol de referencia `DistanceTreeConstructor.nj`, que se usa **solo para contrastar**. El algoritmo NJ es propio y no llama a ninguna función de biblioteca que lo implemente.
- **matplotlib**: figuras.
- **NumPy** y **Pillow**: solo en `generar_animacion.py`, el código proporcionado.
- **pytest**: pruebas.
- Biblioteca estándar (`csv`, `json`, `itertools`, `dataclasses`, `pathlib`): lectura de la matriz y exportación de resultados.

## Resultado con COX1

```
(Homo_sapiens:0.044990272,Pan_troglodytes:0.041909858,(Gorilla_gorilla:0.052285992,(Hylobates_lar:0.078145266,Pongo_pygmaeus:0.074902724):0.019049935):0.008998054);
```

Tiene la misma topología sin raíz que el árbol UPGMA, con las biparticiones {humano, chimpancé} y {orangután, gibón}, y coincide con Biopython con diferencias inferiores a 1e-9. Los detalles están en el informe.