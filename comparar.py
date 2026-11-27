"""Verificación y comparación del árbol NJ propio.

1. Contraste con la implementación de referencia de Biopython
   (DistanceTreeConstructor.nj), con la matriz de COX1 y con la matriz de prueba
   de 5 taxones: topología (biparticiones) y longitudes de rama.
2. Comparación con el árbol UPGMA del script proporcionado, con las mismas
   distancias: agrupaciones, topología, longitudes, raíz y ajuste a la matriz.

Uso:  python comparar.py      (ejecutar antes ejecutar_nj.py)
Salidas en resultados/: comparacion-biopython.csv, comparacion-upgma.csv,
                        comparacion.txt, nj-vs-upgma.png
"""
import csv
import io
from itertools import combinations
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from nj.neighbor_joining import leer_matriz_csv, neighbor_joining

RAIZ = Path(__file__).resolve().parent
SALIDA = RAIZ / "resultados"
SALIDA.mkdir(exist_ok=True)


# ---------------------------------------------------------------------------
# Utilidades sobre árboles de Bio.Phylo (sirven para cualquier Newick)
# ---------------------------------------------------------------------------
def nombre(clado):
    return clado.name.replace("_", " ")


def splits_con_longitud(arbol):
    """Biparticiones no triviales del árbol sin raíz y longitud de la rama que
    las define. Si la raíz es binaria, sus dos ramas forman una sola arista del
    árbol sin raíz y se suman."""
    hojas = frozenset(nombre(t) for t in arbol.get_terminals())
    ref = min(hojas)
    res = {}
    for clado in arbol.find_clades():
        if clado is arbol.root or clado.is_terminal():
            continue
        lado = frozenset(nombre(t) for t in clado.get_terminals())
        if not 1 < len(lado) < len(hojas) - 1:
            continue
        clave = hojas - lado if ref in lado else lado
        res[clave] = res.get(clave, 0.0) + (clado.branch_length or 0.0)
    return res


def ramas_terminales(arbol):
    """Longitud de cada rama terminal vista como árbol sin raíz: si la raíz es
    binaria y uno de sus hijos es una hoja, las dos ramas de la raíz forman una
    sola arista y se suman a esa hoja."""
    res = {nombre(t): t.branch_length or 0.0 for t in arbol.get_terminals()}
    hijos = arbol.root.clades
    if len(hijos) == 2:
        for h, otro in (hijos, hijos[::-1]):
            if h.is_terminal():
                res[nombre(h)] += otro.branch_length or 0.0
                break
    return res


def distancias_patristicas(arbol, nombres):
    return {(a, b): arbol.distance(a.replace(" ", "_"), b.replace(" ", "_"))
            for a, b in combinations(nombres, 2)}


def arbol_biopython_nj(nombres, matriz):
    triangular = [[matriz[i][j] for j in range(i + 1)] for i in range(len(nombres))]
    dm = DistanceMatrix([n.replace(" ", "_") for n in nombres], triangular)
    return DistanceTreeConstructor().nj(dm)


def fmt_split(s):
    return "{" + ", ".join(sorted(s)) + "}"


# ---------------------------------------------------------------------------
def comparar_con_biopython(etiqueta, nombres, matriz, lineas, filas_csv):
    propio = Phylo.read(io.StringIO(neighbor_joining(nombres, matriz).newick), "newick")
    ref = arbol_biopython_nj(nombres, matriz)
    sp, sr = splits_con_longitud(propio), splits_con_longitud(ref)
    tp, tr = ramas_terminales(propio), ramas_terminales(ref)
    misma_topologia = set(sp) == set(sr)
    dif_max = max([abs(tp[h] - tr[h]) for h in tp] + [abs(sp[s] - sr[s]) for s in sp if s in sr])
    lineas += [f"--- {etiqueta} ---",
               f"Newick propio:     {propio.format('newick').strip()}",
               f"Newick Biopython:  {ref.format('newick').strip()}",
               f"Misma topología (biparticiones): {'sí' if misma_topologia else 'NO'}",
               f"Máxima diferencia en longitudes de rama: {dif_max:.2e}", ""]
    for h in nombres:
        filas_csv.append([etiqueta, "terminal", h, f"{tp[h]:.9f}", f"{tr[h]:.9f}",
                          f"{tp[h] - tr[h]:+.2e}"])
    for s in sorted(sp, key=len):
        filas_csv.append([etiqueta, "interna", fmt_split(s), f"{sp[s]:.9f}",
                          f"{sr.get(s, float('nan')):.9f}",
                          f"{sp[s] - sr.get(s, float('nan')):+.2e}"])
    return misma_topologia, dif_max


def main():
    lineas = ["=== 1. Contraste con Biopython (DistanceTreeConstructor.nj) ===", ""]
    filas_bio = []
    nombres, matriz = leer_matriz_csv(RAIZ / "proporcionado" / "distancias.csv")
    comparar_con_biopython("COX1", nombres, matriz, lineas, filas_bio)
    prueba = [[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7],
              [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]]
    comparar_con_biopython("Prueba 5 taxones", list("abcde"), prueba, lineas, filas_bio)
    with (SALIDA / "comparacion-biopython.csv").open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["matriz", "tipo_rama", "rama", "propio", "biopython", "diferencia"])
        w.writerows(filas_bio)

    # ------------------------------------------------------------------ UPGMA
    nj = Phylo.read(SALIDA / "arbol-nj.nwk", "newick")
    up = Phylo.read(RAIZ / "proporcionado" / "arbol-upgma.nwk", "newick")
    s_nj, s_up = splits_con_longitud(nj), splits_con_longitud(up)
    clados_up = [sorted(nombre(t) for t in c.get_terminals())
                 for c in up.find_clades() if not c.is_terminal() and c is not up.root]
    prof = {nombre(t): up.distance(up.root, t) for t in up.get_terminals()}
    d_nj, d_up = distancias_patristicas(nj, nombres), distancias_patristicas(up, nombres)
    dp = {(a, b): matriz[i][j] for (i, a), (j, b) in combinations(enumerate(nombres), 2)}
    sse = lambda dt: sum((dt[k] - dp[k]) ** 2 for k in dp)
    maxe = lambda dt: max(abs(dt[k] - dp[k]) for k in dp)

    lineas += ["=== 2. Comparación NJ – UPGMA (mismas distancias p) ===", "",
               f"Newick UPGMA: {up.format('newick').strip()}",
               f"Newick NJ:    {nj.format('newick').strip()}", "",
               "Clados del árbol UPGMA enraizado: " + "; ".join("(" + ", ".join(c) + ")" for c in clados_up),
               "Biparticiones UPGMA (sin raíz): " + "; ".join(fmt_split(s) for s in s_up),
               "Biparticiones NJ:               " + "; ".join(fmt_split(s) for s in s_nj),
               f"Misma topología sin raíz: {'sí' if set(s_up) == set(s_nj) else 'NO'}", "",
               "Profundidad raíz–hoja en UPGMA: " + "; ".join(f"{k} = {v:.6f}" for k, v in prof.items()),
               f"  (diferencia máxima {max(prof.values()) - min(prof.values()):.1e}: árbol ultramétrico)", "",
               f"Longitud total: UPGMA = {up.total_branch_length():.6f}; NJ = {nj.total_branch_length():.6f}",
               f"Ajuste a la matriz p (suma de cuadrados): UPGMA = {sse(d_up):.3e}; NJ = {sse(d_nj):.3e}",
               f"Error máximo |d_árbol - d_p|:            UPGMA = {maxe(d_up):.6f}; NJ = {maxe(d_nj):.6f}"]

    with (SALIDA / "comparacion-upgma.csv").open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["par", "distancia_p", "distancia_arbol_upgma", "distancia_arbol_nj",
                    "error_upgma", "error_nj"])
        for k in dp:
            w.writerow([f"{k[0]} - {k[1]}", f"{dp[k]:.6f}", f"{d_up[k]:.6f}", f"{d_nj[k]:.6f}",
                        f"{d_up[k] - dp[k]:+.6f}", f"{d_nj[k] - dp[k]:+.6f}"])
        w.writerow([])
        w.writerow(["rama", "", "upgma", "nj"])
        tu, tn = ramas_terminales(up), ramas_terminales(nj)
        for hname in nombres:
            w.writerow([hname, "", f"{tu[hname]:.6f}", f"{tn[hname]:.6f}"])
        for s in sorted(set(s_up) | set(s_nj), key=len):
            w.writerow([fmt_split(s), "", f"{s_up.get(s, float('nan')):.6f}",
                        f"{s_nj.get(s, float('nan')):.6f}"])

    # ---------------------------------------------------------------- figura
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.3))
    for ax, arbol, titulo in [
            (axs[0], up, "A) UPGMA (enraizado, ultramétrico)"),
            (axs[1], nj, "B) Neighbor-Joining (no enraizado)")]:
        Phylo.draw(arbol, axes=ax, do_show=False,
                   label_func=lambda c: c.name.replace("_", " ") if c.is_terminal() else "",
                   branch_labels=lambda c: f"{c.branch_length:.4f}" if c.branch_length else "")
        ax.set_title(titulo, loc="left")
        ax.set_xlabel("distancia p")
        ax.set_ylabel("")
        ax.set_yticks([])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(SALIDA / "nj-vs-upgma.png", dpi=170)

    (SALIDA / "comparacion.txt").write_text("\n".join(lineas) + "\n", encoding="utf-8")
    print("\n".join(lineas))


if __name__ == "__main__":
    main()
