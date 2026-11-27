"""Construye el árbol NJ de COX1 a partir de la matriz de distancias p que genera
el script proporcionado (proporcionado/distancias.csv).

Uso:
    python ejecutar_nj.py                         # usa proporcionado/distancias.csv
    python ejecutar_nj.py ruta/a/distancias.csv   # otra matriz con el mismo formato

Salidas en resultados/:
    arbol-nj.nwk          árbol en formato Newick (no enraizado)
    iteraciones-nj.csv    resumen de cada iteración (par elegido, Q mínimo, ramas, distancias nuevas)
    iteraciones-nj.txt    registro completo: matriz de distancias, r(i) y matriz Q de cada paso
    resultados-nj.json    todo lo anterior en formato JSON
    arbol-nj.png          representación gráfica del árbol
"""
import csv
import io
import json
import sys
from itertools import combinations
from pathlib import Path

from nj.neighbor_joining import (distancias_en_arbol, leer_matriz_csv,
                                 neighbor_joining)

RAIZ = Path(__file__).resolve().parent
SALIDA = RAIZ / "resultados"


def tabla(nodos, valor, ancho=11, dec=5):
    """Texto de una matriz cuadrada con cabeceras (para el registro)."""
    cab = " " * 18 + "".join(f"{n[:ancho-1]:>{ancho}}" for n in nodos)
    filas = [cab]
    for a in nodos:
        filas.append(f"{a[:17]:<18}" + "".join(
            f"{'—':>{ancho}}" if a == b else f"{valor(a, b):>{ancho}.{dec}f}" for b in nodos))
    return "\n".join(filas)


def main():
    ruta = Path(sys.argv[1]) if len(sys.argv) > 1 else RAIZ / "proporcionado" / "distancias.csv"
    nombres, matriz = leer_matriz_csv(ruta)
    res = neighbor_joining(nombres, matriz)          # valida la matriz antes de empezar
    SALIDA.mkdir(exist_ok=True)

    # 1. Newick
    (SALIDA / "arbol-nj.nwk").write_text(res.newick + "\n", encoding="utf-8")

    # 2. Resumen CSV
    with (SALIDA / "iteraciones-nj.csv").open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["paso", "n", "nodo_A", "nodo_B", "Q_minimo", "rama_A", "rama_B",
                    "nuevo_nodo", "nuevas_distancias"])
        for it in res.iteraciones:
            w.writerow([it.paso, it.n, it.par[0], it.par[1], f"{it.q_min:.9f}",
                        f"{it.rama_a:.9f}", f"{it.rama_b:.9f}", it.nuevo,
                        "; ".join(f"{k}={v:.9f}" for k, v in it.nuevas_distancias.items())])
        x, y, z = res.union_final
        w.writerow(["final", 3, "", "", "", "", "", "centro",
                    "; ".join(f"rama_{k}={v:.9f}" for k, v in res.union_final.items())])

    # 3. Registro detallado
    lineas = [f"Matriz de entrada: {ruta}", f"Taxones: {', '.join(nombres)}", ""]
    for it in res.iteraciones:
        dd = lambda a, b: it.distancias[(a, b) if a <= b else (b, a)]
        qq = lambda a, b: it.Q[(a, b) if a <= b else (b, a)]
        lineas += [f"=== Paso {it.paso} (n = {it.n}) ===", "Distancias:", tabla(it.nodos, dd), "",
                   "r(i): " + "; ".join(f"{k} = {v:.5f}" for k, v in it.r.items()), "",
                   "Matriz Q:", tabla(it.nodos, qq), "",
                   f"Par elegido: {it.par[0]} + {it.par[1]}  (Q = {it.q_min:.6f})"
                   + (("   [empate en Q con: " + "; ".join(f"{x} + {y}" for x, y in it.empatados[1:])
                        + "; se elige el primero en orden alfabético]") if it.empatados else ""),
                   f"Ramas: L({it.par[0]}, {it.nuevo}) = {it.rama_a:.6f};  "
                   f"L({it.par[1]}, {it.nuevo}) = {it.rama_b:.6f}",
                   "Distancias al nuevo nodo: " + "; ".join(
                       f"d({it.nuevo}, {k}) = {v:.6f}" for k, v in it.nuevas_distancias.items()), ""]
    lineas += ["=== Unión final (3 nodos) ===",
               "; ".join(f"L({k}, centro) = {v:.6f}" for k, v in res.union_final.items()), "",
               f"Newick: {res.newick}"]

    # Comprobación: ¿reproduce el árbol las distancias de la matriz?
    dt = distancias_en_arbol(res.aristas)
    errores = {(a, b): dt[(a, b)] - matriz[i][j]
               for (i, a), (j, b) in combinations(enumerate(nombres), 2)}
    max_err = max(abs(e) for e in errores.values())
    lineas += ["", "Distancia en el árbol - distancia p de la matriz:"] + [
        f"  {a} - {b}: {e:+.6f}" for (a, b), e in errores.items()] + [
        f"Error máximo: {max_err:.6f}"]
    (SALIDA / "iteraciones-nj.txt").write_text("\n".join(lineas) + "\n", encoding="utf-8")

    # 4. JSON
    def k2s(dic):
        return {f"{a}|{b}": v for (a, b), v in dic.items()}
    (SALIDA / "resultados-nj.json").write_text(json.dumps({
        "matriz_entrada": str(ruta.relative_to(RAIZ)) if ruta.is_relative_to(RAIZ) else str(ruta),
        "nombres": nombres,
        "iteraciones": [{"paso": it.paso, "n": it.n, "nodos": it.nodos, "r": it.r,
                         "distancias": k2s(it.distancias), "Q": k2s(it.Q),
                         "par": list(it.par), "Q_min": it.q_min, "rama_a": it.rama_a,
                         "rama_b": it.rama_b, "nuevo": it.nuevo,
                         "nuevas_distancias": it.nuevas_distancias,
                         "empatados": [list(p) for p in it.empatados]} for it in res.iteraciones],
        "union_final": res.union_final,
        "newick": res.newick,
        "error_maximo_arbol_vs_matriz": max_err,
    }, ensure_ascii=False, indent=2), encoding="utf-8")

    # 5. Figura (Biopython solo para dibujar)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from Bio import Phylo
    arbol = Phylo.read(io.StringIO(res.newick), "newick")
    fig, ax = plt.subplots(figsize=(7.5, 4))
    Phylo.draw(arbol, axes=ax, do_show=False,
               label_func=lambda c: c.name.replace("_", " ") if c.is_terminal() else "",
               branch_labels=lambda c: f"{c.branch_length:.4f}" if c.branch_length else "")
    ax.set_title("Árbol Neighbor-Joining (no enraizado; dibujado desde el nodo central)")
    ax.set_xlabel("Longitud de rama (distancia p)")
    ax.set_ylabel("")
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    fig.savefig(SALIDA / "arbol-nj.png", dpi=170, bbox_inches="tight")

    print("\n".join(lineas))


if __name__ == "__main__":
    main()
