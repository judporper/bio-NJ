"""Implementación propia del método Neighbor-Joining (NJ).

No se usa ninguna función de biblioteca que construya árboles NJ: aquí se
programan la matriz Q, la elección del par, las longitudes de rama, la
actualización de distancias y la unión final.

Notación (la misma que en los apuntes de la asignatura):
    r(i)    = suma de las distancias de i a los demás nodos activos
    Q(i,j)  = (n - 2) * d(i,j) - r(i) - r(j)
    L(i,U)  = d(i,j)/2 + [r(i) - r(j)] / [2(n - 2)]
    L(j,U)  = d(i,j) - L(i,U)
    d(U,k)  = [d(i,k) + d(j,k) - d(i,j)] / 2
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path

TOLERANCIA = 1e-9


class MatrizNoValida(ValueError):
    """La matriz de distancias no cumple las condiciones exigidas."""


# ---------------------------------------------------------------------------
# Lectura y validación de la matriz
# ---------------------------------------------------------------------------
def leer_matriz_csv(ruta: str | Path) -> tuple[list[str], list[list[float]]]:
    """Lee una matriz con el formato de distancias.csv (primera fila y primera
    columna con los nombres)."""
    with open(ruta, newline="", encoding="utf-8") as h:
        filas = [f for f in csv.reader(h) if f]
    if len(filas) < 2:
        raise MatrizNoValida("El archivo no contiene una matriz.")
    nombres_col = [c.strip() for c in filas[0][1:]]
    nombres_fil = [f[0].strip() for f in filas[1:]]
    if nombres_col != nombres_fil:
        raise MatrizNoValida("Los nombres de filas y columnas no coinciden.")
    try:
        matriz = [[float(x) for x in f[1:]] for f in filas[1:]]
    except ValueError as e:
        raise MatrizNoValida(f"Valor no numérico en la matriz: {e}") from None
    return nombres_fil, matriz


def validar_matriz(nombres: list[str], matriz: list[list[float]],
                   tol: float = TOLERANCIA) -> None:
    """Comprueba que la matriz es cuadrada, simétrica, con diagonal nula y sin
    distancias negativas (todo con tolerancia numérica). Lanza MatrizNoValida
    con un mensaje que indica qué celda falla."""
    n = len(nombres)
    if n < 3:
        raise MatrizNoValida("NJ necesita al menos 3 taxones.")
    if len(set(nombres)) != n:
        raise MatrizNoValida("Hay nombres de taxones repetidos.")
    if len(matriz) != n or any(len(fila) != n for fila in matriz):
        raise MatrizNoValida(f"La matriz no es cuadrada {n}x{n}.")
    for i in range(n):
        if abs(matriz[i][i]) > tol:
            raise MatrizNoValida(f"Diagonal no nula en {nombres[i]}: {matriz[i][i]}")
        for j in range(n):
            if matriz[i][j] < -tol:
                raise MatrizNoValida(
                    f"Distancia negativa d({nombres[i]}, {nombres[j]}) = {matriz[i][j]}")
            if abs(matriz[i][j] - matriz[j][i]) > tol:
                raise MatrizNoValida(
                    f"Matriz no simétrica: d({nombres[i]}, {nombres[j]}) = {matriz[i][j]} "
                    f"pero d({nombres[j]}, {nombres[i]}) = {matriz[j][i]}")


# ---------------------------------------------------------------------------
# Algoritmo
# ---------------------------------------------------------------------------
@dataclass
class Iteracion:
    paso: int
    n: int
    nodos: list[str]
    distancias: dict[tuple[str, str], float]   # matriz al empezar el paso
    r: dict[str, float]
    Q: dict[tuple[str, str], float]
    par: tuple[str, str]
    q_min: float
    rama_a: float
    rama_b: float
    nuevo: str
    nuevas_distancias: dict[str, float]
    empatados: list[tuple[str, str]] = field(default_factory=list)


@dataclass
class ResultadoNJ:
    newick: str
    iteraciones: list[Iteracion]
    union_final: dict[str, float]              # nodo -> rama al nodo central
    aristas: list[tuple[str, str, float]] = field(default_factory=list)


def _clave(a: str, b: str) -> tuple[str, str]:
    return (a, b) if a <= b else (b, a)


def neighbor_joining(nombres: list[str], matriz: list[list[float]],
                     validar: bool = True, prefijo: str = "U",
                     decimales: int = 9, tol: float = TOLERANCIA) -> ResultadoNJ:
    """Reconstruye un árbol no enraizado mediante Neighbor-Joining.

    Empates en Q: los pares cuyo Q difiere del mínimo menos que `tol` se
    consideran empatados y se elige el primero en orden alfabético, para que
    el resultado sea reproducible y no dependa de errores de redondeo.
    Longitudes negativas: se conservan tal cual (pueden aparecer con matrices
    no aditivas) y se avisa en el registro; no se truncan a cero.
    """
    if validar:
        validar_matriz(nombres, matriz)

    d: dict[tuple[str, str], float] = {}
    for i, a in enumerate(nombres):
        for j, b in enumerate(nombres):
            if i < j:
                d[_clave(a, b)] = (matriz[i][j] + matriz[j][i]) / 2

    def dist(a: str, b: str) -> float:
        return 0.0 if a == b else d[_clave(a, b)]

    newick = {nm: nm.replace(" ", "_") for nm in nombres}
    nodos = list(nombres)
    aristas: list[tuple[str, str, float]] = []
    iteraciones: list[Iteracion] = []
    paso = 0

    while len(nodos) > 3:
        paso += 1
        n = len(nodos)
        r = {x: sum(dist(x, y) for y in nodos if y != x) for x in nodos}
        Q = {_clave(a, b): (n - 2) * dist(a, b) - r[a] - r[b]
             for a, b in combinations(nodos, 2)}
        q_min = min(Q.values())
        empatados = sorted(p for p, v in Q.items() if v - q_min <= tol)
        a, b = empatados[0]
        dab = dist(a, b)
        rama_a = dab / 2 + (r[a] - r[b]) / (2 * (n - 2))
        rama_b = dab - rama_a
        nuevo = f"{prefijo}{paso}"
        nuevas = {k: (dist(a, k) + dist(b, k) - dab) / 2
                  for k in nodos if k not in (a, b)}

        iteraciones.append(Iteracion(
            paso=paso, n=n, nodos=list(nodos),
            distancias={_clave(x, y): dist(x, y) for x, y in combinations(nodos, 2)},
            r=r, Q=Q, par=(a, b), q_min=Q[(a, b)], rama_a=rama_a, rama_b=rama_b,
            nuevo=nuevo, nuevas_distancias=nuevas,
            empatados=empatados if len(empatados) > 1 else []))
        aristas += [(nuevo, a, rama_a), (nuevo, b, rama_b)]

        newick[nuevo] = (f"({newick[a]}:{rama_a:.{decimales}f},"
                         f"{newick[b]}:{rama_b:.{decimales}f})")
        for k, v in nuevas.items():
            d[_clave(nuevo, k)] = v
        nodos = [k for k in nodos if k not in (a, b)] + [nuevo]

    # Unión final: los tres nodos restantes se unen a un nodo central.
    x, y, z = nodos
    lx = (dist(x, y) + dist(x, z) - dist(y, z)) / 2
    ly = (dist(x, y) + dist(y, z) - dist(x, z)) / 2
    lz = (dist(x, z) + dist(y, z) - dist(x, y)) / 2
    union = {x: lx, y: ly, z: lz}
    aristas += [("centro", k, v) for k, v in union.items()]
    arbol = (f"({newick[x]}:{lx:.{decimales}f},{newick[y]}:{ly:.{decimales}f},"
             f"{newick[z]}:{lz:.{decimales}f});")
    return ResultadoNJ(newick=arbol, iteraciones=iteraciones,
                       union_final=union, aristas=aristas)


# ---------------------------------------------------------------------------
# Utilidades para verificar el árbol
# ---------------------------------------------------------------------------
def distancias_en_arbol(aristas: list[tuple[str, str, float]]) -> dict[tuple[str, str], float]:
    """Distancia por el árbol entre cada par de nodos (suma de ramas del camino)."""
    vecinos: dict[str, list[tuple[str, float]]] = {}
    for u, v, w in aristas:
        vecinos.setdefault(u, []).append((v, w))
        vecinos.setdefault(v, []).append((u, w))
    resultado = {}
    for origen in vecinos:
        pila, visto = [(origen, 0.0)], {origen}
        while pila:
            nodo, acum = pila.pop()
            resultado[(origen, nodo)] = acum
            for sig, w in vecinos[nodo]:
                if sig not in visto:
                    visto.add(sig)
                    pila.append((sig, acum + w))
    return resultado


def biparticiones(aristas: list[tuple[str, str, float]], hojas: list[str]) -> set[frozenset[str]]:
    """Particiones no triviales que define cada rama interna del árbol sin raíz.
    Cada partición se representa por el lado que no contiene la primera hoja."""
    vecinos: dict[str, set[str]] = {}
    for u, v, _ in aristas:
        vecinos.setdefault(u, set()).add(v)
        vecinos.setdefault(v, set()).add(u)
    hojas_set, ref = set(hojas), sorted(hojas)[0]
    particiones = set()
    for u, v, _ in aristas:
        # hojas alcanzables desde v sin pasar por u
        lado, pila, visto = set(), [v], {u, v}
        while pila:
            nodo = pila.pop()
            if nodo in hojas_set:
                lado.add(nodo)
            for s in vecinos[nodo]:
                if s not in visto:
                    visto.add(s)
                    pila.append(s)
        if 1 < len(lado) < len(hojas) - 1:
            if ref in lado:
                lado = hojas_set - lado
            particiones.add(frozenset(lado))
    return particiones
