"""Pruebas de la implementación propia de Neighbor-Joining.

Ejecutar desde la raíz del proyecto:  python -m pytest -v
"""
import random
from itertools import combinations
from pathlib import Path

import pytest

from nj.neighbor_joining import (MatrizNoValida, biparticiones, distancias_en_arbol,
                                 leer_matriz_csv, neighbor_joining, validar_matriz)

RAIZ = Path(__file__).resolve().parents[1]


def matriz_desde_dict(nombres, d):
    return [[0.0 if a == b else d.get((a, b), d.get((b, a))) for b in nombres] for a in nombres]


def error_maximo(res, nombres, matriz):
    dt = distancias_en_arbol(res.aristas)
    return max(abs(dt[(a, b)] - matriz[i][j])
               for (i, a), (j, b) in combinations(enumerate(nombres), 2))


# ---------------------------------------------------------------------------
# 1. Ejemplo de los apuntes de la asignatura (4 especies, resultado conocido)
# ---------------------------------------------------------------------------
def test_ejemplo_apuntes():
    nombres = ["Humano", "Chimpancé", "Gorila", "Orangután"]
    d = {("Humano", "Chimpancé"): 2, ("Humano", "Gorila"): 6, ("Humano", "Orangután"): 10,
         ("Chimpancé", "Gorila"): 6, ("Chimpancé", "Orangután"): 10, ("Gorila", "Orangután"): 10}
    m = matriz_desde_dict(nombres, d)
    res = neighbor_joining(nombres, m)
    it = res.iteraciones[0]
    assert it.r == {"Humano": 18, "Chimpancé": 18, "Gorila": 22, "Orangután": 30}
    assert it.Q[("Chimpancé", "Humano")] == -32
    assert it.Q[("Gorila", "Humano")] == -28
    assert it.Q[("Gorila", "Orangután")] == -32          # empate esperado con 4 taxones
    assert it.empatados == [("Chimpancé", "Humano"), ("Gorila", "Orangután")]
    assert set(it.par) == {"Humano", "Chimpancé"}        # desempate alfabético
    assert it.rama_a == pytest.approx(1) and it.rama_b == pytest.approx(1)
    assert it.nuevas_distancias == {"Gorila": 5, "Orangután": 9}
    assert res.union_final == pytest.approx({"Gorila": 3, "Orangután": 7, "U1": 2})
    assert biparticiones(res.aristas, nombres) == {frozenset({"Gorila", "Orangután"})}


# ---------------------------------------------------------------------------
# 2. Ejemplo clásico de 5 taxones (Saitou y Nei; usado en la Wikipedia)
# ---------------------------------------------------------------------------
def test_ejemplo_cinco_taxones():
    nombres = list("abcde")
    m = [[0, 5, 9, 9, 8],
         [5, 0, 10, 10, 9],
         [9, 10, 0, 8, 7],
         [9, 10, 8, 0, 3],
         [8, 9, 7, 3, 0]]
    res = neighbor_joining(nombres, m)
    primero = res.iteraciones[0]
    assert set(primero.par) == {"a", "b"}
    assert primero.q_min == pytest.approx(-50)
    assert primero.rama_a == pytest.approx(2) and primero.rama_b == pytest.approx(3)
    assert primero.nuevas_distancias == pytest.approx({"c": 7, "d": 7, "e": 6})
    # matriz aditiva: el árbol reproduce exactamente todas las distancias
    assert error_maximo(res, nombres, m) < 1e-9
    assert biparticiones(res.aristas, nombres) == {frozenset("cde"), frozenset("de")}


# ---------------------------------------------------------------------------
# 3. Árboles aditivos aleatorios: NJ debe recuperar topología y ramas exactas
# ---------------------------------------------------------------------------
def arbol_aleatorio(n_hojas, semilla):
    rnd = random.Random(semilla)
    hojas = [f"t{i}" for i in range(n_hojas)]
    aristas = [("c", hojas[0], rnd.uniform(.1, 2)), ("c", hojas[1], rnd.uniform(.1, 2)),
               ("c", hojas[2], rnd.uniform(.1, 2))]
    for k, h in enumerate(hojas[3:], start=1):
        # inserta la hoja nueva en mitad de una arista elegida al azar
        u, v, w = aristas.pop(rnd.randrange(len(aristas)))
        interno, corte = f"i{k}", rnd.uniform(.1, .9) * w
        aristas += [(u, interno, corte), (interno, v, w - corte),
                    (interno, h, rnd.uniform(.1, 2))]
    return hojas, aristas


@pytest.mark.parametrize("semilla", range(20))
def test_arboles_aditivos_aleatorios(semilla):
    hojas, aristas = arbol_aleatorio(8, semilla)
    dt = distancias_en_arbol(aristas)
    m = [[dt[(a, b)] for b in hojas] for a in hojas]
    res = neighbor_joining(hojas, m)
    assert error_maximo(res, hojas, m) < 1e-9
    assert biparticiones(res.aristas, hojas) == biparticiones(aristas, hojas)
    assert all(w > -1e-9 for _, _, w in res.aristas)


# ---------------------------------------------------------------------------
# 4. Validación de la matriz
# ---------------------------------------------------------------------------
NOMBRES = ["A", "B", "C"]
BUENA = [[0, 1, 2], [1, 0, 3], [2, 3, 0]]


def test_matriz_valida_pasa():
    validar_matriz(NOMBRES, BUENA)


def test_tolerancia_numerica():
    casi = [[1e-12, 1, 2], [1 + 1e-12, 0, 3], [2, 3, -1e-12]]
    validar_matriz(NOMBRES, casi)


@pytest.mark.parametrize("matriz, mensaje", [
    ([[0, 1], [1, 0], [2, 3]], "cuadrada"),
    ([[0, 1, 2], [1.5, 0, 3], [2, 3, 0]], "simétrica"),
    ([[0.1, 1, 2], [1, 0, 3], [2, 3, 0]], "Diagonal"),
    ([[0, -1, 2], [-1, 0, 3], [2, 3, 0]], "negativa"),
])
def test_matriz_invalida(matriz, mensaje):
    with pytest.raises(MatrizNoValida, match=mensaje):
        validar_matriz(NOMBRES, matriz)


def test_nombres_repetidos_y_pocos_taxones():
    with pytest.raises(MatrizNoValida, match="repetidos"):
        validar_matriz(["A", "A", "C"], BUENA)
    with pytest.raises(MatrizNoValida, match="al menos 3"):
        validar_matriz(["A", "B"], [[0, 1], [1, 0]])


# ---------------------------------------------------------------------------
# 5. Lectura de la matriz real generada por el script proporcionado
# ---------------------------------------------------------------------------
def test_lectura_distancias_cox1():
    nombres, m = leer_matriz_csv(RAIZ / "proporcionado" / "distancias.csv")
    assert nombres == ["Homo sapiens", "Pan troglodytes", "Gorilla gorilla",
                       "Pongo pygmaeus", "Hylobates lar"]
    validar_matriz(nombres, m)
    assert m[0][1] == pytest.approx(134 / 1542, abs=1e-9)   # Homo–Pan: 134 diferencias / 1542
