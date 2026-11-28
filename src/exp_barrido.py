"""
Experimento 4 (barrido de excentricidad): efecto de e sobre los cuatro métodos.

Para cada excentricidad e (desde órbitas casi circulares hasta e = 0.999) se
resuelve la ecuación de Kepler con los cuatro métodos y varias anomalías
medias M repartidas en toda la órbita. Por método y por e se registra:

    - iteraciones (mediana sobre los M en que el método convergió)
    - tiempo de ejecución (mediana sobre esos M)
    - error verdadero |E_k - E*| (mediana), contra una raíz de referencia
    - porcentaje de casos en que el método falló

Un caso cuenta como fallo si el método no alcanzó la tolerancia, lanzó un
error aritmético (desborde, etc.) o terminó lejos de la raíz de referencia.

Criterio de parada de cada método: el de src/metodos.py con tolerancia 1e-10
(parámetros de src/exp_convergencia.py).

Salidas: tabla en consola y resultados/barrido_excentricidad.png (figura 2x2).
"""
import math
import statistics
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.exp_convergencia import CARPETA_RES, METODOS, llamar, valores_iniciales
from src.problema_halley import E_HALLEY, df_kepler, f_kepler

# --- Parámetros ---------------------------------------------------------
# Excentricidades del barrido (adimensionales), incluida la de Halley
EXCENTRICIDADES = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95,
                   E_HALLEY, 0.98, 0.99, 0.995, 0.999]
N_M = 36                  # anomalías medias repartidas uniformemente en (0, 2*pi)
REPETICIONES = 15         # repeticiones de cada resolución para medir el tiempo
RONDAS_TIEMPO = 6         # rondas completas de medición; por celda se toma la menor mediana
TOL_CORRECTO = 1e-6       # distancia máx. a la raíz de referencia para dar el caso por bueno [rad]

# Color y marcador de cada método en la figura
COLORES = {"Bisección": "#0072B2", "Newton-Raphson": "#E69F00",
           "Secante": "#009E73", "Steffensen": "#D55E00"}
MARCAS = {"Bisección": "o", "Newton-Raphson": "s", "Secante": "^", "Steffensen": "D"}


def anomalias_medias():
    """
    M repartidas en (0, 2*pi) más dos valores muy pequeños (los casos difíciles).

    Retorna la lista de anomalías medias [rad]: 0.01, N_M valores centrados en
    cada subintervalo de (0, 2*pi) y 2*pi - 0.01.
    """
    base = [2.0 * math.pi * (k + 0.5) / N_M for k in range(N_M)]
    return [0.01] + base + [2.0 * math.pi - 0.01]


def raiz_referencia(e, M):
    """
    Raíz de referencia por bisección hasta el límite de la precisión de máquina.

    Es independiente de los métodos que se comparan. Usa que la raíz está en
    [M - e, M + e].

    Parámetros:
        e : excentricidad
        M : anomalía media [rad]

    Retorna la raíz E* [rad].
    """
    a, b = M - e, M + e
    for _ in range(200):
        c = 0.5 * (a + b)
        if f_kepler(c, e, M) > 0:
            b = c
        else:
            a = c
        # Se para cuando el intervalo mide pocas unidades de redondeo: no se puede afinar más
        if b - a <= 4.0 * math.ulp(c):
            break
    return 0.5 * (a + b)


def resolver(nombre, e, M):
    """
    Corre un método con los valores iniciales de src/exp_convergencia.py.

    Parámetros:
        nombre : nombre del método (uno de METODOS)
        e      : excentricidad
        M      : anomalía media [rad]

    Retorna (xk, k, conv), o None si hubo un error aritmético.
    """
    f = lambda E: f_kepler(E, e, M)
    fp = lambda E: df_kepler(E, e)
    try:
        xk, _, k, conv = llamar(nombre, f, fp, valores_iniciales(nombre, e, M))
    except (ArithmeticError, ValueError):
        return None
    return xk, k, conv


def tiempo_resolucion(nombre, e, M):
    """
    Mejor tiempo de una resolución entre REPETICIONES intentos.

    Parámetros:
        nombre : nombre del método (uno de METODOS)
        e      : excentricidad
        M      : anomalía media [rad]

    Retorna el tiempo mínimo [s].
    """
    mejor = float("inf")
    for _ in range(REPETICIONES):
        t0 = time.perf_counter()
        resolver(nombre, e, M)
        mejor = min(mejor, time.perf_counter() - t0)
    return mejor


def mediana(valores):
    """
    Mediana de una lista, tolerando listas vacías.

    Parámetros:
        valores : lista de números

    Retorna la mediana, o nan si la lista está vacía.
    """
    return statistics.median(valores) if valores else float("nan")


def barrido():
    """
    Recorre las excentricidades y resuelve cada (método, e, M).

    Retorna {método: [estadísticas por e]}, con un diccionario por cada e en
    el mismo orden de EXCENTRICIDADES.
    """
    Ms = anomalias_medias()
    datos = {n: [] for n in METODOS}
    casos_buenos = {}         # (método, índice de e) -> lista de M que convergieron
    for e in EXCENTRICIDADES:
        refs = [raiz_referencia(e, M) for M in Ms]
        for nombre in METODOS:
            its, errs, buenos, fallos = [], [], [], 0
            for M, Eref in zip(Ms, refs):
                res = resolver(nombre, e, M)
                bueno = False
                # Fallo: error aritmético, no alcanzó la tolerancia o convergió a otro punto
                if res is not None:
                    xk, k, conv = res
                    bueno = (conv == 1 and xk is not None and math.isfinite(xk)
                             and abs(xk - Eref) < TOL_CORRECTO)
                if not bueno:
                    fallos += 1
                    continue
                its.append(k)
                errs.append(abs(xk - Eref))
                buenos.append(M)
            casos_buenos[(nombre, len(datos[nombre]))] = buenos
            datos[nombre].append({
                "e": e, "casos": len(Ms), "fallos": fallos,
                "pct_fallos": 100.0 * fallos / len(Ms),
                "iter_mediana": mediana(its), "iter_max": max(its) if its else float("nan"),
                "tiempo_us": float("nan"),
                "error_mediano": mediana(errs),
            })
    medir_tiempos(datos, casos_buenos)
    return datos


def medir_tiempos(datos, casos_buenos):
    """
    Mide el tiempo mediano por resolución de cada (método, e).

    Se hacen varias rondas completas sobre todo el barrido y por celda se
    queda la menor mediana: así una ráfaga de ruido del sistema (otros
    procesos usando la CPU) no contamina una celda entera.

    Parámetros:
        datos        : estadísticas de barrido(); se completa "tiempo_us" en sitio
        casos_buenos : {(método, índice de e): lista de M en que el método convergió}
    """
    mejor = {}
    for _ in range(RONDAS_TIEMPO):
        for i, e in enumerate(EXCENTRICIDADES):
            for nombre in METODOS:
                buenos = casos_buenos[(nombre, i)]
                if not buenos:
                    continue
                t = mediana([tiempo_resolucion(nombre, e, M) for M in buenos])
                mejor[(nombre, i)] = min(t, mejor.get((nombre, i), float("inf")))
    for (nombre, i), t in mejor.items():
        datos[nombre][i]["tiempo_us"] = 1e6 * t


def imprimir_tabla(datos):
    """
    Tabla en consola: iteraciones medianas (y fallos) por método y excentricidad.

    Parámetros:
        datos : estadísticas devueltas por barrido()
    """
    print("\n" + "=" * 90)
    print("BARRIDO DE EXCENTRICIDAD: iteraciones mediana/peor caso (entre paréntesis, % de fallos)")
    print("=" * 90)
    print(f"{'e':>8s} " + " ".join(f"{n:>19s}" for n in METODOS))
    for i, e in enumerate(EXCENTRICIDADES):
        celdas = []
        for n in METODOS:
            d = datos[n][i]
            if math.isnan(d["iter_mediana"]):
                celdas.append(f"{'-':>19s}")
            else:
                texto = f"{d['iter_mediana']:.0f}/{d['iter_max']:.0f} ({d['pct_fallos']:.0f}%)"
                celdas.append(f"{texto:>19s}")
        marca = "  <- Halley" if e == E_HALLEY else ""
        print(f"{e:8.4f} " + " ".join(celdas) + marca)

    print("\nTiempo mediano por resolución [µs]")
    print(f"{'e':>8s} " + " ".join(f"{n:>17s}" for n in METODOS))
    for i, e in enumerate(EXCENTRICIDADES):
        celdas = [f"{datos[n][i]['tiempo_us']:17.1f}" for n in METODOS]
        print(f"{e:8.4f} " + " ".join(celdas))


def graficar(datos):
    """
    Figura 2x2 frente a e: iteraciones, tiempo, error verdadero e iteraciones del peor caso.

    Guarda resultados/barrido_excentricidad.png.

    Parámetros:
        datos : estadísticas devueltas por barrido()
    """
    x = list(range(len(EXCENTRICIDADES)))
    etiquetas = [f"{e:g}" if e != E_HALLEY else f"{e:.3f}\n(Halley)" for e in EXCENTRICIDADES]
    paneles = [
        ("iter_mediana", "Iteraciones (mediana)", True),
        ("tiempo_us", "Tiempo por resolución [µs] (mediana)", True),
        ("error_mediano", "Error verdadero |E_k - E*| (mediana)", True),
        ("iter_max", "Iteraciones (peor caso entre los M)", True),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.6), sharex=True)
    for ax, (clave, titulo, log) in zip(axes.flat, paneles):
        for nombre in METODOS:
            y = [d[clave] for d in datos[nombre]]
            ax.plot(x, y, marker=MARCAS[nombre], ms=4.5, lw=1.4,
                    color=COLORES[nombre], label=nombre)
        if log:
            ax.set_yscale("log")
        ax.axvline(EXCENTRICIDADES.index(E_HALLEY), color="gray", ls="--", lw=0.9)
        ax.set_title(titulo, fontsize=10.5)
        ax.grid(alpha=0.3)
    for ax in axes[1]:
        ax.set_xticks(x)
        ax.set_xticklabels(etiquetas, fontsize=7.5, rotation=45, ha="right")
        ax.set_xlabel("excentricidad e")
    axes[0, 0].legend(fontsize=8.5)
    total_fallos = sum(d["fallos"] for n in METODOS for d in datos[n])
    fig.suptitle(f"Ecuación de Kepler: efecto de la excentricidad "
                 f"({len(anomalias_medias())} valores de M por e, tolerancia 1e-10, "
                 f"fallos totales: {total_fallos})", fontsize=11)
    fig.tight_layout()
    ruta = CARPETA_RES / "barrido_excentricidad.png"
    fig.savefig(ruta, dpi=200)
    plt.close(fig)
    print(f"Figura guardada: {ruta}")


def experimento_barrido():
    """
    Corre el barrido de excentricidad, imprime la tabla y guarda la figura.

    Retorna las estadísticas de barrido().
    """
    datos = barrido()
    imprimir_tabla(datos)
    CARPETA_RES.mkdir(exist_ok=True)
    graficar(datos)
    return datos


if __name__ == "__main__":
    experimento_barrido()
