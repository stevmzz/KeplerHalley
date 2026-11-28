"""
Problema físico de Kepler (cometa Halley) y los Experimentos 1 y 2.

Define las constantes orbitales del cometa Halley, la ecuación de Kepler
f(E) = E - e*sen(E) - M y su derivada, la conversión de tiempo a anomalía
media y la posición en el plano orbital. Incluye dos experimentos que
resuelven la ecuación con los cuatro métodos de src/metodos.py:

    experimento_halley_real  : Experimento 1, órbita real de Halley en varios instantes t
    experimento_caso_dificil : Experimento 2, caso extremo e = 0.999, M = 0.01 con
                               distintos valores iniciales

Salidas: solo en consola (método, estado, valores iniciales, iteraciones, E*,
error del criterio de parada, residuo |f(E*)| y tiempo).

Criterio de parada: el de cada método (ver src/metodos.py) con tolerancia 1e-10.
"""
import math
import time

# --- Parámetros ---------------------------------------------------------
# Constantes orbitales reales del cometa Halley (NASA JPL)
E_HALLEY = 0.96714291                 # excentricidad (adimensional)
Q_HALLEY = 0.58597811                 # distancia al Sol en el perihelio [UA]
A_HALLEY = Q_HALLEY / (1.0 - E_HALLEY)  # semieje mayor a = q / (1 - e) [UA]
T_HALLEY = A_HALLEY ** 1.5            # período [años], tercera ley de Kepler con a en UA


def tiempo_a_anomalia_media(t, T=T_HALLEY):
    """
    Convierte el tiempo desde el perihelio en anomalía media M = 2*pi*t/T.

    Parámetros:
        t : tiempo desde el paso por el perihelio [años]
        T : período orbital [años]

    Retorna la anomalía media M [rad].
    """
    return (2.0 * math.pi * t) / T


def f_kepler(E, e, M):
    """
    Ecuación de Kepler escrita como f(E) = E - e*sen(E) - M = 0.

    Parámetros:
        E : anomalía excéntrica [rad]
        e : excentricidad
        M : anomalía media [rad]

    Retorna el valor de f(E).
    """
    return E - e * math.sin(E) - M


def df_kepler(E, e):
    """
    Derivada de la ecuación de Kepler: f'(E) = 1 - e*cos(E).

    Parámetros:
        E : anomalía excéntrica [rad]
        e : excentricidad

    Retorna el valor de f'(E).
    """
    return 1.0 - e * math.cos(E)


def posicion_orbital(E, a=A_HALLEY, e=E_HALLEY):
    """
    Posición en el plano orbital, con el Sol en el origen y el perihelio sobre +x.

    Parámetros:
        E : anomalía excéntrica [rad]
        a : semieje mayor [UA]
        e : excentricidad

    Retorna (x, y, r): coordenadas [UA] y distancia al Sol [UA].
    """
    x = a * (math.cos(E) - e)
    y = a * math.sqrt(1.0 - e ** 2) * math.sin(E)
    r = a * (1.0 - e * math.cos(E))
    return x, y, r


def evaluar_metodo(nombre, func_metodo, args_metodo, e, M, valores_iniciales=None):
    """
    Ejecuta el método, cronometra y muestra la salida exigida por el enunciado.

    Parámetros:
        nombre            : nombre del método para la salida
        func_metodo       : función del método (de src/metodos.py)
        args_metodo       : tupla de argumentos con que se llama a func_metodo
        e                 : excentricidad, para calcular el residuo
        M                 : anomalía media [rad], para calcular el residuo
        valores_iniciales : tupla opcional de valores iniciales a imprimir; si es None
                            se omite ese campo
    """
    t0 = time.perf_counter()
    xk, erk, k, conv = func_metodo(*args_metodo)
    dt = time.perf_counter() - t0
    if xk is None:
        print(f"{nombre:<15} | No convergió (sin cambio de signo)")
        return
    residuo = abs(f_kepler(xk, e, M))
    estado = "Convergió" if conv == 1 else "No convergió"
    ini = ""
    if valores_iniciales is not None:
        texto_ini = "ini=(" + ", ".join(f"{v:.4f}" for v in valores_iniciales) + ")"
        ini = f"{texto_ini:<23} | "
    print(f"{nombre:<15} | {estado:<12} | {ini}k={k:<4} | E*={xk:.10f} | err={erk:.2e} | "
          f"|f(E*)|={residuo:.2e} | t={dt:.6f}s")


def experimento_halley_real(metodos):
    """
    Experimento 1 (órbita real): resuelve la ecuación de Kepler de Halley en varios instantes t.

    Parámetros:
        metodos : módulo src.metodos con los cuatro métodos
    """
    # Con t = T/2 resulta M = pi y la raíz es exactamente E = pi: caso trivial (1 o 2
    # iteraciones) que se deja como referencia
    tiempos = [1.0, 5.0, 15.0, T_HALLEY / 2.0]
    tol = 1e-10
    print("\n--- EXPERIMENTO 1: ÓRBITA REAL DEL COMETA HALLEY ---")

    for t in tiempos:
        M = tiempo_a_anomalia_media(t)
        f = lambda E: f_kepler(E, E_HALLEY, M)
        df = lambda E: df_kepler(E, E_HALLEY)
        print(f"\nt = {t:.2f} años | M = {M:.6f} rad | Intervalo: [{M - E_HALLEY:.4f}, {M + E_HALLEY:.4f}]")

        # Como |E - M| = e*|sen E| <= e, la raíz siempre está en [M - e, M + e]
        evaluar_metodo("Bisección", metodos.biseccion, (f, M - E_HALLEY, M + E_HALLEY, 200, tol), E_HALLEY, M,
                       valores_iniciales=(M - E_HALLEY, M + E_HALLEY))
        evaluar_metodo("Newton-Raphson", metodos.newton_raphson, (f, df, M, 100, tol), E_HALLEY, M,
                       valores_iniciales=(M,))
        evaluar_metodo("Secante", metodos.secante, (f, M, M + E_HALLEY / 2.0, 100, tol), E_HALLEY, M,
                       valores_iniciales=(M, M + E_HALLEY / 2.0))
        evaluar_metodo("Steffensen", metodos.steffensen, (f, M, 100, tol), E_HALLEY, M,
                       valores_iniciales=(M,))


def experimento_caso_dificil(metodos):
    """
    Experimento 2 (caso extremo): e = 0.999, M = 0.01 con varios valores iniciales E0.

    Con e cerca de 1 y M pequeño, f'(E) = 1 - e*cos(E) es casi 0 cerca de la
    raíz, lo que pone a prueba a los métodos abiertos.

    Parámetros:
        metodos : módulo src.metodos con los cuatro métodos
    """
    e_dif = 0.999
    M_peq = 0.01
    tol = 1e-10
    valores_E0 = [M_peq, 0.5, 1.5, math.pi]
    f = lambda E: f_kepler(E, e_dif, M_peq)
    df = lambda E: df_kepler(E, e_dif)

    print("\n--- EXPERIMENTO 2: CASO DIFÍCIL (e = 0.999, M = 0.01) ---")
    for E0 in valores_E0:
        print(f"\nValor inicial E0 = {E0:.4f}:")
        # La Bisección usa siempre [M - e, M + e] y no depende de E0, por eso su resultado
        # se repite en cada valor inicial; se imprime para que las filas sean comparables
        evaluar_metodo("Bisección", metodos.biseccion, (f, M_peq - e_dif, M_peq + e_dif, 200, tol), e_dif, M_peq,
                       valores_iniciales=(M_peq - e_dif, M_peq + e_dif))
        evaluar_metodo("Newton-Raphson", metodos.newton_raphson, (f, df, E0, 100, tol), e_dif, M_peq,
                       valores_iniciales=(E0,))
        evaluar_metodo("Secante", metodos.secante, (f, E0, E0 + e_dif / 2.0, 100, tol), e_dif, M_peq,
                       valores_iniciales=(E0, E0 + e_dif / 2.0))
        evaluar_metodo("Steffensen", metodos.steffensen, (f, E0, 100, tol), e_dif, M_peq,
                       valores_iniciales=(E0,))


if __name__ == "__main__":
    print(f"Constantes cargadas -> a = {A_HALLEY:.4f} UA, T = {T_HALLEY:.4f} años")
