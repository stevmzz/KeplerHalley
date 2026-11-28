"""
Experimento 5 (órbita y animación): animación 2D de la órbita del cometa Halley.

Para cada instante t (igualmente espaciados en el tiempo, medidos desde el
perihelio) se calcula M = 2*pi*t/T, se resuelve la ecuación de Kepler con
Newton-Raphson (valor inicial E0 = pi, que converge siempre; ver abajo) y se
obtiene la posición con x = a(cos E - e), y = a*sqrt(1 - e^2)*sen E.

Como los instantes son equiespaciados, los puntos de la estela se agolpan cerca
del afelio (el cometa es lento) y se separan cerca del perihelio (es rápido):
es la segunda ley de Kepler hecha visible.

Criterio de parada de Newton: |E_{k+1} - E_k| < TOL_ANIMACION, máximo 100 iteraciones.

Salidas en resultados/:
    orbita_halley.png              órbita completa con todos los instantes
    captura_perihelio.png          captura en el perihelio (t = 0)
    captura_afelio.png             captura en el afelio (t = T/2)
    animacion_orbita_halley.mp4    animación en MP4 (solo si ffmpeg está instalado)
"""
import math
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation

from src.exp_convergencia import CARPETA_RES
from src.metodos import newton_raphson
from src.problema_halley import (A_HALLEY, E_HALLEY, Q_HALLEY, T_HALLEY, df_kepler,
                                 f_kepler, posicion_orbital, tiempo_a_anomalia_media)

# --- Parámetros ---------------------------------------------------------
N_FRAMES = 300            # instantes equiespaciados en una órbita completa
FPS = 24                  # cuadros por segundo de la animación
TOL_ANIMACION = 1e-12     # tolerancia de Newton al ubicar el cometa [rad]
# Capturas estáticas: (nombre del archivo, fracción del período desde el perihelio)
FRACCIONES_CAPTURA = [("perihelio", 0.0), ("afelio", 0.5)]
UA_A_KM = 149597870.7               # kilómetros por unidad astronómica [km/UA]
SEG_POR_ANIO = 365.25 * 86400.0     # segundos por año juliano [s/año]
# Radios medios de las órbitas de referencia [UA]
# (nombre, radio, color, ángulo en grados donde se coloca el rótulo)
PLANETAS = [("Tierra", 1.0, "#2a7ab9", 40), ("Júpiter", 5.2, "#b8741a", 40),
            ("Neptuno", 30.07, "#6a51a3", 190)]


def anomalia_excentrica(t, e=E_HALLEY):
    """
    Resuelve la ecuación de Kepler para el instante t (años desde el perihelio).

    Newton-Raphson con E0 = pi converge monótonamente para M en [0, pi]
    (f es creciente y convexa en [E*, pi]). Para M en (pi, 2*pi) se usa la
    simetría E(2*pi - M) = 2*pi - E(M). Así la animación nunca falla,
    aunque e esté cerca de 1.

    Parámetros:
        t : tiempo desde el perihelio [años]
        e : excentricidad

    Retorna la anomalía excéntrica E [rad], en [0, 2*pi).
    """
    M = tiempo_a_anomalia_media(t) % (2.0 * math.pi)
    reflejar = M > math.pi
    if reflejar:
        M = 2.0 * math.pi - M
    f = lambda E: f_kepler(E, e, M)
    fp = lambda E: df_kepler(E, e)
    E, _, _, conv = newton_raphson(f, fp, math.pi, 100, TOL_ANIMACION)
    if not conv:
        raise RuntimeError(f"Newton no convergió para t = {t:.3f} años")
    return 2.0 * math.pi - E if reflejar else E


def trayectoria(n_frames=N_FRAMES):
    """
    Calcula tiempos, posiciones, distancia al Sol y rapidez en cada instante.

    Parámetros:
        n_frames : cantidad de instantes equiespaciados en un período

    Retorna (ts, xs, ys, rs, vs) como arreglos de numpy: tiempo [años],
    posición x, y [UA], distancia al Sol [UA] y rapidez [km/s].
    """
    ts = [T_HALLEY * k / n_frames for k in range(n_frames)]
    xs, ys, rs, vs = [], [], [], []
    for t in ts:
        E = anomalia_excentrica(t)
        x, y, r = posicion_orbital(E)
        # Rapidez por la ecuación vis-viva (GM = 4*pi^2 UA^3/año^2): v = 2*pi*sqrt(2/r - 1/a)
        v_ua_anio = 2.0 * math.pi * math.sqrt(2.0 / r - 1.0 / A_HALLEY)
        xs.append(x)
        ys.append(y)
        rs.append(r)
        vs.append(v_ua_anio * UA_A_KM / SEG_POR_ANIO)
    return np.array(ts), np.array(xs), np.array(ys), np.array(rs), np.array(vs)


def _dibujar_fondo(ax, lim_x, lim_y, planetas):
    """
    Órbita de Halley, Sol y órbitas de referencia en un eje.

    Parámetros:
        ax       : eje de matplotlib donde se dibuja
        lim_x    : límites (min, max) del eje x [UA]
        lim_y    : límites (min, max) del eje y [UA]
        planetas : lista de (nombre, radio [UA], color, ángulo del rótulo [grados])
    """
    Es = np.linspace(0.0, 2.0 * math.pi, 800)
    ax.plot(A_HALLEY * (np.cos(Es) - E_HALLEY),
            A_HALLEY * math.sqrt(1.0 - E_HALLEY ** 2) * np.sin(Es),
            color="#1b2a49", lw=1.3, zorder=2)
    for nombre, radio, color, angulo in planetas:
        c = plt.Circle((0, 0), radio, fill=False, ls=":", lw=0.9, color=color, zorder=1)
        ax.add_patch(c)
        ax.annotate(nombre, (radio * math.cos(math.radians(angulo)),
                             radio * math.sin(math.radians(angulo))),
                    fontsize=7.5, color=color, xytext=(3, 3), textcoords="offset points")
    ax.plot([0], [0], "o", color="#f0a500", ms=9, zorder=5, mec="#b87d00")
    ax.set_xlim(*lim_x)
    ax.set_ylim(*lim_y)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(alpha=0.25)
    ax.set_xlabel("x [UA]")
    ax.set_ylabel("y [UA]")


def crear_figura(datos):
    """
    Crea la figura con la órbita completa y un zoom del sistema solar interior.

    Parámetros:
        datos : tupla (ts, xs, ys, rs, vs) devuelta por trayectoria()

    Retorna (fig, actualizar), donde actualizar(i) dibuja el estado del instante i.
    """
    ts, xs, ys, rs, vs = datos
    fig = plt.figure(figsize=(11, 4.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.6, 1.0], wspace=0.14,
                          left=0.06, right=0.98, top=0.86, bottom=0.14)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])
    _dibujar_fondo(ax1, (-39, 33), (-11, 11), PLANETAS)
    _dibujar_fondo(ax2, (-3.2, 3.2), (-3.2, 3.2), PLANETAS[:1])
    ax1.set_title("Órbita completa", fontsize=10)
    ax2.set_title("Zoom: sistema solar interior", fontsize=10)

    estelas, cometas = [], []
    for ax, ms in ((ax1, 3.0), (ax2, 3.0)):
        estelas.append(ax.plot([], [], ".", color="#c0392b", ms=ms, alpha=0.55, zorder=3)[0])
        cometas.append(ax.plot([], [], "o", color="#c0392b", ms=7, mec="white", mew=0.8, zorder=6)[0])
    texto = ax1.text(0.015, 0.97, "", transform=ax1.transAxes, va="top", fontsize=9,
                     family="monospace",
                     bbox=dict(boxstyle="round", fc="white", ec="#cccccc", alpha=0.9))
    fig.suptitle("Cometa Halley: posiciones en instantes igualmente espaciados en el tiempo "
                 f"(cada {T_HALLEY / len(ts):.2f} años)", fontsize=11)

    def actualizar(i):
        for estela, cometa in zip(estelas, cometas):
            estela.set_data(xs[:i + 1], ys[:i + 1])
            cometa.set_data([xs[i]], [ys[i]])
        texto.set_text(f"t = {ts[i]:5.1f} años\nr = {rs[i]:5.2f} UA\nv = {vs[i]:5.1f} km/s")
        return estelas + cometas + [texto]

    return fig, actualizar


def generar_animacion(n_frames=N_FRAMES):
    """
    Genera la figura completa, las capturas y la animación en resultados/.

    Parámetros:
        n_frames : cantidad de instantes equiespaciados en un período
    """
    CARPETA_RES.mkdir(exist_ok=True)
    datos = trayectoria(n_frames)
    ts, xs, ys, rs, vs = datos
    print("\n" + "=" * 72)
    print("ANIMACIÓN DE LA ÓRBITA DE HALLEY")
    print("=" * 72)
    print(f"  Período T = {T_HALLEY:.2f} años, {n_frames} instantes equiespaciados "
          f"(paso {T_HALLEY / n_frames:.3f} años)")
    print(f"  Perihelio: r = {rs.min():.3f} UA, v = {vs.max():.1f} km/s | "
          f"Afelio: r = {rs.max():.2f} UA, v = {vs.min():.2f} km/s")

    fig, actualizar = crear_figura(datos)

    # Capturas estáticas para la presentación
    for nombre, frac in FRACCIONES_CAPTURA:
        i = min(int(frac * n_frames), n_frames - 1)
        actualizar(i)
        ruta = CARPETA_RES / f"captura_{nombre}.png"
        fig.savefig(ruta, dpi=200)
        print(f"  Captura guardada: {ruta}")
    actualizar(n_frames - 1)
    ruta = CARPETA_RES / "orbita_halley.png"
    fig.savefig(ruta, dpi=200)
    print(f"  Órbita completa guardada: {ruta}")

    # La animación solo se crea si se va a guardar: sin ffmpeg, matplotlib advertiría
    # que se descartó una animación sin renderizar
    if shutil.which("ffmpeg"):
        anim = FuncAnimation(fig, actualizar, frames=n_frames, interval=1000.0 / FPS, blit=False)
        ruta_mp4 = CARPETA_RES / "animacion_orbita_halley.mp4"
        anim.save(ruta_mp4, writer=FFMpegWriter(fps=FPS, bitrate=2500), dpi=100)
        print(f"  Animación guardada: {ruta_mp4}")
    else:
        print("  (ffmpeg no está instalado: se omite la animación en MP4)")
    plt.close(fig)


if __name__ == "__main__":
    generar_animacion()
