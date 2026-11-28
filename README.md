# KeplerHalley: ecuación de Kepler y la órbita del cometa Halley

Resuelve la ecuación de Kepler del cometa Halley con cuatro métodos numéricos de búsqueda de
raíces y los compara en iteraciones, error, tiempo y orden de convergencia.

Proyecto de Investigación del curso CE-1111 Análisis Numérico para Ingeniería, Instituto
Tecnológico de Costa Rica. Profesor: Juan Pablo Soto Quirós. Noviembre de 2026.

## El problema

La ecuación de Kepler relaciona la anomalía media $M = 2\pi t/T$ con la anomalía excéntrica $E$
de un cuerpo en órbita elíptica de excentricidad $e$ y período $T$:

$$M = E - e\sin E$$

Se busca la raíz de $f(E) = E - e\sin E - M$, con $f'(E) = 1 - e\cos E > 0$: la raíz es única y,
como $\lvert E - M\rvert = e\lvert\sin E\rvert \le e$, siempre está dentro de $[M-e,\,M+e]$.
Con $E$ se obtiene la posición en el plano orbital, con el Sol en el origen:

$$x = a(\cos E - e), \qquad y = a\sqrt{1-e^2}\,\sin E$$

Parámetros reales del cometa Halley (NASA JPL): $e = 0.96714291$, perihelio $q = 0.58597811$ UA,
$a = q/(1-e) \approx 17.83$ UA y período $T = a^{3/2} \approx 75.3$ años.

## Métodos implementados

| Método | Valores iniciales | Criterio de parada | Máx. iteraciones | Orden teórico |
| --- | --- | --- | --- | --- |
| Bisección | $[M-e,\,M+e]$ | $\lvert f(x_k)\rvert < 10^{-10}$ | 200 | lineal |
| Newton-Raphson | $E_0 = M$ | $\lvert x_{k+1}-x_k\rvert < 10^{-10}$ | 100 | cuadrático |
| Secante | $E_0 = M$, $E_1 = M + e/2$ | $\lvert x_{k+1}-x_k\rvert < 10^{-10}$ | 100 | $\approx 1.618$ |
| Steffensen | $E_0 = M$ | $\lvert x_{k+1}-x_k\rvert < 10^{-10}$ | 100 | cuadrático |

Todos están en `src/metodos.py` y devuelven `(xk, erk, k, conv)`: aproximación, error según el
criterio de parada, iteraciones y `1` si alcanzó la tolerancia (`0` si no).

## Estructura del proyecto

```text
KeplerHalley/
├── main.py                  # punto de entrada: ejecuta todos los experimentos
├── src/
│   ├── experimentos.py      # orquestador: corre los experimentos en orden
│   ├── metodos.py           # Bisección, Newton-Raphson, Secante y Steffensen
│   ├── problema_halley.py   # modelo de Kepler para Halley; Experimentos 1 y 2
│   ├── exp_convergencia.py  # Experimento 3: convergencia y orden estimado
│   ├── exp_barrido.py       # Experimento 4: barrido de excentricidad
│   └── animacion.py         # Experimento 5: órbita y animación
├── resultados/              # figuras y animación generadas
├── requirements.txt         # dependencias de Python
└── LICENSE
```

## Requisitos

- Python 3.10 o superior (probado en Python 3.13).
- Las dependencias de `requirements.txt`: `numpy` y `matplotlib`.
- Opcional: [ffmpeg](https://ffmpeg.org/) instalado en el sistema y disponible en el `PATH`,
  solo para generar la animación en MP4.

## Instalación y ejecución

1. Clonar el repositorio: `git clone https://github.com/stevmzz/KeplerHalley.git` y entrar con
   `cd KeplerHalley`.
2. Crear el entorno virtual con `python -m venv .venv` y activarlo:
   - Windows (PowerShell): `.venv\Scripts\Activate.ps1`
   - Linux / macOS: `source .venv/bin/activate`
3. Instalar las dependencias: `pip install -r requirements.txt`.
4. Ejecutar todos los experimentos desde la raíz del repositorio: `python main.py`.

Sin ffmpeg la corrida completa tarda unos pocos segundos; con ffmpeg tarda más, porque además
renderiza los 300 cuadros de la animación en MP4.

Para correr un experimento por separado (también desde la raíz):

```bash
python -c "from src.exp_convergencia import experimento_convergencia as e; e()"
python -c "from src import metodos; from src.problema_halley import experimento_halley_real as e; e(metodos)"
python -c "from src import metodos; from src.problema_halley import experimento_caso_dificil as e; e(metodos)"
python -m src.exp_barrido
python -m src.animacion
```

## Qué imprime

Para cada método se imprime el nombre, los valores iniciales, las iteraciones, la aproximación,
el error y el tiempo. Ejemplo real del Experimento 3 (Halley, $t = 7.5$ años):

```text
  Método: Newton-Raphson
    Valores iniciales : 0.625695
    Iteraciones       : 7
    Aproximación E    : 1.592607869374
    Error (criterio)  : 1.110e-15
    Residuo |f(E)|    : 1.110e-16
    Tiempo [s]        : 2.355e-06
    Convergió         : sí
```

## Salidas (carpeta `resultados/`)

- `convergencia_metodos.png`: error $\lvert E_k - E^*\rvert$ por iteración de los cuatro métodos (Experimento 3).
- `barrido_excentricidad.png`: figura 2x2 del barrido de $e$ con iteraciones, tiempo y error (Experimento 4).
- `orbita_halley.png`: órbita completa de Halley con todos los instantes.
- `captura_perihelio.png`: captura de la animación en el perihelio ($t = 0$).
- `captura_afelio.png`: captura de la animación en el afelio ($t = T/2$).
- `animacion_orbita_halley.mp4`: animación de la órbita. Requiere ffmpeg; si no está instalado, el programa lo avisa en consola y continúa.

## Resultados principales

Experimento 3, Halley con $t = 7.5$ años (error según el criterio de parada de cada método):

| Método | Iteraciones | Error | Orden estimado |
| --- | --- | --- | --- |
| Bisección | 33 | $8.1\times10^{-11}$ | lineal (razón media 0.48) |
| Newton-Raphson | 7 | $1.1\times10^{-15}$ | 1.99 |
| Secante | 8 | $7.1\times10^{-14}$ | 1.64 |
| Steffensen | 9 | $2.9\times10^{-15}$ | 2.00 |

- El barrido de excentricidad ($e$ de 0.05 a 0.999, 38 valores de $M$ por cada $e$) hizo 2432
  resoluciones y tuvo un solo fallo: Newton-Raphson con $e = 0.99$ y $M \approx 6.02$, que no
  converge en 100 iteraciones.
- Newton-Raphson fue el más rápido en la mediana para todas las $e$, pero en el peor caso llegó
  a 72 iteraciones ($e = 0.99$).
- Cuanto más cerca de 1 está $e$, más importan el método y el valor inicial.

## Equipo

| Integrante | Responsabilidad |
| --- | --- |
| Steven Aguilar Alvarez ([stevmzz](https://github.com/stevmzz)) | Métodos numéricos (`src/metodos.py`), experimento de convergencia, `main.py` y orquestador |
| David Cordero Zúñiga ([Cordero-GG](https://github.com/Cordero-GG)) | Modelo del problema y experimentos con la órbita real y el caso extremo (`src/problema_halley.py`) |
| Emerson Wallace Marín ([EmersonWallace](https://github.com/EmersonWallace)) | Barrido de excentricidad y animación (`src/exp_barrido.py`, `src/animacion.py`) |

## Referencias

1. GPS Directorate, *IS-GPS-800F*, cambio IRN-IS-800F-002, 25 de septiembre de 2019, Tabla 3.5-2. <https://www.gps.gov/technical/icwg/IRN-IS-800F-002.pdf>
2. ESA Navipedia, *GPS and Galileo Satellite Coordinates Computation*. <https://gssc.esa.int/navipedia/index.php/GPS_and_Galileo_Satellite_Coordinates_Computation>
3. J. M. Kohout y L. Layton, *Optimized solution of Kepler's equation*, NASA TN D-6712, 1972. <https://ntrs.nasa.gov/citations/19720016564>
4. NASA JPL Solar System Dynamics, *Small-Body Element Tables*. <https://ssd.jpl.nasa.gov/sb/elem_tables.html>
5. R. Borghi, *On the Bessel solution of Kepler's equation*, arXiv:2312.01437. <https://arxiv.org/abs/2312.01437>
6. J. D. Cook, *Solving Kepler's equation with Newton's method*, 1 de noviembre de 2022. <https://www.johndcook.com/blog/2022/11/01/kepler-newton/>

## Licencia

Distribuido bajo la licencia MIT. Ver el archivo [LICENSE](LICENSE).
