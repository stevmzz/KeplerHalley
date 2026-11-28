"""
Orquestador: ejecuta los experimentos del proyecto en orden.

Orden de ejecución (con la numeración de la presentación):
    Experimento 3: convergencia de los métodos      (src/exp_convergencia.py)
    Experimento 1: órbita real del cometa Halley    (src/problema_halley.py)
    Experimento 2: caso extremo e = 0.999, M = 0.01 (src/problema_halley.py)
    Experimento 4: barrido de excentricidad         (src/exp_barrido.py)
    Experimento 5: órbita y animación               (src/animacion.py)

Cada experimento imprime sus resultados en consola; las figuras y la
animación se guardan en resultados/.
"""
from src import metodos
from src.exp_convergencia import experimento_convergencia
from src.problema_halley import experimento_halley_real, experimento_caso_dificil
from src.exp_barrido import experimento_barrido
from src.animacion import generar_animacion


def correr_todo():
    """Corre los experimentos del proyecto."""
    experimento_convergencia()                  # Experimento 3: convergencia
    experimento_halley_real(metodos)            # Experimento 1: órbita real
    experimento_caso_dificil(metodos)           # Experimento 2: caso extremo
    experimento_barrido()                       # Experimento 4: barrido de excentricidad
    generar_animacion()                         # Experimento 5: órbita y animación
    print("\nListo.")
