"""
Punto de entrada del proyecto: ejecuta todos los experimentos.

Se corre desde la raíz del repositorio con `python main.py`. Delega en
src.experimentos.correr_todo, que ejecuta los experimentos en orden, imprime
sus resultados en consola y guarda las figuras y la animación en resultados/.
"""
from src.experimentos import correr_todo

if __name__ == "__main__":
    correr_todo()
