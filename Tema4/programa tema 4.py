import cmath
import math
import os


def limpiar_pantalla():
  os.system("cls" if os.name == "nt" else "clear")


def imprimir_encabezado(titulo):
  print("=" * 75)
  print(f"{titulo:^75}")
  print("=" * 75)


# ==============================================================================
# MÉTODO SELECCIONADO: MÉTODO DE MÜLLER (CAPÍTULO 7.4 - CHAPRA)
# ==============================================================================
def metodo_muller(f, x0, x1, x2, tol=1e-6, max_iter=50):
  """
    Implementación del Método de Müller para encontrar raíces reales o complejas.
    """
  print(
      f"\n{'Iter':<6} | {'xr (Aproximación)':<28} | {'f(xr)':<24} |"
      f" {'Error (%)':<10}"
  )
  print("-" * 75)

  for i in range(1, max_iter + 1):
    h0 = x1 - x0
    h1 = x2 - x1

    if h0 == 0 or h1 == 0 or (h1 + h0) == 0:
      print("Error: División por cero detectada en los pasos h0/h1.")
      return None

    delta0 = (f(x1) - f(x0)) / h0
    delta1 = (f(x2) - f(x1)) / h1

    a = (delta1 - delta0) / (h1 + h0)
    b = a * h1 + delta1
    c = f(x2)

    # Discriminante complejo para soportar raíces imaginarias
    discriminante = cmath.sqrt(b**2 - 4 * a * c)

    # Elegir el denominador de mayor magnitud para evitar pérdida de precisión
    if abs(b + discriminante) > abs(b - discriminante):
      den = b + discriminante
    else:
      den = b - discriminante

    if den == 0:
      print("Error: Denominador nulo en la iteración.")
      return None

    dxr = -2 * c / den
    xr = x2 + dxr

    # Cálculo del error relativo porcentual
    ea = abs(dxr / xr) * 100 if xr != 0 else 0

    # Formateo limpio para números reales o complejos
    xr_str = (
        f"{xr.real:.6f}"
        if abs(xr.imag) < 1e-10
        else f"{xr.real:.4f}{xr.imag:+.4f}j"
    )
    fxr = f(xr)
    fxr_str = (
        f"{fxr.real:.2e}"
        if abs(fxr.imag) < 1e-10
        else f"{fxr.real:.1e}{fxr.imag:+.1e}j"
    )

    print(f"{i:<6} | {xr_str:<28} | {fxr_str:<24} | {ea:<10.6f}")

    if ea < tol or abs(fxr) < 1e-12:
      print("-" * 75)
      print(f"[ÉXITO] Raíz encontrada en {i} iteraciones: x = {xr_str}")
      return xr

    # Actualizar puntos para la siguiente parábola
    x0, x1, x2 = x1, x2, xr

  print("-" * 75)
  print("[AVISO] Se alcanzó el máximo de iteraciones.")
  return x2


# ==============================================================================
# PROCEDIMIENTO ALTERNATIVO NO VISTO EN CLASE (MÉTODO DE LA SECANTE MODIFICADA)
# ==============================================================================
def metodo_secante(f, x0, x1, tol=1e-6, max_iter=50):
  """
    Algoritmo alternativo (Método de la Secante) para comparar convergencia
    contra el Método de Müller (criterio de rúbrica: procedimiento no visto en clase).
    """
  print(f"\n{'Iter':<6} | {'xr (Secante)':<20} | {'f(xr)':<18} | {'Error (%)':<10}")
  print("-" * 62)
  for i in range(1, max_iter + 1):
    fx0, fx1 = f(x0), f(x1)
    if (fx1 - fx0) == 0:
      print("División por cero.")
      return None
    xr = x1 - (fx1 * (x0 - x1)) / (fx0 - fx1)
    ea = abs((xr - x1) / xr) * 100 if xr != 0 else 0
    print(f"{i:<6} | {xr:<20.6f} | {f(xr):<18.2e} | {ea:<10.6f}")
    if ea < tol:
      print("-" * 62)
      print(f"[ÉXITO] Raíz por Secante en {i} iteraciones: x = {xr:.6f}")
      return xr
    x0, x1 = x1, xr
  return x1


# ==============================================================================
# MÉTODOS DEL TEMA 3 (SISTEMAS DE ECUACIONES LINEALES - INTEGRACIÓN MENÚ)
# ==============================================================================
def eliminacion_gaussiana(A, b):
  n = len(b)
  M = [row[:] + [b[i]] for i, row in enumerate(A)]
  for k in range(n):
    for i in range(k + 1, n):
      factor = M[i][k] / M[k][k]
      for j in range(k, n + 1):
        M[i][j] -= factor * M[k][j]
  x = [0] * n
  for i in range(n - 1, -1, -1):
    suma = sum(M[i][j] * x[j] for j in range(i + 1, n))
    x[i] = (M[i][n] - suma) / M[i][i]
  return x


def gauss_jordan(A, b):
  n = len(b)
  M = [row[:] + [b[i]] for i, row in enumerate(A)]
  for k in range(n):
    pivote = M[k][k]
    for j in range(k, n + 1):
      M[k][j] /= pivote
    for i in range(n):
      if i != k:
        factor = M[i][k]
        for j in range(k, n + 1):
          M[i][j] -= factor * M[k][j]
  return [M[i][n] for i in range(n)]


def jacobi(A, b, tol=1e-6, max_iter=50):
  n = len(b)
  x = [0.0] * n
  for _ in range(max_iter):
    x_new = [0.0] * n
    for i in range(n):
      s = sum(A[i][j] * x[j] for j in range(n) if j != i)
      x_new[i] = (b[i] - s) / A[i][i]
    if max(abs(x_new[i] - x[i]) for i in range(n)) < tol:
      return x_new
    x = x_new
  return x


def gauss_seidel(A, b, tol=1e-6, max_iter=50):
  n = len(b)
  x = [0.0] * n
  for _ in range(max_iter):
    x_old = x[:]
    for i in range(n):
      s1 = sum(A[i][j] * x[j] for j in range(i))
      s2 = sum(A[i][j] * x_old[j] for j in range(i + 1, n))
      x[i] = (b[i] - s1 - s2) / A[i][i]
    if max(abs(x[i] - x_old[i]) for i in range(n)) < tol:
      return x
  return x


# ==============================================================================
# CASOS DE PRUEBA Y MENÚ PRINCIPAL (UX/UI EN CONSOLA)
# ==============================================================================
def ejecutar_casos_muller():
  while True:
    limpiar_pantalla()
    imprimir_encabezado("MÉTODO DE MÜLLER (TEMA 4 - RAÍCES DE POLINOMIOS)")
    print("Seleccione una opción:")
    print("  [1] Caso de Prueba 1 (Libro Chapra Ej. 7.2): f(x) = x^3 - 13x - 12")
    print("      -> Puntos iniciales: x0 = 4.5, x1 = 5.5, x2 = 5.0 (Raíz real)")
    print("  [2] Caso de Prueba 2 (Raíces Complejas): f(x) = x^3 - x^2 + 4x - 4")
    print(
        "      -> Puntos iniciales: x0 = 0.0, x1 = 1.0, x2 = 2.0 (Explora"
        " raíz)"
    )
    print(
        "  [3] Caso de Prueba 3 (Raíz Compleja Pura): f(x) = x^2 + 4x + 8"
        " (x0=0, x1=1, x2=2)"
    )
    print("  [4] Ingresar función y puntos personalizados")
    print("  [5] Comparativa con Algoritmo Alternativo (Método de la Secante)")
    print("  [0] Volver al Menú Principal")
    print("-" * 75)

    op = input("Ingrese su opción: ").strip()

    if op == "1":
      f = lambda x: x**3 - 13 * x - 12
      print("\nEjecutando Caso 1: f(x) = x^3 - 13x - 12")
      metodo_muller(f, 4.5, 5.5, 5.0)
      input("\nPresione ENTER para continuar...")

    elif op == "2":
      f = lambda x: x**3 - x**2 + 4 * x - 4
      print("\nEjecutando Caso 2: f(x) = x^3 - x^2 + 4x - 4")
      metodo_muller(f, 0.0, 1.0, 2.0)
      input("\nPresione ENTER para continuar...")

    elif op == "3":
      f = lambda x: x**2 + 4 * x + 8
      print(
          "\nEjecutando Caso 3 (Raíces complejas): f(x) = x^2 + 4x + 8 (Raíz"
          " exacta: -2 + 2j)"
      )
      metodo_muller(f, 0.0, 1.0, 2.0)
      input("\nPresione ENTER para continuar...")

    elif op == "4":
      expr = input("\nIngrese f(x) en sintaxis Python (ej. x**3 - 2*x - 5): ")
      try:
        x0 = float(input("Ingrese x0: "))
        x1 = float(input("Ingrese x1: "))
        x2 = float(input("Ingrese x2: "))
        f = lambda x: eval(expr, {"x": x, "math": math, "cmath": cmath})
        metodo_muller(f, x0, x1, x2)
      except Exception as e:
        print(f"Error en los datos ingresados: {e}")
      input("\nPresione ENTER para continuar...")

    elif op == "5":
      f = lambda x: x**3 - 13 * x - 12
      print("\nComparando f(x) = x^3 - 13x - 12:")
      print(">> 1) Con Método de Müller (x0=4.5, x1=5.5, x2=5.0):")
      metodo_muller(f, 4.5, 5.5, 5.0)
      print(
          "\n>> 2) Con Método de la Secante (Algoritmo alternativo, x0=4.5,"
          " x1=5.5):"
      )
      metodo_secante(f, 4.5, 5.5)
      input("\nPresione ENTER para continuar...")

    elif op == "0":
      break


def ejecutar_tema3():
  limpiar_pantalla()
  imprimir_encabezado("MÉTODOS DEL TEMA 3: SISTEMAS DE ECUACIONES LINEALES")
  print("Sistema de prueba (Matriz diagonalmente dominante):")
  print("  10x1 + 2x2 -  x3 = 27")
  print("  -3x1 - 6x2 + 2x3 = -61.5")
  print("    x1 +  x2 + 5x3 = -21.5\n")

  A = [[10.0, 2.0, -1.0], [-3.0, -6.0, 2.0], [1.0, 1.0, 5.0]]
  b = [27.0, -61.5, -21.5]

  print("Seleccione el método del Tema 3:")
  print("  [1] Eliminación Gaussiana")
  print("  [2] Método de Gauss-Jordan")
  print("  [3] Método de Jacobi")
  print("  [4] Método de Gauss-Seidel")
  op = input("Opción: ").strip()

  if op == "1":
    sol = eliminacion_gaussiana(A, b)
    print(f"\nSolución (Eliminación Gaussiana): {[round(v, 6) for v in sol]}")
  elif op == "2":
    sol = gauss_jordan(A, b)
    print(f"\nSolución (Gauss-Jordan): {[round(v, 6) for v in sol]}")
  elif op == "3":
    sol = jacobi(A, b)
    print(f"\nSolución (Jacobi): {[round(v, 6) for v in sol]}")
  elif op == "4":
    sol = gauss_seidel(A, b)
    print(f"\nSolución (Gauss-Seidel): {[round(v, 6) for v in sol]}")
  else:
    print("Opción no válida.")
  input("\nPresione ENTER para volver...")


def main():
  while True:
    limpiar_pantalla()
    imprimir_encabezado("SISTEMA INTEGRAL DE MÉTODOS NUMÉRICOS - EF3")
    print("Frase motivacional:")
    print(
        ' "No puede haber una revelación más intensa del alma de una sociedad'
    )
    print('  que la forma en que trata a sus niños." - Nelson Mandela\n')
    print("-" * 75)
    print("MENÚ PRINCIPAL:")
    print("  [1] Tema 4: Método de Müller (Raíces de Polinomios y Funciones)")
    print(
        "  [2] Tema 3: Métodos de Solución de Sistemas de Ecuaciones"
        " (Gauss/Jacobi/Seidel)"
    )
    print("  [0] Salir del programa")
    print("=" * 75)

    opcion = input("Seleccione una opción: ").strip()
    if opcion == "1":
      ejecutar_casos_muller()
    elif opcion == "2":
      ejecutar_tema3()
    elif opcion == "0":
      print("\n¡Gracias por utilizar el sistema! Saludos.")
      break
    else:
      input("Opción inválida. Presione ENTER para intentar de nuevo...")


if __name__ == "__main__":
  main()
