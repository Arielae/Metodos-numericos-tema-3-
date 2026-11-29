import math

# ==============================================================================
# PROYECTO FINAL TEMA 6: APLICACIÓN DE MÉTODOS NUMÉRICOS (TEMARIO TECNM)
# Método Numérico: Método de Newton-Raphson (Unidad 2 - Tema 2.5)
# Aplicación: Optimización de Presión Crítica de Autoencendido (Knock) y
#             Ángulo de Avance de Chispa en Motor de Combustión Interna
# Alumna: Ariel Sánchez Ávila | ITESA - Ing. en Sistemas Automotrices
# ==============================================================================

"""
PSEUDOCÓDIGO DEL MÉTODO DE NEWTON-RAPHSON
-----------------------------------------
INICIO
    DEFINIR función f(x) y su derivada df(x)
    LEER valor inicial x0, tolerancia tol, máximo de iteraciones max_iter
    i <- 0
    error <- 100.0
    MIENTRAS (error > tol) Y (i < max_iter) HACER
        SI df(x0) == 0 ENTONCES
            ESCRIBIR "Error: Derivada nula, división por cero"
            DETENER
        FIN SI
        x1 <- x0 - f(x0) / df(x0)
        SI x1 != 0 ENTONCES
            error <- ABS((x1 - x0) / x1) * 100
        FIN SI
        IMPRIMIR i, x0, x1, f(x1), error
        x0 <- x1
        i <- i + 1
    FIN MIENTRAS
    RETORNAR x1, error, i
FIN
"""

# ------------------------------------------------------------------------------
# SUBRUTINA PRINCIPAL: MÉTODO DE NEWTON-RAPHSON (PROGRAMACIÓN MODULAR)
# ------------------------------------------------------------------------------
def newton_raphson(f, df, x0, tol=1e-6, max_iter=50):
    """
    Subrutina modular que encuentra la raíz de f(x) = 0 mediante Newton-Raphson.
    Parámetros:
        f        : función objetivo f(x)
        df       : primera derivada f'(x)
        x0       : estimación inicial
        tol      : tolerancia porcentual relativa (%)
        max_iter : límite de iteraciones
    """
    print(f"{'Iter':>4} | {'x_i':>12} | {'x_{i+1}':>12} | {'f(x_{i+1})':>14} | {'Error Rel [%]':>14}")
    print("-" * 68)
    
    for i in range(1, max_iter + 1):
        fx = f(x0)
        dfx = df(x0)
        
        if abs(dfx) < 1e-12:
            raise ZeroDivisionError("Derivada cercana a cero. El método diverge.")
            
        x1 = x0 - (fx / dfx)
        error_rel = abs((x1 - x0) / x1) * 100 if x1 != 0 else 0.0
        
        print(f"{i:4d} | {x0:12.6f} | {x1:12.6f} | {f(x1):14.6e} | {error_rel:14.6f}")
        
        if error_rel < tol:
            print("-" * 68)
            return x1, error_rel, i
            
        x0 = x1
        
    print("-" * 68)
    return x0, error_rel, max_iter


# ------------------------------------------------------------------------------
# CASO DE PRUEBA 1 (CASO REAL): RELACIÓN DE COMPRESIÓN CRÍTICA ANTE DETONACIÓN
# Ecuación no lineal de equilibrio térmico-volumétrico en cámara:
# f(r) = 1.45 * r^1.35 - 18.2 * ln(r) - 12.5 = 0
# donde 'r' es la relación de compresión (V_max / V_min)
# ------------------------------------------------------------------------------
def f_compresion(r):
    return 1.45 * (r ** 1.35) - 18.2 * math.log(r) - 12.5

def df_compresion(r):
    return (1.45 * 1.35) * (r ** 0.35) - (18.2 / r)


# ------------------------------------------------------------------------------
# CASO DE PRUEBA 2: ÁNGULO ÓPTIMO DE AVANCE DE ENCENDIDO (GRADOS APMS)
# Ecuación de par máximo al freno (MBT):
# g(theta) = cos(theta) - 0.85 * theta + 0.35 = 0   (theta en radianes)
# ------------------------------------------------------------------------------
def f_avance(theta):
    return math.cos(theta) - 0.85 * theta + 0.35

def df_avance(theta):
    return -math.sin(theta) - 0.85


# ------------------------------------------------------------------------------
# EJECUCIÓN PRINCIPAL DEL PROGRAMA
# ------------------------------------------------------------------------------
if __name__ == "__main__":
    print("====================================================================")
    print("   APLICACIÓN AUTOMOTRIZ - MÉTODO DE NEWTON-RAPHSON (TEMA 2.5)      ")
    print("====================================================================\n")

    # Ejecución Caso de Prueba 1 (Caso Real)
    print(">>> CASO REAL 1: Relación de Compresión Crítica (r) en Cilindro")
    print("Modelo: f(r) = 1.45*r^1.35 - 18.2*ln(r) - 12.5 = 0 | x0 = 10.0\n")
    raiz_r, err_r, it_r = newton_raphson(f_compresion, df_compresion, x0=10.0, tol=1e-5)
    print(f"RESULTADO CASO 1: Relación de compresión óptima r = {raiz_r:.6f}:1 "
          f"(Error = {err_r:.6f}% en {it_r} iteraciones)\n\n")

    # Ejecución Caso de Prueba 2
    print(">>> CASO DE PRUEBA 2: Ángulo Óptimo de Avance de Chispa (theta)")
    print("Modelo: g(theta) = cos(theta) - 0.85*theta + 0.35 = 0 | x0 = 0.5 rad\n")
    raiz_th, err_th, it_th = newton_raphson(f_avance, df_avance, x0=0.5, tol=1e-5)
    grados = math.degrees(raiz_th)
    print(f"RESULTADO CASO 2: Avance óptimo = {raiz_th:.6f} rad ({grados:.2f}° APMS) "
          f"(Error = {err_th:.6f}% en {it_th} iteraciones)")
