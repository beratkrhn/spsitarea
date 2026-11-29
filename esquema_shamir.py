"""Codigo completo para implementar el esquema de Shamir para compartir secretos.

Asignatura: Seguridad y protección de sistemas informaticos.
Grado: Ingenieria Informatica
Autores: Silvia Martín-Benito y Berat Karahan
Grupo: 18

Contiene todo el codigo del cuaderno, en el mismo orden. Ejecutar con:  python3 esquema_shamir.py
"""


import secrets
import subprocess
import time
from random import SystemRandom
from itertools import combinations, product



# ======================================================================
# Reparto
# ======================================================================



def generar_primo(bits):
    """Función para generar un primo de exactamente tamaño 'bits', usando openssl, (no depende del secreto)."""
    resultado = subprocess.run(
        ["openssl", "prime", "-generate", "-bits", str(bits)],
        capture_output=True, text=True, check=True,
    )
    return int(resultado.stdout.strip())


def evaluar_polinomio(coeficientes, x, p):
    """Funcion para evaluar a0 + a1*x + ... + a_{t-1}*x^(t-1) mod p con el metodo de Horner."""
    resultado = 0
    for c in reversed(coeficientes):
        resultado = (resultado * x + c) % p
    return resultado


def reparto(s, n, t, bits_max):
    """
    Funcion para realizar el reparto de Shamir <n, t>.

    s        -- secreto (entero, 0 <= s < 2^bits_max)
    n, t     -- n >= 3 y 2 <= t <= n
    bits_max -- tamano maximo (en bits) de cualquier secreto posible

    Devuelve (p, participaciones) con participaciones = [(x_i, y_i), ...].
    """
    # Controñl de errores parametros de entrada
    if n < 3 or not (2 <= t <= n):
        raise ValueError("Se requiere n >= 3 y 2 <= t <= n")
    if bits_max < 1 or not (0 <= s < 2 ** bits_max):
        raise ValueError("El secreto no cabe en bits_max bits")

    # Primo publico independiente de s. Con b bits, p >= 2^(b-1) > cualquier
    # secreto de <= b-1 bits; ademas exigimos que p > n.
    b = max(bits_max + 1, n.bit_length() + 1)
    p = generar_primo(b)

    # Coeficientes a_1..a_{t-1} uniformes en Z_p (el 0 incluido); a_0 = s.
    coeficientes = [s] + [secrets.randbelow(p) for _ in range(t - 1)]

    # n puntos x_i distintos dos a dos en Z_p^* = {1, ..., p-1}.
    # (muestreo por rechazo: range(1, p) es demasiado grande para sample() si p es enorme)
    xs = set()
    while len(xs) < n:
        xs.add(1 + secrets.randbelow(p - 1))
    xs = list(xs)
    SystemRandom().shuffle(xs)

    participaciones = [(x, evaluar_polinomio(coeficientes, x, p)) for x in xs]
    # devolver el primo y el conjunto de participaciones, que son de la forma (x_i, y_i)
    return p, participaciones



secreto = 123456789
p, partes = reparto(s=secreto, n=5, t=3, bits_max=32)
print(' apartado a) Reparto.')
print('p =', p)
for x, y in partes:
    print(f'<{x}, {y}>')
print('\n')


# ======================================================================
# Recuperación
# ======================================================================



def recuperar(p, participaciones):
    """Funcion para recuperar s = p(0) a partir de t participaciones (x, y) con interpolacion de Newton en Z_p."""
    t = len(participaciones)

    # divide las participaciones en dos listas, las x's por un lado y las y's por otro: x = [x_0, ..., x_{t-1}], column = [y_0, ..., y_{t-1}]
    x = []
    column = []
    for point in participaciones:
        x.append(point[0] % p)
        column.append(point[1] % p)
        
    # c[k] son los coeficientes de Newton (diferencias divididas), c[0] = y_0
    c = [column[0]]

    #constriumos la tabla de diferencias divididas, columna por columna
    for k in range(1, t):
        new_column = []
        # obtenemos la siguiente columna de diferencias divididas a partir de la anterior
        # operacion modular: (y_{i+1} - y_i) / (x_{i+k} - x_i) mod p
        for i in range(0, t - k):
            numerator = (column[i + 1] - column[i]) % p
            denominator = (x[i + k] - x[i]) % p
            new_column.append(numerator * pow(denominator, -1, p) % p)
        column = new_column
        c.append(column[0])

    # evaluar p(0) desde dentro hacia afuera (esquema de Horner)
    result = c[t - 1]
    for k in range(t - 2, -1, -1):
        result = (c[k] + (-x[k]) * result) % p

    # devolver el resultado, s si las participaciones son correctas, o un valor incorrecto si no lo son
    return result



recuperado = recuperar(p, partes[:3])
print(' apartado b) Recuperación.')
print('Secreto original:', secreto)
print('Secreto recuperado:', recuperado)
assert recuperado == secreto
print('\n')


# ======================================================================
# Comprobación
# ======================================================================



def comprobacion_ejemplo():
    """Funcion que reproduce el ejemplo 8.6.1 de los apuntes"""
    # valores del ejemplo 8.6.1 de los apuntes
    p = 1499
    s = 1132
    t = 7
    # Polinomio de cifrado: 1132 + 1096x + 904x^2 + 474x^3 + 885x^4 + 590x^5 + 1033x^6
    coeficientes = [s, 1096, 904, 474, 885, 590, 1033]
    # valores de x para las participaciones
    xs = [927, 779, 432, 1069, 740, 1445, 1111, 464, 44, 938]
    # participaciones esperadas según los apuntes
    esperadas = [(927, 423), (779, 630), (432, 1135), (1069, 696), (740, 269),
                 (1445, 1054), (1111, 1101), (464, 467), (44, 546), (938, 1216)]

    # primero, Comprobar que las diez participaciones generadas por la función evaluar_polinomio coinciden con las esperadas de los apuntes.
    participaciones = [(x, evaluar_polinomio(coeficientes, x, p)) for x in xs]
    print("Participaciones esperadas:")
    for i, (x, y) in enumerate(esperadas, start=1):
        print(f"  P{i}. <{x}; {y}>")
    assert participaciones == esperadas, "Las participaciones no coinciden"
    print("Participaciones obtenidas:")
    for i, (x, y) in enumerate(participaciones, start=1):
        print(f"  P{i}. <{x}; {y}>")

    # después, comprobar que con cualesquiera 7 de las 10 participaciones se recupera el secreto esperado, s = 1132.
    combinaciones = list(combinations(participaciones, t))
    for subconjunto in combinaciones:
        assert recuperar(p, list(subconjunto)) == s
    print(f"Las {len(combinaciones)} combinaciones de {t} participaciones recuperan s = {s}")



print(' apartado c) Comprobación')
comprobacion_ejemplo()
print('\n')



# ======================================================================
# Umbral
# ======================================================================




def comprobacion_umbral(n=10, t=7, bits_max=32, pruebas=200):
    """Funcion para ver que t participaciones recuperan siempre s y que t-1, en general no."""
    # generar un secreto aleatorio, el primo p y n participaciones
    secreto = secrets.randbelow(2 ** bits_max)
    p, participaciones = reparto(secreto, n, t, bits_max)
    azar = SystemRandom()

    # Comprobar que con t participaciones elegidas al azar: siempre se recupera secreto
    aciertos_t = 0
    for _ in range(pruebas):
        subconjunto = azar.sample(participaciones, t)
        if recuperar(p, subconjunto) == secreto:
            aciertos_t += 1

    #Comprobar que con t-1 participaciones elegidas al azar: se obtiene otro valor distinto a secreto
    aciertos_t_menos_1 = 0
    for _ in range(pruebas):
        subconjunto = azar.sample(participaciones, t - 1)
        if recuperar(p, subconjunto) == secreto:
            aciertos_t_menos_1 += 1

    # Imprimir los resultados
    print(f"n = {n}, t = {t}, p = {p}, secreto = {secreto}")
    print(f"Con {t} participaciones: s recuperado en {aciertos_t} de {pruebas} pruebas")
    print(f"Con {t - 1} participaciones: s recuperado en {aciertos_t_menos_1} de {pruebas} pruebas")
    assert aciertos_t == pruebas
    return aciertos_t, aciertos_t_menos_1



print(' apartado d) Umbral')
comprobacion_umbral()




def tabla_ejemplo_p5():
    """Funcion para reproducir el ejemplo de los apuntes: p = 5, t = 3, participaciones <1; 3> y <2; 1>.
    Para cada secreto s' muestra el unico polinomio s' + a1*x + a2*x^2 que pasa por ellas."""
    # valores del ejemplo de los apuntes
    p, conocidas = 5, [(1, 3), (2, 1)]
    print("s'  a1  a2")
    # Construir todos los polinomios de grado 2 en Z_5 y comprobar cuales pasan por las dos participaciones conocidas
    for s_candidato in range(p):
        for a1, a2 in product(range(p), repeat=2):
            if all(evaluar_polinomio([s_candidato, a1, a2], x, p) == y for x, y in conocidas):
                print(f"{s_candidato:>2}  {a1:>2}  {a2:>2}")


tabla_ejemplo_p5()



def contar_polinomios(p, t, participaciones_conocidas, s_candidato):
    """
    Funcion auxiliar para contar, probando TODOS los polinomios de grado <= t-1 con coeficientes en Z_p
    (hay p^t), cuantos pasan por las participaciones conocidas y cumplen f(0) = s_candidato.
    Solo sirve para p y t pequenos.
    """
    total = 0
    # Construir todos los polinomios de grado <= t-1 en Z_p y comprobar cuales pasan por las participaciones conocidas
    for coef in product(range(p), repeat=t - 1):
        coeficientes = [s_candidato] + list(coef)
        if all(evaluar_polinomio(coeficientes, x, p) == y
               for x, y in participaciones_conocidas):
            total += 1

    # Devolver el numero total de polinomios que cumplen las condiciones
    return total


def comprobacion_teorema(p=7, t=4, conocidas=((1, 3), (2, 5))):
    """Funcion para comprobar el teorema 8.6.2: para cada s' en Z_p, cuenta los polinomios compatibles: deberian ser p^(t-k-1)."""
    k = len(conocidas)
    # valor teorico esperado segun el teorema 8.6.2
    esperado = p ** (t - k - 1)
    print(f"p = {p}, t = {t}, k = {k} participaciones conocidas: {list(conocidas)}")
    print(f"Teorema 8.6.2: debe haber p^(t-k-1) = {esperado} polinomios para cada s'")
    # Comprobar el teorema para cada s' en Z_p
    for s_candidato in range(p):
        cantidad = contar_polinomios(p, t, conocidas, s_candidato)
        print(f"  s' = {s_candidato}: {cantidad} polinomios")
        assert cantidad == esperado


comprobacion_teorema()
print('\n')



# ======================================================================
# Uso realista
# ======================================================================

def uso_realista():
    """Funcion para un caso realista; permite repartir una clave AES de 256 bits entre n = 5 con umbral t = 3."""
    n, t = 5, 3

    # primero, generar la clave AES-256 aleatoria y su conversion a numero entero.
    clave = secrets.token_bytes(32)
    secreto = int.from_bytes(clave, "big")

    # segundo, realizar el reparto: secretos de hasta 256 bits -> primo de 257 bits (p > s).
    p, participaciones = reparto(secreto, n, t, bits_max=256)
    print("Clave original (hex):", clave.hex())
    print(f"Primo p de {p.bit_length()} bits")
    for i, (x, y) in enumerate(participaciones, start=1):
        print(f"  P{i}: x = {x}\n      y = {y}")

    # tercero, recuperacion con tres participaciones elegidas al azar.
    elegidas = SystemRandom().sample(participaciones, t)
    recuperado = recuperar(p, elegidas)

    # cuarto, transformacion del numero a bytes.
    clave_recuperada = recuperado.to_bytes(32, "big")
    print("Clave recuperada (hex):", clave_recuperada.hex())
    assert clave_recuperada == clave
    print("La clave recuperada coincide con la original")

print(' apartado e) Uso realista')
uso_realista()
print('\n')



# ======================================================================
# Interpolación de Lagrange
# ======================================================================


def recuperar_lagrange(p, participaciones):
    """Funcion para recuperar s = p(0) a partir de t participaciones (x, y) mediante la
    interpolacion de Lagrange en Z_p."""
    t = len(participaciones)

    # separar las participaciones en valores x e y (todo mod p)
    x = []
    y = []
    for point in participaciones:
        x.append(point[0] % p)
        y.append(point[1] % p)

    # p(0) = suma de y_i * L_i(0), con L_i(0) = prod_{j != i} (0 - x_j) / (x_i - x_j)
    result = 0
    for i in range(t):
        numerator = 1
        denominator = 1
        # calcular el numerador y denominador de L_i(0)
        for j in range(t):
            if j != i:
                numerator = numerator * (-x[j]) % p
                denominator = denominator * (x[i] - x[j]) % p
        # dividir entre el denominador = multiplicar por su inverso modulo p
        result = (result + y[i] * numerator * pow(denominator, -1, p)) % p

    return result


def comparacion_newton_lagrange(pruebas=200, repeticiones=20):
    """Funcion para comparar resultados y tiempos de ejecución para las 
    implementaciones de recuperar hechas con Newton y Lagrange."""

    # comprobar que se obtienen los mismos resultados en repartos aleatorios (y en el ejemplo 8.6.1).
    azar = SystemRandom()
    for _ in range(pruebas):
        n = azar.randint(3, 10)
        t = azar.randint(2, n)
        # generar un secreto aleatorio de 8, 32, 128 o 256 bits
        bits = azar.choice([8, 32, 128, 256])
        secreto = secrets.randbelow(2 ** bits)
        # generar el reparto y elegir t participaciones al azar
        p, participaciones = reparto(secreto, n, t, bits)
        elegidas = azar.sample(participaciones, t)
        # recuperar con Newton y Lagrange y comprobar que coinciden con el secreto
        r_newton = recuperar(p, elegidas)
        r_lagrange = recuperar_lagrange(p, elegidas)
        assert r_newton == r_lagrange == secreto
    print(f"Newton y Lagrange coinciden con el secreto en {pruebas} repartos aleatorios")

    # medir tiempos con claves de 256 bits (primo de 257 bits) y distintos tamaños de t.
    print(f"\n{'t':>5} {'Newton (ms)':>14} {'Lagrange (ms)':>15} {'Newton/Lagrange':>16}")
    resultados = []
    for t in [3, 5, 10, 20, 50, 100, 200]:
        secreto = secrets.randbelow(2 ** 256)
        p, participaciones = reparto(secreto, t, t, 256)

        # medir tiempo de ejecución de recuperar con Newton 
        inicio = time.perf_counter()
        for _ in range(repeticiones):
            recuperar(p, participaciones)
        tiempo_newton = (time.perf_counter() - inicio) / repeticiones * 1000

        # medir tiempo de ejecución de recuperar con Lagrange
        inicio = time.perf_counter()
        for _ in range(repeticiones):
            recuperar_lagrange(p, participaciones)
        tiempo_lagrange = (time.perf_counter() - inicio) / repeticiones * 1000

        print(f"{t:>5} {tiempo_newton:>14.3f} {tiempo_lagrange:>15.3f} {tiempo_newton / tiempo_lagrange:>16.2f}")
        resultados.append((t, tiempo_newton, tiempo_lagrange))
    # devolver los resultados de la comparacion de tiempos
    return resultados

print(' apartado f) (Opcional.) Lagrange')
resultados = comparacion_newton_lagrange()
print('\n')