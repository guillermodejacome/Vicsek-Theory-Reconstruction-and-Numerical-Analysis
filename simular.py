"""Modelo de Vicsek. Ejecute python simular.py para simular y generar las figuras."""
import argparse  # Permite elegir entre repetir la simulación o leer las series.
from concurrent.futures import ProcessPoolExecutor  # Ejecuta réplicas independientes en varios núcleos.
from pathlib import Path  # Maneja rutas en Windows, macOS y Linux.
import numpy as np  # Opera sobre los 400 individuos a la vez.
from scipy.spatial import cKDTree  # Encuentra pares cercanos a través de bordes periódicos.

BASE = Path(__file__).resolve().parent  # Fija el directorio del proyecto junto a este archivo.
DATOS = BASE / "datos"  # Aquí se conservan los datos del paquete.
N = 400  # Número de individuos.
L = 10.0  # Lado de la caja en unidades de R.
PASOS = 5000  # Cantidad de actualizaciones tras la condición inicial.
DESCARTE = 2000  # Último paso que se excluye de los promedios.
REPLICAS = 10  # Realizaciones por cada ancho de ruido.
INDICES = sorted(set(range(0, 97, 4)) | set(range(52, 61)))  # Malla de 25 puntos más seis refinamientos.
SEMILLA = 903000  # Punto de partida de la secuencia de semillas.

def vecinos(x, y, u, v):  # Suma orientaciones en discos de radio unitario.
    C = u.copy()  # La orientación horizontal propia cuenta una vez.
    S = v.copy()  # La orientación vertical propia también cuenta.
    xy = np.column_stack([x, y])  # Cada fila es una posición.
    arbol = cKDTree(xy, boxsize=L)  # Identifica bordes opuestos de la caja.
    pares = arbol.query_pairs(1.0, output_type="ndarray")  # Recupera cada par a distancia menor o igual a R.
    i, j = pares.T  # Separa los dos extremos de cada par.
    np.add.at(C, i, u[j])  # Acumula todas las contribuciones horizontales de j a i.
    np.add.at(C, j, u[i])  # Aporta también la contribución recíproca.
    np.add.at(S, i, v[j])  # Acumula las contribuciones verticales de j a i.
    np.add.at(S, j, v[i])  # Completa la simetría de las vecindades.
    return C, S  # Ambas sumas determinan el ángulo local.

def trayectoria(tarea):  # Simula un único ruido y una réplica.
    k, j = tarea  # k fija el ruido y j identifica la realización.
    eta = k * np.pi / 48  # Convierte el índice a radianes.
    rng = np.random.default_rng(SEMILLA + 100*k + j)  # Da a cada réplica un generador propio.
    x, y = rng.uniform(0, L, (2, N))  # Distribuye las posiciones uniformemente.
    ang = rng.uniform(0, 2*np.pi, N)  # Sortea orientaciones independientes.
    serie = np.empty(PASOS + 1)  # Incluye la medición en el instante inicial.
    for n in range(PASOS + 1):  # Avanza a través de todos los instantes registrados.
        u, v = np.cos(ang), np.sin(ang)  # Proyecta las orientaciones vigentes.
        serie[n] = np.hypot(u.mean(), v.mean())  # Mide el módulo de la dirección media global.
        if n == PASOS:  # Al llegar al final queda registrada la última medición.
            break  # Evita un avance adicional.
        C, S = vecinos(x, y, u, v)  # Calcula las recomendaciones con el estado viejo.
        ref = np.where(np.hypot(C,S)>1e-12, np.arctan2(S,C), ang)  # Conserva el rumbo si la suma se anula.
        ruido = rng.uniform(-eta/2, eta/2, N)  # Genera un error para cada individuo y paso.
        nuevo = (ref + ruido) % (2*np.pi)  # Reduce los ángulos al intervalo de una vuelta.
        if (k, j, n) == (53, 0, 0):  # Guarda el primer paso de una réplica fijada de antemano.
            estado = np.column_stack([x, y, ang, C, S, ref, ruido, nuevo])  # Registra ocho variables por agente.
        x = (x + 0.03*u) % L  # Avanza horizontalmente con la dirección anterior.
        y = (y + 0.03*v) % L  # Avanza verticalmente y aplica la periodicidad.
        ang = nuevo  # Todos adoptan simultáneamente las nuevas orientaciones.
    return serie, estado if (k, j) == (53, 0) else None  # Devuelve la serie y el estado cuando corresponde.

def ejecutar(destino, trabajos):  # Coordina todas las realizaciones.
    tareas = [(k,j) for k in INDICES for j in range(REPLICAS)]  # Fija el orden del archivo de salida.
    series = np.empty((len(INDICES), REPLICAS, PASOS+1))  # Ejes de ruido, réplica y tiempo.
    with ProcessPoolExecutor(max_workers=trabajos) as grupo:  # Usa procesos con generadores independientes.
        for idx, (historia, estado) in enumerate(grupo.map(trayectoria, tareas)):  # Conserva el orden de tareas.
            fila, j = divmod(idx, REPLICAS)  # Convierte el índice lineal a dos índices.
            series[fila,j] = historia  # Almacena toda la trayectoria de polarización.
            if estado is not None:  # Selecciona la configuración ilustrada.
                local = estado  # Conserva las variables locales para la figura 1.
            if j == REPLICAS - 1:  # Informa al completar cada grupo de diez.
                print(f"Completados {idx+1}/{len(tareas)} ensayos", flush=True)  # Muestra el avance en la terminal.
    temporal = destino / "serie_temporal.npz"  # Escribe primero un archivo provisional.
    np.savez_compressed(temporal, indices=INDICES, phi=series, local=local)  # Guarda las 310 historias en un archivo.
    temporal.replace(destino / "series.npz")  # Publica el conjunto terminado.

if __name__ == "__main__":  # Protege el arranque de procesos en Windows.
    parser = argparse.ArgumentParser(description=__doc__)  # Describe el programa en la ayuda.
    parser.add_argument("--leer", action="store_true", help="Usar los datos adjuntos")  # Reproduce las figuras sin recalcular.
    parser.add_argument("--procesos", type=int, default=4, help="Procesos simultáneos")  # Regula el uso de CPU.
    opciones = parser.parse_args()  # Interpreta las opciones de la terminal.
    destino = DATOS if opciones.leer else BASE / "repeticion"  # Preserva las series entregadas.
    destino.mkdir(exist_ok=True)  # Crea la carpeta de trabajo si hace falta.
    if not opciones.leer:  # El modo completo parte del generador aleatorio.
        ejecutar(destino, opciones.procesos)  # Calcula los datos antes de dibujar.
    from analizar import generar  # Carga las herramientas gráficas solo en el proceso principal.
    generar(destino, BASE / "figuras" if opciones.leer else destino / "figuras")  # Produce las tablas y tres figuras.
