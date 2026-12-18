"""Recorrido numérico desde un microestado hasta la tabla del artículo."""
import numpy as np  # Permite sumar las flechas y comprobar las operaciones.
from simular import DATOS, N, L, DESCARTE  # Comparte la geometría y el intervalo de medición.

def explicar(carpeta=DATOS):  # Acepta los datos adjuntos o una simulación recién calculada.
    with np.load(carpeta/"series.npz",allow_pickle=False) as datos:  # Lee las historias sin ejecutar objetos.
        indices = datos["indices"]  # El índice k representa el ruido k*pi/48.
        phi = datos["phi"]  # Los ejes son ruido, réplica y tiempo.
        local = datos["local"]  # Conserva la primera decisión de los 400 individuos para k=53 y réplica 0.
    fila = int(np.flatnonzero(indices==53)[0])  # En la malla, k=53 ocupa la fila 14 contando desde cero.
    eta = indices[fila]*np.pi/48  # Fija el ancho de ruido de toda la historia.
    x,y,theta,C,S,alfa,xi,nuevo = local.T  # Una columna por variable, una fila por agente.
    i = 5  # En Python la sexta ave ocupa la posición 5.
    dx = (x-x[i]+L/2)%L-L/2  # Toma la imagen más próxima en horizontal.
    dy = (y-y[i]+L/2)%L-L/2  # Repite la operación en vertical.
    distancia = np.hypot(dx,dy)  # Calcula la distancia euclídea periódica en unidades del radio.
    vecinos = np.flatnonzero(distancia<=1)  # Incluye al propio individuo en la vecindad.
    u = np.cos(theta)  # Componentes horizontales de los 400 rumbos iniciales.
    v = np.sin(theta)  # Componentes verticales de esos mismos rumbos.
    c = u[vecinos].sum()  # Solo los vecinos contribuyen al consejo horizontal.
    s = v[vecinos].sum()  # Solo los vecinos contribuyen al consejo vertical.
    np.testing.assert_allclose([c,s],[C[i],S[i]])  # Verifica el cálculo rápido del árbol con distancias directas.
    direccion = np.arctan2(s,c) if np.hypot(c,s)>1e-12 else theta[i]  # Recupera el cuadrante o conserva el rumbo.
    giro = (direccion+xi[i])%(2*np.pi)  # Añade el error sorteado en la trayectoria original.
    np.testing.assert_allclose(giro,nuevo[i])  # Comprueba la flecha naranja de la figura 1.
    posicion = ((x[i]+.03*u[i])%L,(y[i]+.03*v[i])%L)  # La posición usa la orientación anterior.
    aportes = np.column_stack([np.arange(N),dx,dy,distancia,theta,u,v])  # Reúne las entradas de la tabla del guion.
    np.savetxt(carpeta/"aportes.csv",aportes[vecinos],delimiter=",",comments="",header="i,dx,dy,d,theta,cos,sin")  # Guarda las diez filas.
    print(f"1. En la figura 1, k=53 da eta={eta:.6f} rad. Agente {i}, aportes {vecinos}.")  # Identifica el ejemplo.
    print(f"   C={c:.6f}, S={s:.6f}, consejo={direccion:.6f}, error={xi[i]:.6f}, rumbo={giro:.6f}.")  # Expone el giro.
    print(f"   Siguiente posicion en radios: ({posicion[0]:.6f}, {posicion[1]:.6f}).")  # Distingue rumbo de posición.
    for n,angulos in enumerate([theta,nuevo]):  # Ahora se mide la bandada completa antes y después del giro.
        X = np.cos(angulos).sum()  # Suma horizontal global, distinta de C.
        Y = np.sin(angulos).sum()  # Suma vertical global, distinta de S.
        valor = np.hypot(X,Y)/N  # Divide por la máxima longitud posible de la suma.
        np.testing.assert_allclose(valor,phi[fila,0,n])  # Verifica que ese es el dato guardado en la serie.
        print(f"2. Paso {n}: suma de 400 flechas ({X:.6f},{Y:.6f}), Phi={valor:.8f}.")  # Enlaza las figuras 1 y 2.
    a = phi[:,:,DESCARTE+1:]  # Conserva 31 grupos de 10 historias y 3000 instantes por historia.
    medias = a.mean(axis=2)  # Promedia solo el tiempo, aún hay diez cifras por ruido.
    media = medias.mean(axis=1)  # Promedia las diez réplicas y da una cifra por ruido.
    ee = medias.std(axis=1,ddof=1)/np.sqrt(medias.shape[1])  # Estima la precisión a partir de corridas independientes.
    media2 = (a*a).mean(axis=(1,2))  # Primero eleva al cuadrado cada medición y luego promedia.
    varianza = np.maximum(media2-media**2,0)  # Evita valores negativos diminutos por redondeo.
    chi = N*varianza  # Mide la variación de la polarización en la escala elegida.
    pares = (N*media2-1)/(N-1)  # Despeja el coseno medio entre dos agentes distintos de la identidad de pares.
    referencia = np.loadtxt(carpeta/"resultados.csv",delimiter=",",skiprows=1)  # Recupera la salida de analizar.py.
    np.testing.assert_allclose(chi,referencia[:,5],atol=1e-10)  # Contrasta la resta de momentos con la varianza directa.
    np.testing.assert_allclose(media,referencia[:,2])  # Verifica el panel superior de la figura 3.
    print(f"3. Figura 2: suma de la curva central tras descartar = {a[fila,0].sum():.6f}.")  # Rastrea la primera réplica.
    print("   Diez medias temporales:",medias[fila].round(6))  # Hace visible el promedio intermedio.
    print(f"4. Figura 3: media={media[fila]:.8f}, EE={ee[fila]:.8f}, media del cuadrado={media2[fila]:.8f}.")  # Muestra el panel superior.
    print(f"   Varianza={varianza[fila]:.8f}, chi={chi[fila]:.6f}, coseno medio de pares={pares[fila]:.6f}.")  # Explica el panel inferior.
    eta_todos = indices*np.pi/48  # Convierte los índices a radianes para la tabla.
    q = np.sinc(eta_todos/(2*np.pi))  # NumPy define sinc(z)=sin(pi*z)/(pi*z), con sinc(0)=1.
    resumen = np.column_stack([eta_todos,q,media,ee,media2,pares,np.sqrt(varianza),chi])  # Une predicción local y medidas globales.
    np.savetxt(carpeta/"contraste.csv",resumen,delimiter=",",comments="",header="eta,q,media,EE,media2,pares,sigma,chi")  # Incluye los 31 puntos.
    print(f"5. Maximo en eta={eta_todos[chi.argmax()]:.6f}; a ruido maximo, teoria={np.sqrt(np.pi)/(2*np.sqrt(N)):.6f}, dato={media[-1]:.6f}.")  # Compara el extremo aleatorio.
    comprobar_un_paso(alfa,eta,carpeta)  # Contrasta la predicción condicional sin confundirla con el promedio temporal.

def comprobar_un_paso(alfa,eta,carpeta):  # Experimento auxiliar, separado de las 310 corridas.
    q = np.sin(eta/2)/(eta/2)  # En el microestado elegido eta es positivo.
    psi = np.hypot(np.cos(alfa).mean(),np.sin(alfa).mean())  # Polarización de las recomendaciones sin ruido.
    prediccion = 1/N+q*q*(psi*psi-1/N)  # Solo los pares distintos se atenúan por q al cuadrado.
    rng = np.random.default_rng(74123)  # Una semilla aparte evita alterar la simulación original.
    muestras = np.empty(20000)  # Cada observación corresponde al mismo paso con errores nuevos.
    for inicio in range(0,len(muestras),200):  # Procesa lotes pequeños para no agotar memoria.
        errores = rng.uniform(-eta/2,eta/2,(200,N))  # Sortea 400 errores por repetición.
        angulos = alfa+errores  # Conserva exactamente las mismas recomendaciones.
        muestras[inicio:inicio+200] = np.cos(angulos).mean(1)**2+np.sin(angulos).mean(1)**2  # Guarda Phi al cuadrado.
    error = muestras.std(ddof=1)/np.sqrt(len(muestras))  # Las repeticiones independientes comparten solo el estado de partida.
    np.savetxt(carpeta/"un_paso.csv",muestras,delimiter=",",header="phi2",comments="")  # Permite volver a comprobar el promedio.
    print(f"6. Mismo inicio, 20000 sorteos: Psi={psi:.8f}, teoria de Phi^2={prediccion:.8f}, media={muestras.mean():.8f}, EE={error:.8f}.")  # Cierra la prueba.

if __name__=="__main__":  # Permite ejecutar el recorrido por separado sin repetir las 310 corridas.
    explicar()  # Lee las series y la tabla incluidas en datos.
