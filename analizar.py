"""Análisis de las trayectorias y construcción de tres figuras de Vicsek."""
import numpy as np  # Calcula estadísticos y genera tablas.
import matplotlib  # Configura el motor gráfico antes de importar pyplot.
matplotlib.use("Agg")  # Permite generar archivos incluso sin pantalla.
import matplotlib.pyplot as plt  # Dibuja las figuras científicas.
from matplotlib.patches import Circle  # Delimita la vecindad métrica.
from simular import N, L, DESCARTE, REPLICAS, SEMILLA, INDICES, PASOS  # Comparte los parámetros del experimento.

AZUL = "#08646C"  # Identifica dirección media y orden global.
COBRE = "#AD451C"  # Identifica el giro y la fluctuación.
TINTA = "#1D324B"  # Color de ejes y textos.
plt.rcParams.update({"font.size":10,"text.color":TINTA,"axes.labelcolor":TINTA})  # Uniforma tipografía y etiquetas.
plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#9aa8b1"})  # Reduce los bordes.

def guardar(fig, ruta):  # Exporta dos formatos de la misma figura.
    fig.savefig(ruta.with_suffix(".pdf"),metadata={"CreationDate":None})  # Versión vectorial para LaTeX.
    fig.savefig(ruta.with_suffix(".png"),dpi=220)  # Versión para inspección rápida.
    plt.close(fig)  # Libera la memoria de la figura.

def vecindad(local, ruta):  # Figura 1, una decisión angular medible.
    x,y,theta,C,S,ref,error,nueva = local.T  # Lee las ocho columnas de la primera actualización.
    i = 5  # Sexto agente del archivo, elegido para distinguir los tres ángulos.
    dx = (x-x[i]+L/2)%L-L/2  # Desplazamiento horizontal de mínima imagen.
    dy = (y-y[i]+L/2)%L-L/2  # Desplazamiento vertical de mínima imagen.
    cerca = dx**2 + dy**2 <= 1  # Verifica de forma independiente el disco de radio R.
    assert cerca[i] and np.isclose(np.cos(theta[cerca]).sum(),C[i])  # Comprueba el conteo propio y la suma horizontal.
    assert np.isclose(np.sin(theta[cerca]).sum(),S[i])  # Comprueba la suma vertical.
    assert np.allclose((ref+error)%(2*np.pi),nueva)  # Verifica los 400 giros.
    fig, (a,b) = plt.subplots(1,2,figsize=(8,3.35),layout="constrained")  # Compara el vecindario con el giro.
    a.add_patch(Circle((0,0),1,fc="#e1f2ef",ec=AZUL,lw=1.2))  # Traza el alcance.
    visible = (abs(dx)<1.4)&(abs(dy)<1.4)  # Recorta el entorno inmediato para leer las flechas.
    for mascara,color in [(~cerca,"#919EAD"),(cerca,AZUL)]:  # Distingue aportes activos e individuos externos.
        m = visible & mascara  # Dibuja solo agentes dentro del encuadre.
        a.scatter(dx[m],dy[m],s=9,color=color)  # La cola marca la posición que decide la pertenencia.
        a.quiver(dx[m],dy[m],np.cos(theta[m]),np.sin(theta[m]),color=color,angles="xy",scale_units="xy",scale=4,width=.009)  # Flechas de igual longitud.
    a.scatter(0,0,s=98,color=COBRE,marker="*",zorder=4)  # Resalta el individuo focal.
    a.set(xlim=(-1.46,1.46),ylim=(-1.46,1.46),aspect="equal",xlabel="Δx / R",ylabel="Δy / R",title=f"a   Disco de interacción · {cerca.sum()} aportes")  # Indica las escalas.
    b.add_patch(Circle((0,0),1,fill=False,ec="#ccd6df",lw=1))  # Muestra el círculo de direcciones unitarias.
    b.axhline(0,color="#ccd6df",lw=.8)  # Marca el eje de referencia horizontal.
    b.axvline(0,color="#ccd6df",lw=.8)  # Marca la vertical.
    for ang,color,nombre in [(theta[i],TINTA,"Inicial"),(ref[i],AZUL,"Promedio"),(nueva[i],COBRE,"Siguiente")]:  # Compara rumbos.
        b.quiver(0,0,np.cos(ang),np.sin(ang),color=color,angles="xy",scale_units="xy",scale=1,width=.014,label=f"{nombre}  {ang:.3f} rad")  # Muestra ángulos numéricos.
    b.set(xlim=(-1.1,1.1),ylim=(-1.1,1.1),aspect="equal",title="b   Giro del individuo focal",xlabel="Componente horizontal",ylabel="Componente vertical")  # Usa la misma escala en ambos ejes.
    b.legend(loc="lower center",fontsize=8,frameon=False)  # Sitúa las etiquetas debajo de las flechas.
    guardar(fig,ruta)  # Guarda la primera figura.

def tiempo(indices, series, ruta):  # Figura 2, trayectorias sin suavizar.
    fig, ejes = plt.subplots(3,1,sharex=True,sharey=True,figsize=(8,3.6),layout="constrained")  # Alinea tiempos y escalas.
    for ax,k in zip(ejes,[8,53,96]):  # Elige ruido bajo, intermedio y máximo.
        historia = series[indices==k,0,:][0]  # Usa siempre la primera réplica.
        ax.axvspan(0,DESCARTE,color="#F5E5C8",alpha=.8)  # Resalta el descarte.
        ax.plot(historia,color=AZUL,lw=.52)  # Muestra todos los pasos.
        ax.set(xlim=(0,PASOS),ylim=(-.04,1.06),yticks=[0,.5,1],ylabel="Φ")  # Mantiene los mismos límites verticales.
        ax.text(1.018,.5,f"η = {k*np.pi/48:.3f} rad\nMedia {historia[DESCARTE+1:].mean():.3f}",transform=ax.transAxes,va="center",fontsize=9)  # Identifica cada corrida.
    ejes[-1].set_xlabel("Paso n")  # Distingue tiempo y parámetro de control.
    guardar(fig,ruta)  # Guarda la segunda figura.

def barrido(tabla,ruta):  # Figura 3, estadísticos frente al ruido.
    eta,media,ee,chi = tabla[:,[1,2,3,5]].T  # Selecciona los ejes y el error estándar.
    pico = np.argmax(chi)  # Encuentra el máximo discreto observado.
    fig,(a,b) = plt.subplots(2,1,sharex=True,figsize=(8,4.55),layout="constrained")  # Usa abscisas comunes.
    a.errorbar(eta,media,yerr=ee,fmt="o-",ms=4,lw=1.5,capsize=3,color=AZUL)  # Indica la precisión entre réplicas.
    a.set(ylabel="Polarización media",ylim=(-.03,1.06))  # Identifica el observable adimensional.
    b.plot(eta,chi,"o-",ms=4,lw=1.5,color=COBRE)  # Representa la varianza multiplicada por N.
    b.set(xlabel="Ancho del ruido η (rad)",ylabel="χ₄₀₀",ylim=(-.08,chi.max()*1.16))  # Da espacio al máximo.
    for eje in (a,b):  # Aplica el mismo estilo a los dos paneles.
        eje.grid(axis="y",color="#e2e8eb",lw=.7)  # Facilita la lectura de las ordenadas.
        eje.axvline(eta[pico],color="#8495A4",ls="--",lw=1)  # Señala el mismo ruido en ambas curvas.
        eje.set_xlim(-.1,6.4)  # Incluye 0 y la vuelta completa.
    b.annotate(f"Máximo en {eta[pico]:.3f} rad",xy=(eta[pico],chi[pico]),xytext=(.24,.8),textcoords="axes fraction",ha="center",arrowprops={"arrowstyle":"->","color":TINTA})  # Señala el punto, sin interpolarlo.
    a.text(.97,.83,"Media ± 1 EE",ha="right",transform=a.transAxes,color=AZUL)  # Aclara las barras.
    guardar(fig,ruta)  # Guarda la tercera figura.

def generar(datos, figuras):  # Regenera el análisis completo desde un archivo comprimido.
    figuras.mkdir(exist_ok=True)  # Asegura la carpeta de exportación.
    with np.load(datos/"series.npz",allow_pickle=False) as archivo:  # Abre solo arreglos numéricos.
        k,phi,local = archivo["indices"],archivo["phi"],archivo["local"]  # Extrae malla, historias y microestado.
    assert np.array_equal(k,INDICES) and phi.shape==(len(k),REPLICAS,PASOS+1)  # Verifica dimensiones e índices.
    assert np.all((phi>=0)&(phi<=1+1e-12))  # Comprueba la desigualdad triangular, admitiendo redondeo.
    a = phi[:,:,DESCARTE+1:]  # Conserva los pasos 2001 a 5000.
    mitad = a.shape[2]//2  # Divide la ventana en dos bloques de 1500.
    m = a.mean(axis=2)  # Media temporal de cada realización.
    m2 = (a*a).mean(axis=2)  # Segundo momento, calculado antes de promediar.
    primero = a[:,:,:mitad].mean(axis=2)  # Primer bloque conservado.
    ultimo = a[:,:,mitad:].mean(axis=2)  # Segundo bloque conservado.
    ee = m.std(axis=1,ddof=1)/np.sqrt(REPLICAS)  # Error estándar de las medias por réplica.
    sensibilidad = []  # Reservamos una fila por cada réplica excluida.
    for j in range(REPLICAS):  # Repite el barrido omitiendo el mismo índice en cada ruido.
        restantes = np.delete(a,j,axis=1)  # Deja nueve historias por cada valor de eta.
        curva = N*restantes.var(axis=(1,2))  # Recalcula la fluctuación agrupada.
        mejor = np.argmax(curva)  # Selecciona la mayor fluctuación de esta malla.
        sensibilidad.append([j,k[mejor],k[mejor]*np.pi/48,curva[mejor]])  # Registra dónde cambia el pico.
    np.savetxt(datos/"sensibilidad.csv",sensibilidad,delimiter=",",header="j_omitido,k,eta_rad,chi",comments="")  # Exporta la prueba de sensibilidad.
    chi = N*a.var(axis=(1,2))  # Varianza agrupada de todos los instantes y réplicas.
    tabla = np.column_stack([k,k*np.pi/48,m.mean(1),ee,m2.mean(1),chi,primero.mean(1),ultimo.mean(1)])  # Una fila por ruido.
    np.savetxt(datos/"resultados.csv",tabla,delimiter=",",header="k,eta_rad,media,EE,media2,chi,bloque1,bloque2",comments="")  # Tabla de la figura 3.
    fila,j = np.indices(m.shape)  # Identifica cada realización de forma inequívoca.
    detalle = np.stack([k[fila],j,SEMILLA+100*k[fila]+j,m,m2,primero,ultimo],axis=-1)  # Registra semillas y momentos.
    np.savetxt(datos/"replicas.csv",detalle.reshape(-1,7),delimiter=",",header="k,j,semilla,media,media2,bloque1,bloque2",comments="")  # Exporta 310 filas.
    np.savetxt(datos/"vecindad.csv",local,delimiter=",",header="x_R,y_R,theta,C,S,referencia,ruido,nueva",comments="")  # Permite comprobar la actualización.
    vecindad(local,figuras/"interaccion")  # Relaciona vecinos y giro.
    tiempo(k,phi,figuras/"tiempo")  # Relaciona evolución y descarte.
    barrido(tabla,figuras/"orden")  # Relaciona ruido y orden.
    print("Resultados en",datos,"y figuras en",figuras)  # Confirma la finalización.
    from paso_a_paso import explicar  # Añade los cálculos comentados y los controles del informe.
    explicar(datos)  # Reproduce los valores publicados usando la carpeta de esta ejecución.
