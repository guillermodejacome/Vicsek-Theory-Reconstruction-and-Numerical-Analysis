## Ejecutar en Windows con Python 3.11 de Microsoft Store

Extrae el ZIP completo antes de ejecutar. En VS Code abre la carpeta que contiene simular.py y abre una terminal de PowerShell. Ejecuta una línea a la vez.

\~\~\~powershell
$python = "$env:LOCALAPPDATA\\Microsoft\\WindowsApps\\python3.11.exe"
\& $python -m pip install numpy scipy matplotlib
\& $python .\\paso\_a\_paso.py
\~\~\~

El último comando lee los datos entregados, imprime los cálculos de recorrido.txt y regenera aportes.csv, contraste.csv y un\_paso.csv. No hace falta el lanzador py. Si el ejecutable se llama python, usa los comandos de la sección siguiente.

Para regenerar todas las tablas y gráficas desde las series usa en PowerShell:

\~\~\~powershell
\& $python .\\simular.py --leer
\~\~\~

Para simular desde cero usa:

\~\~\~powershell
\& $python .\\simular.py --procesos 4
\~\~\~

## Otros entornos con Python

\~\~\~sh
python -m pip install numpy scipy matplotlib
python paso\_a\_paso.py
python simular.py --leer
\~\~\~

Solo si deseas repetir las 310 corridas desde cero ejecuta python simular.py --procesos 4. El barrido inicial se ejecutó con Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 y Matplotlib 3.10.8. Con Python 3.12 puedes instalar esas versiones mediante python -m pip install -r requirements.txt. Con Python 3.11 instala versiones compatibles sin fijarlas. Distintas implementaciones numéricas pueden modificar una trayectoria cerca del umbral de interacción. Para reproducir exactamente las cifras publicadas parte de datos/series.npz.

## Qué hace cada programa

1. simular.py configura los parámetros, busca vecinos, actualiza simultáneamente, mide la polarización y guarda las series. Sin --leer escribe en repeticion/ sin reemplazar las series entregadas. Usa 1 550 000 pasos colectivos e informa el progreso cada diez historias. El número de procesos solo controla el reparto del trabajo.
2. analizar.py es un módulo que llama simular.py. Calcula medias, errores, segundos momentos, fluctuaciones y sensibilidad del máximo. Con --leer reemplaza los CSV derivados en datos/ y las figuras en figuras/. No abre ventanas. Cada figura se guarda en PNG y PDF.
3. paso\_a\_paso.py reconstruye la decisión de la estrella, comprueba los dos primeros valores de la historia, repite el análisis mediante la identidad de momentos y contrasta la ecuación de un paso con 20 000 sorteos. Estos sorteos no forman parte de las 310 historias.
4. Para conservar los documentos originales, las copias PNG usadas por LaTeX están al lado de los .tex. Las generadas se escriben en figuras/ o repeticion/figuras/. Si modificas parámetros, actualiza también los gráficos y las cifras del texto. El ejemplo de comprobación requiere conservar k=53, la corrida 0 y el agente de índice 5.

## Diccionario de datos

|Archivo en datos/|Significado|
|-|-|
|series.npz|Contiene indices de longitud 31, phi\[ruido, réplica, instante] de forma (31,10,5001) y local de forma (400,8). El índice de fila 14 representa k=53.|
|vecindad.csv|Cada fila es un agente de la primera foto, con posición en radios, rumbo, sumas C y S, recomendación, error y nuevo ángulo en radianes.|
|aportes.csv|Los diez sumandos de la figura 1, con distancias al agente 5.|
|replicas.csv|Una fila por historia con semilla y medias de los dos bloques temporales.|
|resultados.csv|31 filas. media es M, media2 es B, EE mide precisión de M y chi es N veces la varianza poblacional.|
|contraste.csv|Tabla 1 completa, con proyección local q, correlación de pares P y dispersión sigma.|
|sensibilidad.csv|Un máximo por cada exclusión de una réplica por ruido.|
|un\_paso.csv|20 000 valores de la polarización al cuadrado desde el mismo inicio para validar un giro.|

Los ángulos se expresan en radianes y las distancias en radios. R=1 m y el paso de 1 s son escalas de referencia. Se guardan todas las polarizaciones y una sola fotografía microscópica con su giro. No se almacenan las posiciones de los 400 agentes para todos los instantes.

