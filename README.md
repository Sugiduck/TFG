Autor: Carlos Arenas Ramos
Contacto: carlosarenasra@gmail.com

En la carpeta "Codigo" se encuentra el código desarrollado en este Trabajo Fin de Grado y una pequeña muestra de los datos usados.
Para ejecutar el código es necesario tener instalado el software ROOT.

Funcionalidad de los scripts:
  - seleccion_general.C:
    Calcula las variables de selección, y realiza la identificación de sucesos. Los resultados se guardan en la carpeta ./out
    
  - noise_vs_cosmic.C:
    Realiza la distinción de sucesos entre cósmicos y ruido, comprobando si la señal se ajusta a una recta.

  - event_display.C:
    Permite visualizar la imagen dejada en el detector en los eventos seleccionados.
    
  - clusterizacion.C:
    Realiza el algoritmo de agrupamiento para los sucesos seleccionados como muones.
    Determina qué clústeres pertenecen a la trayectoria y calcula la recta que mejor se le ajusta.

  - eficiencia_vs_multiplicidad.C:
    Calcula la eficiencia y multiplicidad a partir de los datos creados con clusterizatcion.C

  - plots_python.py:
    Realiza un par de gráficas con matplotlib.

  - plot_histograms.C:
    Grafica los histogramas que han sido creados durante el proceso (seleccion_genera.C, noise_vs_cosmic.C, clusterizacion.C)
