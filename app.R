library(ggplot2)
library(dplyr)
library(GGally)
library(patchwork)
library(reshape2)   
library(gridExtra)  
library(FactoMineR)
library(factoextra)
library(corrplot)
library(psych)
library(igraph)
library(tidygraph)
library(ggraph)
library(hopkins)
library(cluster) 
library(tidyr)
library(reshape2)
library(biotools)
library(dbscan)
library(e1071)
library(caret)
library(NbClust)
library(mda)
library(shiny)
library(bslib)
library(drawCell)

# Cargar los datos
yeast <- read.table("data/yeast.data", sep = "", header = FALSE)
colnames(yeast) <- c("seq_name", "mcg", "gvh", "alm", "mit", "erl", "pox", "vac", "nuc", "loc")

# Paletas de colores personalizadas
paleta_proteinas <- c(
  "NUC" = "#8E44AD",
  "CYT" = "#3498DB",
  "ME1" = "#E74C3C",
  "ME2" = "#E67E22",
  "ME3" = "#F1C40F",
  "MIT" = "#1ABC9C",
  "ERL" = "#2ECC71",
  "POX" = "#95A5A6",
  "VAC" = "#FF69B4",
  "EXC" = "#fffd81"
)

paleta_graf <- c(
  "0" = "#8b0000",
  "1" = "#ff6961",
  "2" = "#ff7c70",
  "3" = "#7cb7f8",
  "4" = "#52a6fa",
  "5" = "#12079e",
  "6" = "#000048"
)
# Actualizar tema con nuevo fondo sutil
custom_theme <- bs_theme(
  version = 5,
  bootswatch = "materia",
  primary = "#2E8B57",
  secondary = "#FF8C00",
  success = "#20B2AA",
  info = "#00CED1",
  warning = "#FF8C00",
  danger = "#DC143C",
  base_font = font_google("Roboto"),
  code_font = font_google("Fira Code"),
  bg = "#f2f4f6",       # fondo gris claro azuláceo, menos plano que blanco
  fg = "#1f1f1f"        # texto ligeramente más suave que negro puro
)

# Estilos CSS adicionales para contraste y diseño
custom_styles <- tags$head(
  tags$style(HTML(
    "body, .container-fluid {
      background-color: #e6ecf0 !important;
      color: #1a1a1a !important;
    }

    h1, h2, h3, h4, h5, h6 {
      color: #2E8B57 !important;
      font-weight: 600;
    }

    /* Colores de texto de pestañas individuales */
    .navbar-nav > li:nth-child(1) > a { color: #2E8B57 !important; }
    .navbar-nav > li:nth-child(2) > a { color: #1E90FF !important; }  /* Azul profundo */
    .navbar-nav > li:nth-child(3) > a { color: #3CB371 !important; }  /* Verde menta */
    .navbar-nav > li:nth-child(4) > a { color: #DAA520 !important; }  /* Dorado suave */
    .navbar-nav > li:nth-child(5) > a { color: #B22222 !important; }  /* Rojo granate */

    .navbar-nav > li.active > a {
      font-weight: bold;
    }

    .tab-pane {
      background-color: #ffffff;
      padding: 20px;
      border-radius: 8px;
      box-shadow: 0px 1px 5px rgba(0,0,0,0.1);
    }

    /* Imágenes adaptables y estilizadas */
    img {
      max-width: 100%;
      height: auto;
      display: block;
      margin: 0 auto 20px auto;
      border-radius: 8px;
      box-shadow: 0 0 8px rgba(0,0,0,0.1);
    }
  "))
)



# Define UI
ui <- navbarPage(
  title = "Localización Celular de Proteínas en Levadura",
  header = custom_styles,
  theme = custom_theme,
  
  # Pantalla principal
  tabPanel("Inicio",
           fluidPage(
             titlePanel("Introducción al Experimento"),
             fluidRow(
               column(6,
                      h3("Resumen de Contexto"),
                      p("Se ha realizado un estudio en el que el objetivo es predecir la localización (dentro de una célula) de una proteína en la levadura. Dadas 8 variables predictivas que son diferentes propiedades de cada proteína queremos ser capaces de saber en qué lugar se encuentra."),
                      p("Su importancia radica en que la ubicación de una proteína en la célula está estrechamente relacionada con su función. Esto tiene aplicaciones en la investigación de enfermedades, desarrollo de fármacos y terapias génicas, ya que muchas patologías están vinculadas a proteínas mal localizadas. También es útil en biotecnología para optimizar la producción de enzimas y proteínas terapéuticas. Su avance podría mejorar significativamente la predicción de funciones proteicas y su impacto en diversos campos científicos."),
                      p("Nuestro trabajo no se centra en la aplicación de modelos para la predicción, sino en el análisis y la visualización de datos para identificar relaciones y comprender su comportamiento. Por ello, realizaremos un estudio profundo de los datos para entender completamente su distribución antes de aplicar cualquier modelo predictivo."),
                      p("Cabe mencionar que es una tarea difícil la de predecir en que posición se encuentra una proteína ya que muchas de estas se mueven por dentro de la célula y no están en una posición fija, por ello seria recomendable no atribuir la proteína a una sola posición sino poder etiquetar una proteína con mas de una posición."),
                      h3("El Dataset"),
                      p("Es un conjunto de datos real recogido en 1996, que consta de 1484 instancias. Al no ser un data set muy grande, no será necesario dividir el análisis en muestras, por lo que podremos trabajar con todas las instancias. Afortunadamente, no presenta valores perdidos. En principio, las 8 variables a estudiar se consideran continuas (mas adelante veremos que no todas son continuas), pero al cargar los datos hemos observado que algunas columnas contienen valores que podrían ser discretos, por lo que será necesario revisarlo."),
                      br()
               ),
               column(6,
                      h3("Laboratorio"),
                      p("En la pestaña llamada 'Laboratorio', se ofrece un entorno interactivo para experimentar con los datos de forma visual."),
                      p("En la sección 'predicciones' podrás seleccionar entradas reales del conjunto y observar a qué compartimento celular pertenecen o  elegir un modelo de predicción (como SVM, MDA, etc.) y ver en qué localización celular clasifica el modelo a esa proteína artificial que podras generar."),
                      p("En la sección 'clustering' podrás experimentar con diferentes metodos y numeros de clusters"),
                      h3("Importante"),
                      p("Si hay apartados que pone que tarda en cargar, espere, si que funciona pero le puede cosatar a la web unos segundos."),
                      h3("Colores"),
                      p("Para facilitar la interpretación de los resultados, hemos seleccionado dos paletas de colores específicas. En la representación de las localizaciones celulares, cada color corresponde a un compartimento concreto (por ejemplo, el núcleo en púrpura o el citoplasma en azul), siguiendo criterios habituales en la comunidad científica. Para los gráficos de análisis, utilizamos una escala que va del rojo al azul, diseñada para reflejar diferencias de intensidad o relevancia entre categorías. Los colores claros indican valores menos extremos, mientras que los colores intensos representan valores más marcados. Cuando se combinan ambos extremos, los tonos rojos se asocian a valores positivos y los tonos azules a los negativos, permitiendo identificar patrones de forma clara y visualmente intuitiva.")
                      
                      
                      )
               
             )
           )
  ),
  
  # Pantalla de Evaluaciones
  navbarMenu("ANALISIS DE LOS DATOS",
             
             tabPanel("loc",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'loc'"),
                        p("La variable 'loc' es la variable objetivo de nuestro estudio. Representa la localización celular de cada proteína en la levadura."),
                        p("Se trata de una variable categórica, donde cada categoría corresponde a una posición específica dentro de la célula, como el núcleo, el citoplasma, las mitocondrias, etc."),
                        plotOutput("plot_loc"),
                        p("Observamos que la variable 'loc' está claramente desbalanceada. Algunas localizaciones, como el citoplasma (CYT) y el núcleo (NUC), aparecen con mucha más frecuencia que otras."),
                        p("Este desbalance puede causar sesgos al aplicar modelos de predicción, ya que tenderán a predecir las clases más frecuentes. Será importante considerar estrategias de balanceo si se desea construir modelos predictivos eficaces."),
                        p("Desde una perspectiva biológica, tiene sentido que la mayoría de proteínas estén en el citoplasma y el núcleo, ya que estos compartimentos representan zonas funcionales amplias dentro de la célula."),
                        p("En el resto del análisis, exploraremos cómo se relacionan las variables predictoras con esta variable objetivo para determinar su utilidad en la tarea de clasificación.")
                      )
             ),
             tabPanel("mcg",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'mcg'"),
                        p("La variable 'mcg' representa la puntuación obtenida mediante el método de McGeoch para el reconocimiento de secuencias señal."),
                        p("Este método se basa en identificar patrones característicos de los péptidos señal, que son secuencias de aminoácidos que dirigen a las proteínas hacia su destino dentro de la célula. Suele centrarse en regiones hidrofóbicas en el extremo N-terminal de las proteínas."),
                        p("La puntuación indica la probabilidad de que una secuencia funcione como un péptido señal. Un valor cercano a 1 sugiere una alta probabilidad de presencia de señal, mientras que valores bajos indican lo contrario."),
                        h3("Estadísticas Descriptivas de 'mcg'"),
                        verbatimTextOutput("summary_mcg"),
                        
                        h3("Histograma y Densidad de 'mcg'"),
                        plotOutput("hist_mcg"),
                        
                        h3("Test de Normalidad (Shapiro-Wilk)"),
                        verbatimTextOutput("shapiro_mcg"),
                        
                        h3("Diagrama de Violín"),
                        plotOutput("violin_mcg"),
                        
                        h3("Diagrama de Caja"),
                        plotOutput("box_mcg"),
                        p("La media se encuentra cerca de 0.5, lo cual indica una probabilidad moderada general de presencia de péptido señal. El valor máximo es 1, lo que confirma que hay al menos una proteína con alta probabilidad. El mínimo no es 0, lo que sugiere que todas tienen alguna probabilidad."),
                        p("La distribución es unimodal con una clara cola hacia la derecha, reflejando algunos valores extremos positivos. Esto también se observa en el diagrama de caja y violín. Se detecta un posible outlier cerca del valor mínimo."),
                        
                        h3("Boxplot de 'mcg' por Localización"),
                        plotOutput("box_mcg_loc"),
                        
                        h3("Densidad de 'mcg' por Localización (Facetas)"),
                        plotOutput("densidad_mcg_facet"),
                        
                        h3("Distribución Combinada de Densidades"),
                        plotOutput("densidad_mcg_combined"),
                        
                        h3("Análisis de Varianza (ANOVA)"),
                        verbatimTextOutput("anova_mcg"),
                        p("Se observa que cuando la puntuación 'mcg' está por encima de 0.75, las proteínas tienden a localizarse en membranas, el retículo endoplasmático o en el exterior celular, lo cual es coherente biológicamente."),
                        p("El resto de las localizaciones muestran distribuciones centradas en 0.5, lo que sugiere que esta variable no ofrece una gran capacidad predictiva para esas ubicaciones. La vacuola presenta una distribución dispersa, lo que también dificulta su uso como criterio diferenciador en ese caso.")
                      )
             ),
             tabPanel("gvh",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'gvh'"),
                        p("La variable 'gvh' proviene del método de Gunnar von Heijne para el reconocimiento de secuencias señal. Se basa en la estructura y composición de las regiones N-terminales, incluyendo la región cargada (n), el núcleo hidrofóbico (h) y el sitio de corte (c)."),
                        p("Este método asigna una puntuación que representa la probabilidad de que una secuencia contenga un péptido señal y sugiere el punto de corte de dicho péptido. Valores más altos indican una mayor probabilidad de ser una secuencia señal."),
                        p("Es razonable esperar similitudes entre los resultados de las variables 'gvh' y 'mcg', ya que ambas evalúan la presencia de secuencias señal mediante métodos distintos pero complementarios."),
                        
                        h3("Estadísticas Descriptivas de 'gvh'"),
                        verbatimTextOutput("summary_gvh"),
                        
                        h3("Histograma y Densidad de 'gvh'"),
                        plotOutput("hist_gvh"),
                        
                        h3("Test de Normalidad (Shapiro-Wilk)"),
                        verbatimTextOutput("shapiro_gvh"),
                        
                        h3("Diagrama de Violín"),
                        plotOutput("violin_gvh"),
                        
                        h3("Diagrama de Caja"),
                        plotOutput("box_gvh"),
                        p("La distribución de 'gvh' es parecida a la de 'mcg', aunque ligeramente más simétrica. Se confirma la normalidad mediante el test de Shapiro-Wilk (p-valor < 0.05). Se observa una cola derecha leve y una posible anomalía en el valor 1.0."),
                        p("Al igual que en 'mcg', la mayoría de los datos se concentran alrededor de 0.5. No obstante, 'gvh' parece más conservadora, ya que hay menos observaciones por encima de 0.75."),
                        
                        h3("Boxplot de 'gvh' por Localización"),
                        plotOutput("box_gvh_loc"),
                        
                        h3("Densidad de 'gvh' por Localización (Facetas)"),
                        plotOutput("densidad_gvh_facet"),
                        
                        h3("Distribución Combinada de Densidades"),
                        plotOutput("densidad_gvh_combined"),
                        
                        h3("Análisis de Varianza (ANOVA)"),
                        verbatimTextOutput("anova_gvh"),
                        p("Los resultados muestran que puntuaciones altas (mayores a 0.75) suelen asociarse con proteínas localizadas en el retículo endoplasmático, el exterior celular o una de las membranas. Estas coincidencias son coherentes biológicamente, dado que los péptidos señal dirigen las proteínas hacia esas zonas."),
                        p("En el resto de localizaciones, las puntuaciones tienden a centrarse en torno a 0.5, lo que indica que la variable 'gvh' no ofrece una gran capacidad de discriminación fuera de esos contextos específicos. Esto refuerza las conclusiones extraídas del análisis de la variable 'mcg'.")
                      )
             ),
             tabPanel("alm",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'alm'"),
                        p("La variable 'alm' representa la puntuación obtenida mediante el programa ALOM, el cual predice regiones transmembrana en proteínas, basándose principalmente en la hidrofobicidad de sus secuencias de aminoácidos."),
                        p("Estas regiones transmembrana están compuestas por aminoácidos no polares, que interactúan favorablemente con las bicapas lipídicas de las membranas celulares. La puntuación ALOM refleja la probabilidad de que un segmento de una proteína esté incrustado en una membrana."),
                        p("A diferencia de 'mcg' y 'gvh', que se enfocan en péptidos señal, 'alm' evalúa la posible pertenencia a regiones transmembrana completas."),
                        
                        h3("Estadísticas Descriptivas de 'alm'"),
                        verbatimTextOutput("summary_alm"),
                        
                        h3("Histograma y Densidad de 'alm'"),
                        plotOutput("hist_alm"),
                        
                        h3("Test de Normalidad (Shapiro-Wilk)"),
                        verbatimTextOutput("shapiro_alm"),
                        
                        h3("Diagrama de Violín"),
                        plotOutput("violin_alm"),
                        
                        h3("Diagrama de Caja"),
                        plotOutput("box_alm"),
                        p("La media de 'alm' está alrededor de 0.5, similar a otras variables analizadas. No obstante, la desviación estándar es algo menor, lo que indica una menor variabilidad y mayor concentración en torno a la media."),
                        p("Se observa una clara cola izquierda, lo que sugiere que la mayoría de las puntuaciones se inclinan hacia valores inferiores. Los valores extremos de 1.0 se consideran posibles outliers."),
                        p("Curiosamente, algunas de las proteínas con puntuación de 1.0 se encuentran en el citoplasma, lo que resulta contradictorio, ya que una puntuación tan alta indicaría que deberían ser transmembrana. Esto podría deberse a que atraviesan membranas internas de orgánulos y no necesariamente la membrana plasmática."),
                        
                        h3("Boxplot de 'alm' por Localización"),
                        plotOutput("box_alm_loc"),
                        
                        h3("Densidad de 'alm' por Localización (Facetas)"),
                        plotOutput("densidad_alm_facet"),
                        
                        h3("Distribución Combinada de Densidades"),
                        plotOutput("densidad_alm_combined"),
                        
                        h3("Análisis de Varianza (ANOVA)"),
                        verbatimTextOutput("anova_alm"),
                        p("Se evidencia que la probabilidad de pertenecer a regiones transmembrana es baja en la mayoría de las localizaciones, incluso en aquellas donde se esperaría lo contrario. El retículo endoplasmático muestra un comportamiento peculiar con picos marcados en tres valores distintos (0.3, 0.5 y 0.6)."),
                        p("Este comportamiento sugiere que 'alm' no es una variable particularmente útil para predecir la pertenencia a una membrana específica, aunque sí podría tener valor complementario cuando se combina con otras variables.")
                      )
             ),
             tabPanel("mit",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'mit'"),
                        p("La variable 'mit' representa una puntuación derivada de un análisis discriminante basado en la composición de aminoácidos en la región N-terminal (los primeros 20 residuos) de las proteínas."),
                        p("Este análisis intenta distinguir entre proteínas mitocondriales y no mitocondriales, ya que las mitocondriales suelen tener secuencias específicas que permiten su importación a las mitocondrias."),
                        p("Una puntuación alta sugiere alta probabilidad de que la proteína sea mitocondrial. Una puntuación baja, por el contrario, indica que es probable que no lo sea."),
                        
                        h3("Estadísticas Descriptivas de 'mit'"),
                        verbatimTextOutput("summary_mit"),
                        
                        h3("Histograma y Densidad de 'mit'"),
                        plotOutput("hist_mit"),
                        
                        h3("Test de Normalidad (Shapiro-Wilk)"),
                        verbatimTextOutput("shapiro_mit"),
                        
                        h3("Diagrama de Violín"),
                        plotOutput("violin_mit"),
                        
                        h3("Diagrama de Caja"),
                        plotOutput("box_mit"),
                        p("La media de la variable 'mit' es baja, alrededor de 0.26, lo cual sugiere que la mayoría de las proteínas del conjunto no son mitocondriales. El mínimo es 0, lo que indica que algunas proteínas están clasificadas con certeza como no mitocondriales."),
                        p("El valor máximo de 1.0 representa una predicción completamente mitocondrial. Sin embargo, es llamativo que estos casos estén etiquetados como pertenecientes al citoplasma, lo cual puede deberse a que las proteínas atraviesan membranas mitocondriales externas o están asociadas funcionalmente a la mitocondria desde el citoplasma."),
                        p("La distribución muestra una clara asimetría a la derecha, indicando que solo unas pocas proteínas tienen una puntuación alta en esta variable."),
                        
                        h3("Boxplot de 'mit' por Localización"),
                        plotOutput("box_mit_loc"),
                        
                        h3("Densidad de 'mit' por Localización (Facetas)"),
                        plotOutput("densidad_mit_facet"),
                        
                        h3("Distribución Combinada de Densidades"),
                        plotOutput("densidad_mit_combined"),
                        
                        h3("Análisis de Varianza (ANOVA)"),
                        verbatimTextOutput("anova_mit"),
                        p("Se observa que solo en la localización 'MIT' la puntuación 'mit' presenta una mayor variabilidad y distribución extendida hacia valores más altos, lo cual es esperable. En el resto de categorías, los valores son consistentemente bajos."),
                        p("Este patrón sugiere que la variable 'mit' es bastante útil para identificar proteínas mitocondriales, aunque podrían existir algunos casos incorrectamente etiquetados o ambiguos en su clasificación.")
                      )
             ),
             tabPanel("erl",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'erl'"),
                        p("La variable 'erl' indica la presencia de la secuencia HDEL, que actúa como una señal de retención en el lumen del retículo endoplasmático (RE)."),
                        p("HDEL es una secuencia de cuatro aminoácidos (Histidina, Ácido Aspártico, Glutámico y Leucina) ubicada en el extremo C-terminal de una proteína. Su función es evitar que la proteína salga del RE, reteniéndola en ese compartimento."),
                        p("El valor de 'erl' es categórico y toma dos posibles valores: 1 si la secuencia HDEL está presente, y 0.5 si no lo está. Esto convierte a 'erl' en una variable binaria codificada de forma numérica."),
                        
                        h3("Distribución de 'erl'"),
                        plotOutput("dist_erl"),
                        
                        h3("Conteo de Casos con 'erl' Diferente de 0.5"),
                        verbatimTextOutput("conteo_erl"),
                        
                        p("La mayoría de las proteínas no presentan la secuencia HDEL, lo cual es coherente, ya que no todas deben permanecer en el RE. Esto genera un claro desbalance en los datos."),
                        p("Todas las proteínas con localización ERL tienen erl = 1, lo cual confirma la utilidad de esta variable para identificar proteínas del RE. Sin embargo, también existen proteínas con erl = 1 que no están etiquetadas como ERL, lo cual introduce cierta ambigüedad."),
                        p("Es importante tener en cuenta que, aunque 'erl' es numérica en el dataset, en realidad representa una variable categórica. Esto puede afectar ciertos métodos estadísticos y modelos predictivos, como PCA, que requieren datos continuos. Una posible solución sería transformar estos valores para mantener la interpretación probabilística."),
                        
                        h3("Distribución de 'erl' según Localización"),
                        plotOutput("erl_loc"),
                        
                        h3("Distribución de Casos con 'erl' = 1 por Localización"),
                        plotOutput("erl_1_loc"),
                        
                        h3("Test de Independencia (Chi-cuadrado)"),
                        verbatimTextOutput("chi2_erl"),
                        
                        p("Los resultados muestran que cuando 'erl' = 1, se pueden descartar directamente varias localizaciones. No obstante, también se observa que proteínas con 'erl' = 1 aparecen en otras localizaciones, como el núcleo o el citoplasma, lo que indica que esta variable no es completamente determinante por sí sola."),
                        p("En conclusión, 'erl' es muy útil para detectar proteínas que probablemente se ubiquen en el RE, pero debe usarse con precaución en modelos predictivos y, si es posible, junto con otras variables complementarias.")
                      )
             ),
             tabPanel("pox",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'pox'"),
                        p("La variable 'pox' representa la presencia de una señal de destino peroxisomal en el extremo C-terminal de una proteína. Estas señales son conocidas como PTS (Peroxisomal Targeting Signals)."),
                        p("Existen dos tipos principales de señales peroxisomales:",
                          tags$ul(
                            tags$li("PTS1: La más común. Suele ser la secuencia SKL (Ser-Lys-Leu) al final de la cadena."),
                            tags$li("PTS2: Más rara, se encuentra en el extremo N-terminal y tiene una secuencia menos específica.")
                          )
                        ),
                        p("En el conjunto de datos, 'pox' toma valores numéricos que hemos interpretado como probabilidades de contener dichas señales:",
                          tags$ul(
                            tags$li("0: No se detectó ninguna señal peroxisomal."),
                            tags$li("0.5: Probablemente contiene una señal PTS2."),
                            tags$li("0.83: Probablemente contiene una señal PTS1.")
                          )
                        ),
                        
                        h3("Distribución de 'pox'"),
                        plotOutput("dist_pox"),
                        
                        h3("Conteo de Casos con Valores Distintos de 0"),
                        verbatimTextOutput("conteo_pox"),
                        
                        p("La mayoría de las proteínas no presentan señales peroxisomales, como indica la alta frecuencia del valor 0. No obstante, hay un subconjunto con puntuaciones de 0.5 o 0.83 que merece ser estudiado."),
                        p("Este patrón sugiere que la codificación de la variable podría ser el resultado de una transformación desde un atributo binario a uno probabilístico, con el fin de facilitar su análisis mediante modelos estadísticos."),
                        
                        h3("Distribución de 'pox' según Localización"),
                        plotOutput("pox_loc"),
                        
                        h3("Distribución de Casos con 'pox' = 0.5 o 0.83 por Localización"),
                        plotOutput("pox_0.5_0.83_loc"),
                        
                        h3("Test de Independencia (Chi-cuadrado)"),
                        verbatimTextOutput("chi2_pox"),
                        
                        p("Los casos donde 'pox' ≠ 0 tienden a localizarse en un número reducido de compartimentos celulares. Particularmente, un valor de 0.83 está fuertemente asociado con la localización 'POX', lo cual valida el uso de esta variable para predecir presencia peroxisomal."),
                        p("En cambio, cuando 'pox' = 0.5, la incertidumbre es mayor, ya que estos casos se distribuyen entre peroxisomas, mitocondrias y citoplasma. Esto sugiere que dicha puntuación podría representar una ambigüedad funcional o una señal débil.")
                      )
             ),
             tabPanel("vac",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'vac'"),
                        p("La variable 'vac' representa la puntuación obtenida a partir de un análisis discriminante que compara proteínas vacuolares y extracelulares, utilizando como base su composición de aminoácidos."),
                        p("La puntuación refleja la probabilidad de que una proteína esté localizada en la vacuola. Valores altos indican mayor probabilidad, mientras que valores cercanos a 0.5 indican incertidumbre."),
                        
                        h3("Estadísticas Descriptivas de 'vac'"),
                        verbatimTextOutput("summary_vac"),
                        
                        h3("Histograma y Densidad de 'vac'"),
                        plotOutput("hist_vac"),
                        
                        h3("Test de Normalidad (Shapiro-Wilk)"),
                        verbatimTextOutput("shapiro_vac"),
                        
                        h3("Diagrama de Violín"),
                        plotOutput("violin_vac"),
                        
                        h3("Diagrama de Caja"),
                        plotOutput("box_vac"),
                        
                        p("La media de esta variable está alrededor de 0.5, lo cual implica una distribución bastante centralizada, sin inclinación clara hacia valores extremos. Esto sugiere que la variable 'vac' por sí sola ofrece poca información concluyente."),
                        p("Se detecta una ligera cola derecha, lo cual es útil porque los valores más altos ayudan a identificar proteínas vacuolares más fácilmente. Sin embargo, este beneficio es limitado, ya que la mayoría de los valores están agrupados alrededor de la media."),
                        
                        h3("Boxplot de 'vac' por Localización"),
                        plotOutput("box_vac_loc"),
                        
                        h3("Densidad de 'vac' por Localización (Facetas)"),
                        plotOutput("densidad_vac_facet"),
                        
                        h3("Distribución Combinada de Densidades"),
                        plotOutput("densidad_vac_combined"),
                        
                        h3("Análisis de Varianza (ANOVA)"),
                        verbatimTextOutput("anova_vac"),
                        
                        p("El análisis por localización muestra que no hay diferencias significativas entre las medias de 'vac' para la mayoría de las clases. Incluso algunas proteínas clasificadas como vacuolares presentan valores bajos, lo cual puede ser indicativo de outliers o ruido en la variable."),
                        p("En general, la variable 'vac' no parece ser una buena predictora individual de la localización vacuolar, aunque podría aportar algo de valor cuando se combina con otras variables en un enfoque multivariable.")
                      )
             ),
             tabPanel("nuc",
                      fluidPage(
                        titlePanel("Análisis de la Variable 'nuc'"),
                        p("La variable 'nuc' representa una puntuación generada por un análisis discriminante que evalúa señales de localización nuclear (NLS, Nuclear Localization Signals) en proteínas."),
                        p("Las NLS son secuencias específicas de aminoácidos que permiten que una proteína sea transportada al núcleo celular. Son reconocidas por proteínas transportadoras como las importinas, que facilitan su paso a través de la envoltura nuclear."),
                        p("Una puntuación alta en 'nuc' sugiere que la proteína tiene características asociadas a una localización nuclear, mientras que valores bajos indican que es más probable que se encuentre en otros compartimentos celulares."),
                        
                        h3("Estadísticas Descriptivas de 'nuc'"),
                        verbatimTextOutput("summary_nuc"),
                        
                        h3("Histograma y Densidad de 'nuc'"),
                        plotOutput("hist_nuc"),
                        
                        h3("Test de Normalidad (Shapiro-Wilk)"),
                        verbatimTextOutput("shapiro_nuc"),
                        
                        h3("Diagrama de Violín"),
                        plotOutput("violin_nuc"),
                        
                        h3("Diagrama de Caja"),
                        plotOutput("box_nuc"),
                        
                        p("La media de la variable 'nuc' se sitúa en valores bajos, lo que indica que la mayoría de las proteínas no presentan señales nucleares evidentes. Sin embargo, hay una clara cola hacia la derecha, lo cual sugiere que algunas proteínas tienen alta probabilidad de estar localizadas en el núcleo."),
                        p("Esta variable es prometedora, ya que los valores altos parecen correlacionarse bien con la localización nuclear, lo que podría convertirla en una herramienta útil para la clasificación."),
                        
                        h3("Boxplot de 'nuc' por Localización"),
                        plotOutput("box_nuc_loc"),
                        
                        h3("Densidad de 'nuc' por Localización (Facetas)"),
                        plotOutput("densidad_nuc_facet"),
                        
                        h3("Distribución Combinada de Densidades"),
                        plotOutput("densidad_nuc_combined"),
                        
                        h3("Análisis de Varianza (ANOVA)"),
                        verbatimTextOutput("anova_nuc"),
                        
                        p("El análisis por localización muestra que, aunque hay solapamientos entre clases, la puntuación 'nuc' permite una cierta diferenciación, especialmente en proteínas realmente nucleares."),
                        p("Sin embargo, también se observa que algunas proteínas no nucleares presentan puntuaciones altas, lo cual puede deberse a señales ambiguas o multifuncionalidad de las proteínas. Aun así, esta variable es una de las más informativas del conjunto para predecir ubicación nuclear.")
                      )
             ),
             tabPanel("Correlaciones (tarda en cargar)",
                      fluidPage(
                        titlePanel("Análisis de Correlaciones entre Variables"),
                        
                        p("El siguiente paso consiste en estudiar las correlaciones entre las variables predictoras. Este análisis nos permitirá identificar posibles relaciones lineales, redundancias y la necesidad de aplicar técnicas como Análisis de Componentes Principales (PCA) o selección de variables."),
                        
                        p("Dado el enfoque experimental de las variables, no esperamos encontrar correlaciones fuertes entre la mayoría de ellas. La posible excepción sería entre variables que evalúan aspectos similares, como 'mcg' y 'gvh', ambas relacionadas con señales de localización por péptido señal."),
                        
                        h3("Matriz de Correlaciones (Pearson)"),
                        plotOutput("plot_correlaciones"),
                        
                        h3("Matriz de Nubes de Puntos (ggpairs)"),
                        plotOutput("plot_ggpairs", height = "800px"),
                        
                        p("Las correlaciones entre la mayoría de variables son bajas, lo que indica que cada una mide propiedades distintas de las proteínas. La excepción notable es la correlación de 0.582 entre 'mcg' y 'gvh', lo cual tiene sentido dada su naturaleza similar."),
                        
                        p("Esto no implica que una de las dos deba eliminarse, pero sí requiere precaución si se usan ambas en análisis multivariados, ya que podrían introducir redundancia parcial."),
                        
                        h3("Relaciones Destacadas entre Variables"),
                        plotOutput("plot_relaciones", height = "1000px"),
                        
                        p("En el gráfico que relaciona 'mcg' con 'gvh', observamos una clara asociación lineal reforzada por los colores de las clases de localización. Las puntuaciones altas coinciden con proteínas asociadas a membranas, el RE y el exterior celular."),
                        
                        p("En los gráficos con 'nuc' como variable dependiente, se aprecia que incluso cuando las otras variables rondan 0.5, 'nuc' puede alcanzar valores elevados. Esto sugiere que 'nuc' capta una característica única no presente en otras variables, lo que la convierte en una variable potencialmente informativa para análisis posteriores.")
                      )
             )
  ),
  
  # Pantalla de Modelos de Predicción
  navbarMenu("MEJORES MODEOS DE PREDICCION",
             
             tabPanel("K-means",
                      fluidPage(
                        titlePanel("Análisis con K-means"),
                        
                        p("Se ha aplicado el algoritmo K-means para segmentar las proteínas en grupos basados en sus características. Este método intenta minimizar la variabilidad interna de cada grupo. A través del criterio del codo, se determinó que el número óptimo de clústeres es 8."),
                        
                        h3("Gráfico de Silueta"),
                        p("Se utilizó la distancia euclídea como métrica de similitud. Esta elección es adecuada por su simplicidad y por producir resultados interpretables. Aunque los resultados generales no son del todo satisfactorios, destaca un clúster con comportamiento claramente diferenciado del resto."),
                        plotOutput("silhouette_kmeans"),
                        
                        h3("Tabla de Asignación de Clústeres"),
                        verbatimTextOutput("tabla_clusters"),
                        
                        h3("Contenido del Clúster 4"),
                        verbatimTextOutput("cluster_4"),
                        
                        h3("Porcentajes de 'loc' por Clúster"),
                        tableOutput("porcentajes_loc"),
                        
                        p("En el clúster 4, la mayoría de las proteínas se localizan en el núcleo. Este comportamiento explica el buen rendimiento de este grupo. Sin embargo, otros clústeres contienen proteínas que pertenecen a múltiples compartimentos, reflejando la complejidad biológica de la localización proteica."),
                        
                        p("Aunque los resultados no permiten una clasificación clara, sí revelan patrones interesantes. Por ejemplo, los clústeres 1, 3, 6 y 8 agrupan proteínas del núcleo y citoplasma; los clústeres 2 y 5 contienen proteínas mitocondriales y citoplasmáticas; y el clúster 4 agrupa proteínas de peroxisomas y mitocondrias."),
                        
                        p("Cabe destacar que clases como vacuolas y retículo endoplasmático no están bien representadas en ningún clúster. Esto sugiere que podría ser beneficioso reducir el número de clústeres (a 4 o 5) para reflejar agrupaciones más coherentes funcionalmente."),
                        
                        p("Por último, como algunas clases son mucho más frecuentes que otras, es importante tener cuidado al interpretar los porcentajes por clúster, ya que podrían estar sesgados por el desbalance del conjunto de datos.")
                      )
             ),
             tabPanel("AGNES (tarda en cargar)",
                      fluidPage(
                        titlePanel("Clustering Jerárquico - AGNES"),
                        
                        p("AGNES (Agglomerative Nesting) es un algoritmo jerárquico que comienza considerando cada observación como un clúster individual y luego fusiona iterativamente los más cercanos hasta formar un único grupo. Se ha utilizado el método de Ward, que minimiza la varianza dentro de cada grupo."),
                        
                        p("Con base en la inspección visual del dendrograma y la regla del codo, se ha sugerido cortar el árbol en 5 clústeres."),
                        
                        h3("Dendrograma con k = 5"),
                        plotOutput("dend_k5"),
                        
                        h3("Gráfico de Silueta para k = 5"),
                        plotOutput("silhouette_k5"),
                        
                        p("El clustering con k = 5 mostró una estructura razonablemente coherente. Aunque el clúster más grande tuvo una silueta baja, otros clústeres más pequeños estuvieron bien definidos. No se detectaron outliers evidentes."),
                        
                        h3("Distribución porcentual por Clúster (k = 5)"),
                        tableOutput("tabla_k5"),
                        
                        p("El clúster 1 contiene principalmente proteínas del citoplasma, mitocondria y núcleo. El clúster 2 se concentra mayoritariamente en mitocondrias. El clúster 3 está dominado por proteínas peroxisomales. El clúster 4 agrupa proteínas citoplasmáticas y nucleares, mientras que el clúster 5 combina proteínas de membrana y extracelulares."),
                        
                        p("Esta división refleja patrones funcionales diferentes en la localización de las proteínas."),
                        
                        p("No obstante, desde el punto de vista estrictamente matemático (según la silueta), un número óptimo de clústeres podría ser 3. Por eso se ha realizado un segundo análisis para ese valor de k."),
                        
                        h3("Dendrograma con k = 3"),
                        plotOutput("dend_k3"),
                        
                        h3("Gráfico de Silueta para k = 3"),
                        plotOutput("silhouette_k3"),
                        
                        h3("Distribución porcentual por Clúster (k = 3)"),
                        tableOutput("tabla_k3"),
                        
                        p("Con tres clústeres, se observó una mejor silueta general. Desde el punto de vista biológico, los grupos obtenidos también tienen sentido."),
                        
                        p("El clúster 1 incluye mayormente proteínas citoplasmáticas y nucleares. El clúster 2 contiene principalmente proteínas mitocondriales. El clúster 3 agrupa proteínas de membrana y extracelulares."),
                        
                        p("Aunque la versión con k = 5 permite distinguir peroxisomas, la división en tres grupos parece más robusta desde una perspectiva estadística y biológica general.")
                      )
             ),
             tabPanel("DBSCAN (tarda en cargar)",
                      fluidPage(
                        titlePanel("Clustering con DBSCAN"),
                        
                        p("Se ha aplicado el algoritmo DBSCAN (Density-Based Spatial Clustering of Applications with Noise), que forma clústeres basados en la densidad de puntos en el espacio. Es especialmente útil para detectar grupos con formas arbitrarias y para identificar ruido (outliers)."),
                        
                        h3("Selección del Parámetro Epsilon (eps) usando Distancia k-NN"),
                        plotOutput("dbscan_knn"),
                        
                        p("Se ha utilizado un gráfico de distancias k-vecino más cercano (k-NN) para elegir el valor óptimo del parámetro eps. Según la regla del codo, el valor apropiado se encuentra en torno a 0.18."),
                        
                        h3("Visualización del Clustering DBSCAN"),
                        plotOutput("dbscan_cluster_plot"),
                        
                        h3("Gráfico de Silueta"),
                        plotOutput("dbscan_silhouette"),
                        
                        h3("Primeras Observaciones Clasificadas por Clúster"),
                        verbatimTextOutput("dbscan_table"),
                        
                        h3("Distribución Porcentual de 'loc' en cada Clúster"),
                        verbatimTextOutput("dbscan_porcentajes"),
                        
                        p("Aunque los resultados de agrupamiento no son tan estructurados como con otros algoritmos, se identificaron patrones interesantes. Por ejemplo, el clúster 2 está compuesto exclusivamente por proteínas peroxisomales, lo que valida la capacidad del algoritmo para detectar estructuras densas representativas."),
                        
                        p("El clúster 3 agrupa proteínas que podrían tener funciones en membranas celulares. Además, DBSCAN permite identificar ruido (puntos no asignados a ningún clúster), lo cual es útil para detectar posibles outliers biológicos."),
                        
                        p("En resumen, aunque DBSCAN no produce particiones equilibradas ni óptimas desde el punto de vista estadístico general, proporciona información valiosa sobre subgrupos densamente conectados dentro de los datos, especialmente para casos específicos como los peroxisomas.")
                      )
             ),
             tabPanel("MDA(tarda en cargar)",
                      fluidPage(
                        titlePanel("Modelo Discriminante de Mínima Distancia (MDA)"),
                        
                        h3("Normalidad por Clase y Variable (Shapiro-Wilk)"),
                        tableOutput("mda_shapiro"),
                        
                        p("Se ha realizado el test de normalidad de Shapiro-Wilk para cada combinación de clase y variable. Aunque la mayoría de los grupos cumplen con el supuesto de normalidad, algunos no lo hacen. Además, el test de homogeneidad de covarianzas no se cumple."),
                        
                        p("Esto descarta el uso de métodos como LDA (Análisis Discriminante Lineal) o FDA (Análisis Discriminante Flexible). Si bien QDA (Análisis Discriminante Cuadrático) podría aplicarse, la falta de normalidad lo debilita. En este contexto, MDA es una alternativa sólida al no requerir estos supuestos.") ,
                        
                        h3("Homogeneidad de Matrices de Covarianzas (Box’s M test)"),
                        verbatimTextOutput("mda_boxM"),
                        
                        h3("Entrenamiento del Modelo y Precisión"),
                        verbatimTextOutput("mda_accuracy"),
                        
                        h3("Matriz de Confusión"),
                        verbatimTextOutput("mda_confmat"),
                        
                        p("El modelo MDA ha alcanzado una precisión global del 58.36%, superando levemente la obtenida en el estudio original (55%). Algunas clases como ME3, EXC y ME1 se clasifican de forma razonablemente precisa, mientras que otras como ERL, POX y VAC presentan un rendimiento deficiente."),
                        
                        p("Este comportamiento probablemente se deba al desbalance entre clases. Sería recomendable aplicar técnicas de balanceo de clases si se desea usar este modelo con fines predictivos más robustos."),
                        
                        p("Sin embargo, por el momento no profundizaremos más en esta estrategia, ya que incluso con balanceo, este modelo no parece ser el enfoque más prometedor para este problema específico.")
                      )
             ),
             tabPanel("SVM (tarda en cargar)",
                      fluidPage(
                        titlePanel("Máquinas de Vectores de Soporte (SVM)"),
                        
                        p("Se ha aplicado el modelo de Máquinas de Vectores de Soporte (SVM), un método supervisado ampliamente utilizado para tareas de clasificación. Su objetivo es encontrar un hiperplano óptimo que separe las distintas clases, maximizando la distancia entre los vectores de soporte y dicho hiperplano."),
                        
                        p("Para este análisis se ha empleado un kernel radial (RBF), ideal para manejar datos no lineales al transformar el espacio de características a una dimensión superior donde las clases son más fácilmente separables."),
                        
                        h3("Mejores Parámetros del Modelo (tune.svm)"),
                        verbatimTextOutput("svm_best_params"),
                        
                        h3("Precisión sobre el Conjunto de Test"),
                        verbatimTextOutput("svm_accuracy"),
                        
                        h3("Matriz de Confusión"),
                        verbatimTextOutput("svm_confusion"),
                        
                        p("El valor óptimo del parámetro de coste (C) encontrado fue 1, lo que ofrece un buen equilibrio entre complejidad del modelo y capacidad de generalización."),
                        
                        p("Desde el punto de vista biológico, el modelo busca predecir correctamente la localización celular de cada proteína. Se observa que el modelo clasifica bien ciertas clases como 'CYT' y 'NUC', indicando que estas poseen características distinguibles."),
                        
                        p("No obstante, otras clases como 'ME3' y 'POX' muestran mayor tasa de error, posiblemente debido a similitudes con otras clases o al bajo número de instancias disponibles en el conjunto de datos para estas etiquetas."),
                        
                        p("En conclusión, el modelo SVM con kernel radial ofrece un rendimiento aceptable. Puede ser una herramienta útil si se complementa con técnicas de balanceo de clases y ajuste fino de hiperparámetros para mejorar su precisión en las clases minoritarias.")
                        
                        
                        
                      )
             )
  ),
  navbarMenu("LABORATORIO",
             tabPanel("Predicciones",
                      fluidPage(
                        titlePanel("Visualización de Nuestros Datos (tarda en cargar)"),
                        p("Filtrado de datos: Selecciona los valores de las variables y dale al botón del filtro. Este devolvera en caso de que exista a una distancia cercana, la probabilidad de que ese dato pertenezca a cada clase de salida mediante un filtrado en los datos originales"),
                        fluidRow(
                          # Panel izquierdo (filtros)
                          column(width = 3,
                                 wellPanel(
                                   h4("Filtros", icon("sliders")),
                                   sliderInput("mcg", "McGeoch's method:", min = 0, max = 1, value = 0.5),
                                   sliderInput("gvh", "von Heijne's method:", min = 0, max = 1, value = 0.5),
                                   sliderInput("alm", "ALOM membrane score:", min = 0, max = 1, value = 0.5),
                                   sliderInput("mit", "Mitochondrial score:", min = 0, max = 1, value = 0.5),
                                   radioButtons("erl", "Endoplasmic Reticulum:", 
                                                choices = c("No" = 0.5, "Yes" = 1), selected = 0.5),
                                   radioButtons("pox", "Peroxisomal signal:", 
                                                choices = c("No" = 0, "PTS1" = 0.5, "PTS2" = 0.83), selected = 0),
                                   sliderInput("vac", "Vacuolar score:", min = 0, max = 1, value = 0.5),
                                   sliderInput("nuc", "Nuclear score:", min = 0, max = 1, value = 0.5),
                                   
                                   h4("Selecciona el metodo de visualización"),
                                   selectInput("modelo", label = "Método de Predicción:", 
                                               choices = c("Filtrado", "SVM", "MDA")),
                                   conditionalPanel(
                                     condition = "input.modelo == 'SVM'",
                                     numericInput("svm_cost", "Cost (SVM)", value = 1, min = 0.001, max = 20, step = 0.1)
                                   ),
                                   actionButton("apply_filter", "Aplicar Filtro/Modelo", 
                                                icon = icon("filter"), class = "btn-primary")
                                 )
                          ),
                          
                          # Panel central (visualización)
                          column(width = 6,
                                 div(class = "panel panel-primary",
                                     div(class = "panel-heading", "Visualización Celular"),
                                     div(id = "cell-container", style = "width:100%; height:800px;",
                                         htmlOutput("cellPlot"))
                                 )
                          ),
                          # Panel derecho (probabilidades)
                          column(width = 2,
                                 wellPanel(
                                   style = "height: 500px; overflow-y: auto; background: white; margin-top: 50px; border: 1px solid #ddd;",
                                   
                                   h4("Predicciónes de Localización", icon("percent")),
                                   
                                   # Usamos uiOutput para contenido dinámico
                                   uiOutput("probabilidadesTexto"),
                                   
                                   tags$style(HTML("
                                       .localizacion-item {
                                         display: flex;
                                         justify-content: space-between;
                                         padding: 10px 15px;
                                         margin: 5px 0;
                                         background-color: #f8f9fa;
                                         border-radius: 4px;
                                         border-left: 4px solid #3c8dbc;
                                       }
                                       .localizacion-nombre {
                                         font-weight: 500;
                                         color: #333;
                                       }
                                       .localizacion-prob {
                                         font-weight: bold;
                                         color: #28a745;
                                       }
                                       .mensaje-info {
                                         padding: 10px;
                                         background-color: #e2f0fd;
                                         border-radius: 4px;
                                         margin-top: 10px;
                                         color: #31708f;
                                       }
                                     "))
                                 )
                          )
                        )
                      )
             ),
             tabPanel("Clustering",
                      fluidPage(
                        titlePanel("Generador de Predicciones Personalizadas"),
                        sidebarLayout(
                          sidebarPanel(
                            h4("Introduce los valores de tu proteína"),
                            sliderInput("mcg", "McGeoch's method:", min = 0, max = 1, value = 0.5),
                            sliderInput("gvh", "von Heijne's method:", min = 0, max = 1, value = 0.5),
                            sliderInput("alm", "ALOM membrane score:", min = 0, max = 1, value = 0.5),
                            sliderInput("mit", "Mitochondrial score:", min = 0, max = 1, value = 0.5),
                            radioButtons("erl", "Endoplasmic Reticulum:", 
                                         choices = c("No" = 0.5, "Yes" = 1), selected = 0.5),
                            radioButtons("pox", "Peroxisomal signal:", 
                                         choices = c("No" = 0, "PTS1" = 0.5, "PTS2" = 0.83), selected = 0),
                            sliderInput("vac", "Vacuolar score:", min = 0, max = 1, value = 0.5),
                            sliderInput("nuc", "Nuclear score:", min = 0, max = 1, value = 0.5),
                            hr(),
                            h4("Selecciona el modelo"),
                            selectInput("modelo_pred", "Modelo", choices = c("K-means", "AGNES", "DBSCAN")),
                            
                            conditionalPanel(
                              condition = "input.modelo_pred == 'K-means' || input.modelo_pred == 'AGNES'",
                              numericInput("n_clusters", "Número de Clústeres", value = 5, min = 2, max = 10)
                            ),
                            conditionalPanel(
                              condition = "input.modelo_pred == 'DBSCAN'",
                              numericInput("eps", "Epsilon (eps)", value = 0.2, min = 0.01, max = 1, step = 0.01),
                              numericInput("minPts", "MinPts", value = 4, min = 1, max = 10)
                            ),
                            
                            actionButton("predecir", "Predecir", class = "btn-success")
                          ),
                          mainPanel(
                            h3("Resultado de la Predicción"),
                            verbatimTextOutput("resultado_prediccion"),
                            conditionalPanel(
                              condition = "input.modelo_pred == 'K-means' || input.modelo_pred == 'AGNES' || input.modelo_pred == 'DBSCAN'",
                              h4("Visualización del Clustering"),
                              plotOutput("grafico_silhouette"),
                              plotOutput("grafico_clusters")
                            )
                          )
                        )
                  )
)))

# Define Server
server <- function(input, output, session) {
  # Navegación entre pantallas usando los botones
  observeEvent(input$go_analisis, {
    updateNavbarPage(session, "Análisis de Localización Celular", selected = "Evaluaciones")
  })
  
  observeEvent(input$go_prediccion, {
    updateNavbarPage(session, "Análisis de Localización Celular", selected = "Modelos de Predicción")
  })
  #Graficos loc
  output$plot_loc <- renderPlot({
    yeast %>%
      filter(!is.na(loc)) %>%
      count(loc) %>%
      ggplot(aes(x = as.factor(loc), y = n, fill = loc)) +
      geom_bar(stat = "identity") +
      scale_fill_manual(values = paleta_proteinas) +
      labs(x = "Valor de loc", y = "Frecuencia", title = "Distribución de valores de loc") +
      theme_minimal()
  })
  
  # Gráficos para mcg
  output$summary_mcg <- renderPrint({
    yeast %>%
      summarise(
        media = mean(mcg, na.rm = TRUE),
        mediana = median(mcg, na.rm = TRUE),
        desviacion_estandar = sd(mcg, na.rm = TRUE),
        min_valor = min(mcg, na.rm = TRUE),
        max_valor = max(mcg, na.rm = TRUE)
      )
  })
  
  output$hist_mcg <- renderPlot({
    ggplot(yeast, aes(x = mcg)) +
      geom_histogram(aes(y = ..density..), fill = "#ff7c70", color = "black") +
      geom_density(color = "#52a6fa", size = 1) +
      labs(title = "Histograma de mcg") +
      theme_minimal()
  })
  
  output$shapiro_mcg <- renderPrint({
    shapiro.test(yeast$mcg)
  })
  
  output$violin_mcg <- renderPlot({
    ggplot(yeast, aes(x = "", y = mcg)) +
      geom_violin(fill = "#ff7c70", color = "black") +
      labs(title = "Diagrama de Violín de mcg", x = "", y = "mcg") +
      theme_minimal()
  })
  
  output$box_mcg <- renderPlot({
    ggplot(yeast, aes(x = "", y = mcg)) +
      geom_boxplot(width = 0.1, fill = "#ff7c70") +
      labs(title = "Diagrama de caja de mcg", x = "", y = "mcg") +
      theme_minimal()
  })
  
  output$box_mcg_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, y = mcg, fill = loc)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.3) +
      labs(title = "Distribución de mcg según loc", x = "Localización (loc)", y = "mcg") +
      theme_minimal() +
      theme(legend.position = "none") +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_mcg_facet <- renderPlot({
    ggplot(yeast, aes(x = mcg, fill = loc)) +
      geom_density(alpha = 0.7) +
      facet_wrap(~loc, scales = "free_y") +
      labs(title = "Densidad de mcg por localización", x = "mcg", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_mcg_combined <- renderPlot({
    ggplot(yeast, aes(x = mcg, fill = loc)) +
      geom_density(alpha = 0.5) +
      labs(title = "Distribución de densidad de mcg por loc", x = "mcg", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$anova_mcg <- renderPrint({
    summary(aov(mcg ~ loc, data = yeast))
  })
  #Graficos para gvh
  output$summary_gvh <- renderPrint({
    yeast %>%
      summarise(
        media = mean(gvh, na.rm = TRUE),
        mediana = median(gvh, na.rm = TRUE),
        desviacion_estandar = sd(gvh, na.rm = TRUE),
        min_valor = min(gvh, na.rm = TRUE),
        max_valor = max(gvh, na.rm = TRUE)
      )
  })
  
  output$hist_gvh <- renderPlot({
    ggplot(yeast, aes(x = gvh)) +
      geom_histogram(aes(y = ..density..), fill = "#ff7c70", color = "black") +
      geom_density(color = "#52a6fa", size = 1) +
      labs(title = "Histograma de gvh") +
      theme_minimal()
  })
  
  output$shapiro_gvh <- renderPrint({
    shapiro.test(yeast$gvh)
  })
  
  output$violin_gvh <- renderPlot({
    ggplot(yeast, aes(x = "", y = gvh)) +
      geom_violin(fill = "#ff7c70", color = "black") +
      labs(title = "Diagrama de Violín de gvh", x = "", y = "gvh") +
      theme_minimal()
  })
  
  output$box_gvh <- renderPlot({
    ggplot(yeast, aes(x = "", y = gvh)) +
      geom_boxplot(width = 0.1, fill = "#ff7c70") +
      labs(title = "Diagrama de caja de gvh", x = "", y = "gvh") +
      theme_minimal()
  })
  
  output$box_gvh_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, y = gvh, fill = loc)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.3) +
      labs(title = "Distribución de gvh según loc", x = "Localización (loc)", y = "gvh") +
      theme_minimal() +
      theme(legend.position = "none") +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_gvh_facet <- renderPlot({
    ggplot(yeast, aes(x = gvh, fill = loc)) +
      geom_density(alpha = 0.7) +
      facet_wrap(~loc, scales = "free_y") +
      labs(title = "Densidad de gvh por localización", x = "gvh", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_gvh_combined <- renderPlot({
    ggplot(yeast, aes(x = gvh, fill = loc)) +
      geom_density(alpha = 0.5) +
      labs(title = "Distribución de densidad de gvh por loc", x = "gvh", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$anova_gvh <- renderPrint({
    summary(aov(gvh ~ loc, data = yeast))
  })
  #Codigo alm
  output$summary_alm <- renderPrint({
    yeast %>%
      summarise(
        media = mean(alm, na.rm = TRUE),
        mediana = median(alm, na.rm = TRUE),
        desviacion_estandar = sd(alm, na.rm = TRUE),
        min_valor = min(alm, na.rm = TRUE),
        max_valor = max(alm, na.rm = TRUE)
      )
  })
  
  output$hist_alm <- renderPlot({
    ggplot(yeast, aes(x = alm)) +
      geom_histogram(aes(y = ..density..), fill = "#ff7c70", color = "black") +
      geom_density(color = "#52a6fa", size = 1) +
      labs(title = "Histograma de alm") +
      theme_minimal()
  })
  
  output$shapiro_alm <- renderPrint({
    shapiro.test(yeast$alm)
  })
  
  output$violin_alm <- renderPlot({
    ggplot(yeast, aes(x = "", y = alm)) +
      geom_violin(fill = "#ff7c70", color = "black") +
      labs(title = "Diagrama de Violín de alm", x = "", y = "alm") +
      theme_minimal()
  })
  
  output$box_alm <- renderPlot({
    ggplot(yeast, aes(x = "", y = alm)) +
      geom_boxplot(width = 0.1, fill = "#ff7c70") +
      labs(title = "Diagrama de caja de alm", x = "", y = "alm") +
      theme_minimal()
  })
  
  output$box_alm_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, y = alm, fill = loc)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.3) +
      labs(title = "Distribución de alm según loc", x = "Localización (loc)", y = "alm") +
      theme_minimal() +
      theme(legend.position = "none") +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_alm_facet <- renderPlot({
    ggplot(yeast, aes(x = alm, fill = loc)) +
      geom_density(alpha = 0.7) +
      facet_wrap(~loc, scales = "free_y") +
      labs(title = "Densidad de alm por localización", x = "alm", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_alm_combined <- renderPlot({
    ggplot(yeast, aes(x = alm, fill = loc)) +
      geom_density(alpha = 0.5) +
      labs(title = "Distribución de densidad de alm por loc", x = "alm", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$anova_alm <- renderPrint({
    summary(aov(alm ~ loc, data = yeast))
  })
  #Graficas mit
  output$summary_mit <- renderPrint({
    yeast %>%
      summarise(
        media = mean(mit, na.rm = TRUE),
        mediana = median(mit, na.rm = TRUE),
        desviacion_estandar = sd(mit, na.rm = TRUE),
        min_valor = min(mit, na.rm = TRUE),
        max_valor = max(mit, na.rm = TRUE)
      )
  })
  
  output$hist_mit <- renderPlot({
    ggplot(yeast, aes(x = mit)) +
      geom_histogram(aes(y = ..density..), fill = "#ff7c70", color = "black") +
      geom_density(color = "#52a6fa", size = 1) +
      labs(title = "Histograma de mit") +
      theme_minimal()
  })
  
  output$shapiro_mit <- renderPrint({
    shapiro.test(yeast$mit)
  })
  
  output$violin_mit <- renderPlot({
    ggplot(yeast, aes(x = "", y = mit)) +
      geom_violin(fill = "#ff7c70", color = "black") +
      labs(title = "Diagrama de Violín de mit", x = "", y = "mit") +
      theme_minimal()
  })
  
  output$box_mit <- renderPlot({
    ggplot(yeast, aes(x = "", y = mit)) +
      geom_boxplot(width = 0.1, fill = "#ff7c70") +
      labs(title = "Diagrama de caja de mit", x = "", y = "mit") +
      theme_minimal()
  })
  
  output$box_mit_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, y = mit, fill = loc)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.3) +
      labs(title = "Distribución de mit según loc", x = "Localización (loc)", y = "mit") +
      theme_minimal() +
      theme(legend.position = "none") +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_mit_facet <- renderPlot({
    ggplot(yeast, aes(x = mit, fill = loc)) +
      geom_density(alpha = 0.7) +
      facet_wrap(~loc, scales = "free_y") +
      labs(title = "Densidad de mit por localización", x = "mit", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_mit_combined <- renderPlot({
    ggplot(yeast, aes(x = mit, fill = loc)) +
      geom_density(alpha = 0.5) +
      labs(title = "Distribución de densidad de mit por loc", x = "mit", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$anova_mit <- renderPrint({
    summary(aov(mit ~ loc, data = yeast))
  })
  #Graficas erl
  output$dist_erl <- renderPlot({
    yeast %>%
      filter(!is.na(erl)) %>%
      count(erl) %>%
      ggplot(aes(x = as.factor(erl), y = n, fill = as.factor(erl))) +
      geom_bar(stat = "identity") +
      labs(x = "Valor de erl", y = "Frecuencia", title = "Distribución de valores de erl") +
      theme_minimal() +
      scale_fill_manual(values = c("0.5" = "#ff7c70", "1" = "#52a6fa"))
  })
  
  output$conteo_erl <- renderPrint({
    yeast %>%
      filter(erl != 0.5) %>%
      print()
  })
  
  output$erl_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, fill = as.factor(erl))) +
      geom_bar(position = "dodge") +
      labs(x = "Categorías de loc", y = "Número de veces", fill = "Valor de erl") +
      theme_minimal() +
      scale_fill_manual(values = c("1" = "#ff6961", "0.5" = "#52a6fa"))
  })
  
  output$erl_1_loc <- renderPlot({
    datos_erl_1 <- subset(yeast, erl == 1)
    ggplot(datos_erl_1, aes(x = loc, fill = as.factor(erl))) +
      geom_bar(position = "dodge") +
      labs(x = "Categorías de loc", y = "Número de veces", fill = "Valor de erl") +
      theme_minimal() +
      scale_fill_manual(values = c("1" = "#ff6961"))
  })
  
  output$chi2_erl <- renderPrint({
    chisq.test(table(yeast$loc, yeast$erl))
  })
  
  #Graficas pox
  output$dist_pox <- renderPlot({
    yeast %>%
      filter(!is.na(pox)) %>%
      count(pox) %>%
      ggplot(aes(x = as.factor(pox), y = n, fill = as.factor(pox))) +
      geom_bar(stat = "identity") +
      labs(x = "Valor de pox", y = "Frecuencia", title = "Distribución de valores de pox") +
      theme_minimal() +
      scale_fill_manual(values = c("0" = "#52a6fa", "0.5" = "#ff6961", "0.83" = "#ff7c70"))
  })
  
  output$conteo_pox <- renderPrint({
    yeast %>%
      filter(pox != 0) %>%
      print()
  })
  
  output$pox_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, fill = as.factor(pox))) +
      geom_bar(position = "dodge") +
      labs(x = "Categorías de loc", y = "Número de veces", fill = "Valor de pox") +
      theme_minimal() +
      scale_fill_manual(values = c("0" = "#52a6fa", "0.5" = "#ff7c70", "0.83" = "#ff6961"))
  })
  
  output$pox_0.5_0.83_loc <- renderPlot({
    datos_pox_0.5_0.83 <- subset(yeast, pox == 0.5 | pox == 0.83)
    ggplot(datos_pox_0.5_0.83, aes(x = loc, fill = as.factor(pox))) +
      geom_bar(position = "dodge") +
      labs(x = "Categorías de loc", y = "Número de veces", fill = "Valor de pox") +
      theme_minimal() +
      scale_fill_manual(values = c("0.5" = "#ff7c70", "0.83" = "#ff6961"))
  })
  
  output$chi2_pox <- renderPrint({
    chisq.test(table(yeast$loc, yeast$pox))
  })
  #Graficas vac
  output$summary_vac <- renderPrint({
    yeast %>%
      summarise(
        media = mean(vac, na.rm = TRUE),
        mediana = median(vac, na.rm = TRUE),
        desviacion_estandar = sd(vac, na.rm = TRUE),
        min_valor = min(vac, na.rm = TRUE),
        max_valor = max(vac, na.rm = TRUE)
      )
  })
  
  output$hist_vac <- renderPlot({
    ggplot(yeast, aes(x = vac)) +
      geom_histogram(aes(y = ..density..), fill = "#ff7c70", color = "black") +
      geom_density(color = "#52a6fa", size = 1) +
      labs(title = "Histograma de vac") +
      theme_minimal()
  })
  
  output$shapiro_vac <- renderPrint({
    shapiro.test(yeast$vac)
  })
  
  output$violin_vac <- renderPlot({
    ggplot(yeast, aes(x = "", y = vac)) +
      geom_violin(fill = "#ff7c70", color = "black") +
      labs(title = "Diagrama de Violín de vac", x = "", y = "vac") +
      theme_minimal()
  })
  
  output$box_vac <- renderPlot({
    ggplot(yeast, aes(x = "", y = vac)) +
      geom_boxplot(width = 0.1, fill = "#ff7c70") +
      labs(title = "Diagrama de caja de vac", x = "", y = "vac") +
      theme_minimal()
  })
  
  output$box_vac_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, y = vac, fill = loc)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.3) +
      labs(title = "Distribución de vac según loc", x = "Localización (loc)", y = "vac") +
      theme_minimal() +
      theme(legend.position = "none") +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_vac_facet <- renderPlot({
    ggplot(yeast, aes(x = vac, fill = loc)) +
      geom_density(alpha = 0.7) +
      facet_wrap(~loc, scales = "free_y") +
      labs(title = "Densidad de vac por localización", x = "vac", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_vac_combined <- renderPlot({
    ggplot(yeast, aes(x = vac, fill = loc)) +
      geom_density(alpha = 0.5) +
      labs(title = "Distribución de densidad de vac por loc", x = "vac", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$anova_vac <- renderPrint({
    summary(aov(vac ~ loc, data = yeast))
  })
  #Graficos nuc
  output$summary_nuc <- renderPrint({
    yeast %>%
      summarise(
        media = mean(nuc, na.rm = TRUE),
        mediana = median(nuc, na.rm = TRUE),
        desviacion_estandar = sd(nuc, na.rm = TRUE),
        min_valor = min(nuc, na.rm = TRUE),
        max_valor = max(nuc, na.rm = TRUE)
      )
  })
  
  output$hist_nuc <- renderPlot({
    ggplot(yeast, aes(x = nuc)) +
      geom_histogram(aes(y = ..density..), fill = "#ff7c70", color = "black") +
      geom_density(color = "#52a6fa", size = 1) +
      labs(title = "Histograma de nuc") +
      theme_minimal()
  })
  
  output$shapiro_nuc <- renderPrint({
    shapiro.test(yeast$nuc)
  })
  
  output$violin_nuc <- renderPlot({
    ggplot(yeast, aes(x = "", y = nuc)) +
      geom_violin(fill = "#ff7c70", color = "black") +
      labs(title = "Diagrama de Violín de nuc", x = "", y = "nuc") +
      theme_minimal()
  })
  
  output$box_nuc <- renderPlot({
    ggplot(yeast, aes(x = "", y = nuc)) +
      geom_boxplot(width = 0.1, fill = "#ff7c70") +
      labs(title = "Diagrama de caja de nuc", x = "", y = "nuc") +
      theme_minimal()
  })
  
  output$box_nuc_loc <- renderPlot({
    ggplot(yeast, aes(x = loc, y = nuc, fill = loc)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.3) +
      labs(title = "Distribución de nuc según loc", x = "Localización (loc)", y = "nuc") +
      theme_minimal() +
      theme(legend.position = "none") +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_nuc_facet <- renderPlot({
    ggplot(yeast, aes(x = nuc, fill = loc)) +
      geom_density(alpha = 0.7) +
      facet_wrap(~loc, scales = "free_y") +
      labs(title = "Densidad de nuc por localización", x = "nuc", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$densidad_nuc_combined <- renderPlot({
    ggplot(yeast, aes(x = nuc, fill = loc)) +
      geom_density(alpha = 0.5) +
      labs(title = "Distribución de densidad de nuc por loc", x = "nuc", y = "Densidad") +
      theme_minimal() +
      scale_fill_manual(values = paleta_proteinas)
  })
  
  output$anova_nuc <- renderPrint({
    summary(aov(nuc ~ loc, data = yeast))
  })
  #Graficas correlaciones
  output$plot_correlaciones <- renderPlot({
    mydata <- yeast %>% dplyr::select(-seq_name, -loc)
    cormat <- cor(mydata)
    cormat[lower.tri(cormat)] <- NA
    cormat_melted <- melt(cormat, na.rm = TRUE)
    
    ggplot(cormat_melted, aes(x = Var2, y = Var1, fill = value)) +
      geom_tile(color = "white") +
      scale_fill_gradientn(colors = rev(paleta_graf), limits = c(-1, 1), name = "Pearson\nCorrelation") +
      geom_text(aes(label = round(value, 3)), color = "black", size = 4) +
      theme_minimal() +
      theme(axis.title.x = element_blank(),
            axis.title.y = element_blank(),
            panel.grid.major = element_blank(),
            panel.border = element_blank(),
            panel.background = element_blank(),
            axis.ticks = element_blank())
  })
  
  output$plot_ggpairs <- renderPlot({
    mydata <- yeast %>% dplyr::select(-seq_name, -loc)
    ggpairs(mydata)
  })
  
  output$plot_relaciones <- renderPlot({
    p1 <- ggplot(yeast, aes(x = gvh, y = mcg, color = loc)) +
      geom_point(alpha = 0.6, size = 3) +
      scale_color_manual(values = paleta_proteinas) +
      geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed") +
      theme_minimal() +
      labs(title = "Relación entre gvh y mcg con recta de regresión", x = "gvh", y = "mcg", color = "Loc") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    p2 <- ggplot(yeast, aes(x = gvh, y = nuc, color = loc)) +
      geom_point(alpha = 0.6, size = 3) +
      scale_color_manual(values = paleta_proteinas) +
      theme_minimal() +
      labs(title = "gvh vs nuc", x = "gvh", y = "nuc", color = "Loc") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    p3 <- ggplot(yeast, aes(x = alm, y = nuc, color = loc)) +
      geom_point(alpha = 0.6, size = 3) +
      scale_color_manual(values = paleta_proteinas) +
      theme_minimal() +
      labs(title = "alm vs nuc", x = "alm", y = "nuc", color = "Loc") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    p4 <- ggplot(yeast, aes(x = vac, y = nuc, color = loc)) +
      geom_point(alpha = 0.6, size = 3) +
      scale_color_manual(values = paleta_proteinas) +
      theme_minimal() +
      labs(title = "vac vs nuc", x = "vac", y = "nuc", color = "Loc") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    grid.arrange(p1, p2, p3, p4, ncol = 1)
  })
  #k-means
  mydata <- yeast %>% dplyr::select(-seq_name, -loc)
  
  km_clusters <- eclust(x = mydata, FUNcluster = "kmeans", k = 8, seed = 123,
                        hc_metric = "euclidean", nstart = 50, graph = FALSE)
  
  mydata_clusters <- cbind(yeast, Cluster = km_clusters$cluster)
  mydata_clusters <- mydata_clusters[order(mydata_clusters$Cluster), ]
  
  cluster_4 <- mydata_clusters[mydata_clusters$Cluster == 4, ]
  
  percentage_table <- data.frame()
  for (clust in unique(mydata_clusters$Cluster)) {
    cluster_data <- mydata_clusters[mydata_clusters$Cluster == clust, ]
    loc_counts <- table(cluster_data$loc)
    loc_percentages <- loc_counts / sum(loc_counts) * 100
    cluster_percentage <- data.frame(
      Cluster = clust,
      Loc_Value = names(loc_percentages),
      Percentage = loc_percentages
    )
    percentage_table <- rbind(percentage_table, cluster_percentage)
  }
  
  output$silhouette_kmeans <- renderPlot({
    fviz_silhouette(km_clusters, print.summary = TRUE,
                    palette = "paleta_proteinas", ggtheme = theme_classic())
  })
  
  output$tabla_clusters <- renderPrint({
    print(mydata_clusters)
  })
  
  output$cluster_4 <- renderPrint({
    print(cluster_4)
  })
  
  output$porcentajes_loc <- renderTable({
    percentage_table
  })
  #AGNES
  # AGNES k=5
  hc_k5 <- hclust(dist(mydata, method = "euclidean"), method = "ward.D2")
  grupos_k5 <- cutree(hc_k5, k = 5)
  
  mydata_k5 <- cbind(yeast, Cluster = grupos_k5)
  mydata_k5 <- mydata_k5[order(mydata_k5$Cluster), ]
  
  percentage_k5 <- data.frame()
  for (clust in unique(mydata_k5$Cluster)) {
    cluster_data <- mydata_k5[mydata_k5$Cluster == clust, ]
    if (nrow(cluster_data) > 0 && "loc" %in% colnames(cluster_data)) {
      loc_counts <- table(cluster_data$loc)
      loc_percentages <- loc_counts / sum(loc_counts) * 100
      cluster_percentage <- data.frame(
        Cluster = clust,
        Loc_Value = names(loc_percentages),
        Percentage = as.numeric(loc_percentages)
      )
      percentage_k5 <- rbind(percentage_k5, cluster_percentage)
    }
  }
  
  # AGNES k=3
  grupos_k3 <- cutree(hc_k5, k = 3)
  mydata_k3 <- cbind(yeast, Cluster = grupos_k3)
  mydata_k3 <- mydata_k3[order(mydata_k3$Cluster), ]
  
  percentage_k3 <- data.frame()
  for (clust in unique(mydata_k3$Cluster)) {
    cluster_data <- mydata_k3[mydata_k3$Cluster == clust, ]
    if (nrow(cluster_data) > 0 && "loc" %in% colnames(cluster_data)) {
      loc_counts <- table(cluster_data$loc)
      loc_percentages <- loc_counts / sum(loc_counts) * 100
      cluster_percentage <- data.frame(
        Cluster = clust,
        Loc_Value = names(loc_percentages),
        Percentage = as.numeric(loc_percentages)
      )
      percentage_k3 <- rbind(percentage_k3, cluster_percentage)
    }
  }
  
  output$dend_k5 <- renderPlot({
    fviz_dend(hc_k5, k = 5, cex = 0.6) +
      geom_hline(yintercept = 5.5, linetype = "dashed") +
      labs(title = "Hierarchical clustering", subtitle = "Distancia euclídea, Linkage Ward, K=5")
  })
  
  output$silhouette_k5 <- renderPlot({
    fviz_silhouette(silhouette(grupos_k5, dist(mydata)),
                    print.summary = TRUE,
                    palette = "paleta_proteinas",
                    ggtheme = theme_classic())
  })
  
  output$tabla_k5 <- renderTable({
    percentage_k5
  })
  
  output$dend_k3 <- renderPlot({
    fviz_dend(hc_k5, k = 3, cex = 0.6) +
      geom_hline(yintercept = 2.5, linetype = "dashed") +
      labs(title = "Hierarchical clustering", subtitle = "Distancia euclídea, Linkage Ward, K=3")
  })
  
  output$silhouette_k3 <- renderPlot({
    fviz_silhouette(silhouette(grupos_k3, dist(mydata)),
                    print.summary = TRUE,
                    palette = "paleta_proteinas",
                    ggtheme = theme_classic())
  })
  
  output$tabla_k3 <- renderTable({
    percentage_k3
  })
  #DBSAM
  output$dbscan_knn <- renderPlot({
    dbscan::kNNdistplot(mydata, k = 4)
  })
  dbscan_cluster <- fpc::dbscan(data = mydata, eps = 0.18, MinPts = 4)
  output$dbscan_cluster_plot <- renderPlot({
    fviz_cluster(object = dbscan_cluster, data = mydata, stand = FALSE, geom = "point",
                 ellipse = FALSE, show.clust.cent = FALSE, palette = "paleta_graf") +
      theme_bw() + theme(legend.position = "bottom")
  })
  output$dbscan_silhouette <- renderPlot({
    sil <- silhouette(dbscan_cluster$cluster, dist(mydata, method = "euclidean"))
    fviz_silhouette(sil.obj = sil, print.summary = TRUE,
                    palette = "paleta_proteinas", ggtheme = theme_classic())
  })
  output$dbscan_table <- renderPrint({
    mydata_clusters_dbscam <- cbind(yeast, Cluster = dbscan_cluster$cluster)
    mydata_clusters_dbscam <- mydata_clusters_dbscam[order(mydata_clusters_dbscam$Cluster), ]
    print(head(mydata_clusters_dbscam, 10))  # muestra las primeras 10
  })
  
  output$dbscan_porcentajes <- renderPrint({
    percentage_table_dbscam <- data.frame()
    for (clust in unique(dbscan_cluster$cluster)) {
      cluster_data <- yeast[dbscan_cluster$cluster == clust, ]
      if (nrow(cluster_data) > 0) {
        loc_counts <- table(cluster_data$loc)
        loc_percentages <- loc_counts / sum(loc_counts) * 100
        cluster_percentage <- data.frame(
          Cluster = clust,
          Loc_Value = names(loc_percentages),
          Percentage = as.numeric(loc_percentages)
        )
        percentage_table_dbscam <- rbind(percentage_table_dbscam, cluster_percentage)
      }
    }
    print(percentage_table_dbscam)
  })
  #MDA
  output$mda_shapiro <- renderTable({
    datos_tidy <- yeast %>%
      dplyr::select(-c(seq_name, erl, pox)) %>%
      reshape2::melt(value.name = "valor")
    
    datos_tidy %>%
      group_by(loc, variable) %>%
      summarise(p_value_Shapiro.test = shapiro.test(valor)$p.value)
  })
  output$mda_boxM <- renderPrint({
    boxM(data = mydata, grouping = yeast$loc)
  })
  output$mda_accuracy <- renderPrint({
    data_cat <- yeast
    data_cat$loc <- as.factor(data_cat$loc)
    
    training.samples <- createDataPartition(data_cat$loc, p = 0.8, list = FALSE)
    train.data <- data_cat[training.samples, ]
    test.data <- data_cat[-training.samples, ]
    
    preproc.param <- preProcess(train.data, method = c("center", "scale"))
    train.transformed <- predict(preproc.param, train.data)
    test.transformed <- predict(preproc.param, test.data)
    test.transformed$loc <- factor(test.transformed$loc, levels = levels(train.transformed$loc))
    
    cols_to_remove <- c("seq_name", "erl", "pox")
    train.transformed <- train.transformed[, !(names(train.transformed) %in% cols_to_remove)]
    test.transformed <- test.transformed[, !(names(test.transformed) %in% cols_to_remove)]
    
    model <- mda(loc ~ ., data = train.transformed)
    predicted.classes <- predict(model, newdata = test.transformed)
    
    accuracy <- mean(predicted.classes == test.transformed$loc)
    cat("Accuracy del modelo en test:", round(accuracy * 100, 2), "%\n")
  })
  output$mda_confmat <- renderPrint({
    # Se reutilizan objetos anteriores para coherencia
    confusionMatrix(predicted.classes, test.transformed$loc)
  })
  #SVM
  output$svm_best_params <- renderPrint({
    dataSVM <- yeast %>% dplyr::select(-seq_name)
    dataSVM$loc <- as.factor(dataSVM$loc)
    
    training.samples <- dataSVM$loc %>% createDataPartition(p = 0.7, list = FALSE)
    train.data <- dataSVM[training.samples, ]
    test.data <- dataSVM[-training.samples, ]
    
    svm_cv <- tune("svm", loc ~ ., data = train.data, kernel = "radial",
                   ranges = list(cost = c(0.001, 0.01, 0.1, 1, 5, 10, 20)))
    assign("svm_model", svm_cv$best.model, envir = .GlobalEnv)
    assign("svm_test_data", test.data, envir = .GlobalEnv)
    assign("svm_pred", predict(svm_cv$best.model, test.data), envir = .GlobalEnv)
    
    svm_cv$best.parameters
  })
  output$svm_accuracy <- renderPrint({
    mean(svm_pred == svm_test_data$loc)
  })
  output$svm_confusion <- renderPrint({
    table(Pred = svm_pred, Real = svm_test_data$loc)
  })
  # Predicción personalizada
  observeEvent(input$predecir, {
    new_protein <- data.frame(
      mcg = input$mcg,
      gvh = input$gvh,
      alm = input$alm,
      mit = input$mit,
      erl = as.numeric(input$erl),
      pox = as.numeric(input$pox),
      vac = input$vac,
      nuc = input$nuc
    )
    
    modelo <- input$modelo_pred
    
    output$resultado_prediccion <- renderPrint({
      if (modelo == "K-means") {
        km <- kmeans(mydata, centers = input$n_clusters, nstart = 25)
        distancias <- apply(km$centers, 1, function(c) sum((as.numeric(new_protein) - c)^2))
        cluster_pred <- which.min(distancias)
        cat("Clúster asignado (K-means):", cluster_pred)
        
        output$grafico_silhouette <- renderPlot({
          fviz_silhouette(silhouette(km$cluster, dist(mydata)),
                          print.summary = TRUE,
                          palette = "paleta_proteinas",
                          ggtheme = theme_minimal())
        })
        output$grafico_clusters <- renderPlot({
          fviz_cluster(list(data = mydata, cluster = km$cluster), palette = "paleta_proteinas")
        })
        
      } else if (modelo == "AGNES") {
        hc <- hclust(dist(mydata), method = "ward.D2")
        grupos <- cutree(hc, k = input$n_clusters)
        centers <- aggregate(mydata, by = list(grupos), FUN = mean)[, -1]
        distancias <- apply(centers, 1, function(c) sum((as.numeric(new_protein) - c)^2))
        cat("Clúster asignado (AGNES):", which.min(distancias))
        
        output$grafico_silhouette <- renderPlot({
          fviz_silhouette(silhouette(grupos, dist(mydata)),
                          print.summary = TRUE,
                          palette = "paleta_proteinas",
                          ggtheme = theme_minimal())
        })
        output$grafico_clusters <- renderPlot({
          fviz_cluster(list(data = mydata, cluster = grupos), palette = "paleta_proteinas")
        })
        
      } else if (modelo == "DBSCAN") {
        db <- fpc::dbscan(mydata, eps = input$eps, MinPts = input$minPts)
        clus_centros <- aggregate(mydata, by = list(db$cluster), FUN = mean)
        clus_centros <- clus_centros[clus_centros$Group.1 != 0, -1]
        distancias <- apply(clus_centros, 1, function(c) sum((as.numeric(new_protein) - c)^2))
        cat("Clúster más cercano (DBSCAN):", which.min(distancias))
        
        output$grafico_silhouette <- renderPlot({
          sil <- silhouette(db$cluster, dist(mydata))
          fviz_silhouette(sil, print.summary = TRUE,
                          palette = "paleta_proteinas",
                          ggtheme = theme_minimal())
        })
        output$grafico_clusters <- renderPlot({
          fviz_cluster(list(data = mydata, cluster = db$cluster), palette = "paleta_proteinas")
        })
      }
    })
  })
  
  load_yeast_data <- function() {
    df <- read.csv("data/yeast.data", header = FALSE, sep = "")
    colnames(df) <- c("seq_name", "mcg", "gvh", "alm", "mit", "erl", "pox", "vac", "nuc", "loc")
    return(df)
  }
  
  # Filtro de datos
  filtered_data <- eventReactive(input$apply_filter, {
    data <- load_yeast_data()
    data %>%
      dplyr::filter(
        abs(mcg - input$mcg) <= 0.3,
        abs(gvh - input$gvh) <= 0.3,
        abs(alm - input$alm) <= 0.3,
        abs(mit - input$mit) <= 0.3,
        erl == input$erl,
        pox == input$pox,
        abs(vac - input$vac) <= 0.3,
        abs(nuc - input$nuc) <= 0.3
      )
  })
  
  filtro_aplicado <- reactiveVal(FALSE)
  observeEvent(input$apply_filter, {
    filtro_aplicado(TRUE)
  })
  
  ini <- reactive({
    !filtro_aplicado()
  })
  
  # Predicción
  pred_info <- eventReactive(input$apply_filter, {
    req(input$modelo)
    
    if (input$modelo == "Filtrado") return(NULL)
    
    # Nueva proteína desde los inputs
    new_protein <- data.frame(
      mcg = input$mcg,
      gvh = input$gvh,
      alm = input$alm,
      mit = input$mit,
      erl = as.numeric(input$erl),
      pox = as.numeric(input$pox),
      vac = input$vac,
      nuc = input$nuc
    )
    
    # Cargar y preparar los datos
    data <- load_yeast_data()
    data$loc <- as.factor(data$loc)
    
    if (input$modelo == "SVM") {
      # SVM: eliminar columnas no numéricas
      dataSVM <- data %>% dplyr::select(-seq_name)
      dataSVM$loc <- as.factor(dataSVM$loc)
      
      # Partición de entrenamiento
      training.samples <- createDataPartition(dataSVM$loc, p = 0.7, list = FALSE)
      train.data <- dataSVM[training.samples, ]
      test.data <- dataSVM[-training.samples, ]
      
      # Entrenamiento con tune.svm
      svm_cv <- tune("svm", loc ~ ., data = train.data, kernel = "radial",
                     ranges = list(cost = c(input$svm_cost)))
      modelo_svm_rbf <- svm_cv$best.model
      
      # Predecir sobre la proteína personalizada
      pred <- predict(modelo_svm_rbf, new_protein)
      pred_str <- as.character(pred)
      
      return(list(
        loc = pred_str,
        color = "#FF6347",
        modelo = "SVM",
        error = FALSE
      ))
      
    } else if (input$modelo == "MDA") {
      # MDA: eliminar columnas categóricas
      data_cat <- data
      data_cat$loc <- as.factor(data_cat$loc)
      
      training.samples <- createDataPartition(data_cat$loc, p = 0.8, list = FALSE)
      train.data <- data_cat[training.samples, ]
      test.data <- data_cat[-training.samples, ]
      
      preproc.param <- preProcess(train.data, method = c("center", "scale"))
      train.transformed <- predict(preproc.param, train.data)
      test.transformed <- predict(preproc.param, test.data)
      
      test.transformed$loc <- factor(test.transformed$loc, levels = levels(train.transformed$loc))
      
      cols_to_remove <- c("seq_name", "erl", "pox")
      train.transformed <- train.transformed[, !(names(train.transformed) %in% cols_to_remove)]
      test.transformed <- test.transformed[, !(names(test.transformed) %in% cols_to_remove)]
      
      # Aplicar mismo preprocesamiento a la nueva proteína
      new_transformed <- predict(preproc.param, new_protein)
      new_transformed <- new_transformed[, !(names(new_transformed) %in% c("erl", "pox"))]
      
      model <- mda::mda(loc ~ ., data = train.transformed)
      pred <- predict(model, newdata = new_transformed)
      pred_str <- as.character(pred)
      
      return(list(
        loc = pred_str,
        color = "#FF6347",
        modelo = "MDA",
        error = FALSE
      ))
    }
    
    return(NULL)
  })
  
  
  # Mapeo de localizaciones
  mapeo <- list(
    CYT = c("SL0090", "SL0091"), NUC = c("SL0188", "SL0191"), MIT = c("SL0173"),
    ME1 = c("SL0041"), ME2 = c("SL0041"), ME3 = c("SL0039"), VAC = c("SL0272"),
    POX = c("SL0202", "SL0204"), ERL = c("SL0095"), EXT = c("SL0112")
  )
  
  colores_organulos_ini <- setNames(rep("white", length(unlist(mapeo))), unlist(mapeo))
  
  # Para colorear la predicción
  colores_prediccion <- reactive({
    # Solo proceder si hay una predicción válida
    req(pred_info())
    info <- pred_info()
    
    # Crear copia de los colores base (todos blancos)
    colores <- list(
      "SL0091" = "white", "SL0090" = "white",
      "SL0191" = "white", "SL0188" = "white",
      "SL0173" = "white",
      "SL0041" = "white", "SL0039" = "white",
      "SL0272" = "white",
      "SL0204" = "white", "SL0202" = "white",
      "SL0095" = "white", "SL0112" = "white"
    )
    
    # Pintar solo el orgánulo predicho
    sl_ids <- mapeo[[info$loc]]
    if (!is.null(sl_ids)) {
      for (sl in sl_ids) {
        if (sl %in% names(colores)) {
          colores[[sl]] <- info$color
        }
      }
    }
    
    return(colores)
  })
  
  # Para el caso filtrado
  loc_counts <- reactive({
    df <- filtered_data()
    if (nrow(df) == 0) {
      return(data.frame(loc = character(), count = numeric(), probability = numeric(), color = character()))
    }
    
    total <- nrow(df)
    result <- df %>%
      group_by(loc) %>%
      summarise(count = n(), .groups = "drop") %>%
      mutate(probability = count / total)
    
    result$int_scaled <- pmax(1, pmin(100, round(result$probability * 100)))
    color_gradient <- colorRampPalette(c("#F0F8FF", "#4682B4", "#FF6347", "#FF0000"))
    colores <- color_gradient(100)
    result$color <- colores[result$int_scaled]
    result
  })
  
  colores_filtrados <- reactive({
    df <- loc_counts()
    col_final <- colores_organulos_ini
    
    for (loc in names(mapeo)) {
      sl_ids <- mapeo[[loc]]
      if (loc %in% df$loc) {
        color_loc <- df$color[df$loc == loc]
      } else {
        color_loc <- "white"
      }
      for (sl in sl_ids) {
        col_final[[sl]] <- color_loc
      }
    }
    
    col_final
  })
  
  # Colores iniciales para cada organelo
  colores_organulos_ini <- list(
    "SL0091" = "#3498DB",  # CYT
    "SL0090" = "#3498DB",
    "SL0191" = "#8E44AD",  # NUC
    "SL0188" = "#8E44AD",
    "SL0173" = "#1ABC9C",  # MIT
    "SL0041" = "#F1C40F",  # ME1 y ME2
    "SL0039" = "#E67E22",  # ME3 
    "SL0272" = "#FF69B4",  # VAC
    "SL0204" = "#95A5A6",  # POX
    "SL0202" = "#95A5A6",  # POX
    "SL0095" = "#2ECC71",  # ERL
    "SL0112" = "white"     # EXT
  )
  
  # Dibujo del organigrama celular
  output$cellPlot <- renderUI({
    # Si hay un modelo activo (SVM o MDA), usa colores de predicción
    if (!is.null(input$modelo) && input$modelo %in% c("SVM", "MDA")) {
      info <- pred_info()
      if (!is.null(info)) {
        return(drawCell("147537", colores_prediccion(), width = "1500px", height = "1500px"))
      }
    }
    
    # Si no hay modelo, pero hay filtro aplicado
    if (!ini()) {
      return(drawCell("147537", colores_filtrados(), width = "1500px", height = "1500px"))
    }
    
    # Estado inicial sin filtro
    drawCell("147537", colores_organulos_ini, width = "1500px", height = "1500px")
  })
  
  
  # Texto de predicción o probabilidades
  output$probabilidadesTexto <- renderUI({
    if (ini()) {
      return(div(class = "mensaje-info", "Aplica el filtro para ver la predicción"))
    }
    
    if (!is.null(input$modelo) && input$modelo %in% c("SVM", "MDA")) {
      info <- pred_info()
      if (is.null(info)) return(div(class = "mensaje-info", "No se pudo predecir."))
      
      return(div(class = "localizacion-item",
                 span(class = "localizacion-nombre", paste("Predicción (", info$modelo, "):")),
                 span(class = "localizacion-prob", info$loc)))
    }
    
    # Si no hay modelo, mostramos las probabilidades por filtro
    df <- loc_counts()
    if (nrow(df) == 0) return(div(class = "mensaje-info", "No hay datos que coincidan con el filtro"))
    
    df <- df[df$probability > 0, ]
    if (nrow(df) == 0) return(div(class = "mensaje-info", "No hay localizaciones con probabilidad significativa"))
    
    df <- df[order(-df$probability), ]
    if (nrow(df) > 10) df <- df[1:10, ]
    
    items <- lapply(1:nrow(df), function(i) {
      div(class = "localizacion-item",
          span(class = "localizacion-nombre", df$loc[i]),
          span(class = "localizacion-prob", scales::percent(df$probability[i], accuracy = 0.1)))
    })
    
    if (nrow(loc_counts()) > 10) {
      items[[length(items) + 1]] <- div(
        style = "font-size: 0.9em; color: #6c757d; text-align: right; margin-top: 5px;",
        paste("Mostrando las 10 principales de", nrow(loc_counts()), "localizaciones")
      )
    }
    
    tagList(items)
  })
  
  
  
  
}

# Run the application 
shinyApp(ui = ui, server = server)

