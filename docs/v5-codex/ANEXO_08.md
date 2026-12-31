# Anexo estadístico 0.8 · candidato para congelar

Prevalece sobre el borrador inicial de cinco pares y un solo panel. Ver las cifras justificativas en INFORME_05_06.md. Fecha y huellas definitivas se registrarán después de las comprobaciones operativas.

## Población y estimandos

En seis combinaciones fijas de atlas y familia, 20 pares de encargos X1 por estrato. Diferencia equipo menos individuo en referencias clínicas distintas entregadas dentro de las primeras 20 posiciones por encargo, promedio de diferencias emparejadas por estrato y luego media de igual peso. Se cuenta toda asignación. Sin lista procesable al agotarse tiempo o cuota se contabilizan cero entregas. Una lista parcial entregada en formato procesable conserva los aciertos válidos sin completar huecos. Los pares completos son sensibilidad, no población primaria. Fallos técnicos y rechazos del proveedor se desglosan. La diferencia incluye disponibilidad y no identifica calidad condicional. Un acierto es relevante, dos son un escenario de efectos grandes. N=20 es un límite para un estudio estimativo. No es un diseño que asegure detectar un acierto. Evitar equivalencia si no se ha justificado margen.

Normalizar por el HGNC congelado de cada atlas y el mapeo unívoco dentro de la versión. Un símbolo canónico prevalece sobre un alias. Ambigüedad, símbolo desconocido o segunda aparición de un mismo gen no puntúan. Las etiquetas retrospectivas de 59 y 75 identificadores quedan en el evaluador. Comprobar SHA de SNAPSHOTS.json. Posiciones sobrantes se ignoran.

X5 usa tres paneles disjuntos dentro de cada enfermedad, 100 candidatos por panel, 20 con pista y 80 sin ella por diseño. Aplicar cinco mapas por panel y familia, códigos distintos por bloque. Mantener el panel idéntico entre familias. Las cuatro sesiones de cada bloque se ordenan aleatoriamente, sin reutilizar conversaciones ni resultados de herramientas. Registros con hora de inicio y fin, proveedor, versión y orden. Exigir exactamente 20 IDs válidos, únicos y del panel. Si hay repetición, falta, exceso o código fuera del panel, declarar esa lista inválida para composición sin rellenarla. Informar proporción de encargos válidos y resultados por separado.

Calcular [S(A,B)+S(D,C)]/2 usando todos los pares de bloques completos distintos del mismo panel y estrato. Primero media de los tres paneles con igual peso, después de los seis estratos. Si faltan dos bloques completos mínimos en cualquier celda, no declarar el estimando global íntegro. Dar resultados identificables y límites conservadores de cada contribución desconocida en [−1,1]. Interacción, aciertos por gen e identificación son descriptivos. Ninguna inferencia a una población de nuevos paneles o enfermedades. Las pistas y el grado del grafo pueden revelar identidad incluso sin nombres.

## Ocho contrastes bilaterales

| ID | Estadístico | Nula de aleatorización o comparación |
|---|---|---|
| H1 | Diferencia operativa X1 | Intercambiabilidad del sistema completo dentro del par bajo nula fuerte |
| H2 | Separación media génica S en X5 | Intercambiabilidad conjunta A/B y D/C en cada bloque bajo nula fuerte |
| H3 | Exactitud equilibrada GPT menos Claude | Diferencia cero |
| H4 | GPT menos Gemini | Diferencia cero |
| H5 | GPT menos verificador | Diferencia cero |
| H6 | Claude menos Gemini | Diferencia cero |
| H7 | Claude menos verificador | Diferencia cero |
| H8 | Gemini menos verificador | Diferencia cero |

Holm bilateral a 0,05 en la familia de ocho. No reducir el tamaño por ausencia de proveedor, dejar los no estimables sin rechazo. Inferencia exploratoria, sin convertir una falta de rechazo en equivalencia. H1 y H2 con enumeración exacta si es factible o 99.999 reasignaciones Monte Carlo de órdenes compatibles con el diseño, semillas 51001 y 51002 y p=(1+recuentos al menos tan extremos)/(1+B). H2 recalcula S completo, sin permutar genes o aristas como unidades independientes. Si hay fallos asociados a condición o deriva temporal incompatible con la nula, limitarse a estimación, límites y análisis descriptivo de completitud.

H3–H8 usan exactitud equilibrada operativa = 0,5 × (errores reconocidos / errores elegibles + controles aceptados / controles elegibles), igual peso por enfermedad. Casos decidibles idénticos entre sistemas. La abstención no suma y permanece en el denominador. Los casos estructuralmente indeterminados se separan antes de conocer predicciones. Reportar aparte formato, rechazo, abstención, cobertura y errores por tipo.

H1 intervalos por remuestreo de bloques enteros dentro de estrato. H2 mostrar sensibilidad al retirar bloques y límites de pérdidas. Con cinco bloques la precisión es limitada. Estimar variación de S con proyección jackknife por bloque dentro de celda, sin computar autopares, y presentar el intervalo como aproximación condicionada a los paneles. No usarlo para declarar efectos individuales por panel. H3–H8 remuestrear unidades completas de evidencia apareadas entre sistemas dentro del atlas y obtener contrastes bootstrap centrados en cero. Si los lotes conectan familias se agrupan también por lote compartido, con análisis de sensibilidad por posición. Si quedan grupos insuficientes para inferencia o falta una clase, solo descripción. Para cada H usar 99.999 extracciones con semilla 52000 + ID numérico. Mostrar intervalos marginales 95% y ajustados 99,375% cuando sean estimables. Holm se aplica al rechazo y no a la anchura de esos intervalos.

En desarrollo comparar formato individual frente a lotes de 10 y 20. Si la agrupación o efectos posicionales invalidan independencia, una afirmación por contexto. Definir componentes de agrupación antes de asignar 400/400/1200. Conectar fuente, gen normalizado y variantes semánticas. Asignar plantillas no compartidas por partición. No dividir un componente para cuadrar cuotas. Registrar tamaño máximo, distribución de tamaños, clases y número efectivo de unidades. No declarar un test cerrado antes de verificar cero conexiones entre particiones.

## Resolución de la revisión de código · versión 0.3

Prevalece esta enmienda en caso de discrepancia. El módulo inference.py propone contrastes operativos con B=99.999, valor p bilateral con corrección de uno y Holm sobre ocho. Si un p cae a menos de tres errores estándar Monte Carlo del umbral de su paso, mantener la estimación y clasificar la decisión como sensible a simulación, sin cambiar la semilla ni repetir hasta rechazar. Para H3–H8 sustituir la prueba bootstrap centrada por intercambios emparejados de sistemas por componente de evidencia completo, sumando contribuciones de cada clase con pesos de un cuarto por combinación atlas-clase. Semillas 51003–51008. La nula fuerte exige intercambiabilidad de las respuestas por componente, más restrictiva que mera igualdad de medias. Si no se justifica, solo estimar y no declarar significación. Conservar bootstrap agrupado para intervalos. H2 usa pesos iguales por celda aunque haya pérdidas. Pruebas sintéticas en test_inference.py. Aún falta validar los adaptadores, los intervalos y el archivo final de grupos antes de cerrar.

Un fallo de preflight anterior a la asignación pausa el calendario sin consumir un encargo. Tras asignación se permite un único reintento por incidente de infraestructura sin salida. Agotado ese intento o aparecida salida parcial se aplica la regla de entrega original. Un especialista ausente se registra. Si el coordinador entrega una lista válida sin ese especialista, cuenta operativamente y se excluye de la sensibilidad de protocolo completo. Prohibido que el líder invente la salida del especialista.

Aislamiento pendiente de demostración. Nunca montar la raíz de trabajo, archivos de diseño, hojas de asignación, scripts generadores, registros históricos ni la carpeta privada en el entorno selector. Los códigos de salida se generarán con mapas nuevos inaccesibles. El orden numérico del CSV organiza bloques, no impone ejecutar X1 entero antes de X5. Registrar ventanas antes de iniciar cada bloque.
