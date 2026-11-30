# 2026-11-30 · Ayuno y glucosa: ¿protege al tejido sano de la quimio? ¿ayuda a ver el tumor?

**Pregunta.** Circula la idea de que «el ayuno hace que el cuerpo se coma las células
malas» y de que «el cáncer se detecta por el azúcar, porque las células cancerosas se
quedan con él». La segunda parte es cierta: es el efecto Warburg, y en él se basa el PET con
FDG. La primera está deformada. El ayuno activa la autofagia, pero así cada célula recicla
sus propios componentes; el cuerpo no se come las células tumorales, y a un tumor ya formado
la autofagia le ayuda a sobrevivir. Lo que sí tiene base es otra cosa: la **resistencia
diferencial al estrés**. Con el ayuno, la célula sana se pone en reposo y aguanta mejor la
quimio; la tumoral no puede frenar. El ensayo **DIRECT** (de Groot, *Nat Commun* 2020) lo
probó en cáncer de mama con una dieta que imita el ayuno alrededor de cada ciclo de quimio.

**Respuesta corta (en el modelo).**
- **El ayuno solo no hace nada al tumor**: tumor/control 0,99.
- **Alrededor de la quimio, protege al tejido sano**: muere la mitad de células sanas
  (0,51×) y el tumor responde igual o algo mejor (0,80 frente a 0,85 del control).
  La condición es que el ayuno **cubra todo el tiempo en que la quimio actúa**. Si no lo
  cubre, la protección casi desaparece (0,91×).
- **La protección sale entera del reposo de la célula sana.** Quitando el supuesto de
  protección directa queda igual (0,51×): la quimio mata lo que se divide, y la sana en
  ayuno se divide menos.
- **En el PET, el ayuno previo cambia lo que se ve**: en ayunas se detecta el tumor en 22 de
  24 pacientes; habiendo comido, en 3 de 24. Esta cifra depende de un supuesto del modelo
  (ver limitaciones).

## Qué se ha añadido al modelo

Todo va apagado por defecto (`glucose_model=False`). Apagado, el modelo da exactamente los
mismos números que antes: la huella de `tests/test_fingerprint.py` no se mueve.

- **Campo de glucosa** (`Simulation.G`). Llega por los vasos y lo consume cada célula. El
  tumor consume ×4 (efecto Warburg), menos si no tiene señal PI3K/MYC y ×1,5 si está
  hipóxico. Sin glucosa no hay división, y por debajo de un umbral la célula muere.
- **`Simulation.fast(días)`**: el ayuno o la dieta que lo imita.
  - La glucosa en sangre baja al 75 %.
  - La célula sana conserva solo un 30 % de su división.
  - La tumoral con oncogenes no se frena.
  - La quimio mata la mitad de sanas.
  - La autofagia reduce un 30 % la muerte tumoral por falta de O₂ o de glucosa.
- **`Simulation.pet_scan(fasted)`**: un PET con FDG con un SUV relativo al epitelio sano.
- **Laboratorio**: grupo de parámetros «Glucosa y ayuno», intervención «Ayuno» y dos
  plantillas de brazo («Quimioterapia + ayuno» y «Ayuno solo»).

## Diseño

Escenario luminal ER+ en 2D, con la glucosa encendida y 24 pacientes. Cada paciente crece
hasta 200 células tumorales (día mediano 170). Ahí se hace el PET y se copia la simulación en
brazos emparejados: 4 ciclos de quimio cada 21 días, con dosis de 300 como en el test T17.
El criterio está escrito en el docstring de `studies/fasting.py` antes de ejecutar.

**Ajuste antes del banco completo.** En el modelo, el agente «quimio» sigue matando hasta
unos 9 días después de la infusión. En la paciente, el fármaco se elimina en 1-2 días, dentro
de los 3 días de ayuno de DIRECT. Por eso el equivalente justo es ayunar mientras dure la
exposición, que en el modelo son unos 12 días por ciclo. El brazo literal de 3 días se deja
para comparar. Lo vi en la prueba con 2 pacientes y lo corregí antes de lanzar las 24.

## Resultados

`bcabm study fasting --seeds 24 --processes 6` (242 s) → `results/2026-11-30/01_fasting.txt`

| Brazo | Tumor/control | Sanas muertas por el tratamiento | Frente a quimio |
|---|---|---|---|
| Control | 1,00 | 0 | |
| Ayuno solo (3 días por ciclo) | 0,99 | 0 | |
| Quimio | 0,85 | 96 | 1× |
| Quimio + ayuno literal (3 días) | 0,89 | 87 | 0,91× |
| **Quimio + ayuno que cubre la exposición** | **0,80** | **49** | **0,51×** |
| El mismo, sin protección directa | 0,83 | 49 | 0,51× |

| PET con FDG a las 200 células | Detecta | Sensibilidad por célula | SUV máx. |
|---|---|---|---|
| En ayunas | 22/24 | 33 % | 3,9 |
| Habiendo comido | 3/24 | 5 % | 2,7 |

**Frente al criterio:**
1. «Ayuno solo no cura» (≥ 0,8): **se cumple** (0,99).
2. «Ayuda como en DIRECT» (≤ 0,7× sanas y el tumor no empeora más de un 10 %): **se
   cumple** si el ayuno cubre la exposición (0,51× y 0,80). Con el literal de 3 días, no
   (0,91×).
3. «¿Basta con el reposo?»: **sí**, sin protección directa sale lo mismo (0,51×).
4. «El PET en ayunas ve al menos lo mismo»: **se cumple** (22/24 frente a 3/24).

## Limitaciones

- **La quimio del modelo ya era demasiado débil en ER+** (T17 falla por pesimista):
  ninguna paciente tiene respuesta objetiva en ningún brazo. Por eso el estudio mide bien el
  daño al tejido sano y mal el efecto sobre el tumor.
- **Los 12 días de ayuno por ciclo son una medida del modelo, no una recomendación.** Es lo
  que dura la exposición del agente «quimio», no la del fármaco real.
- **La diferencia del PET entre ayunas y comida está exagerada.** El SUV del tumor (~3,9)
  queda cerca del umbral de 2,5, así que el 20 % menos de captación (un supuesto) lo empuja
  por debajo en casi todas. El sentido del efecto está bien documentado; su tamaño no.
- **El modelo no tiene caquexia ni pérdida de peso**, que es el riesgo real del ayuno en
  pacientes. Ayunar durante un tratamiento solo puede hacerse con el oncólogo.
- Con la glucosa encendida el tumor crece algo más despacio que sin ella: es una variante
  del modelo, no está calibrada contra T16.
