# 2026-11-16 · Cuando el ctDNA da positivo, ¿el tumor ya había salido de la mama?

**Pregunta.** Nuestro mejor protocolo (ctDNA mensual → ablación guiada,
[05-11](2026-11-05-treatment-without-surgery.md) y [06-11](2026-11-06-no-scalpel-in-3d.md))
trata cada positivo como enfermedad **en la mama**. Pero en 2026 el ensayo TRAK-ER ha
mostrado que, cuando el ctDNA da positivo, muchas pacientes ya tienen metástasis. ¿Cuántas
de nuestras pacientes «controladas» tenían ya células tumorales en la médula ósea cuando
saltó el positivo?

**Respuesta corta (en el modelo).** Si el diagnóstico es el día 250, que es cuando la
diseminación está calibrada, **un 29-33 % de los positivos ya tenía células en la médula**.
Es la misma cifra que el día del diagnóstico (7 de 24): la siembra ocurre **antes** de
tratar, no durante la vigilancia. Por eso da igual vigilar cada mes o cada tres meses, o con una prueba cuatro veces más
sensible. Diagnosticar 30 días antes reduce a menos de la mitad las pacientes con células
en la médula al diagnóstico (del 29 % al 12 %). Pero esperar 60 días hasta el primer
análisis deja que el tumor siembre otra vez, y en el positivo la ventaja se queda en 6
puntos. Si el diagnóstico es el día 120, ninguna paciente tiene aún células fuera, y
tratar evita toda siembra.

## Qué hay de nuevo en el mundo (2026)

- **TRAK-ER** (ESMO Breast 2026): ctDNA cada 3 meses en 480 pacientes HR+ de alto riesgo.
  Dio positivo al menos una vez en un 11-12 %, y el 40 % de ellas **ya tenía metástasis
  visibles en la imagen**, el 70 % si el positivo era el primer análisis.
- **Prueba epigenética en sangre** (Weizmann / Universidad Hebrea, *Nature* 2026): 95 % de
  acierto en tumores localizados de menos de 2 cm. Promete diagnosticar antes. El brazo
  «30 días antes» lo imita.

## Diseño

Estudio [`studies/ctdna_origin.py`](../../src/breast_cancer_abm/studies/ctdna_origin.py), con
el criterio escrito en el código **antes de cada ejecución**:

- Luminal, 2D, organismo completo (mama + circulación + médula ósea,
  [`model/dissemination.py`](../../src/breast_cancer_abm/model/dissemination.py), fase 1 v2).
  24 pacientes, emparejadas entre brazos, 500 días. Tasa de mutación realista desde el
  diagnóstico. Arsenal: troyano + guardiana de nicho + memoria, dosis 300.
- ctDNA calibrado a una sensibilidad del 75 % (9,91e-2 fragmentos por célula). El primer
  análisis se hace 60 días después del diagnóstico, igual que en los avances anteriores.
- Brazos: nada · cirugía + arsenal · ctDNA mensual + guiada · ctDNA trimestral (como
  TRAK-ER) · ctDNA 4 veces más sensible · diagnóstico 30 días antes + ctDNA mensual.
- **Predicción:** entre el 30 y el 45 % de los positivos tendrán ya DTC (células tumorales
  diseminadas en la médula). Vigilar más a menudo o con más sensibilidad cambiará < 10
  puntos. Diagnosticar 30 días antes bajará la cifra ≥ 10 puntos.

## Primera ejecución: diagnóstico el día 120 (y un error mío)

[Salida bruta](../../results/2026-11-16/01_ctdna_origin.txt).

| Brazo | DTC al diagnóstico | ctDNA positivo | Positivos con DTC | Siembra después del diagnóstico |
|---|---|---|---|---|
| Nada | 0/24 | – | – | **10/24 (42 %)** |
| Cirugía + arsenal | 0/24 | – | – | 0/24 |
| ctDNA mensual + guiada | 0/24 | 20 | 0/20 | 0/24 |
| ctDNA trimestral | 0/24 | 17 | 0/17 | 0/24 |
| ctDNA ×4 sensible | 0/24 | 21 | 0/21 | 0/24 |
| Diagnóstico el día 90 | 0/24 | 18 | 0/18 | 0/24 |

**Error mío al escribir el criterio:** la fase 1 de la diseminación está calibrada para que
un 25-50 % de las pacientes tenga DTC **el día 250**, no el 120. El día 120 el tumor
todavía no ha soltado ninguna célula, así que la predicción no podía cumplirse y la
comparación con TRAK-ER no tiene sentido. Lo único que dice esta ejecución: **tratar el
día 120 evita toda siembra** hasta el día 500 (0/24 con cualquier tratamiento, frente a
10/24 sin tratar).

## Repetición: diagnóstico el día 250

Antes de lanzarla, añadí al estudio la opción `--diag-day` y un segundo criterio con las
mismas reglas, escrito en el código. [Salida bruta](../../results/2026-11-16/02_ctdna_origin_day250.txt)
(la cabecera de esa salida todavía no indicaba el día de diagnóstico; ya está corregida).

| Brazo | DTC al diagnóstico | ctDNA positivo | Positivos con DTC | Siembra después del diagnóstico | Peligrosas (mediana, día 500) | DTC al final (mediana) |
|---|---|---|---|---|---|---|
| Nada | 7/24 (29 %) | – | – | 21/24 (88 %) | 9.940 | 4 |
| Cirugía + arsenal | 7/24 (29 %) | – | – | 4/24 (17 %) | 0 | 0 |
| **ctDNA mensual + guiada** | 7/24 (29 %) | 23 | **7/23 (30 %)** | 5/24 (21 %) | 1 | 0 |
| ctDNA trimestral | 7/24 (29 %) | 21 | 7/21 (33 %) | 5/24 (21 %) | 1 | 0 |
| ctDNA ×4 sensible | 7/24 (29 %) | 24 | 7/24 (29 %) | 5/24 (21 %) | 1 | 0 |
| Diagnóstico el día 220 | **3/24 (12 %)** | 21 | 5/21 (24 %) | 4/24 (17 %) | 2 | 0 |

**Veredicto según el criterio previo:**

| Predicción | Resultado | ¿Se cumple? |
|---|---|---|
| DTC al diagnóstico en el 25-50 % | 29 % | Sí (pero es la calibración, no un acierto) |
| Positivos con DTC en el 30-50 % | 29-33 % | Sí, en el borde |
| Frecuencia o sensibilidad cambian < 10 puntos | 29 %, 30 %, 33 % | Sí |
| Diagnosticar 30 días antes baja ≥ 10 puntos en el positivo | 30 % → 24 % (6 puntos) | **No** |
| El protocolo local sigue controlando el tumor de 250 días | mediana de 1 célula peligrosa | Sí |

### Hallazgos

1. **Un tercio de los «controlados» tienen enfermedad fuera de la mama.** El protocolo sin
   bisturí controla el tumor en la mama igual que la cirugía (mediana de 1 célula peligrosa
   frente a 0), pero el 30 % de las pacientes con positivo ya tenía DTC. El «control» local
   de los avances anteriores sobreestima la curación al menos en esa fracción. Estas
   pacientes necesitarían tratamiento sistémico (en HR+, la hormonoterapia adyuvante que ya
   es el estándar).
2. **La siembra ocurre antes del tratamiento, no durante la vigilancia.** Las pacientes
   con DTC en el positivo son 7, las mismas en número que al diagnóstico (el estudio no
   guarda la identidad, así que puede haber alguna que cambie). Por eso
   vigilar cada tres meses (como TRAK-ER) o con una prueba cuatro veces más sensible no
   cambia nada. En nuestro modelo, el ctDNA positivo informa de la mama, no de la médula.
3. **Casi todos los positivos llegan en el primer análisis.** El día 250, 21 de 23 positivos
   salen en el primer análisis (día 310). El arsenal no limpia un tumor de 250 días en 60
   días. Encaja con lo que describe TRAK-ER, donde un positivo en el primer análisis indica
   enfermedad que ya estaba ahí.
4. **Diagnosticar antes ayuda, pero esperar se come la ventaja.** Con diagnóstico el día
   220, solo 3/24 tienen DTC (frente a 7/24), pero en el positivo ya son 5. Durante los 60
   días sin ablación el tumor sigue soltando células. Diagnosticar antes solo rinde si se
   trata el tumor localmente enseguida. Es una hipótesis para un estudio futuro, no un
   resultado: son dos pacientes de diferencia.
5. **Muchas DTC mueren en el nicho.** En el brazo mensual, de las 7 pacientes con DTC al
   diagnóstico, solo 3 conservan alguna el día 500. Es el supuesto `prob_dies_in_niche`,
   sin fuente propia.

## Limitaciones

- **No hay fase 2.** Las DTC despiertas no crecen como metástasis. El estudio dice quién
  tiene células fuera de la mama, no quién recae.
- **DTC no es metástasis visible.** TRAK-ER cuenta metástasis en la imagen; nosotros,
  células sueltas en la médula. Que las cifras se parezcan (40 % frente a 30 %) no valida
  nada.
- **El 29 % al diagnóstico es la calibración funcionando**, no una predicción: la fase 1
  se ajustó para dar un 25-50 % el día 250. Lo no trivial son las comparaciones entre
  brazos.
- La fase 1 v2 no está terminada (D2 pendiente), y los parámetros marcados como
  SUPUESTO no se han variado en este estudio.
- 24 pacientes, una sola tasa realista de mutación, 2D y luminal.
