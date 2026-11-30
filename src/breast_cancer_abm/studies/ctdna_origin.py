"""Cuando el ctDNA da positivo, ¿el tumor ya se había escapado de la mama?

Lo que motiva el estudio (2026):

  · TRAK-ER (ESMO Breast 2026): ctDNA cada 3 meses en 480 pacientes HR+ de alto riesgo.
    Dio positivo al menos una vez en el 11-12 %, y el 40 % de esas pacientes YA tenía
    metástasis en la imagen (el 70 % si el positivo era el primer análisis).
  · Prueba epigenética en sangre (Weizmann / Hebrew University, Nature 2026): 95 % de
    acierto en tumores localizados de menos de 2 cm. Promete DIAGNOSTICAR ANTES.

Nuestro mejor protocolo (ctDNA mensual → ablación guiada, avances del 05-11 y 06-11)
trata el positivo como enfermedad EN LA MAMA. Este estudio lo pone a prueba con el
organismo completo (mama + circulación + médula ósea, ``model/dissemination.py``):
en el momento de cada positivo, ¿cuántas pacientes tenían ya células en la médula?

Brazos (luminal, 2D, tasa de mutación realista desde el tratamiento, 500 días, las
mismas pacientes en todos):
  nada · cirugía + arsenal (día 120) · ctDNA mensual + guiada (el protocolo) ·
  ctDNA TRIMESTRAL (como TRAK-ER) · ctDNA 4 veces más sensible ·
  diagnóstico 30 días ANTES (día 90, como prometería el cribado en sangre).

CRITERIO, escrito antes de ejecutar (2026-11-16):
  · Predicción: la fase 1 está calibrada para que ~30-40 % de las pacientes tengan DTC
    al operar. Espero que entre el 30 y el 45 % de las pacientes con ctDNA positivo
    tengan ya DTC en ese momento, cifra comparable al 40 % de TRAK-ER (que mide otra
    cosa, metástasis VISIBLES, así que nuestra cifra es una cota superior).
  · Si ≥ 30 % de los positivos tienen DTC: el «control» local del protocolo sobreestima
    la curación en al menos esa fracción → necesita tratamiento sistémico adyuvante.
  · Vigilar más a menudo o con más sensibilidad NO debería cambiar casi nada si la
    siembra ocurre ANTES del tratamiento: lo decidiré con una diferencia < 10 puntos en
    la fracción con DTC. Diagnosticar antes (día 90) SÍ debería reducirla ≥ 10 puntos.
  · Limitación conocida: no hay fase 2 (las DTC despiertas no crecen como metástasis),
    así que el estudio dice quién tiene enfermedad fuera de la mama, no quién recae.

RESULTADO de la primera ejecución (diagnóstico el día 120): 0/24 con DTC al diagnóstico
en todos los brazos y 0 % en los positivos. La predicción no se podía cumplir: la fase 1
está calibrada en el día 250, no en el 120 (error mío al escribir el criterio). Lo que sí
dice: tratar el día 120 evita toda siembra (0/24 frente a 10/24 sin tratar).

CRITERIO de la REPETICIÓN con --diag-day 250, escrito antes de ejecutarla (2026-11-16):
  · Mismos brazos desplazados: diagnóstico el día 250 y «antes» el día 220.
  · Predicción: DTC al diagnóstico en el 25-50 % (el rango de calibración D1). Fracción de
    positivos con DTC: 30-50 %. Mismas reglas de decisión que arriba (frecuencia o
    sensibilidad: < 10 puntos; diagnosticar 30 días antes: ≥ 10 puntos menos).
  · Además se mira si el protocolo local sigue controlando el tumor de 250 días.

RESULTADO de la repetición (día 250): DTC al diagnóstico 7/24 (29 %, dentro del rango);
positivos con DTC: 30 % mensual, 33 % trimestral, 29 % ×4 (en el borde del rango; las
diferencias son < 10 puntos, así que se cumple). Diagnosticar 30 días antes baja las DTC al
diagnóstico de 29 a 12 %, pero en el positivo solo de 30 a 24 % (6 puntos: NO se cumple el
≥ 10). Detalle en docs/progress/2026-11-16-ctdna-positive-origin.md.

    bcabm study ctdna-origin --seeds 24 --processes 5                  # día 120
    bcabm study ctdna-origin --seeds 24 --processes 5 --diag-day 250   # repetición
"""

from __future__ import annotations

import argparse
import random
import statistics
import time
from multiprocessing import Pool

from breast_cancer_abm.model.biology import CALIBRATIONS, STEPS_PER_DAY, Parameters
from breast_cancer_abm.model.dissemination import DisseminationParams, Organism
from breast_cancer_abm.model.tissue import Simulation

ARSENAL = "trojan+niche_guardian+memory"
CTDNA_FRAGMENTS = 9.91e-2  # calibrado en residual_test.py: sensibilidad pre-tratamiento 75 %
CTDNA_UNTIL = 480
FIRST_TEST_AFTER = 60  # días entre el tratamiento y el primer análisis (como no_surgery.py)

# (etiqueta, tipo, días respecto al diagnóstico, cada cuántos días el ctDNA, multiplicador de sensibilidad)
ARMS = (
    ("nada", "none", 0, 0, 1.0),
    ("cirugía + arsenal", "surgery", 0, 0, 1.0),
    ("ctDNA mensual + guiada", "ctdna", 0, 30, 1.0),
    ("ctDNA trimestral + guiada (TRAK-ER)", "ctdna", 0, 90, 1.0),
    ("ctDNA ×4 sensible + guiada", "ctdna", 0, 30, 4.0),
    ("diagnóstico 30 días antes + ctDNA mensual", "ctdna", -30, 30, 1.0),
)


def _snapshot(org: Organism) -> dict:
    awake = sum(1 for d in org.marrow if not d.dormant)
    return {"dtc": len(org.marrow), "awake": awake, "seeded": org.stats["seeded"]}


def run(args) -> dict:
    arm, seed, days, dose, diag = args
    _, kind, offset, every, sens = arm
    diag_day = diag + offset
    sim = Simulation("luminal", seed, Parameters(prob_neoantigen=0.1, editing_error=0.01))
    org = Organism(sim, DisseminationParams(), rng_marrow=random.Random(1_000_003 + seed))
    p0 = int(diag_day * STEPS_PER_DAY)
    checkpoints = set()
    if kind == "ctdna":
        start = diag_day + FIRST_TEST_AFTER
        checkpoints = {int(d * STEPS_PER_DAY) for d in range(int(start), CTDNA_UNTIL + 1, every)}
    out = dict(rescue_day=None, healthy_destroyed=0, at_diagnosis=None, at_rescue=None, draws=0)
    p_rearsenal = None
    for step in range(int(days * STEPS_PER_DAY)):
        if step == p0:
            out["at_diagnosis"] = _snapshot(org)
            sim.p.mutation_rate = CALIBRATIONS["realistic"]
            if kind == "surgery":
                out["healthy_destroyed"] = sim.resect()["healthy"]
                p_rearsenal = step + 4 * STEPS_PER_DAY
            elif kind == "ctdna":
                sim.release_therapy(ARSENAL, dose)
        if step in checkpoints and out["rescue_day"] is None:
            out["draws"] += 1
            if sim.ctdna(CTDNA_FRAGMENTS * sens)["positive"]:
                out["at_rescue"] = _snapshot(org)
                ab = sim.ablate(rim_survival=0.3, guided=True, rim=1)
                out["healthy_destroyed"] = ab["healthy"]
                out["rescue_day"] = round(sim.day)
                p_rearsenal = step + 4 * STEPS_PER_DAY
        if step == p_rearsenal:
            sim.release_therapy(ARSENAL, dose)
        org.step()
    r = org.summary()
    out.update(
        dangerous=sim.summary()["dangerous"],
        dtc_end=r["dtc"],
        awake_end=r["awake"],
        seeded_total=r["seeded"],
        seeded_after_diagnosis=r["seeded"] - out["at_diagnosis"]["seeded"],
    )
    return out


def _pct(k: int, n: int) -> str:
    return f"{k}/{n} ({k / n:.0%})" if n else "–"


def main(argv: list[str] | None = None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seeds", type=int, default=24)
    ap.add_argument("--days", type=float, default=500)
    ap.add_argument("--dose", type=int, default=300)
    ap.add_argument("--processes", type=int, default=5)
    ap.add_argument(
        "--diag-day", type=int, default=120, help="día del diagnóstico (la fase 1 se calibró en el 250)"
    )
    a = ap.parse_args(argv)
    seeds = list(range(1, a.seeds + 1))
    t0 = time.time()
    tasks = [(arm, s, a.days, a.dose, a.diag_day) for arm in ARMS for s in seeds]
    with Pool(a.processes, maxtasksperchild=4) as pool:
        res = pool.map(run, tasks, chunksize=1)
    n = len(seeds)
    print(
        f"ORIGEN DEL ctDNA POSITIVO · luminal 2D · {n} pacientes · {a.days:g} días · "
        f"diagnóstico el día {a.diag_day} · organismo completo\n"
    )
    print(
        f"{'brazo':<46}{'DTC al diagn.':>15}{'positivas':>11}{'con DTC al +':>16}{'siembra tras':>14}"
        f"{'peligr. med.':>14}{'DTC fin med.':>14}"
    )
    for i, arm in enumerate(ARMS):
        rs = res[i * n : (i + 1) * n]
        at_diag = sum(r["at_diagnosis"]["dtc"] > 0 for r in rs)
        pos = [r for r in rs if r["at_rescue"] is not None]
        pos_dtc = sum(r["at_rescue"]["dtc"] > 0 for r in pos)
        after = sum(r["seeded_after_diagnosis"] > 0 for r in rs)
        print(
            f"{arm[0]:<46}{_pct(at_diag, n):>15}{len(pos):>11}{_pct(pos_dtc, len(pos)):>16}{_pct(after, n):>14}"
            f"{statistics.median(r['dangerous'] for r in rs):>14.0f}{statistics.median(r['dtc_end'] for r in rs):>14.0f}"
        )
        if pos:
            print(f"{'':<46}rescates (día): {sorted(r['rescue_day'] for r in pos)}")
            print(
                f"{'':<46}DTC en el positivo: {[r['at_rescue']['dtc'] for r in sorted(pos, key=lambda r: r['rescue_day'])]}"
            )
    print("\npor paciente (DTC al diagnóstico → al final), brazo «ctDNA mensual + guiada»:")
    rs = res[2 * n : 3 * n]
    print("  " + " · ".join(f"{s}:{r['at_diagnosis']['dtc']}→{r['dtc_end']}" for s, r in zip(seeds, rs)))
    print(f"\n({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
