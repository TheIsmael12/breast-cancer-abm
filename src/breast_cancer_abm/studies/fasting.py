"""Ayuno y cáncer de mama: ¿protege al tejido sano de la quimio? ¿ayuda a ver el tumor en el PET?

Lo que motiva el estudio (pregunta del 2026-11-30: «el ayuno hace que el cuerpo se coma las
células malas, y el cáncer se detecta por el azúcar»):

  · Efecto Warburg: la célula tumoral capta mucha más glucosa. El PET con FDG lo aprovecha,
    y por eso se pide ayunar 4-6 horas antes: con la glucosa y la insulina altas el tumor
    destaca menos.
  · Resistencia diferencial al estrés (Raffaghello 2008; Lee 2012): en ayuno la célula sana
    se pone en reposo y aguanta la quimio; la tumoral no puede frenar.
  · Ensayo DIRECT (de Groot, Nat Commun 2020;11:3083): dieta que imita el ayuno 3 días
    alrededor de cada ciclo de quimio neoadyuvante en cáncer de mama HER2−. Mejor respuesta
    radiológica y patológica en las que la cumplieron; menos daño en el ADN de los linfocitos.
  · Autofagia: el ayuno la activa y al tumor YA formado le ayuda a sobrevivir. Juega en contra.

Diseño (luminal ER+, 2D, ``glucose_model`` encendido en todas): cada paciente crece hasta
200 células tumorales (como T17 de validation.py); ahí se hace el PET (en ayunas y habiendo
comido) y se copia la simulación en brazos emparejados durante 4 ciclos de 21 días:
  control · ayuno solo (3 días por ciclo) · quimio · quimio + ayuno literal (3 días: 2 antes y
  el de la quimio, como DIRECT) · quimio + ayuno que CUBRE LA EXPOSICIÓN · el mismo SIN
  protección directa (``fasting_chemo_protection`` = 0: solo cuenta el reposo de la sana;
  mide cuánto depende el resultado de ese supuesto).

  Por qué hay dos versiones del ayuno: en el modelo el agente «quimio» sigue matando hasta
  ~9 días después de la infusión (vive 10 días y tiene que llegar desde el vaso), mientras
  que en la paciente el fármaco se elimina en 1-2 días, DENTRO de los 3 días de ayuno. El
  equivalente justo de DIRECT es, por tanto, ayunar mientras dure la exposición en el
  modelo; el literal de 3 días se deja para ver lo que pasa si no se cubre. Descubierto en
  la prueba con 2 pacientes, ANTES del banco completo; el criterio 2 se evalúa sobre el
  brazo que cubre la exposición.

CRITERIO, escrito antes de ejecutar (2026-11-30):
  1. Ayuno solo NO cura: tumor/control (mediana) ≥ 0,8. Si baja de 0,5, el modelo es
     demasiado optimista con el ayuno (no hay ningún dato humano que lo respalde).
  2. Quimio + ayuno «AYUDA como en DIRECT» si mata ≤ 0,7× las células sanas que la quimio
     sola y el tumor/control no empeora más de un 10 %. Si no, el modelo no reproduce la idea.
  3. El brazo sin protección directa dice si basta con el reposo: si mata ≤ 0,85× sanas que
     la quimio sola, el reposo explica parte del efecto; si no, todo depende del supuesto.
  4. PET: en ayunas detecta al menos tantas pacientes como habiendo comido, con más
     sensibilidad por célula.

RESULTADO (24 pacientes, results/2026-11-30/01_fasting.txt): ayuno solo 0,99 (1 se cumple).
Quimio + ayuno que cubre la exposición: 0,51× sanas muertas y tumor/control 0,80 frente a
0,85 (2 se cumple); el literal de 3 días, 0,91× (no). Sin protección directa, también 0,51×:
basta con el reposo (3). PET: en ayunas 22/24, habiendo comido 3/24 (4 se cumple, tamaño
exagerado por el supuesto del 20 %). Detalle en docs/progress/2026-11-30-fasting-and-glucose.md.

    bcabm study fasting --seeds 24 --processes 6
"""

from __future__ import annotations

import argparse
import copy
import statistics
import time
from multiprocessing import Pool

from breast_cancer_abm.model.biology import STEPS_PER_DAY, Parameters
from breast_cancer_abm.model.tissue import Simulation

THRESHOLD, MAX_DAY = 200, 400
CYCLES, INTERVAL, DOSE = 4, 21, 300
FAST_DAYS, CHEMO_OFFSET = 3, 2  # ayuno desde el día 0 del ciclo; quimio el día 2 (DIRECT)

# (etiqueta, ayuno: "" | "3d" | "exposure", quimio, cambios de parámetros)
ARMS = (
    ("control", "", False, {}),
    ("ayuno solo (3 días)", "3d", False, {}),
    ("quimio", "", True, {}),
    ("quimio + ayuno literal (3 días)", "3d", True, {}),
    ("quimio + ayuno que cubre la exposición", "exposure", True, {}),
    ("  el mismo, sin protección directa", "exposure", True, {"fasting_chemo_protection": 0.0}),
)


def run(seed: int):
    sim = Simulation("luminal", seed, Parameters(prob_neoantigen=0.1, glucose_model=True))
    d = 0
    while d < MAX_DAY and sim.summary()["tumor_cells"] < THRESHOLD:
        for _ in range(STEPS_PER_DAY):
            sim.step()
        d += 1
    base = sim.summary()
    if base["tumor_cells"] < THRESHOLD:
        return None
    pet = {"ayunas": sim.pet_scan(fasted=True), "comida": sim.pet_scan(fasted=False)}
    total = (CYCLES - 1) * INTERVAL + INTERVAL + CHEMO_OFFSET
    out = {"day0": d, "base": base, "pet": pet, "arms": []}
    for _, fast, chemo, changes in ARMS:
        s = copy.deepcopy(sim)
        for k, v in changes.items():
            setattr(s.p, k, v)
        for day in range(total):
            cycle, offset = divmod(day, INTERVAL)
            if cycle < CYCLES:
                if fast and offset == 0:
                    s.fast(FAST_DAYS)
                if chemo and offset == CHEMO_OFFSET:
                    s.release_therapy("chemo", DOSE)
            if (
                fast == "exposure"
                and day % INTERVAL >= FAST_DAYS
                and any(g.name == "chemo" for g in s.agents)
            ):
                s.fast(1)  # se alarga mientras quede quimio actuando
            for _ in range(STEPS_PER_DAY):
                s.step()
        out["arms"].append(s.summary() | {"fasting_days": s.stats.get("fasting_days", 0)})
    return out


def main(argv: list[str] | None = None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seeds", type=int, default=24)
    ap.add_argument("--processes", type=int, default=6)
    a = ap.parse_args(argv)
    t0 = time.time()
    with Pool(a.processes, maxtasksperchild=4) as pool:
        rows = [r for r in pool.map(run, range(1, a.seeds + 1), chunksize=1) if r]
    k = len(rows)
    print(
        f"AYUNO Y QUIMIO · luminal 2D con glucosa · {k}/{a.seeds} pacientes llegan a {THRESHOLD} células "
        f"(día mediano {statistics.median(r['day0'] for r in rows):.0f}) · {CYCLES} ciclos de {INTERVAL} días\n"
    )
    ctrl = [r["arms"][0] for r in rows]
    print(
        f"{'brazo':<42}{'tumor/control':>14}{'respuesta':>11}{'pCR':>7}{'sanas muertas':>15}"
        f"{'vs quimio':>11}{'sanas fin':>11}{'sin glucosa':>13}{'días ayuno':>12}"
    )
    chemo_kill = None
    for i, (label, *_rest) in enumerate(ARMS):
        arm = [r["arms"][i] for r in rows]
        ratio = statistics.median(t["tumor_cells"] / max(c["tumor_cells"], 1) for t, c in zip(arm, ctrl))
        resp = sum(t["tumor_cells"] <= 0.49 * r["base"]["tumor_cells"] for t, r in zip(arm, rows))
        pcr = sum(t["invasive_cells"] == 0 and t["queens"] == 0 and t["in_situ"] == 0 for t in arm)
        # Sanas muertas por el tratamiento: daño colateral por encima del del control.
        killed = statistics.median(t["collateral"] - c["collateral"] for t, c in zip(arm, ctrl))
        if label == "quimio":
            chemo_kill = killed
        vs = f"{killed / chemo_kill:.2f}×" if chemo_kill and i > 2 else ""
        print(
            f"{label:<42}{ratio:>14.2f}{resp:>6}/{k:<4}{pcr:>3}/{k:<3}{killed:>15.0f}{vs:>11}"
            f"{statistics.median(t['normal_cells'] for t in arm):>11.0f}"
            f"{statistics.median(t.get('glucose_deaths', 0) for t in arm):>13.0f}"
            f"{statistics.median(t['fasting_days'] for t in arm):>12.0f}"
        )
    print("\nPET con FDG al llegar a 200 células (umbral SUV 2,5; ve el tumor con ≥ 25 células calientes):")
    for state in ("ayunas", "comida"):
        p = [r["pet"][state] for r in rows]
        print(
            f"  {state:<8} detecta {sum(x['detected'] for x in p)}/{k} · sensibilidad por célula "
            f"{statistics.median(x['sensitivity'] for x in p):.0%} · SUV máx. "
            f"{statistics.median(x['suv_max'] for x in p):.1f} · sanas calientes "
            f"{statistics.median(x['false_hot'] for x in p):.0f}"
        )
    print(f"\n({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
