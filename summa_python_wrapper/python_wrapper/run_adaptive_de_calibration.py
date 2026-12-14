#!/usr/bin/env python3
"""
SHADE and L-SHADE calibration with SUMMA's native Python/Fortran API.

Algorithms: success-history adaptive DE/current-to-pbest/1/bin, archive,
weighted Lehmer memories; L-SHADE adds linear population reduction.
Every attempted candidate, including infeasible/failed trials, uses one
budget slot and is recorded through SummaEvaluator.

This should give better performance compared with original DE.
Because it adapts mutation and crossover throughout optimisation instead of using fixed values. 

package = NumPy
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "pymoo_calibration"))
from calibration_config import load_calibration_config
from optimization_core import SummaEvaluator
from parameter_space import ParameterSpace
from summa_ctypes import SummaModel


def parse_args(): # Reads command-line inputs, including SHADE/L-SHADE settings, random seed, evaluation budget and file paths. 
    p = argparse.ArgumentParser(description="SUMMA SHADE / L-SHADE calibration")
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--library", type=Path, required=True)
    p.add_argument("--output-prefix", type=Path, required=True)
    p.add_argument("--algorithm", choices=("shade", "lshade"), required=True)
    p.add_argument("--n-evaluations", type=int, default=None)
    p.add_argument("--population-size", type=int, default=50)
    p.add_argument("--memory-size", type=int, default=5)
    p.add_argument("--p-best-rate", type=float, default=0.11)
    p.add_argument("--run-index", type=int, default=1)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def evolve(evaluator, lower, upper, algorithm, pop_size, memory_size,
           p_best_rate, budget, rng): # Runs SHADE or L-SHADE optimization, adapting mutation and crossover parameters, managing the population and evaluating candidates through SUMMA.
    """Run sequential SHADE/L-SHADE in bounded transformed SUMMA coordinates."""
    dim = len(lower)
    pop = rng.uniform(lower, upper, size=(pop_size, dim))
    scores = np.empty(pop_size, dtype=float)
    for i in range(pop_size):
        scores[i] = evaluator.evaluate_search(pop[i])["scalar"]

    memory_f = np.full(memory_size, 0.5)
    memory_cr = np.full(memory_size, 0.5)
    memory_index = 0
    archive = np.empty((0, dim))
    generation = 0

    while evaluator.trial_count < budget:
        generation += 1
        n = len(pop)
        order = np.argsort(scores, kind="stable")
        top_count = max(2, min(n, int(np.ceil(p_best_rate * n))))
        next_pop = pop.copy()
        next_scores = scores.copy()
        successful_f, successful_cr, improvements = [], [], []
        discarded = []

        for i in range(n):
            if evaluator.trial_count >= budget:
                break

            slot = int(rng.integers(memory_size))
            cr = float(np.clip(rng.normal(memory_cr[slot], 0.1), 0.0, 1.0))
            f = -1.0
            while f <= 0.0:
                f = float(memory_f[slot] + 0.1 * rng.standard_cauchy())
            f = min(f, 1.0)

            pbest = int(rng.choice(order[:top_count]))
            r1_candidates = [j for j in range(n) if j != i]
            r1 = int(rng.choice(r1_candidates))

            # r2 is distinct from i and r1. It may come from the archive.
            candidates = [j for j in range(n + len(archive))
                          if j != i and j != r1]
            r2 = int(rng.choice(candidates))
            x_r2 = pop[r2] if r2 < n else archive[r2 - n]

            mutant = (pop[i] + f * (pop[pbest] - pop[i])
                      + f * (pop[r1] - x_r2))
            mask = rng.random(dim) < cr
            mask[int(rng.integers(dim))] = True
            trial = np.where(mask, mutant, pop[i])
            # SHADE's parent-midpoint boundary repair; SUMMA sees valid bounds.
            trial = np.where(trial < lower, (lower + pop[i]) / 2.0, trial)
            trial = np.where(trial > upper, (upper + pop[i]) / 2.0, trial)
            trial = np.clip(trial, lower, upper)

            value = float(evaluator.evaluate_search(trial)["scalar"])
            if value <= scores[i]:
                next_pop[i] = trial
                next_scores[i] = value
                if value < scores[i]:
                    successful_f.append(f)
                    successful_cr.append(cr)
                    improvements.append(float(scores[i] - value))
                    discarded.append(pop[i].copy())

        pop, scores = next_pop, next_scores
        if discarded:
            archive = np.concatenate([archive, np.asarray(discarded)], axis=0)
        if len(archive) > len(pop):
            keep = rng.choice(len(archive), size=len(pop), replace=False)
            archive = archive[keep]

        if improvements:
            weights = np.asarray(improvements, dtype=float)
            weights /= weights.sum()
            sf = np.asarray(successful_f)
            scr = np.asarray(successful_cr)
            memory_f[memory_index] = np.sum(weights * sf**2) / np.sum(weights * sf)
            memory_cr[memory_index] = (float(np.sum(weights * scr)) if algorithm == "shade" else
                float(np.sum(weights * scr**2) / np.sum(weights * scr)) if np.sum(weights * scr) > 0 else 0.0)
            memory_index = (memory_index + 1) % memory_size

        # L-SHADE reduces population after each generation, from NPinit to 4.
        if algorithm == "lshade":
            target = round(pop_size - (pop_size - 4) * evaluator.trial_count / budget)
            target = max(4, target)
            if len(pop) > target:
                select = np.argsort(scores, kind="stable")[:target]
                pop, scores = pop[select], scores[select]
                if len(archive) > len(pop):
                    keep = rng.choice(len(archive), size=len(pop), replace=False)
                    archive = archive[keep]

        print(f"generation={generation} evaluations={evaluator.trial_count}/{budget} "
              f"population={len(pop)} best={evaluator.best_score:.8g}", flush=True)

    if evaluator.trial_count != budget:
        raise RuntimeError(f"Expected {budget} evaluations; got {evaluator.trial_count}")


def main(): 	# initiates SUMMA, configures adaptive DE, executes calibration and saves NetCDF results.
    args = parse_args()
    cfg = load_calibration_config(args.config)
    budget = args.n_evaluations if args.n_evaluations is not None else cfg["n_samples"]
    if args.run_index < 1 or args.population_size < 4 or args.memory_size < 1:
        raise ValueError("run-index >= 1, population >= 4 and memory-size >= 1 required")
    if budget < args.population_size:
        raise ValueError("Budget must accommodate initial population")
    if not 0 < args.p_best_rate <= 1:
        raise ValueError("p-best-rate must be in (0, 1]")

    prefix = args.output_prefix.resolve()
    output = Path(str(prefix) + "_calibration.nc")
    print(f"Algorithm: {args.algorithm}\nSeed: {args.seed}\nRun index: {args.run_index}"
          f"\nBudget: {budget}\nInitial population: {args.population_size}"
          f"\nMemory size: {args.memory_size}\np-best rate: {args.p_best_rate}"
          f"\nOutput: {output}", flush=True)
    if args.dry_run:
        print("ADAPTIVE DE CONFIGURATION: PASS")
        return
    if not args.library.is_file():
        raise FileNotFoundError(args.library)
    if output.exists():
        raise FileExistsError(output)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    model = None
    opened = False
    try:
        model = SummaModel(library_path=str(args.library.resolve()),
                           config_path=str(cfg["config_path"]),
                           run_index=args.run_index)
        model.set_optimizer("differential_evolution")
        space = ParameterSpace(model.get_parameters())
        evaluator = SummaEvaluator(model=model, space=space,
                                   targets=cfg["targets"], budget=budget)
        lower, upper = space.bounds()
        model.output_open(path=str(output), n_trials=budget)
        opened = True
        evolve(evaluator, lower, upper, args.algorithm, args.population_size,
               args.memory_size, args.p_best_rate, budget,
               np.random.default_rng(args.seed))
        model.output_close()
        opened = False
        if evaluator.best_physical is None:
            raise RuntimeError("No successful SUMMA evaluation found")
        best_path = Path(str(prefix) + f"_sample{evaluator.best_trial}_trialParams.nc")
        model.export_best(path=str(best_path), trial=evaluator.best_trial,
                          values=evaluator.best_physical)
        print(f"ADAPTIVE DE COMPLETE: evaluations={evaluator.trial_count} "
              f"simulations={evaluator.simulation_count} failed={evaluator.failed_count} "
              f"best_score={evaluator.best_score:.8g}\n"
              f"Calibration: {output}\nBest parameters: {best_path}", flush=True)
    finally:
        if model is not None:
            try:
                if opened:
                    model.output_close()
            finally:
                model.finalize()


if __name__ == "__main__":
    main()
