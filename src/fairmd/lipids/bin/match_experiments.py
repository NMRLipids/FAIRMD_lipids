#!/usr/bin/env python3
r"""
Match simulations with experiments in the databank.

Script goes through all simulations and experiments in the databank and finds pairs of simulations
and experiments that match in composition, temperature and other conditions. The found pairs are
written into the simulation :ref:`README.yaml <readmesimu>` files and into a log file. If an
exception is raised in the middle of the process, the updated pairings remain updated up to the point
of the failure.

**Usage:**

.. code-block:: console

    fmdl_match_experiments

No arguments are needed. TODO: check if EXPERIMENT section changed and trigger the action!
"""

from fairmd.lipids.core import initialize_databank
from fairmd.lipids.experiment import ExperimentCollection
from fairmd.lipids.matcher import log_pairs, pair_all_simulations


def match_experiments() -> None:
    """Run matching for all databank simulations and experiment types."""
    simulations = initialize_databank()

    with open("search-databank-pairs.log", "w") as logf:
        exps = ExperimentCollection.load_from_data("OPExperiment")
        print(f"{len(exps)} OP experiments loaded.")

        print("Scanning simulation-experiment pairs among order parameter experiments.")
        for simulation in simulations:
            simulation["EXPERIMENT"]["ORDERPARAMETER"] = {}
            for lipid in simulation.lipids:
                simulation["EXPERIMENT"]["ORDERPARAMETER"][lipid] = []
        pairs_op = pair_all_simulations(exps, simulations)
        logf.write("=== OP PAIRS ===\n")
        log_pairs(pairs_op, logf)

        exps = ExperimentCollection.load_from_data("FFExperiment")
        print(f"{len(exps)} FF experiments loaded.")

        print("Scanning simulation-experiment pairs among form factor experiments.")
        for simulation in simulations:
            simulation["EXPERIMENT"]["FORMFACTOR"] = []
        pairs_ff = pair_all_simulations(exps, simulations)
        logf.write("=== FF PAIRS ===\n")
        log_pairs(pairs_ff, logf)

    print("Found order parameter data for " + str(len(pairs_op)) + " pairs")
    print("Found form factor data for " + str(len(pairs_ff)) + " pairs")


if __name__ == "__main__":
    match_experiments()
