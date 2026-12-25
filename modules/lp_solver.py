"""
modules/lp_solver.py
Pick a PuLP solver that actually runs on this machine.

PuLP bundles a CBC binary, but on some platforms it cannot execute: on Apple
Silicon without Rosetta the bundled binary is x86-64 ("Bad CPU type in
executable"). pulp.listSolvers() still reports CBC as available there, because
it only checks that the file exists. So the first solve here runs CBC on a tiny
problem; if that fails, HiGHS (pip package highspy, through PuLP's HiGHS
interface) is used instead. Where CBC works (Linux CI, Render) it stays the
solver, so results there do not change.
"""
from __future__ import annotations

import logging
from typing import Callable, Optional

import pulp

logger = logging.getLogger(__name__)

_FACTORY: Optional[Callable[[], object]] = None
SOLVER_NAME: Optional[str] = None


def _cbc():
    return pulp.PULP_CBC_CMD(msg=0)


def _highs():
    return pulp.HiGHS(msg=False)


def _runs(factory) -> bool:
    try:
        prob = pulp.LpProblem("probe", pulp.LpMinimize)
        x = pulp.LpVariable("x", lowBound=0, upBound=1)
        prob += x
        prob += x >= 0.5
        prob.solve(factory())
        return pulp.LpStatus[prob.status] == "Optimal" and abs(pulp.value(x) - 0.5) < 1e-6
    except Exception as exc:          # OSError (wrong CPU type), PulpSolverError, missing highspy
        logger.debug(f"[lp_solver] {getattr(factory, '__name__', factory)} unusable: {exc}")
        return False


def solver():
    """A fresh PuLP solver object: CBC if it runs here, else HiGHS."""
    global _FACTORY, SOLVER_NAME
    if _FACTORY is None:
        for name, factory in (("CBC", _cbc), ("HiGHS", _highs)):
            if _runs(factory):
                _FACTORY, SOLVER_NAME = factory, name
                break
        else:
            raise RuntimeError(
                "No working LP solver: PuLP's bundled CBC does not run on this machine and HiGHS is "
                "not installed. Run: pip install highspy")
        if SOLVER_NAME != "CBC":
            logger.info(f"[lp_solver] PuLP's CBC binary does not run here; using {SOLVER_NAME}")
    return _FACTORY()


def solve(prob: "pulp.LpProblem") -> int:
    """Solve prob with the working solver; returns PuLP's status code."""
    return prob.solve(solver())
