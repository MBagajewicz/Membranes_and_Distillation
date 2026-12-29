"""Where the candidate logs of a run go (review of 24-Nov-2026, item 17; done on 28-Nov-2026).

Until 28-Nov the three candidate logs (`errored_candidates.log`, `timed_out_candidates.log`, `slow_candidates.log`)
grew at the repository root forever, mixing every run; `tools/pos_corrida.py` separated the entries by the time window
of each result. Now, when the run script says where the results are, each scenario gets its own logs next to its
`Results_*.txt`, named after the scenario: `errored_candidates_Scenario_S0.log` and so on.

Use. `consistency` in `Parameters_Update_HFM` calls `define(pasta, rotulo)` once per scenario, with the folder that the
Main_Design `save_result` carries in `save_result.pasta_logs` and the scenario name. `define` deletes the logs of this
scenario left by a previous run, as Main_Design does with `Results_*.txt`: a file exists only if the current run wrote
to it. A writer asks `caminho(nome, padrao)` for the path. Without `define` (golden master, tests, a single simulation,
`tools/` scripts that do not set `pasta_logs`), `caminho` returns `padrao`, the usual place.

Module state on purpose: the three writers live in places that do not see each other (simulator library, enumeration
constraints, slow-candidate watchdog thread), and there is one run per process at a time.
"""
import os

NOMES = ("errored_candidates.log", "timed_out_candidates.log", "slow_candidates.log")

_PASTA = None
_ROTULO = None


def _nome(nome, rotulo):
    """File name of log `nome` with the run label, e.g. errored_candidates_Scenario_S0.log."""
    base, ext = os.path.splitext(nome)
    return f"{base}_{rotulo}{ext or '.log'}"


def define(pasta, rotulo):
    """Send the logs to `pasta` with the suffix `rotulo` from now on, and delete the ones of this label that exist."""
    global _PASTA, _ROTULO
    rotulo = "".join(c if (c.isalnum() or c in "_-") else "_" for c in str(rotulo)) or "corrida"
    _PASTA, _ROTULO = os.path.abspath(pasta), rotulo
    for n in NOMES:
        p = os.path.join(_PASTA, _nome(n, rotulo))
        try:
            if os.path.isfile(p):
                os.remove(p)
        except OSError:
            pass


def limpa():
    """Back to the usual paths."""
    global _PASTA, _ROTULO
    _PASTA, _ROTULO = None, None


def caminho(nome, padrao):
    """Path of log `nome` (one of NOMES) in this run; `padrao` when no run defined a folder."""
    if _PASTA is None:
        return padrao
    return os.path.join(_PASTA, _nome(nome, _ROTULO))


def ativo():
    """True when a run defined a folder for its logs."""
    return _PASTA is not None
