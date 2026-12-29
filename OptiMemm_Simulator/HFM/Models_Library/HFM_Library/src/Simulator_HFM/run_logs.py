"""Where the candidate logs of a run go (review of 24-Nov-2026, item 17; done on 28-Nov-2026).

Until 28-Nov the three candidate logs (`errored_candidates.log`, `timed_out_candidates.log`, `slow_candidates.log`)
grew at the repository root forever, mixing every run; `tools/pos_corrida.py` separated the entries by the time window
of each result. Now, when the run script says where the results are, each scenario gets its own logs next to its
`Results_*.txt`, named after the scenario: `errored_candidates_Scenario_S0.log` and so on.

Use. `consistency` in `Parameters_Update_HFM` calls `set_folder(folder, label)` once per scenario, with the folder that the
Main_Design `save_result` carries in `save_result.log_folder` and the scenario name. `set_folder` deletes the logs of this
scenario left by a previous run, as Main_Design does with `Results_*.txt`: a file exists only if the current run wrote
to it. A writer asks `log_path(name, default)` for the path. Without `set_folder` (golden master, tests, a single simulation,
`tools/` scripts that do not set `log_folder`), `log_path` returns `default`, the usual place.

Module state on purpose: the three writers live in places that do not see each other (simulator library, enumeration
constraints, slow-candidate watchdog thread), and there is one run per process at a time.
"""
import os

LOG_NAMES = ("errored_candidates.log", "timed_out_candidates.log", "slow_candidates.log")

_FOLDER = None
_LABEL = None


def _name_with_label(name, label):
    """File name of log `name` with the run label, e.g. errored_candidates_Scenario_S0.log."""
    base, ext = os.path.splitext(name)
    return f"{base}_{label}{ext or '.log'}"


def set_folder(folder, label):
    """Send the logs to `folder` with the suffix `label` from now on, and delete the ones of this label that exist."""
    global _FOLDER, _LABEL
    label = "".join(c if (c.isalnum() or c in "_-") else "_" for c in str(label)) or "run"
    _FOLDER, _LABEL = os.path.abspath(folder), label
    for n in LOG_NAMES:
        p = os.path.join(_FOLDER, _name_with_label(n, label))
        try:
            if os.path.isfile(p):
                os.remove(p)
        except OSError:
            pass


def reset():
    """Back to the usual paths."""
    global _FOLDER, _LABEL
    _FOLDER, _LABEL = None, None


def log_path(name, default):
    """Path of log `name` (one of LOG_NAMES) in this run; `default` when no run defined a folder."""
    if _FOLDER is None:
        return default
    return os.path.join(_FOLDER, _name_with_label(name, _LABEL))


def active():
    """True when a run defined a folder for its logs."""
    return _FOLDER is not None
