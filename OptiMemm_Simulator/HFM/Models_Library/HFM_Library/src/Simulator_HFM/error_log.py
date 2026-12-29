"""Log of the candidates skipped after an unexpected failure.

Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 (step 3). The "cannot write the log" warning
is given once per process; its flag lives in `_ESTADO` here (it was `SimulatorRunHFM._errlog_warned`). The class still
exposes `_log_errored_candidate` and `_write_errored_log`.
"""


class _Estado:
    """Process-wide flag: the "cannot write the log" warning was already given."""
    avisado = False


_ESTADO = _Estado()


def log_errored_candidate(sim, exc: BaseException) -> None:
    """Record a candidate skipped after an UNEXPECTED failure.

    Mirrors the discipline of the timed-out log: these candidates are
    UNRESOLVED, not infeasible, so the record is what keeps the enumeration
    auditable. Written to `errored_candidates.log` in the working directory
    (the project root for the batch runs), or, since 28-Nov-2026, to the
    run's own `errored_candidates_<scenario>.log` next to the results when the
    run script asks for it (`logs_corrida`), with the full traceback, because
    the useful information here is the exception chain -- the surface error
    is usually several frames away from the cause.
    """
    # This handler must NEVER raise. It runs while an exception is already
    # being contained, so anything it throws would escape run() and abort
    # the enumeration -- reintroducing exactly the failure it exists to
    # prevent. (It did: a wrong attribute name here turned a contained
    # CoolProp error back into a run-killing AttributeError.) Hence every
    # field is read defensively and the whole body is wrapped.
    try:
        import os
        import time
        import traceback

        g = getattr(sim, "geometry", None)
        geom = "geometry unavailable"
        if g is not None:
            geom = (f"L={getattr(g, 'LHidraulic', '?')} "
                    f"D={getattr(g, 'DiamShell', '?')} "
                    f"dfo={getattr(g, 'DiamFiber_o', '?')} "
                    f"dfi={getattr(g, 'DiamFiber_i', '?')} "
                    f"NFibers={getattr(g, 'NFibers', '?')}")
        comps = ""
        try:
            comps = "+".join(sim.feed.components)
        except Exception:
            pass
        # The permeance identifies the material: without it the same d_o/d_i/D with PI and with CA could not be told
        # apart in the log (04-Oct-2026, code review C6).
        perm = ""
        try:
            perm = "Q=[" + ",".join(f"{float(q):.4g}" for q in sim.permeance) + "]"
        except Exception:
            pass
        header = (f"{time.strftime('%Y-%m-%d %H:%M:%S')}  "
                  f"components={comps}  {geom}  {perm}  "
                  f"flags(fug={getattr(sim, 'use_fugacity', '?')}, "
                  f"dP={getattr(sim, 'pressure_drop', '?')}, "
                  f"energy={getattr(sim, 'energy', '?')})  "
                  f"{type(exc).__name__}: {exc}")
        path = os.path.join(os.getcwd(), "errored_candidates.log")
        # One log per run, next to the results, when the run script asks for it (28-Nov-2026, item 17).
        from .logs_corrida import caminho as _caminho_log
        path = _caminho_log("errored_candidates.log", path)
        sim._write_errored_log(path, header, exc, traceback)
    except Exception as log_exc:      # pragma: no cover - last-resort guard
        print(f"[ERRORED] candidate skipped, and the logger itself failed "
              f"({type(log_exc).__name__}: {log_exc}). Original error: "
              f"{type(exc).__name__}: {exc}", flush=True)


@staticmethod
def write_errored_log(path, header, exc, traceback) -> None:
    """Append the header and the traceback of one skipped candidate to `path`; warn once if it cannot write."""
    try:
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(header + "\n")
            fh.write("".join(traceback.format_exception(
                type(exc), exc, exc.__traceback__)))
            fh.write("-" * 100 + "\n")
    except Exception as write_exc:
        # Do NOT swallow this: losing the record would leave no trace that
        # candidates were dropped at all. Warned once, then the console
        # line below is the only remaining evidence.
        if not getattr(_ESTADO, "avisado", False):
            _ESTADO.avisado = True
            print(f"[ERRORED] WARNING: cannot write {path} "
                  f"({type(write_exc).__name__}: {write_exc}). Errored "
                  f"candidates will appear on the console only.", flush=True)
    print(f"[ERRORED] candidate skipped (UNRESOLVED, not infeasible): {header}",
          flush=True)
