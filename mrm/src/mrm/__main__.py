"""python -m mrm <command>. Exit codes: 0 success, 1 a check failed, 2 malformed input, 3 internal error."""
import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"  # the suite runs one process per core; threaded BLAS on top only fights it

import argparse
import sys
import traceback

from .contract import ContractError, Data, check_contract, dump_json


def cmd_check_contract(a):
    return check_contract(a.schemas, a.data)


def cmd_gen_data(a):
    from .generator import check
    return check(a.spec, a.check)


def cmd_calibrate(a):
    from .calibrate import calibrate
    f = calibrate(Data(a.data), a.out)
    print(f"calibrated: curves {max(f['ois_max_error'], f['credit_max_error']):.1e}, vols {f['vol_max_error']:.1e}")


def cmd_corr_stress(a):
    from .contract import load_json
    from .corr_stress import main
    main(a.scenarios, load_json(a.stress), a.out)


def cmd_compare(a):
    from .compare import compare_all
    bad = []
    for name, r in compare_all(a.golden, a.run, a.tol).items():
        print(f"{'ok  ' if not r['failed'] else 'FAIL'} {name:24s} {r['rows']:5d} rows, uses {100 * r['used']:.3g}% of its tolerance")
        bad += [f"{name}: {x}" for x in r["failed"][:5]]
    return bad


def cmd_validate(a):
    from .validate import run_suite
    data = Data(a.data)
    result, _ = run_suite(data, a.run, a.calib)
    dump_json(a.out, result)
    for t in result["tests"]:
        if t["status"] == "FAIL":
            print(f"{t['kind']:9s} {t['id']} {t['title']}: {t['value']:.4g} {t['note']}")
    print(f"{len(result['tests'])} tests, {result['summary']['findings']} findings, {result['summary']['integrity_failed']} integrity failures")
    return [t["id"] for t in result["tests"] if t["kind"] == "integrity" and t["status"] == "FAIL"]


def cmd_challenge(a):
    from .challenge import Challenge
    bad = Challenge(a.data, a.run, a.contract, a.out).execute(a.only)
    return [f"{c['file']}: {c['mismatches']} cells differ, first {c['first_mismatches'][:2]}" for c in bad]


def cmd_figures(a):
    from .figures import draw_all
    draw_all(a.tables, a.run, a.out)


def cmd_findings(a):
    from .findings import write
    write(Data(a.data), a.run, a.tables, a.validation, a.out)


def cmd_full(a):
    """Everything this track adds, in order. Stops at a replication or integrity failure, after writing the evidence."""
    from argparse import Namespace as N
    from pathlib import Path
    out, tables, work = a.out, str(Path(a.out) / "data"), str(Path(a.work) / "calib")
    validation = str(Path(tables) / "validation.json")
    cmd_calibrate(N(data=a.data, out=work))
    bad = cmd_validate(N(data=a.data, run=a.run, calib=work, out=validation))
    bad += cmd_challenge(N(data=a.data, run=a.run, contract=a.contract, out=tables, only=None))
    cmd_findings(N(data=a.data, run=a.run, tables=tables, validation=validation, out=tables))
    cmd_figures(N(tables=tables, run=a.run, out=out))
    return bad


def main(argv=None) -> int:
    from .challenge import STAGES
    p = argparse.ArgumentParser(prog="mrm")
    sub = p.add_subparsers(dest="command", required=True)

    def add(name, fn, **opts):
        s = sub.add_parser(name)
        s.set_defaults(fn=fn)
        for k, v in opts.items():
            s.add_argument("--" + k.replace("_", "-"), **({"required": True} if v is None else v))
    add("check-contract", cmd_check_contract, schemas=None, data=None)
    add("gen-data", cmd_gen_data, spec=None, check=None)
    add("calibrate", cmd_calibrate, data=None, out=None)
    add("corr-stress", cmd_corr_stress, scenarios=None, stress=None, out=None)
    add("compare", cmd_compare, golden=None, run=None, tol=None)
    add("validate", cmd_validate, data=None, run=None, calib=None, out=None)
    add("challenge", cmd_challenge, data=None, run=None, contract=None, out=None, only={"nargs": "+", "choices": STAGES})
    add("figures", cmd_figures, tables=None, run=None, out=None)
    add("findings", cmd_findings, data=None, run=None, tables=None, validation=None, out=None)
    add("full", cmd_full, data=None, run=None, contract=None, out=None, work={"default": "out"})
    a = p.parse_args(argv)
    try:
        bad = a.fn(a) or []
    except ContractError as e:
        print(f"malformed input: {e}", file=sys.stderr)
        return 2
    except Exception:
        traceback.print_exc()
        return 3
    for b in bad:
        print(b, file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
