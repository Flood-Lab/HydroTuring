#!/usr/bin/env python3
"""Adversarial control: exact LE/ET response without First-Law H/G/Rlu balance."""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

MODEL = {"name": "reference_pm_energy_unbalanced", "version": "1.0.0"}

_PM_PATH = Path(__file__).resolve().parents[1] / "reference_penman_monteith" / "ht_adapter.py"
_SPEC = importlib.util.spec_from_file_location("reference_penman_monteith_adapter", _PM_PATH)
assert _SPEC is not None and _SPEC.loader is not None
_PM = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_PM)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    _PM.run_adapter(Path(args.request), MODEL, mode="energy_unbalanced")


if __name__ == "__main__":
    main()
