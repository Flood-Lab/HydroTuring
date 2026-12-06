"""Offline unit checks for reproducible build input verification (no weights)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

FILE = Path(__file__).resolve().parents[1] / 'models/hydrolstm/build_assets.py'
spec = importlib.util.spec_from_file_location('hydrolstm_build_assets_test', FILE)
assert spec is not None and spec.loader is not None
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def test_blob_oid_matches_empty_git_blob():
    assert m.blob_oid(b'') == 'e69de29bb2d1d6434b8b29ae775ad8c2e48c5391'


def test_missing_upstream_file_fails_closed(tmp_path):
    with pytest.raises(FileNotFoundError, match='Pinned upstream asset absent'):
        m.retrieve(tmp_path, fetch=False)


def test_untrusted_modified_asset_is_rejected(tmp_path):
    path = next(iter(m.ASSETS))
    item = tmp_path / path
    item.parent.mkdir(parents=True)
    item.write_text('modified')
    with pytest.raises(ValueError, match='Git blob SHA-1 mismatch'):
        m.retrieve(tmp_path, fetch=False)


def test_pinned_revision_has_no_moving_branch():
    assert len(m.REV) == 40
    assert '/main/' not in m.BASE and '/master/' not in m.BASE
    assert m.MEMBER == 6
