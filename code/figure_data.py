"""Strict, offline, checksum-verified access to the frozen figure inputs."""
from __future__ import annotations
from pathlib import Path
import hashlib
import json
from typing import Any
import pandas as pd


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class FigureInputs:
    def __init__(self, root: Path, require_derived: bool = True):
        self.root = Path(root).resolve()
        self.meta = json.loads((self.root / 'CANONICAL_INPUTS.json').read_text())
        self.entries = dict(self.meta['files'])
        if require_derived:
            path = self.root / 'DERIVED_INPUTS.json'
            if not path.is_file():
                raise FileNotFoundError('Missing DERIVED_INPUTS.json: run prepare_figure_inputs.py first.')
            self.derived = json.loads(path.read_text())
            producer = self.root / self.derived['producer']
            if sha256(producer) != self.derived['producer_sha256']:
                raise ValueError('Derived-input producer changed; rerun prepare_figure_inputs.py.')
            for source, expected in self.derived['source_sha256'].items():
                if self.entries[source]['sha256'] != expected:
                    raise ValueError(f'Derived-input provenance mismatch: {source}')
            self.entries.update(self.derived['files'])
        self.verify_all()

    def path(self, relative: str) -> Path:
        if relative not in self.entries:
            raise ValueError(f'Input is not in the verified manifest: {relative}')
        path = self.root / relative
        if not path.is_file():
            raise FileNotFoundError(f'Missing required input: {relative}. No numerical fallback is permitted.')
        actual = sha256(path)
        expected = self.entries[relative]['sha256']
        if actual != expected:
            raise ValueError(f'SHA256 mismatch for {relative}: expected {expected}, got {actual}')
        return path

    def verify_all(self) -> None:
        for relative in self.entries:
            self.path(relative)

    def csv(self, relative: str, columns: tuple[str, ...] = ()) -> pd.DataFrame:
        frame = pd.read_csv(self.path(relative), float_precision='round_trip')
        missing = set(columns).difference(frame.columns)
        if missing:
            raise ValueError(f'Missing CSV columns in {relative}: {sorted(missing)}')
        if frame.empty:
            raise ValueError(f'Empty required CSV: {relative}')
        return frame

    def json(self, relative: str) -> dict[str, Any]:
        return json.loads(self.path(relative).read_text())
