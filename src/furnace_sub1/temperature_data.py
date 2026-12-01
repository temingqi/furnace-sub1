"""Concentrate-specific interpolation of apparent flame temperature."""

import csv
from dataclasses import dataclass
from math import isfinite
from pathlib import Path

import numpy as np


@dataclass(frozen=True, slots=True)
class TemperatureObservation:
    concentrate_id: str
    oxygen_volume_fraction: float
    apparent_flame_temperature_k: float
    reported_estimation_error_percent: float


@dataclass(frozen=True, slots=True)
class TemperatureTable:
    observations: dict[str, tuple[TemperatureObservation, ...]]

    def estimate(self, concentrate_id: str, oxygen_volume_fraction: float) -> float:
        """Return kelvin within the measured oxygen-fraction interval of a concentrate."""
        if concentrate_id not in self.observations:
            raise ValueError(f"Unknown concentrate {concentrate_id!r}. Choose A, B or C.")
        observations = self.observations[concentrate_id]
        fractions = [row.oxygen_volume_fraction for row in observations]
        if not fractions[0] <= oxygen_volume_fraction <= fractions[-1]:
            raise ValueError(f"Oxygen volume fraction for {concentrate_id} must be in [{fractions[0]}, {fractions[-1]}].")
        temperatures = [row.apparent_flame_temperature_k for row in observations]
        return float(np.interp(oxygen_volume_fraction, fractions, temperatures))


def load_temperature_table(path: Path) -> TemperatureTable:
    groups: dict[str, list[TemperatureObservation]] = {name: [] for name in ("A", "B", "C")}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for record in csv.DictReader(stream):
            row = TemperatureObservation(
                concentrate_id=record["concentrate_id"],
                oxygen_volume_fraction=float(record["oxygen_volume_fraction"]),
                apparent_flame_temperature_k=float(record["apparent_flame_temperature_k"]),
                reported_estimation_error_percent=float(record["reported_estimation_error_percent"]),
            )
            if (
                row.concentrate_id not in groups
                or not 0 <= row.oxygen_volume_fraction <= 1
                or not isfinite(row.apparent_flame_temperature_k)
                or row.apparent_flame_temperature_k <= 0
                or not 0 <= row.reported_estimation_error_percent <= 100
            ):
                raise ValueError(f"Invalid temperature observation: {row}")
            groups[row.concentrate_id].append(row)

    observations = {}
    for name, rows in groups.items():
        if len(rows) < 2 or len({row.oxygen_volume_fraction for row in rows}) != len(rows):
            raise ValueError(f"Concentrate {name} requires at least two distinct oxygen fractions.")
        observations[name] = tuple(sorted(rows, key=lambda row: row.oxygen_volume_fraction))
    return TemperatureTable(observations)
