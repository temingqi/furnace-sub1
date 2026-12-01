"""Axial flight of one reactive particle through prescribed gas conditions."""

import csv
from dataclasses import asdict, dataclass
from math import isfinite, pi
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

from furnace_sub1.mechanism import FES_MOLAR_MASS_KG_MOL, FeSOxidation

GRAVITY_M_S2 = 9.80665
STEFAN_BOLTZMANN_W_M2_K4 = 5.670374419e-8


@dataclass(frozen=True, slots=True)
class GasProfile:
    height_fraction: NDArray[np.float64]
    gas_downward_velocity_m_s: NDArray[np.float64]
    gas_temperature_k: NDArray[np.float64]
    oxygen_volume_fraction: NDArray[np.float64]
    radiation_temperature_k: NDArray[np.float64]

    def __post_init__(self) -> None:
        fields = (
            self.height_fraction,
            self.gas_downward_velocity_m_s,
            self.gas_temperature_k,
            self.oxygen_volume_fraction,
            self.radiation_temperature_k,
        )
        if len(self.height_fraction) < 2 or any(
            column.shape != self.height_fraction.shape or column.ndim != 1 or not np.isfinite(column).all()
            for column in fields
        ):
            raise ValueError("Gas profile columns must have equal length and finite values.")
        if (
            self.height_fraction[0] != 0.0 or self.height_fraction[-1] != 1.0
            or np.any(np.diff(self.height_fraction) <= 0)
        ):
            raise ValueError("The gas profile must cover height fractions 0 to 1 in increasing order.")
        if (
            np.any(self.gas_downward_velocity_m_s < 0) or np.any(self.gas_temperature_k <= 0)
            or np.any(self.radiation_temperature_k <= 0)
            or np.any((self.oxygen_volume_fraction < 0) | (self.oxygen_volume_fraction > 1))
        ):
            raise ValueError("The gas profile requires downward flow, positive temperatures and oxygen fractions in [0, 1].")


@dataclass(frozen=True, slots=True)
class ParticleCase:
    diameter_m: float = 80e-6
    density_kg_m3: float = 4200.0
    heat_capacity_j_kg_k: float = 900.0
    initial_fes_mass_fraction: float = 0.50
    initial_downward_velocity_m_s: float = 6.2
    initial_temperature_k: float = 850.0
    initial_conversion: float = 0.0
    emissivity: float = 0.75
    convection_w_m2_k: float = 1250.0
    gas_density_kg_m3: float = 0.26
    gas_viscosity_pa_s: float = 5e-5
    total_pressure_pa: float = 101325.0

    def __post_init__(self) -> None:
        if not all(isfinite(value) for value in asdict(self).values()):
            raise ValueError("Particle-case parameters must be finite.")
        if min(
            self.diameter_m, self.density_kg_m3, self.heat_capacity_j_kg_k,
            self.initial_temperature_k, self.convection_w_m2_k, self.gas_density_kg_m3,
            self.gas_viscosity_pa_s, self.total_pressure_pa,
        ) <= 0:
            raise ValueError("Particle and gas properties and the heat transfer coefficient must be positive.")
        if self.density_kg_m3 <= self.gas_density_kg_m3 or self.initial_downward_velocity_m_s < 0:
            raise ValueError("The particle must be denser than the gas and enter with a nonnegative downward speed.")
        if not (0 <= self.emissivity <= 1 and 0 <= self.initial_conversion <= 1 and 0 < self.initial_fes_mass_fraction <= 1):
            raise ValueError("Emissivity and conversion must lie in [0, 1] and the initial FeS fraction in (0, 1].")


@dataclass(frozen=True, slots=True)
class Trajectory:
    time_s: NDArray[np.float64]
    height_m: NDArray[np.float64]
    downward_velocity_m_s: NDArray[np.float64]
    particle_temperature_k: NDArray[np.float64]
    fes_conversion: NDArray[np.float64]


def write_trajectory(path: Path, trajectory: Trajectory) -> None:
    """Save the states at each accepted integration time."""
    columns = ("time_s", "height_m", "downward_velocity_m_s", "particle_temperature_k", "fes_conversion")
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        for row in zip(*(getattr(trajectory, name) for name in columns), strict=True):
            writer.writerow(f"{value:.12g}" for value in row)


def load_gas_profile(path: Path) -> GasProfile:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    return GasProfile(
        **{
            name: np.array([float(record[name]) for record in rows], dtype=float)
            for name in GasProfile.__dataclass_fields__
        }
    )


def simulate_particle(
    *,
    shaft_height_m: float,
    profile: GasProfile,
    particle: ParticleCase,
    mechanism: FeSOxidation,
    max_step_s: float = 0.04,
    max_time_s: float = 10.0,
) -> Trajectory:
    """Integrate height, downward velocity, temperature and FeS conversion to the shaft bottom."""
    if not all(isfinite(value) and value > 0 for value in (shaft_height_m, max_step_s, max_time_s)):
        raise ValueError("Shaft height, maximum time step and maximum integration time must be positive.")
    area = pi * particle.diameter_m**2
    mass = particle.density_kg_m3 * pi * particle.diameter_m**3 / 6
    initial_fes_moles = particle.initial_fes_mass_fraction * mass / FES_MOLAR_MASS_KG_MOL
    buoyant_gravity = GRAVITY_M_S2 * (1 - particle.gas_density_kg_m3 / particle.density_kg_m3)

    def derivatives(_: float, state: NDArray[np.float64]) -> tuple[float, float, float, float]:
        height, velocity, temperature, conversion = state
        level = height / shaft_height_m
        levels = profile.height_fraction
        gas_velocity = np.interp(level, levels, profile.gas_downward_velocity_m_s)
        gas_temperature = np.interp(level, levels, profile.gas_temperature_k)
        oxygen_fraction = np.interp(level, levels, profile.oxygen_volume_fraction)
        radiation_temperature = np.interp(level, levels, profile.radiation_temperature_k)

        slip = gas_velocity - velocity
        reynolds = particle.gas_density_kg_m3 * abs(slip) * particle.diameter_m / particle.gas_viscosity_pa_s
        if reynolds < 1000:
            stokes_factor = 18 * particle.gas_viscosity_pa_s / (particle.density_kg_m3 * particle.diameter_m**2)
            drag_acceleration = stokes_factor * slip * (1 + 0.15 * reynolds**0.687)
        else:
            drag_acceleration = 0.75 * 0.44 * particle.gas_density_kg_m3 * slip * abs(slip) / (
                particle.density_kg_m3 * particle.diameter_m
            )

        rates = mechanism.rates(
            particle_temperature_k=temperature,
            particle_diameter_m=particle.diameter_m,
            conversion=min(1.0, max(0.0, conversion)),
            oxygen_partial_pressure_pa=oxygen_fraction * particle.total_pressure_pa,
            gas_temperature_k=gas_temperature,
        )
        convection = particle.convection_w_m2_k * area * (gas_temperature - temperature)
        radiation = particle.emissivity * STEFAN_BOLTZMANN_W_M2_K4 * area * (
            radiation_temperature**4 - temperature**4
        )
        heating = (convection + radiation + rates.heat_release_w) / (mass * particle.heat_capacity_j_kg_k)
        return -float(velocity), float(buoyant_gravity + drag_acceleration), float(heating), float(
            rates.fes_consumption_mol_s / initial_fes_moles
        )

    def bottom_reached(_: float, state: NDArray[np.float64]) -> float:
        return float(state[0])

    def fes_depleted(_: float, state: NDArray[np.float64]) -> float:
        return float(1 - state[3])

    bottom_reached.terminal = True
    bottom_reached.direction = -1
    fes_depleted.terminal = True
    fes_depleted.direction = -1

    def integrate(start_s: float, state: NDArray[np.float64], *, track_depletion: bool):
        events = (bottom_reached, fes_depleted) if track_depletion else (bottom_reached,)
        solution = solve_ivp(
            derivatives,
            (start_s, max_time_s),
            state,
            method="RK45",
            events=events,
            max_step=max_step_s,
            rtol=1e-7,
            atol=(1e-8, 1e-8, 1e-5, 1e-9),
        )
        if not solution.success:
            raise RuntimeError(f"Particle integration failed: {solution.message}")
        return solution

    initial_state = np.array([
        shaft_height_m, particle.initial_downward_velocity_m_s,
        particle.initial_temperature_k, particle.initial_conversion,
    ])
    solution = integrate(0.0, initial_state, track_depletion=particle.initial_conversion < 1)
    time, states = solution.t, solution.y
    if len(solution.t_events) == 2 and solution.t_events[1].size:
        states[3, -1] = 1.0
        solution = integrate(float(time[-1]), states[:, -1], track_depletion=False)
        time = np.concatenate((time, solution.t[1:]))
        states = np.column_stack((states, solution.y[:, 1:]))
    if not solution.t_events[0].size:
        raise RuntimeError(f"The particle did not reach the shaft bottom within {max_time_s:g} s.")

    states[0, -1] = 0.0  # Numerical rounding at the bottom event.
    if np.any(states[3] < -1e-8) or np.any(states[3] > 1 + 1e-8):
        raise RuntimeError("The computed conversion is outside the physical interval.")
    return Trajectory(time, states[0], states[1], states[2], np.clip(states[3], 0, 1))
