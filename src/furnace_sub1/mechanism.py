"""Local FeS oxidation with a gas film and a first-order surface reaction."""

from dataclasses import dataclass
from math import exp, isfinite, pi
from pathlib import Path

import yaml

GAS_CONSTANT_J_MOL_K = 8.314462618
FES_MOLAR_MASS_KG_MOL = 0.087910


@dataclass(frozen=True, slots=True)
class Species:
    name: str
    phase: str
    atoms: dict[str, int]
    coefficient: float
    formation_enthalpy_j_mol: float


@dataclass(frozen=True, slots=True)
class ReactionRates:
    fes_consumption_mol_s: float
    oxygen_consumption_mol_s: float
    so2_production_mol_s: float
    heat_release_w: float


@dataclass(frozen=True, slots=True)
class FeSOxidation:
    species: tuple[Species, ...]
    pre_exponential_m_s: float
    activation_energy_j_mol: float
    oxygen_diffusivity_m2_s: float
    sherwood_number: float

    @property
    def reaction_enthalpy_j_mol(self) -> float:
        return sum(s.coefficient * s.formation_enthalpy_j_mol for s in self.species)

    def element_residuals(self) -> dict[str, float]:
        elements = sorted({element for s in self.species for element in s.atoms})
        return {
            element: sum(s.coefficient * s.atoms.get(element, 0) for s in self.species)
            for element in elements
        }

    def rates(
        self,
        *,
        particle_temperature_k: float,
        particle_diameter_m: float,
        conversion: float,
        oxygen_partial_pressure_pa: float,
        gas_temperature_k: float | None = None,
    ) -> ReactionRates:
        """Return nonnegative consumption, production and heat-release rates per particle."""
        if gas_temperature_k is None:
            gas_temperature_k = particle_temperature_k
        if not all(
            isfinite(value) and value > 0
            for value in (particle_temperature_k, gas_temperature_k, particle_diameter_m)
        ):
            raise ValueError("Both temperatures and the particle diameter must be finite and positive.")
        if not 0 <= conversion <= 1:
            raise ValueError("FeS conversion must be within [0, 1].")
        if not isfinite(oxygen_partial_pressure_pa) or oxygen_partial_pressure_pa < 0:
            raise ValueError("The oxygen partial pressure must be finite and nonnegative.")
        if conversion == 1 or oxygen_partial_pressure_pa == 0.0:
            return ReactionRates(0.0, 0.0, 0.0, 0.0)

        film_area = pi * particle_diameter_m**2
        surface_area = film_area * (1 - conversion)**(2 / 3)
        film_coefficient = self.sherwood_number * self.oxygen_diffusivity_m2_s / particle_diameter_m
        surface_coefficient = self.pre_exponential_m_s * exp(
            -self.activation_energy_j_mol / (GAS_CONSTANT_J_MOL_K * particle_temperature_k)
        )
        film_conductance = film_area * film_coefficient
        surface_conductance = surface_area * surface_coefficient
        conductance = surface_conductance / (1 + surface_conductance / film_conductance)
        oxygen_concentration = oxygen_partial_pressure_pa / (GAS_CONSTANT_J_MOL_K * gas_temperature_k)
        oxygen_consumption = conductance * oxygen_concentration

        fes, oxygen, _, so2 = self.species
        extent = oxygen_consumption / -oxygen.coefficient
        return ReactionRates(
            fes_consumption_mol_s=-fes.coefficient * extent,
            oxygen_consumption_mol_s=oxygen_consumption,
            so2_production_mol_s=so2.coefficient * extent,
            heat_release_w=-self.reaction_enthalpy_j_mol * extent,
        )


def load_mechanism(path: Path) -> FeSOxidation:
    """Load the coefficients for the FeS branch and verify its elemental balance."""
    with path.open(encoding="utf-8") as stream:
        document = yaml.safe_load(stream)
    species = tuple(Species(name, **document["species"][name]) for name in ("FeS", "O2", "FeO", "SO2"))
    parameters = document["rate_parameters"]
    if not all(isfinite(value) and value > 0 for value in parameters.values()):
        raise ValueError("Rate parameters must be finite and positive.")
    model = FeSOxidation(species, **parameters)
    if tuple(s.coefficient for s in species) != (-1.0, -1.5, 1.0, 1.0):
        raise ValueError("The FeS branch requires the declared FeS + 1.5 O2 -> FeO + SO2 stoichiometry.")
    if any(model.element_residuals().values()):
        raise ValueError("The reaction fails the elemental balance.")
    if not isfinite(model.reaction_enthalpy_j_mol) or model.reaction_enthalpy_j_mol >= 0:
        raise ValueError("A finite exothermic reaction enthalpy is required for this branch.")
    return model
