"""Run and verify the four furnace model examples."""

import argparse
import json
import platform
from dataclasses import asdict, replace
from math import isclose, pi
from pathlib import Path
from tempfile import TemporaryDirectory

import gmsh
import matplotlib
import numpy as np
import scipy
import yaml

from furnace_sub1.evolution import GasProfile, ParticleCase, Trajectory, load_gas_profile, simulate_particle, write_trajectory
from furnace_sub1.geometry import ShaftGeometry, build_mesh
from furnace_sub1.mechanism import FeSOxidation, load_mechanism
from furnace_sub1.preview import write_preview
from furnace_sub1.temperature_data import TemperatureTable, load_temperature_table

PROJECT = Path(__file__).resolve().parents[1]
ASSETS = PROJECT / "assets"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def check_reaction(mechanism: FeSOxidation, inputs: dict[str, float]) -> dict:
    rates = mechanism.rates(**inputs)
    residuals = mechanism.element_residuals()
    require(all(value == 0 for value in residuals.values()), "The reaction does not balance Fe, O and S.")
    require(rates.heat_release_w > 0 and rates.so2_production_mol_s > 0, "Expected exothermic oxidation.")
    ratio = rates.oxygen_consumption_mol_s / rates.so2_production_mol_s
    require(isclose(ratio, 1.5, rel_tol=1e-12), "O2 consumption / SO2 production must be 1.5.")
    for override in ({"oxygen_partial_pressure_pa": 0.0}, {"conversion": 1.0}):
        zero = mechanism.rates(**(inputs | override))
        require(all(value == 0 for value in asdict(zero).values()), "A zero-source limit failed.")
    return {
        "status": "passed",
        "input_provenance": "demonstration",
        "inputs": inputs,
        "rates": asdict(rates),
        "reaction_enthalpy_at_298_15_k_j_mol": mechanism.reaction_enthalpy_j_mol,
        "element_balance_mol_atoms_per_mol_reaction": residuals,
        "oxygen_consumption_to_so2_production_molar_ratio": ratio,
        "zero_oxygen_and_depleted_fes_limits": "passed",
    }


def check_temperature_table(table: TemperatureTable) -> dict:
    # Reported temperatures independently transcribed for the table acceptance test.
    expected_k = {
        "A": (1655, 1762, 1902, 2045),
        "B": (1732, 1761, 2090, 1833),
        "C": (1754, 1892, 1902, 1850),
    }
    fractions = (0.30, 0.45, 0.60, 0.80)
    residuals = []
    for name, values in expected_k.items():
        require(tuple(row.oxygen_volume_fraction for row in table.observations[name]) == fractions,
                f"The CSV oxygen-fraction points for concentrate {name} disagree with Table 4.")
        residuals.extend(abs(table.estimate(name, fraction) - observed)
                         for fraction, observed in zip(fractions, values, strict=True))
    require(max(residuals) == 0.0, "The interpolation did not recover all 12 published readings.")
    interpolated = table.estimate("B", 0.525)
    require(isclose(interpolated, 1925.5, abs_tol=1e-10), "The interior interpolation check failed.")
    for name, fraction in (("unknown", 0.60), ("B", 0.20), ("B", 0.81)):
        try:
            table.estimate(name, fraction)
        except ValueError:
            continue
        raise RuntimeError("The data model accepted an input outside its domain.")
    return {
        "status": "passed",
        "source": "Arias et al. (2018), Table 4, DOI 10.3390/s18072009",
        "reference_points_checked": len(residuals),
        "maximum_absolute_error_at_table_points_k": max(residuals),
        "example_B_at_0_60_k": table.estimate("B", 0.60),
        "interpolation_B_at_0_525_k": interpolated,
        "out_of_domain_inputs": "rejected",
    }


def run_particle_case(
    shaft: ShaftGeometry, profile: GasProfile, mechanism: FeSOxidation,
) -> tuple[Trajectory, dict]:
    particle = ParticleCase()
    inputs = {
        "shaft_height_m": shaft.shaft_height_m,
        "profile": profile,
        "particle": particle,
        "mechanism": mechanism,
    }
    coarse = simulate_particle(**inputs, max_step_s=0.04)
    refined = simulate_particle(**inputs, max_step_s=0.02)
    for result in (coarse, refined):
        require(result.height_m[0] == shaft.shaft_height_m and result.height_m[-1] == 0.0,
                "The trajectory did not connect the roof inlet to the shaft bottom.")
        require(bool(np.all((0 <= result.fes_conversion) & (result.fes_conversion <= 1))),
                "FeS conversion left the physical interval.")
        require(bool(np.all(np.diff(result.fes_conversion) >= -1e-8)), "FeS conversion decreased.")
        require(bool(np.all(np.diff(result.time_s) > 0)), "Trajectory times must increase strictly.")
    outlet_k = float(refined.particle_temperature_k[-1])
    residence_s = float(refined.time_s[-1])
    temperature_change = abs(outlet_k - float(coarse.particle_temperature_k[-1])) / outlet_k
    time_change = abs(residence_s - float(coarse.time_s[-1])) / residence_s
    require(max(temperature_change, time_change) < 0.01, "Step refinement changed an outlet value by 1% or more.")

    # Independent analytical temperature check with convection as the only heat exchange.
    constant_gas_temperature = 1250.0
    inert_profile = replace(
        profile,
        gas_temperature_k=np.full_like(profile.height_fraction, constant_gas_temperature),
        oxygen_volume_fraction=np.zeros_like(profile.height_fraction),
    )
    inert = simulate_particle(**(inputs | {"profile": inert_profile, "particle": replace(particle, emissivity=0.0)}))
    mass = particle.density_kg_m3 * pi * particle.diameter_m**3 / 6
    area = pi * particle.diameter_m**2
    decay = particle.convection_w_m2_k * area / (mass * particle.heat_capacity_j_kg_k)
    exact = constant_gas_temperature + (particle.initial_temperature_k - constant_gas_temperature) * np.exp(
        -decay * inert.time_s
    )
    analytical_error = float(np.max(np.abs(inert.particle_temperature_k - exact)))
    require(analytical_error < 0.001 and bool(np.all(inert.fes_conversion == 0)),
            "The convection-only temperature case fails its analytical solution.")

    depleted = simulate_particle(**(inputs | {"particle": replace(particle, initial_fes_mass_fraction=0.05)}))
    require(bool(np.any(depleted.fes_conversion[:-1] == 1.0)) and depleted.fes_conversion[-1] == 1.0,
            "The FeS-depleted particle did not continue at unit conversion to the shaft bottom.")

    measurement_depths_m = (2.6, 3.7, 5.1)
    temperature_at_depth = np.interp(
        measurement_depths_m, shaft.shaft_height_m - refined.height_m, refined.particle_temperature_k,
    )
    return refined, {
        "status": "passed",
        "input_provenance": "Geometry height from Guo et al. (2025). Particle parameters and gas profile are demonstrative.",
        "particle_parameters": asdict(particle),
        "exit_temperature_k": outlet_k,
        "exit_fes_conversion": float(refined.fes_conversion[-1]),
        "residence_time_s": residence_s,
        "maximum_sampled_particle_temperature_k": float(np.max(refined.particle_temperature_k)),
        "step_refinement": {
            "coarse_max_step_s": 0.04,
            "refined_max_step_s": 0.02,
            "exit_temperature_relative_change_percent": temperature_change * 100,
            "residence_time_relative_change_percent": time_change * 100,
            "limit_percent": 1.0,
        },
        "convection_only_analytical_max_abs_error_k": analytical_error,
        "fes_depletion_before_shaft_bottom": "passed",
        "experimental_temperature_reference": {
            "source": "Sasaki et al. (2009), Sections 5.1–5.2 and Figures 10–11, DOI 10.2473/journalofmmij.125.31",
            "observable": "Molten concentrate particle temperature measured with a consumable PR thermocouple",
            "measurement_depths_from_roof_m": measurement_depths_m,
            "published_temperature_range_across_nine_points_k": [1400, 1560],
            "demonstration_temperature_at_same_depths_k": temperature_at_depth.tolist(),
            "comparison_scope": "Cross-study temperature scale only. Matched furnace, flow and feed conditions are required for experimental validation.",
        },
    }


def run(output: Path) -> dict:
    mechanism = load_mechanism(ASSETS / "fes_oxidation.yaml")
    shaft = ShaftGeometry()
    table = load_temperature_table(ASSETS / "arias_2018_table4.csv")
    profile = load_gas_profile(ASSETS / "demonstration_gas_profile.csv")
    mechanism_inputs = {
        "particle_temperature_k": 1500.0,
        "particle_diameter_m": 80e-6,
        "conversion": 0.25,
        "oxygen_partial_pressure_pa": 25000.0,
        "gas_temperature_k": 1500.0,
    }
    report = {
        "mechanism": check_reaction(mechanism, mechanism_inputs),
        "data_model": check_temperature_table(table),
        "runtime": {
            "python": platform.python_version(), "gmsh": gmsh.__version__,
            "numpy": np.__version__, "scipy": scipy.__version__,
            "pyyaml": yaml.__version__, "matplotlib": matplotlib.__version__,
        },
    }
    trajectory, report["evolution"] = run_particle_case(shaft, profile, mechanism)
    proposal = (PROJECT / "研究方法_第1项.md").read_text(encoding="utf-8")
    proposal_chars = sum(not char.isspace() for char in proposal)
    require(260 <= proposal_chars <= 280, "The subproject proposal must be 260 to 280 characters including its title.")
    report["proposal"] = {"characters_including_title_and_punctuation": proposal_chars, "status": "passed"}

    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".run-", dir=output) as working_directory:
        stage = Path(working_directory)
        mesh = build_mesh(shaft, geo_path=stage / "reaction_shaft.geo", mesh_path=stage / "reaction_shaft.msh")
        require(isclose(mesh.shaft_diameter_m, 7.00, abs_tol=1e-8) and isclose(mesh.shaft_height_m, 7.90, abs_tol=1e-8),
                "The default shaft size must match Guo et al. (2025), Table 2.")
        report["geometry"] = {
            "status": "passed", "parameters": asdict(shaft), "mesh": asdict(mesh),
            "dimension_source": "Guo et al. (2025), Table 2",
            "inlet_radii_and_mesh_sizes_provenance": "demonstration",
        }
        write_trajectory(stage / "particle_trajectory.csv", trajectory)
        write_preview(stage / "model_preview.png", mechanism=mechanism, mechanism_inputs=mechanism_inputs,
                      shaft=shaft, table=table, trajectory=trajectory)
        report_path = stage / "verification.json"
        report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
        for artifact in sorted(stage.iterdir()):
            if artifact != report_path:
                artifact.replace(output / artifact.name)
        report_path.replace(output / report_path.name)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "outputs", help="Destination for results.")
    arguments = parser.parse_args()
    output = arguments.output_dir.resolve()
    report = run(output)
    print(f"All four model examples passed. Proposal length: {report['proposal']['characters_including_title_and_punctuation']}.")
    print(f"Results: {output}")


if __name__ == "__main__":
    main()
