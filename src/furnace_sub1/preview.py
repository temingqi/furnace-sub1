"""Draw an overview of the four reference examples."""

from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle

from furnace_sub1.evolution import Trajectory
from furnace_sub1.geometry import ShaftGeometry
from furnace_sub1.mechanism import FeSOxidation
from furnace_sub1.temperature_data import TemperatureTable

INK = "#193249"
BLUE = "#246794"
ORANGE = "#A64C22"
GREEN = "#388477"
MUTED = "#496176"


def write_preview(
    path: Path,
    *,
    mechanism: FeSOxidation,
    mechanism_inputs: dict[str, float],
    shaft: ShaftGeometry,
    table: TemperatureTable,
    trajectory: Trajectory,
) -> None:
    figure = Figure(figsize=(13, 8.6), layout="constrained", facecolor="white")
    FigureCanvasAgg(figure)
    figure.suptitle("Copper flash smelting shaft  |  Four model forms", color=INK,
                    fontsize=20, fontweight="bold")
    figure.supxlabel("(a), (d) Demonstration inputs   |   (b) Guo et al., 2025   |   (c) Arias et al., 2018, Table 4",
                     color=MUTED, fontsize=10)
    grid = figure.add_gridspec(2, 2)
    reaction_plot = figure.add_subplot(grid[0, 0])
    geometry_grid = grid[0, 1].subgridspec(1, 2, width_ratios=(1.0, 1.1))
    section_plot = figure.add_subplot(geometry_grid[0])
    inlet_plot = figure.add_subplot(geometry_grid[1])
    temperature_plot = figure.add_subplot(grid[1, 0])
    evolution_plot = figure.add_subplot(grid[1, 1])

    temperatures = np.linspace(900, 1600, 81)
    heat = [
        1000 * mechanism.rates(**(mechanism_inputs | {"particle_temperature_k": temperature})).heat_release_w
        for temperature in temperatures
    ]
    reaction_plot.plot(temperatures, heat, color=ORANGE, linewidth=2.5)
    reaction_plot.set(title="(a) Reaction mechanism", xlabel="Particle temperature (K)",
                      ylabel="Heat release per particle (mW)")
    reaction_plot.text(
        0.03, 0.96, "FeS + 1.5 O$_2$ → FeO + SO$_2$\n"
        f"d = {mechanism_inputs['particle_diameter_m'] * 1e6:g} μm, X = {mechanism_inputs['conversion']:g}, "
        f"p$_{{O_2}}$ = {mechanism_inputs['oxygen_partial_pressure_pa'] / 1000:g} kPa\n"
        f"Gas temperature = {mechanism_inputs['gas_temperature_k']:g} K",
        transform=reaction_plot.transAxes, va="top", color=MUTED, fontsize=9,
    )

    radius = shaft.shaft_diameter_m / 2
    section_plot.add_patch(Rectangle((-radius, 0), 2 * radius, shaft.shaft_height_m,
                                     facecolor="#E5EFF5", edgecolor=BLUE, lw=1.8))
    section_plot.axvline(0, color=MUTED, ls=":", lw=1.0, alpha=0.8)
    section_plot.plot([-shaft.process_air_radius_m, shaft.process_air_radius_m],
                      [shaft.shaft_height_m] * 2, color=ORANGE, lw=5, solid_capstyle="butt")
    section_plot.plot([-radius, radius], [0, 0], color=GREEN, lw=2.6)
    section_plot.text(0, shaft.shaft_height_m / 2, f"Ø {shaft.shaft_diameter_m:.2f} m",
                      ha="center", color=INK, bbox={"fc": "#E5EFF5", "ec": "none", "pad": 3})
    section_plot.set(xlim=(-1.16 * radius, 1.16 * radius), ylim=(-0.35, 1.10 * shaft.shaft_height_m),
                     xlabel="Axial section", ylabel="Height (m)", title="(b) Shaft geometry")
    section_plot.set_yticks([0, shaft.shaft_height_m / 2, shaft.shaft_height_m])
    section_plot.set_yticklabels(["0", f"{shaft.shaft_height_m / 2:.2f}", f"{shaft.shaft_height_m:.2f}"])
    section_plot.set_xticks([])
    section_plot.set_aspect("equal", adjustable="box")
    inlet_radius = shaft.process_air_radius_m
    for inlet_r, color, label in (
        (inlet_radius, BLUE, "Process air"),
        (shaft.fluidized_feed_radius_m, GREEN, "Fluidizing air + particles"),
        (shaft.central_air_radius_m, ORANGE, "Central air"),
    ):
        inlet_plot.add_patch(Circle((0, 0), inlet_r, facecolor=color, edgecolor="white", lw=1.8,
                                   label=label))
    inlet_plot.set(xlim=(-1.1 * inlet_radius, 1.1 * inlet_radius),
                   ylim=(-1.1 * inlet_radius, 1.1 * inlet_radius), aspect="equal")
    inlet_plot.set_title("Roof inlet detail", color=MUTED, fontsize=11)
    inlet_plot.set_axis_off()
    inlet_plot.legend(loc="upper center", bbox_to_anchor=(0.5, 0.02), frameon=False, fontsize=9)

    for (name, rows), color in zip(table.observations.items(), (BLUE, ORANGE, GREEN), strict=True):
        oxygen = np.array([row.oxygen_volume_fraction for row in rows])
        prediction = [table.estimate(name, value) for value in oxygen]
        temperature_plot.plot(100 * oxygen, prediction, color=color, marker="o", lw=2, label=f"Concentrate {name}")
    temperature_plot.set(title="(c) Data model", xlabel="Oxygen volume fraction (%)",
                         ylabel="Apparent flame temperature (K)")
    temperature_plot.legend(loc="upper left", frameon=False, fontsize=9)

    evolution_plot.plot(trajectory.time_s, trajectory.particle_temperature_k, color=BLUE,
                        lw=2.4, label="Particle temperature")
    evolution_plot.set(title="(d) Particle evolution", xlabel="Time from roof inlet (s)",
                       ylabel="Particle temperature (K)")
    evolution_plot.yaxis.label.set_color(BLUE)
    conversion_plot = evolution_plot.twinx()
    conversion_plot.plot(trajectory.time_s, 100 * trajectory.fes_conversion, color=ORANGE,
                         ls="--", lw=2, label="FeS conversion")
    conversion_plot.set_ylabel("FeS conversion (%)", color=ORANGE)
    conversion_plot.set_ylim(0, 100)
    conversion_plot.spines["top"].set_visible(False)
    lines = evolution_plot.lines + conversion_plot.lines
    evolution_plot.legend(lines, [line.get_label() for line in lines], loc="lower right", frameon=False,
                          fontsize=9)

    for plot in (reaction_plot, section_plot, temperature_plot, evolution_plot):
        plot.title.set_color(INK)
        plot.title.set_fontweight("bold")
        plot.grid(alpha=0.20)
        plot.spines["top"].set_visible(False)
        if plot is not evolution_plot:
            plot.spines["right"].set_visible(False)
    figure.savefig(path, dpi=160)
