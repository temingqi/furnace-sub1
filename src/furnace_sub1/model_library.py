"""Validate model cards and run the packaged models through one interface."""

import json
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any
from uuid import uuid4

import yaml
from jsonschema import Draft202012Validator

from furnace_sub1.mechanism import load_mechanism

PROJECT_ROOT = Path(__file__).resolve().parents[2]
ModelCard = dict[str, Any]
Values = dict[str, Any]


def _validate(validator: Draft202012Validator, value: Any, context: str) -> None:
    issue = next(validator.iter_errors(value), None)
    if issue is None:
        return
    path = list(map(str, issue.absolute_path))
    if issue.validator == "required":
        path.extend(name for name in issue.validator_value if name not in issue.instance)
    raise ValueError(f"{context} · {'.'.join(path) or '根对象'} · {issue.message}")


def _validate_values(fields: dict, values: Values, required: list[str], context: str) -> None:
    schema = {"type": "object", "properties": fields, "required": required, "additionalProperties": False}
    _validate(Draft202012Validator(schema), values, context)
    try:
        json.dumps(values, allow_nan=False)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{context} · 需要有限、可保存为 JSON 的值") from error


class ModelLibrary:
    """Load each card once and keep each successful run in its own directory."""

    def __init__(self, root: Path = PROJECT_ROOT, *, output_dir: Path | None = None) -> None:
        self.root = root.resolve()
        self.output_dir = (output_dir or self.root / "outputs" / "demo").resolve()
        schema = json.loads((self.root / "model_schema.json").read_text(encoding="utf-8"))
        Draft202012Validator.check_schema(schema)
        self._validator = Draft202012Validator(schema)
        self.cards: dict[str, ModelCard] = {}
        for path in sorted((self.root / "model_cards").glob("*.md")):
            lines = path.read_text(encoding="utf-8-sig").splitlines()
            if not lines or lines[0] != "---" or "---" not in lines[1:]:
                raise ValueError(f"{path.name} 缺少 YAML 头部")
            card = yaml.safe_load("\n".join(lines[1:lines.index("---", 1)]))
            self.validate_card(card, context=path.name)
            model_id = card["model_id"]
            if model_id in self.cards:
                raise ValueError(f"{path.name} 的模型标识重复：{model_id}")
            if model_id not in _ADAPTERS:
                raise ValueError(f"{path.name} 未注册运行适配器：{model_id}")
            for role in card["artifacts"]:
                self.resource(card, role)
            self.cards[model_id] = card
        if not self.cards:
            raise ValueError(f"未找到模型卡：{self.root / 'model_cards'}")
        for model_id, card in self.cards.items():
            for dependency_id in card["required_models"]:
                if dependency_id not in self.cards or dependency_id == model_id:
                    raise ValueError(f"{model_id} 的模型依赖无效：{dependency_id}")

    def validate_card(self, card: ModelCard, *, context: str = "模型卡") -> None:
        """Check structure and identify any invalid field or default value."""
        _validate(self._validator, card, context)
        # Valid defaults make it possible to reproduce the effective inputs.
        for group in ("inputs", "parameters"):
            for name, field in card[group].items():
                if "default" in field:
                    _validate(Draft202012Validator(field), field["default"], f"{context} · {group}.{name}.default")

    def resource(self, card: ModelCard, role: str) -> Path:
        """Resolve a bundled asset relative to the package root."""
        relative = Path(card["artifacts"][role])
        path = (self.root / relative).resolve()
        if relative.is_absolute() or not path.is_relative_to(self.root) or not path.is_file():
            raise ValueError(f"{card['model_id']} 的包内文件无效：{relative}")
        return path

    def run_model(self, model_id: str, inputs: Values) -> dict[str, Any]:
        """Run a model with SI inputs and return values, files and reproducibility data."""
        if model_id not in self.cards:
            raise ValueError(f"模型未入库：{model_id}")
        card = self.cards[model_id]
        if not isinstance(inputs, dict):
            raise ValueError(f"{model_id} 的输入需要一个字典")
        configurable = {name: field for name, field in card["parameters"].items() if "default" in field}
        fields = card["inputs"] | configurable
        required = [name for name, field in fields.items() if not field.get("optional") and "default" not in field]
        defaults = {name: field["default"] for name, field in fields.items() if "default" in field}
        effective = defaults | inputs
        _validate_values(fields, effective, required, f"{model_id} 输入")
        dependency_versions = {dep: self.cards[dep]["version"] for dep in card["required_models"]}

        run_id = uuid4().hex
        self.output_dir.mkdir(parents=True, exist_ok=True)
        destination = self.output_dir / f"run-{run_id}"
        with TemporaryDirectory(prefix=".run-", dir=self.output_dir) as staging:
            stage = Path(staging).resolve()
            files = {role: stage / name for role, name in card["output_files"].items()}
            values = _ADAPTERS[model_id](self, card, effective, files)
            _validate_values(card["outputs"], values, list(card["outputs"]), f"{model_id} 输出")
            if any(not file.is_file() for file in files.values()):
                raise RuntimeError(f"{model_id} 缺少模型卡声明的输出文件")
            manifest = {
                "run_id": run_id,
                "model_id": model_id,
                "version": card["version"],
                "inputs": effective,
                "results": values,
                "artifacts": card["output_files"].copy(),
                "required_models": dependency_versions,
                "model_assets": {
                    name: self.cards[name]["artifacts"].copy() for name in (model_id, *dependency_versions)
                },
            }
            (stage / "run.json").write_text(
                json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8",
            )
            if stage.parent != self.output_dir or destination.resolve().parent != self.output_dir:
                raise RuntimeError("运行产物必须留在指定的输出目录")
            stage.rename(destination)
        return manifest | {"run_dir": str(destination)}


def _run_mechanism(library: ModelLibrary, card: ModelCard, inputs: Values, files: dict[str, Path]) -> Values:
    mechanism = load_mechanism(library.resource(card, "configuration"))
    inputs.setdefault("gas_temperature_k", inputs["particle_temperature_k"])
    return asdict(mechanism.rates(**inputs)) | {"element_residuals": mechanism.element_residuals()}


def _run_geometry(library: ModelLibrary, card: ModelCard, inputs: Values, files: dict[str, Path]) -> Values:
    from furnace_sub1.geometry import ShaftGeometry, build_mesh

    mesh = build_mesh(
        ShaftGeometry(**inputs),
        geo_path=files["geometry_geo"],
        mesh_path=files["mesh_msh"],
        geometry_source=library.resource(card, "geometry_source"),
    )
    return asdict(mesh)


def _run_data(library: ModelLibrary, card: ModelCard, inputs: Values, files: dict[str, Path]) -> Values:
    from furnace_sub1.temperature_data import load_temperature_table

    table = load_temperature_table(library.resource(card, "observations"))
    return {"apparent_flame_temperature_k": table.estimate(**inputs)}


def _run_evolution(library: ModelLibrary, card: ModelCard, inputs: Values, files: dict[str, Path]) -> Values:
    from furnace_sub1.evolution import ParticleCase, load_gas_profile, simulate_particle, write_trajectory

    mechanism_cards = [
        library.cards[model_id] for model_id in card["required_models"]
        if library.cards[model_id]["kind"] == "combustion_mechanism"
    ]
    if len(mechanism_cards) != 1:
        raise ValueError("颗粒演化模型需要声明一个可调用的燃烧机理")
    mechanism = load_mechanism(library.resource(mechanism_cards[0], "configuration"))
    particle_fields = ParticleCase.__dataclass_fields__.keys() - {"diameter_m"}
    particle = ParticleCase(
        diameter_m=inputs["particle_diameter_m"],
        **{name: inputs[name] for name in particle_fields},
    )
    trajectory = simulate_particle(
        shaft_height_m=inputs["shaft_height_m"],
        profile=load_gas_profile(library.resource(card, "gas_profile")),
        particle=particle,
        mechanism=mechanism,
        max_step_s=inputs["max_step_s"],
        max_time_s=inputs["max_time_s"],
    )
    write_trajectory(files["trajectory_csv"], trajectory)
    return {
        "exit_fes_conversion": float(trajectory.fes_conversion[-1]),
        "exit_particle_temperature_k": float(trajectory.particle_temperature_k[-1]),
        "residence_time_s": float(trajectory.time_s[-1]),
    }


_ADAPTERS = {
    "fes_oxidation": _run_mechanism,
    "flash_reaction_shaft_geometry": _run_geometry,
    "apparent_flame_temperature_interpolation": _run_data,
    "axial_particle_evolution": _run_evolution,
}
