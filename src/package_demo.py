"""Build a portable ZIP of the notebook, model cards, code and input resources."""

from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZIP_DEFLATED, ZipFile

from nbformat import read, writes

PROJECT = Path(__file__).resolve().parents[1]


def build_package(destination: Path) -> Path:
    files = [
        PROJECT / name for name in (
            "model_schema.json", "environment.yml",
            "README.md", "研究方法_第1项.md",
        )
    ]
    files.extend(path for path in (PROJECT / "assets").iterdir() if path.is_file())
    files.extend((PROJECT / "model_cards").glob("*.md"))
    files.extend((PROJECT / "src").glob("*.py"))
    files.extend((PROJECT / "src" / "furnace_sub1").glob("*.py"))
    destination.parent.mkdir(parents=True, exist_ok=True)

    with NamedTemporaryFile(prefix=".model-package-", suffix=".zip", dir=destination.parent, delete=False) as temp:
        staging = Path(temp.name)
    try:
        with ZipFile(staging, "w", compression=ZIP_DEFLATED) as archive:
            # The extracted notebook generates its own output paths and run records.
            notebook = read(PROJECT / "furnace_demo.ipynb", as_version=4)
            for cell in notebook.cells:
                if cell.cell_type == "code":
                    cell.outputs = []
                    cell.execution_count = None
                    cell.metadata.pop("execution", None)
            archive.writestr("furnace_demo.ipynb", writes(notebook))
            for path in sorted(files):
                archive.write(path, path.relative_to(PROJECT).as_posix())
        staging.replace(destination)
    finally:
        staging.unlink(missing_ok=True)
    return destination


if __name__ == "__main__":
    print(build_package(PROJECT / "outputs" / "furnace_model_package.zip"))
