"""The simulation name is user input: it must not move result files outside the results folder.

Run from the python/ folder:  python -m pytest tests  (or: python tests/test_safe_file_name.py)
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from pedigree_lr.config import load_config, safe_file_name  # noqa: E402


def test_safe_file_name():
    for name in ("../../etc/x", "/etc/x", "..\\x", "a\0b", "a\nb", "..", ""):
        safe = safe_file_name(name)
        assert safe and Path(safe).name == safe and not set(safe) & set("./\\\0\n"), (name, safe)
    assert safe_file_name("Zaak_12-é") == "Zaak_12-é"
    assert safe_file_name("../") == "simulation"


def test_config_keeps_results_inside_results_path():
    with tempfile.TemporaryDirectory() as tmp:
        results = Path(tmp).resolve() / "results"
        ini = Path(tmp) / "config.ini"
        ini.write_text(
            "[pedigree]\npath = p.tgf\nknown_haplotypes = h.json\nmarker_set = m.csv\nuser_name = u\n"
            "exclude_individuals =\ntwo_step_mutation_fraction = 0.03\nbatch_length = 10\n"
            "convergence_criterion = 0.05\nnumber_of_threads = 1\n"
            f"results_path = {results}\nsimulation_name = ../../escaped\n"
        )
        folder = load_config(ini).simulation_parameters.results_path
        assert folder.resolve().parent == results, folder


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
