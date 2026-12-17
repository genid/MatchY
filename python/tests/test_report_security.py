"""Security checks for the PDF reports: user-supplied names must render as text.

Run from the python/ folder:  python -m pytest tests  (or: python tests/test_report_security.py)
"""
import sys
import tempfile
from datetime import timedelta
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from weasyprint.urls import URLFetcher  # noqa: E402

from pedigree_lr import reporting  # noqa: E402
from pedigree_lr.models import (  # noqa: E402
    Individual, Marker, MarkerSet, Pedigree, SimulationParameters, SimulationResult,
)

# Markup that would read a server file into the PDF if it were not escaped.
EVIL = '<link rel="attachment" href="file:///etc/hostname"><img src="file:///etc/hostname">'


def _result(results_path: Path) -> SimulationResult:
    markers = MarkerSet()
    markers.add_marker(Marker(name=EVIL, mutation_rate=0.01))
    pedigree = Pedigree(individuals=[Individual(id="1", name=EVIL, haplotype_class="known"),
                                     Individual(id="2", name="B")])
    params = SimulationParameters(two_step_mutation_factor=0.03, stability_window=10, model_validity_threshold=0.05,
                                  number_of_threads=1, simulation_name=EVIL, results_path=results_path, user_name=EVIL)
    zero, td = Decimal(0), timedelta(0)
    return SimulationResult(
        pedigree=pedigree, marker_set=markers, root_name="1", simulation_parameters=params,
        average_pedigree_probability=zero, extended_average_pedigree_probability=zero,
        inside_match_probability={1: zero}, outside_match_probability=zero,
        average_pedigree_needed_iterations=[0], extended_needed_iterations=[0],
        inside_needed_iterations=[0], outside_needed_iterations=[0],
        average_pedigree_model_pedigree_probabilities=[zero], extended_model_pedigree_probabilities=[zero],
        inside_model_probabilities=[zero], outside_model_probabilities=[zero],
        per_individual_probabilities={EVIL: Decimal("0.9"), "B": Decimal("0.1")},
        run_time_pedigree_probability=td, run_time_proposal_distribution=td,
        run_time_extended_average_pedigree_probability=td, run_time_outside_match_probability=td,
        total_run_time=td,
    )


def _render_all():
    """Run both report builders and return the HTML strings handed to WeasyPrint."""
    captured = []
    real_html = reporting.HTML

    def spy(**kwargs):
        captured.append(kwargs)
        return real_html(**kwargs)

    reporting.HTML = spy
    try:
        with tempfile.TemporaryDirectory() as tmp:
            result = _result(Path(tmp))
            reporting.create_html_pdf_report(result)
            reporting.create_trace_mode_report(result)
    finally:
        reporting.HTML = real_html
    return captured


def test_names_are_escaped_in_report_html():
    for call in _render_all():
        assert EVIL not in call["string"], "raw markup from a name reached WeasyPrint"
        assert "&lt;img src=" in call["string"]


def test_url_fetcher_serves_only_report_assets():
    """Raw markup (as if escaping failed) must not make WeasyPrint read other files; report assets still load."""
    fetched = []
    real_fetch = URLFetcher.fetch

    def recording_fetch(self, url, headers=None):
        fetched.append(url)
        return real_fetch(self, url, headers)

    URLFetcher.fetch = recording_fetch
    try:
        with tempfile.TemporaryDirectory() as tmp:
            plot = Path(tmp) / "plot.png"
            plot.write_bytes((Path(reporting.__file__).resolve().parent.parent / "assets" / "logo.png").read_bytes())
            html = f'{EVIL}<img src="{plot}"><img src="http://127.0.0.1:9/x.png">'
            reporting.HTML(string=html, base_url=".", url_fetcher=reporting.ReportURLFetcher([str(plot)])).write_pdf()
    finally:
        URLFetcher.fetch = real_fetch
    assert not any("hostname" in u or "127.0.0.1" in u for u in fetched), fetched
    assert any(u.endswith("plot.png") for u in fetched), "allowed plot image was not loaded"


def test_url_fetcher_rejects_file_urls_on_other_hosts():
    logo = Path(reporting.__file__).resolve().parent.parent / "assets" / "logo.png"
    fetcher = reporting.ReportURLFetcher([str(logo)])
    fetcher.fetch(logo.as_uri())
    try:
        fetcher.fetch(f"file://example.invalid{logo}")
    except ValueError as e:
        assert "Blocked resource" in str(e), e
    else:
        raise AssertionError("file URL with a remote host was accepted")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
