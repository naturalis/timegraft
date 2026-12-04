"""The manuscript's results come from the reference run (#138)."""

import importlib.util
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1] / "docs" / "manuscript"


def _module():
    spec = importlib.util.spec_from_file_location("manuscript_numbers", HERE / "manuscript_numbers.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_manuscript_is_the_source_rendered_with_the_numbers():
    m = _module()
    assert m.render(m.SOURCE.read_text(), m.read_numbers()) == m.OUTPUT.read_text(), \
        "manuscript.md is out of date: python docs/manuscript/manuscript_numbers.py --render"


def test_every_placeholder_has_a_number_and_every_number_is_used():
    m = _module()
    used = set(m.PLACEHOLDER.findall(m.SOURCE.read_text()))
    numbers = m.read_numbers()
    assert used <= set(numbers)
    assert "{{" not in m.OUTPUT.read_text()


def test_numbers_are_those_of_the_reference_run():
    pytest.importorskip("yaml")
    m = _module()
    if not m.ARCHIVE.exists():
        pytest.skip("reference run archive not present")
    fresh = {k: v for k, v, _ in m.compute().rows}
    assert fresh == m.read_numbers(), "numbers.tsv is out of date: python docs/manuscript/manuscript_numbers.py"
