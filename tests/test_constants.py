"""The constants register (#137): every numeric setting of config.yaml has an origin, and the page is current."""

import pytest

pytest.importorskip("yaml")

from timegraft import constants  # noqa: E402


def test_every_numeric_setting_has_an_entry_and_the_page_is_current():
    config, entries, fixed = constants.load()
    assert constants.problems(config, entries) == []
    assert constants.PAGE.read_text() == constants.render(config, entries, fixed), \
        "docs/technical/constants.md is out of date: run python -m timegraft.constants"


def test_a_new_or_changed_setting_without_an_entry_fails():
    config, entries, _ = constants.load()
    added = {**config, "markers.coi.screening.new_threshold": 0.3}
    assert any("new_threshold: numeric setting without an entry" in p for p in constants.problems(added, entries))
    changed = {**config, "markers.coi.crown_age.rate": 0.02}
    assert any("crown_age.rate: value" in p for p in constants.problems(changed, entries))
    removed = {k: v for k, v in config.items() if k != "n_shards"}
    assert any("n_shards: entry for a setting that is not in config.yaml" in p
               for p in constants.problems(removed, entries))


def test_numeric_settings_skip_booleans_and_text():
    found = constants.numeric_settings({"a": {"b": 1, "c": True, "d": "x", "e": None, "f": 0.5}, "g": 2})
    assert found == {"a.b": 1, "a.f": 0.5, "g": 2}


def test_entries_use_the_vocabulary():
    _, entries, _ = constants.load()
    bad = {**entries, "n_shards": {**entries["n_shards"], "origin": "guess"}}
    assert any("origin 'guess'" in p for p in constants.problems({"n_shards": 4}, {"n_shards": bad["n_shards"]}))


def test_no_text_in_the_origins_is_cut_off_as_a_comment():
    # an unquoted " #" (an issue number) starts a YAML comment and silently shortens the text
    import re
    for n, line in enumerate(constants.ORIGINS.read_text().splitlines(), 1):
        assert not re.match(r'\s+(basis|next|since|where|name|value): [^"\'].* #', line), f"line {n}: quote it"


def test_a_value_changed_after_the_cutoff_and_restored_counts_as_after():
    assert constants.classify(0.9, 0.9, run_began_by_cutoff=True) == "before"
    assert constants.classify(0.9, 0.9, run_began_by_cutoff=False) == "after"  # changed, then restored
    assert constants.classify(0.9, 0.8, run_began_by_cutoff=False) == "after"
    assert constants.classify(0.9, None, run_began_by_cutoff=False) == "after"  # new since


def test_history_mismatches_give_a_nonzero_exit(monkeypatch):
    monkeypatch.setattr(constants, "history", lambda config, entries: ["n_shards: iberia 'after' in the register"])
    assert constants.main(["--history"]) == 1
    monkeypatch.setattr(constants, "history", lambda config, entries: [])
    assert constants.main(["--history"]) == 0
