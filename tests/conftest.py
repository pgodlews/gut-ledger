import pytest
from gut import config


@pytest.fixture(autouse=True)
def isolate_data_root(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "GUT_ROOT", tmp_path / "gut-root")
