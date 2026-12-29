"""What USAGE.md shows has to run."""

import re
from pathlib import Path


def test_the_python_in_usage(tmp_path, monkeypatch, capsys):
    text = (Path(__file__).parents[1] / "USAGE.md").read_text()
    monkeypatch.chdir(tmp_path)
    names: dict = {}
    for block in re.findall(r"```python\n(.*?)```", text, re.DOTALL):
        exec(compile(block, "USAGE.md", "exec"), names)  # noqa: S102
    assert names["definitions"] == ["4fa3e0=4.4"]
    assert abs(names["same"].solve().z0 / names["r"].z0 - 1) < 1e-4
    assert capsys.readouterr().out
