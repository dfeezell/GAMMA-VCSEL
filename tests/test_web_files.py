"""The browser engine loads the package file by file (web/app.js PY_FILES): every module that
another engine module imports must be in that list, or the live site fails where the tests pass."""
import os, re

ROOT = os.path.join(os.path.dirname(__file__), "..")


def test_every_imported_module_is_loaded_in_the_browser():
    src = open(os.path.join(ROOT, "web", "app.js"), encoding="utf-8").read()
    listed = set(re.findall(r'"(\w+\.py)"', src[src.index("PY_FILES"):src.index("];", src.index("PY_FILES"))]))
    pkg = os.path.join(ROOT, "vcsel_sim")
    needed = set()
    for f in os.listdir(pkg):
        if f.endswith(".py") and f in listed:
            text = open(os.path.join(pkg, f), encoding="utf-8").read()
            for m in re.findall(r"from \.(\w+) import|from \. import (\w+)|import vcsel_sim\.(\w+)|from vcsel_sim(?:\.(\w+))? import (\w+)", text):
                for name in m:
                    if name and os.path.exists(os.path.join(pkg, name + ".py")):
                        needed.add(name + ".py")
    assert needed <= listed, f"missing from PY_FILES in web/app.js: {sorted(needed - listed)}"
