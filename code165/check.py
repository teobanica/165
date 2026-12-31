"""Run every check and compare its output with the adjacent records."""
from pathlib import Path
import os
import subprocess
import sys

tests = ['moments5', 'walk', 'blocks', 'precision', 'prefix', 'turns', 'choice', 'reflections', 'ranks']
if __name__ == "__main__":
    folder = Path(__file__).resolve().parent
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    env.pop("PYTHONOPTIMIZE", None)
    for name in tests:
        actual = subprocess.check_output(
            [sys.executable, "-B", str(folder / (name + ".py"))],
            cwd=folder, env=env, text=True)
        reference = (folder / (name + ".txt")).read_text(encoding="utf-8")
        if actual.split() != reference.split():
            raise ValueError(f"{name} disagrees with the archived output.")
        print("MATCH", name, flush=True)
    print(f"PASS on {len(tests)} programs.")
