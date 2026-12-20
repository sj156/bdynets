"""Keep the historical Divvy rolling command available."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    run_path(str(Path(__file__).resolve().parent / "legacy-rolling" / "run.py"), run_name="__main__")
