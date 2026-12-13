"""Run the existing Rayleigh trial on the 8x8 or 4x4 spatial slice."""
from pathlib import Path
import runpy
import sys


sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CODE = ROOT / "su2-trc4" / "code"


if __name__ == "__main__":
    if "--side4" in sys.argv:
        sys.argv.remove("--side4")
        sys.path[:0] = [str(CODE), str(ROOT / "su2-beta")]
        path = CODE / "double8.py"
        source = path.read_text()
        assert source.count("SIDE = 8\n") == 1
        source = source.replace("SIDE = 8\n", "SIDE = 4\n")
        exec(compile(source,str(path),"exec"), dict(__file__=str(path),__name__="__main__"))
    else:
        source = ROOT / "su2-L4beta" / "rayleigh.py"
        if not source.exists():
            source = HERE / "rayleigh_source.py"
        runpy.run_path(str(source),run_name="__main__")
