"""Demonstrate failure on altered copies only. Requires a writable temporary directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2
import subprocess, sys
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
src=Path(__file__).resolve().parents[1]
with TemporaryDirectory() as tmp:
    dest=Path(tmp)
    paths=[Path("verify.py"),Path("EXPECTED.txt"),Path("checks/printed.py")]
    paths.extend(p.relative_to(src) for p in (src/"src").glob("*.tex"))
    for f in paths:
        (dest/f).parent.mkdir(exist_ok=True,parents=True)
        copy2(src/f,dest/f)
    def run(options,expected):
        p=subprocess.run([sys.executable,"-B",*options],cwd=dest,capture_output=True,text=True)
        if expected:
            assert p.returncode!=0 and expected in p.stderr,(options,p.stderr)
        else:
            assert p.returncode==0,(options,p.stderr)
    run(["checks/printed.py"],None)
    run(["-O","verify.py"],"Assertions must be enabled")
    print("Rejected disabled assertions.")
    def change(f,before,after,program):
        p=dest/f
        original=p.read_text()
        assert original.count(before)==1
        p.write_text(original.replace(before,after))
        run([program],"AssertionError")
        p.write_text(original)
        print("Rejected alteration to",f)
    change("verify.py","-220889656]","220889656]","verify.py")
    change("src/coefficients.tex","6179131626","6179131627","checks/printed.py")
    change("src/appendix.tex","0.081771","0.081770","checks/printed.py")
    change("src/closure.tex","7372000000","7372000001","checks/printed.py")
    change("EXPECTED.txt","Bernstein leaves 1987","Bernstein leaves 1986","checks/printed.py")
    run(["checks/printed.py"],None)
print("PASS | 6/6 negative controls")
