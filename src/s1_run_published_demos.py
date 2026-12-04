"""Run the published demo notebooks (Zenodo / kaschube-lab Influence_mapping) and check them.

Copies the release to a temp dir, executes demos/fig4.ipynb and demos/fig5.ipynb,
saves the final figure of each to ../figures/s1_run_published_demos_<nb>.png, and
compares every cell's text output to the output stored in the released notebook
(warnings and paths ignored). Runtime ~5 min (fig4) + fig5 scan on 8 cores.

Environment: ../env/requirements-py312.txt (Python 3.12).
Usage: python s1_run_published_demos.py [fig4 fig5]
"""
import base64, json, re, shutil, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT / "vendor" / "influence_mapping"
FIGS = ROOT / "figures"
SKIP = re.compile(r"Warning|torch\.tensor|/Users/|/home/|/var/folders|/tmp/|cb = |cbar = |cmap = ")


def cell_text(cell):
    t = []
    for o in cell.get("outputs", []):
        if "text" in o:
            t.append("".join(o["text"]))
        elif "data" in o and "image/png" not in o["data"] and "text/plain" in o["data"]:
            t.append("".join(o["data"]["text/plain"]))
    return "\n".join(l for l in "\n".join(t).splitlines() if l.strip() and not SKIP.search(l))


def last_png(nb):
    png = None
    for c in nb["cells"]:
        for o in c.get("outputs", []):
            if "data" in o and "image/png" in o["data"]:
                png = o["data"]["image/png"]
    return base64.b64decode(png)


def main(names):
    FIGS.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        repo = Path(tmp) / "repo"
        shutil.copytree(REPO, repo)
        for name in names:
            nb_in = repo / "demos" / f"{name}.ipynb"
            subprocess.run([sys.executable, "-m", "jupyter", "nbconvert", "--to", "notebook", "--execute",
                            nb_in.name, "--output", f"{name}_run.ipynb",
                            "--ExecutePreprocessor.timeout=7200"], cwd=nb_in.parent, check=True)
            ref = json.loads(nb_in.read_text())
            new = json.loads((nb_in.parent / f"{name}_run.ipynb").read_text())
            out = FIGS / f"{Path(__file__).stem}_{name}.png"
            out.write_bytes(last_png(new))
            print(f"[{name}] saved {out}")
            codes = lambda nb: [c for c in nb["cells"] if c["cell_type"] == "code"]
            for i, (a, b) in enumerate(zip(codes(ref), codes(new))):
                ta, tb = cell_text(a), cell_text(b)
                if ta != tb:
                    print(f"[{name}] code cell {i} text differs\n  released: {ta[:300]!r}\n  rerun:    {tb[:300]!r}")
            print(f"[{name}] text comparison done")


if __name__ == "__main__":
    main(sys.argv[1:] or ["fig4", "fig5"])
