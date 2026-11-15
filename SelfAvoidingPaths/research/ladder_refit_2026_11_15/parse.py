"""Per-run phase timings from a --crt --mitm [--ladder] campaign's stderr (progress lines carry the campaign clock)."""
import re, sys

UPD = re.compile(r"update\s+(\d+)/(\d+).*t=\s*([\d.]+)s")
RUN = re.compile(r"(run (\d+)|verify): counting mod")
LOAD = re.compile(r"ladder load row (\d+): ([\d.]+)s")
BUILD = re.compile(r"rung (\d+) ready \((\d+) digits.*built in ([\d.]+)s")
WAIT = re.compile(r"waited ([\d.]+)s")
COLS = 21


def parse(path):
    raw = open(path, encoding="utf-8", errors="replace").read().replace("\r", "\n").split("\n")
    runs, cur, pending_build = [], None, 0.0
    for ln in raw:
        m = RUN.search(ln)
        if m:
            cur = dict(name=m.group(2) or "v", upd=[], load=0.0, loadrow=0, build=pending_build, wait=0.0)
            pending_build = 0.0
            runs.append(cur)
            continue
        m = BUILD.search(ln)
        if m:
            pending_build += float(m.group(3))
            continue
        if cur is None:
            continue
        m = LOAD.search(ln)
        if m:
            cur["loadrow"], cur["load"] = int(m.group(1)), float(m.group(2))
            continue
        m = WAIT.search(ln)
        if m:
            cur["wait"] = float(m.group(1))
            continue
        m = UPD.search(ln)
        if m:
            cur["upd"].append((int(m.group(1)), int(m.group(2)), float(m.group(3))))
    return runs


def rows_of(run):
    """{row index (1-based, row finished): seconds} from the progress clock; None rows if unresolved."""
    u = run["upd"]
    out = {}
    if not u:
        return out
    t_at = {}
    for d, tot, t in u:
        t_at.setdefault(d, t)
    first_done = u[0][0]
    start_row = (first_done - 1) // COLS + 1          # sweep rows are numbered from 1 (row 0 is closed form)
    last_row = u[-1][1] // COLS
    for r in range(start_row, last_row + 1):
        a, b = (r - 1) * COLS, r * COLS
        if a in t_at and b in t_at:
            out[r] = t_at[b] - t_at[a]
    return out


def report(path):
    runs = parse(path)
    print(f"== {path}")
    prev_end = 0.0
    tab = []
    for i, r in enumerate(runs):
        u = r["upd"]
        if u:
            t0, t1 = u[0][2], u[-1][2]
            gap = t0 - prev_end           # previous join (+dump tail) + build + load + first update
            rw = rows_of(r)
            tab.append((r, gap, t1 - t0, rw))
            prev_end = t1
        else:
            tab.append((r, None, None, {}))
    for r, gap, sw, rw in tab:
        rws = " ".join(f"{k}:{v:.1f}" for k, v in sorted(rw.items()))
        print(f" run {r['name']:>2} loadrow {r['loadrow']:2d} load {r['load']:5.1f} build {r['build']:6.1f} wait {r['wait']:3.1f} "
              f"gap {gap if gap is None else round(gap,1)!s:>7} sweep {sw if sw is None else round(sw,1)!s:>7}  rows {rws}")
    return tab


if __name__ == "__main__":
    for p in sys.argv[1:]:
        report(p)
