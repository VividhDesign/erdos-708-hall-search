"""usage (from code/): python3 compare_fast.py ../results
Compare the C pair mode (results/pair_hall_fast.txt) with the Python program (results/pair_hall.txt
for t <= 54, results/pair_hall_t55.txt ... t66.txt) in every field of the summary line except the time,
and the clique lines too where both print one."""
import os, re, sys
res = sys.argv[1]

def lines(path):
    out, cur = {}, None
    for l in open(path):
        m = re.match(r"t=\s*(\d+)\s", l)
        if m:
            cur = int(m.group(1))
            out[cur] = [re.sub(r"\s*\[[\d.]+s\]\s*$", "", l.rstrip("\n"))]
        elif cur is not None and l.strip():
            out[cur].append(l.rstrip("\n"))
    return out

py = lines(os.path.join(res, "pair_hall.txt"))
for t in range(55, 67):
    py.update(lines(os.path.join(res, f"pair_hall_t{t}.txt")))
fast = lines(os.path.join(res, "pair_hall_fast.txt"))
ts = sorted(py)
assert ts == list(range(2, 67)), ts
same_head = all(py[t][0] == fast[t][0] for t in ts)
bad = [t for t in ts if py[t][0] != fast[t][0]]
extra_py = [t for t in ts if len(py[t]) > 1]
extra_fast = [t for t in ts if len(fast[t]) > 1]
print(f"t = 2..66: summary lines (every field but the time) identical: {same_head}; differing t: {bad}; "
      f"t with extra lines: Python {extra_py}, C {extra_fast}")
