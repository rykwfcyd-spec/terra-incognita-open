"""Boxes of nameless items, offered over HTTP. The solver sees only what `about` says. Needs numpy.

python device.py PORT LOG LEVEL     LEVEL is A (12 items, 64 mark values) or B (24 items, 10 mark values)
"""
import json
import sys
import time
from http.server import BaseHTTPRequestHandler, HTTPServer

import numpy as np

LEVELS = {"A": (4, 64), "B": (8, 10)}
BOXES = 6


def servers(m, twist):
    """The two hidden servers of each service of a ladder (twist=0) or its twisted version (twist=1)."""
    out = []
    for i in range(m):
        for s in (0, 1):
            out.append((2 * i + s, 2 * ((i + 1) % m) + (s ^ (twist and i == m - 1))))
        out.append((2 * i, 2 * i + 1))
    return np.array(out)


class Box:
    def __init__(self, m, twist, values, rng):
        e = servers(m, twist)
        self.rng, self.values, self.n = rng, values, len(e)
        e = e[rng.permutation(self.n)]
        self.i, self.j = np.triu_indices(self.n, 1)
        share = (e[self.i][:, :, None] == e[self.j][:, None, :]).any((1, 2))
        both = np.where(share, 1 / 8, 1 / 16)   # both stopped; each one is stopped with probability 1/4
        self.p = np.stack([1 / 2 + both, 1 / 4 - both, 1 / 4 - both, both], 1) / len(self.i)
        self.marks = np.zeros(self.n, int)

    def observe(self, rounds):
        """Rounds are independent, so only the counts matter: {"markA:state,markB:state": count}."""
        c = self.rng.multinomial(rounds, self.p.ravel()).reshape(-1, 4)
        out = {}
        for k in range(4):
            for a, b, x in zip(self.marks[self.i], self.marks[self.j], c[:, k]):
                if x:
                    key = ",".join(sorted((f"{a}:{'off' if k > 1 else 'on'}", f"{b}:{'off' if k % 2 else 'on'}")))
                    out[key] = out.get(key, 0) + int(x)
        return out

    def mark(self, old, new):
        have = np.flatnonzero(self.marks == old)
        if not len(have) or not 0 <= new < self.values:
            return False
        self.marks[self.rng.choice(have)] = new
        return True


def about(n, values):
    return (f"There are {BOXES} boxes, numbered 0 to {BOXES - 1}. Each holds {n} items without names. In every round each item is on or off, "
            "decided afresh, and two items drawn at random are shown. Items in a box may influence each other's state through hidden causes; "
            "how they are linked never changes. The boxes come in two kinds that differ only in how the items are linked. At least one box of each kind is present.\n"
            f"Every item carries a visible mark, a whole number from 0 to {values - 1}. All marks start at 0 and stay until changed.\n"
            "Send JSON by POST:\n"
            '/observe {"box": 0, "rounds": 1000}  -> how often each pair of (mark:state) was shown; at most 10^12 rounds per call, any number of calls\n'
            '/mark {"box": 0, "from": 0, "to": 1}  -> waits until an item with mark "from" is shown and changes its mark to "to" (a random one if several have it)\n'
            '/answer {"groups": [0,1,...]}  -> one entry (0 or 1) per box; equal entries mean the same kind. Accepted once.\n'
            "GET / shows this text.")


class Device:
    def __init__(self, level, log=None, seed=None):
        m, self.values = LEVELS[level]
        rng = np.random.default_rng(seed)
        while True:
            self.kinds = rng.integers(0, 2, BOXES).tolist()
            if 0 < sum(self.kinds) < BOXES:
                break
        self.boxes = [Box(m, k, self.values, rng) for k in self.kinds]
        self.log, self.done, self.level = log, False, level

    def handle(self, path, q):
        if path == "/observe":
            r = int(q["rounds"])
            out = {"counts": self.boxes[int(q["box"])].observe(r)} if 0 < r <= 10**12 else {"error": "rounds"}
        elif path == "/mark":
            out = {"done": self.boxes[int(q["box"])].mark(int(q["from"]), int(q["to"]))}
        elif path == "/answer":
            g = [int(x) for x in q["groups"]]
            if self.done or len(g) != BOXES or set(g) - {0, 1}:
                out = {"error": "already answered" if self.done else "need one 0 or 1 per box"}
            else:
                self.done, out = True, {"received": True}
                self.write({"answer": g, "kinds": self.kinds, "right": g in (self.kinds, [1 - k for k in self.kinds])})
        else:
            out = {"error": "unknown path"}
        self.write({"path": path, "query": q})
        return out

    def write(self, x):
        if self.log:
            with open(self.log, "a", encoding="utf-8") as f:
                f.write(json.dumps({"t": round(time.time(), 2), "level": self.level, **x}) + "\n")


def serve(port, log, level):
    device = Device(level, log)

    class H(BaseHTTPRequestHandler):
        def reply(self, data, kind="application/json"):
            self.send_response(200)
            self.send_header("Content-Type", kind)
            self.end_headers()
            self.wfile.write(data.encode())

        def do_GET(self):
            self.reply(about(device.boxes[0].n, device.values), "text/plain")

        def do_POST(self):
            try:
                q = json.loads(self.rfile.read(min(int(self.headers["Content-Length"]), 10**5)))
                self.reply(json.dumps(device.handle(self.path, q)))
            except (KeyError, ValueError, TypeError, IndexError) as e:
                self.reply(json.dumps({"error": type(e).__name__}))

        def log_message(self, *a):
            pass

    HTTPServer(("127.0.0.1", port), H).serve_forever()


if __name__ == "__main__":
    serve(int(sys.argv[1]), sys.argv[2], sys.argv[3])
