"""Parallel range download for a large GEO supplementary file.

NCBI FTP throttles a single connection hard enough that a 533 MB file takes over
an hour. The server advertises Accept-Ranges: bytes, so the remainder is split
into N segments fetched concurrently and concatenated afterwards.

The partial file left by an interrupted single-connection curl is reused as the
prefix: whatever byte count it reached is a valid prefix of the resource, and
the segments cover exactly the bytes after it. A segment whose .part file is
already the expected size is skipped, so re-running resumes rather than restarts.

Usage: python scripts/dl_parallel.py <url> <outfile> [n_segments]
"""
import os
import sys
import threading
import time
import urllib.request

URL = sys.argv[1]
OUT = sys.argv[2]
NSEG = int(sys.argv[3]) if len(sys.argv) > 3 else 12

req = urllib.request.Request(URL, method="HEAD")
with urllib.request.urlopen(req, timeout=60) as r:
    TOTAL = int(r.headers["Content-Length"])
print("total %d bytes (%.0f MB)" % (TOTAL, TOTAL / 1048576))

have = os.path.getsize(OUT) if os.path.exists(OUT) else 0
if have > TOTAL:
    raise SystemExit("existing file larger than resource")
print("reusing prefix %d bytes (%.0f MB)" % (have, have / 1048576))

remain = TOTAL - have
seg = remain // NSEG
spans = []
for i in range(NSEG):
    a = have + i * seg
    b = TOTAL - 1 if i == NSEG - 1 else have + (i + 1) * seg - 1
    spans.append((i, a, b))

lock = threading.Lock()
done = [0] * NSEG
errs = []


def fetch(i, a, b):
    part = "%s.part%d" % (OUT, i)
    want = b - a + 1
    if os.path.exists(part) and os.path.getsize(part) == want:
        with lock:
            done[i] = want
        print("  seg %2d cached" % i)
        return
    for attempt in range(5):
        try:
            got = 0
            if os.path.exists(part):
                got = os.path.getsize(part)
                if got > want:
                    os.remove(part)
                    got = 0
            hdr = {"Range": "bytes=%d-%d" % (a + got, b)}
            with urllib.request.urlopen(
                    urllib.request.Request(URL, headers=hdr), timeout=180) as r:
                mode = "ab" if got else "wb"
                with open(part, mode) as fh:
                    while True:
                        chunk = r.read(1 << 18)
                        if not chunk:
                            break
                        fh.write(chunk)
                        with lock:
                            done[i] += len(chunk)
            if os.path.getsize(part) == want:
                print("  seg %2d ok  %.0f MB" % (i, want / 1048576))
                return
        except Exception as e:                      # noqa: BLE001
            print("  seg %2d retry %d: %s" % (i, attempt + 1, e))
            time.sleep(2 + 2 * attempt)
    errs.append(i)


t0 = time.time()
ths = [threading.Thread(target=fetch, args=s) for s in spans]
for t in ths:
    t.start()
while any(t.is_alive() for t in ths):
    time.sleep(5)
    with lock:
        pct = 100.0 * (have + sum(done)) / TOTAL
    print("  %.1f%%  (%.0f MB / %.0f MB, %.0fs)"
          % (pct, (have + sum(done)) / 1048576, TOTAL / 1048576, time.time() - t0))
for t in ths:
    t.join()

if errs:
    raise SystemExit("segments failed: %s" % errs)

with open(OUT, "ab") as out:
    for i, a, b in spans:
        part = "%s.part%d" % (OUT, i)
        with open(part, "rb") as fh:
            while True:
                chunk = fh.read(1 << 22)
                if not chunk:
                    break
                out.write(chunk)
        os.remove(part)
size = os.path.getsize(OUT)
print("assembled %d bytes (%.0f MB) in %.0fs" % (size, size / 1048576,
                                                 time.time() - t0))
assert size == TOTAL, (size, TOTAL)
