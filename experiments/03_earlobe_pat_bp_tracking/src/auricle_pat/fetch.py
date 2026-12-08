"""Download only the requested Auricle records (header + signal) from PhysioNet, verifying SHA-256. Resumable."""
import argparse, concurrent.futures as cf, hashlib, os, time, urllib.request

BASE = "https://physionet.org/files/auricle/1.0.1/"


def get(rel, dst_root, tries=4):
    dst = os.path.join(dst_root, rel); os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(dst) and os.path.getsize(dst) > 0:
        return rel, "cached"
    err = ""
    for k in range(tries):
        try:
            urllib.request.urlretrieve(BASE + rel, dst + ".part"); os.replace(dst + ".part", dst); return rel, "ok"
        except Exception as e:
            err = str(e); time.sleep(3 * (k + 1))
    return rel, "FAIL " + err


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--records", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    print(get("SHA256SUMS.txt", a.out))
    sums = {}
    for l in open(os.path.join(a.out, "SHA256SUMS.txt")):
        if l.strip():
            h, f = l.split(None, 1); sums[f.strip()] = h
    recs = [l.strip() for l in open(a.records) if l.strip()]
    files = [f for f in sums if os.path.basename(f).rsplit(".", 1)[0] in set(recs) and f.endswith((".hea", ".dat"))]
    print(len(recs), "records requested;", len(files), "files to fetch"); t = time.time()
    with cf.ThreadPoolExecutor(12) as ex:
        res = list(ex.map(lambda f: get(f, a.out), files))
    bad = [r for r in res if r[1].startswith("FAIL")]
    with cf.ThreadPoolExecutor(4) as ex:
        chk = list(ex.map(lambda f: (f, sha(os.path.join(a.out, f)) == sums[f]) if os.path.exists(os.path.join(a.out, f)) else (f, False), files))
    mism = [f for f, ok in chk if not ok]
    print(f"fetched in {(time.time() - t) / 60:.1f} min; failed {len(bad)}; sha256 mismatches {len(mism)}", mism[:3], bad[:3])
    if bad or mism:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
