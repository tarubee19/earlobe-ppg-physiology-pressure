#!/bin/bash
# Auricle Phase 0, stage A: download the dataset (headers + signals) to the Colab VM, copy metadata to Drive.
set -e
R=/content/drive/MyDrive/pressure_aware_ppg
A=/content/auricle; mkdir -p $A $R/auricle/meta
pip -q install wfdb >/dev/null 2>&1 || true
nproc; df -h /content | tail -1
python - <<'PY'
import urllib.request, concurrent.futures as cf, os, time, hashlib
base="https://physionet.org/files/auricle/1.0.1/"
A="/content/auricle"
def get(rel, tries=4):
    dst=os.path.join(A,rel); os.makedirs(os.path.dirname(dst),exist_ok=True)
    if os.path.exists(dst) and os.path.getsize(dst)>0: return rel, os.path.getsize(dst), "cached"
    for k in range(tries):
        try:
            urllib.request.urlretrieve(base+rel, dst+".part"); os.replace(dst+".part",dst); return rel, os.path.getsize(dst), "ok"
        except Exception as e:
            err=str(e); time.sleep(3*(k+1))
    return rel, 0, "FAIL "+err
for f in ["RECORDS","SHA256SUMS.txt","demographics.csv","activity_labels.csv","sensor_coordinates.csv","LICENSE.txt"]:
    print(get(f))
recs=[l.strip().rstrip("/") for l in open(f"{A}/RECORDS") if l.strip()]
print(len(recs),"records; first",recs[:3])
t=time.time()
def paths(r):
    parts=r.split("/")
    if len(parts)>1 and parts[-1]==parts[-2]: d="/".join(parts[:-1])
    else: d=r
    n=d.split("/")[-1]
    return f"{d}/{n}.hea", f"{d}/{n}.dat"
allf=[l.split(None,1)[1].strip() for l in open(f"{A}/SHA256SUMS.txt") if l.strip()]
hea=sorted(f for f in allf if f.endswith(".hea")); dat=sorted(f for f in allf if f.endswith(".dat"))
print(len(hea),"hea",len(dat),"dat in SHA256SUMS; e.g.",hea[:2])
with cf.ThreadPoolExecutor(16) as ex: res=list(ex.map(get,hea))
print("headers ok", sum(1 for x in res if not x[2].startswith("FAIL")), [x for x in res if x[2].startswith("FAIL")][:3])
with cf.ThreadPoolExecutor(12) as ex: res=list(ex.map(get,dat))
fails=[x for x in res if x[2].startswith("FAIL")]
print("dat files", len(res)-len(fails), "failed", fails[:5], "GB", round(sum(x[1] for x in res)/1e9,2), "min", round((time.time()-t)/60,1))
# sha256 verification against SHA256SUMS.txt
sums={}
for l in open(f"{A}/SHA256SUMS.txt"):
    h,f=l.split(None,1); sums[f.strip()]=h
bad=[]
def chk(rel):
    p=os.path.join(A,rel)
    if rel not in sums or not os.path.exists(p): return rel,"nosum"
    h=hashlib.sha256()
    with open(p,"rb") as fh:
        for b in iter(lambda: fh.read(1<<22), b""): h.update(b)
    return rel, "ok" if h.hexdigest()==sums[rel] else "MISMATCH"
with cf.ThreadPoolExecutor(4) as ex: v=list(ex.map(chk, hea+dat))
print("sha256:", {s: sum(1 for _,x in v if x==s) for s in ("ok","MISMATCH","nosum")}, [r for r,x in v if x!="ok"][:5])
PY
cp $A/RECORDS $A/*.csv $A/SHA256SUMS.txt $R/auricle/meta/ 2>/dev/null || true
mkdir -p $R/auricle/meta/headers && find $A -name "*.hea" -exec cp {} $R/auricle/meta/headers/ \;
echo "=== example header"; cat $(find $A -name "NCC_1_1.hea" | head -1)
echo "=== activity_labels"; cat $A/activity_labels.csv
echo "=== demographics head"; head -5 $A/demographics.csv
du -sh $A; date
