#!/usr/bin/env python3
print('use lxplus hehe')
import json
import subprocess
import sys
from urllib.parse import quote

import requests

# ------------- configure these -------------
XSDB_BASE = "https://xsecdb-xsdb-official.app.cern.ch"
COOKIE_JAR = "xsdb.cookie"

# You may need to adjust this path once you know the instance’s API.
# Common patterns historically have included paths like /xsdb/search/... (older docs)
# so we keep it configurable and obvious.
XSDB_SEARCH_URL = XSDB_BASE + "/xsdb/search?query={q}"   # <-- adjust if needed
# -------------------------------------------

def run(cmd):
    p = subprocess.run(cmd, text=True, capture_output=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr.strip())
    return p.stdout

def ensure_cookie():
    # Only runs if cookie file missing/empty
    try:
        with open(COOKIE_JAR, "r") as f:
            if f.read().strip():
                return
    except FileNotFoundError:
        pass
    run(["cern-get-sso-cookie", "-u", XSDB_BASE + "/", "-o", COOKIE_JAR, "--krb"])

def das_nevents(dataset: str) -> int:
    out = run(["dasgoclient", "-query", f"summary dataset={dataset}", "-json"])
    j = json.loads(out)
    return int(j[0]["summary"][0]["nevents"])

def primary_name(dataset: str) -> str:
    return dataset.strip("/").split("/")[0]

def xsdb_lookup(primary: str) -> dict:
    ensure_cookie()
    url = XSDB_SEARCH_URL.format(q=quote(primary, safe=""))
    r = requests.get(url, timeout=60, cookies=requests.utils.cookiejar_from_dict({}))
    # requests doesn’t automatically read Netscape cookie jars; simplest is to use curl
    # unless you want to parse the cookie jar. So: call curl and parse JSON.
    txt = run(["curl", "-sSL", "-b", COOKIE_JAR, url])
    return json.loads(txt)

def pick_best_entry(payload: dict) -> dict:
    """
    XSDB search often returns multiple matches/versions.
    You’ll want to inspect payload once and tailor this.
    For now, return payload as-is and let the user print it.
    """
    return payload

def main():
    datasets = [l.strip() for l in sys.stdin if l.strip() and not l.startswith("#")]
    if not datasets:
        print("Usage: cat datasets.txt | python3 xsdb_xsec_lumi.py", file=sys.stderr)
        sys.exit(2)

    for ds in datasets:
        prim = primary_name(ds)
        nevt = das_nevents(ds)

        payload = xsdb_lookup(prim)
        entry = pick_best_entry(payload)

        # TODO: adjust these keys to what your XSDB payload contains
        xsec = entry.get("cross_section_pb") or entry.get("xsec") or entry.get("cross_section")
        feff = entry.get("filter_efficiency", 1.0)
        kfac = entry.get("k_factor", 1.0)

        lumi_pb = None
        if xsec:
            lumi_pb = nevt / (float(xsec) * float(feff) * float(kfac))

        print("\n==>", ds)
        print("  primary:", prim)
        print("  nevents:", nevt)
        print("  xsdb raw (first 500 chars):", json.dumps(payload)[:500])
        print("  xsec_pb:", xsec, " feff:", feff, " kfac:", kfac)
        print("  equiv_lumi_pb-1:", lumi_pb, " equiv_lumi_fb-1:", (lumi_pb/1000.0 if lumi_pb else None))

if __name__ == "__main__":
    main()

