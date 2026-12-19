"""노트북 출력에 찍힌 로컬 사용자명을 치환한다.

scanpy/anndata 등이 경고를 낼 때 라이브러리 파일의 절대경로를 함께
출력하므로, Windows 계정명이 노트북에 남는다. 이 스크립트는 출력
텍스트(text / text-* data / traceback / evalue)만 치환하며, 셀의
source와 execution_count는 건드리지 않는다.

주의: 노트북을 재실행하면 계정명이 다시 들어오므로,
Restart & Run All 이후에는 이 스크립트를 다시 실행해야 한다.

사용:
    python utils/anonymize_notebook_outputs.py --old 82108 --new USER nb.ipynb
"""
import argparse, hashlib, json
from pathlib import Path


def source_fingerprint(nb):
    h = hashlib.sha256()
    for c in nb["cells"]:
        src = c["source"]
        h.update(("".join(src) if isinstance(src, list) else src).encode())
        h.update(str(c.get("execution_count")).encode())
    return h.hexdigest()


def sub(value, old, new, counter):
    """문자열 또는 문자열 리스트 안의 old를 new로 치환."""
    if isinstance(value, str):
        counter[0] += value.count(old)
        return value.replace(old, new)
    if isinstance(value, list):
        return [sub(v, old, new, counter) for v in value]
    return value


def process(path, old, new):
    path = Path(path)
    nb = json.loads(path.read_text(encoding="utf-8"))
    fp = source_fingerprint(nb)
    n = [0]

    for cell in nb["cells"]:
        for out in cell.get("outputs", []):
            if "text" in out:
                out["text"] = sub(out["text"], old, new, n)
            if "traceback" in out:
                out["traceback"] = sub(out["traceback"], old, new, n)
            if "evalue" in out:
                out["evalue"] = sub(out["evalue"], old, new, n)
            for k, v in out.get("data", {}).items():
                if k.startswith("text"):
                    out["data"][k] = sub(v, old, new, n)

    if n[0]:
        path.write_text(json.dumps(nb, ensure_ascii=False, indent=1) + "\n",
                        encoding="utf-8")
        nb2 = json.loads(path.read_text(encoding="utf-8"))
        assert source_fingerprint(nb2) == fp, "source가 변경됨"
    return n[0]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("notebooks", nargs="+")
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", default="USER")
    a = ap.parse_args()
    total = 0
    for p in a.notebooks:
        c = process(p, a.old, a.new)
        total += c
        if c:
            print(f"{p:58s} {c:3d}건 치환")
    print(f"\n총 {total}건")
