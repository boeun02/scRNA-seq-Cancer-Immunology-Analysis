"""노트북에 임베딩된 출력 이미지를 재인코딩해 파일 크기를 줄인다.

GitHub은 .ipynb를 약 900px 폭으로 렌더링하고, 용량이 큰 노트북은
렌더링이 타임아웃으로 실패한다. 이 스크립트는 outputs의 image/png
base64만 교체하며, 셀의 source(코드·마크다운)와 execution_count는
건드리지 않는다. 분석 결과는 바뀌지 않는다.

주의: 노트북을 재실행하면 이미지가 원래 해상도로 돌아오므로,
Restart & Run All 이후에는 이 스크립트를 다시 실행해야 한다.

사용:
    python utils/compress_notebook_images.py nb1.ipynb nb2.ipynb
    python utils/compress_notebook_images.py nb.ipynb --max-width 900 --colors 256
"""
import argparse, base64, hashlib, io, json, shutil
from pathlib import Path
from PIL import Image

PNG_KEYS = ("image/png",)


def recompress(b64, max_width, colors):
    raw = base64.b64decode(b64)
    im = Image.open(io.BytesIO(raw))
    rgb = Image.new("RGB", im.size, (255, 255, 255))
    rgb.paste(im, mask=im.split()[-1] if im.mode == "RGBA" else None)
    if rgb.width > max_width:
        h = round(rgb.height * max_width / rgb.width)
        rgb = rgb.resize((max_width, h), Image.LANCZOS)
    pal = rgb.quantize(colors=colors, method=Image.Quantize.MEDIANCUT)
    q = rgb.quantize(palette=pal, dither=Image.Dither.FLOYDSTEINBERG)
    buf = io.BytesIO()
    q.save(buf, "PNG", optimize=True)
    out = buf.getvalue()
    if len(out) >= len(raw):          # 커지면 원본 유지
        return b64, 0
    return base64.b64encode(out).decode("ascii"), len(raw) - len(out)


def source_fingerprint(nb):
    """셀 source + execution_count 지문 — 변환 전후 비교용."""
    h = hashlib.sha256()
    for c in nb["cells"]:
        src = c["source"]
        h.update(("".join(src) if isinstance(src, list) else src).encode())
        h.update(str(c.get("execution_count")).encode())
    return h.hexdigest()


def process(path, max_width, colors, backup_dir):
    path = Path(path)
    nb = json.loads(path.read_text(encoding="utf-8"))
    before_fp = source_fingerprint(nb)
    before_cells = len(nb["cells"])
    before_outputs = sum(len(c.get("outputs", [])) for c in nb["cells"])

    if backup_dir:
        backup_dir = Path(backup_dir)
        backup_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, backup_dir / path.name)

    n_img = saved = 0
    for cell in nb["cells"]:
        for out in cell.get("outputs", []):
            data = out.get("data", {})
            for k in PNG_KEYS:
                if k not in data:
                    continue
                v = data[k]
                b64 = "".join(v) if isinstance(v, list) else v
                new, gain = recompress(b64.strip(), max_width, colors)
                data[k] = new
                n_img += 1
                saved += gain

    before_size = path.stat().st_size
    path.write_text(json.dumps(nb, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    after_size = path.stat().st_size

    nb2 = json.loads(path.read_text(encoding="utf-8"))
    assert source_fingerprint(nb2) == before_fp, "source가 변경됨"
    assert len(nb2["cells"]) == before_cells, "셀 수 불일치"
    assert sum(len(c.get("outputs", [])) for c in nb2["cells"]) == before_outputs, "출력 수 불일치"

    return dict(name=path.name, images=n_img,
                before=before_size / 1048576, after=after_size / 1048576)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("notebooks", nargs="+")
    ap.add_argument("--max-width", type=int, default=900)
    ap.add_argument("--colors", type=int, default=256)
    ap.add_argument("--backup-dir", default="bak/nb_original")
    a = ap.parse_args()
    print(f"설정: 최대폭 {a.max_width}px / {a.colors}색 / Floyd-Steinberg 디더\n")
    for nbp in a.notebooks:
        r = process(nbp, a.max_width, a.colors, a.backup_dir)
        print(f"{r['name']:45s} 이미지 {r['images']:3d}장  "
              f"{r['before']:6.1f} → {r['after']:5.1f} MB")
