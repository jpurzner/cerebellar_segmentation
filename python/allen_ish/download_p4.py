"""
Download full-resolution cerebellum crops of P4 ISH series (and the Nissl series of the same
brains) from the Allen Developing Mouse Brain Atlas.

    python download_p4.py                       # the pilot marker panel (markers.py)
    python download_p4.py --genes Atoh1 Pax6    # chosen genes
    python download_p4.py --all-genes           # every P4 sagittal ISH series (tens of GB)

Each brain was cut into 8 interleaved series (1 Nissl + 7 genes), one 20 um section in every 8,
so a gene series is ~17-20 sections 160 um apart from the lateral hemisphere to the midline, and
every ISH section has a Nissl section of the same brain 20-80 um away.

For every section the cerebellum is found by mapping a pixel grid into P4 reference space with the
section's own Allen alignment (allen_api.SectionTransform) and looking up the P4 annotation's
cerebellum candidate labels; the crop is that region plus a 300 um margin.

Output (under --out):
    meta/                          cached API records, the P4 annotation volume
    crops/<specimen>/<gene>_<ds>/s<NNN>_<image id>.jpg
    manifest.json, manifest.tsv    one row per crop (geometry, midline distance, gene, file)
    qc/<gene>_<ds>.jpg             contact sheet of each series' crops
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from PIL import Image, ImageDraw

sys.path.insert(0, str(Path(__file__).resolve().parent))
import allen_api as aa  # noqa: E402
from markers import MARKERS  # noqa: E402

DEFAULT_OUT = Path.home() / "Dropbox/Q_research/py_projects/cerebellar_allen_p4"


def select_series(rows: list[dict], genes: list[str] | None, with_nissl: bool) -> list[dict]:
    sag = [r for r in rows if r["plane_of_section"]["name"] == "sagittal"]
    if genes is None:
        ish = [r for r in sag if aa.treatment(r) == "ISH"]
    else:
        want = set(genes)
        ish = [r for r in sag if aa.treatment(r) == "ISH" and any(g["acronym"] in want for g in r["genes"])]
        missing = want - {g["acronym"] for r in ish for g in r["genes"]}
        if missing:
            print(f"no P4 sagittal ISH series for: {', '.join(sorted(missing))}")
    chosen = list(ish)
    if with_nissl:
        specimens = {r["specimen_id"] for r in ish}
        chosen += [r for r in sag if aa.treatment(r) == "NISSL" and r["specimen_id"] in specimens]
    return chosen


def qc_sheet(rows: list[dict], out: Path, path: Path, tile: int = 260):
    rows = sorted(rows, key=lambda r: r["section_number"])
    S = Image.new("RGB", (tile * min(len(rows), 10), (tile + 16) * ((len(rows) + 9) // 10)), "white")
    d = ImageDraw.Draw(S)
    for k, r in enumerate(rows):
        im = Image.open(out / r["file"]).convert("RGB")
        im.thumbnail((tile, tile))
        x, y = (k % 10) * tile, (k // 10) * (tile + 16)
        S.paste(im, (x, y + 16))
        d.text((x + 2, y + 2), f"s{r['section_number']} {r['from_midline_um']:.0f}um", fill="black")
    path.parent.mkdir(parents=True, exist_ok=True)
    S.save(path, quality=85)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--genes", nargs="+", help="gene symbols (default: markers.py panel)")
    g.add_argument("--all-genes", action="store_true", help="every P4 sagittal ISH series")
    ap.add_argument("--no-nissl", action="store_true", help="skip the Nissl series of the same brains")
    ap.add_argument("--quality", type=int, default=90, help="JPEG quality requested from the API (default 90)")
    ap.add_argument("--downsample", type=int, default=0, help="0 = full resolution, 0.99 um/px")
    ap.add_argument("--max-from-midline", type=float, default=None, help="only sections within this many um of the midline")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    out, meta = args.out, args.out / "meta"
    genes = None if args.all_genes else (args.genes or list(MARKERS))
    rows = aa.p4_datasets(meta / "p4_datasets.json")
    series = select_series(rows, genes, not args.no_nissl)
    print(f"{len(series)} series ({sum(aa.treatment(s) == 'ISH' for s in series)} ISH, "
          f"{sum(aa.treatment(s) == 'NISSL' for s in series)} Nissl) -> {out}", flush=True)

    ann = aa.P4Annotation(meta)
    jobs = []
    for s in series:
        d = aa.dataset_sections(s["id"], meta)
        gene = aa.gene_symbol(s)
        for si in d["section_images"]:
            box = aa.cerebellum_box(d, si, ann)
            if box is None:
                continue
            if args.max_from_midline is not None and box["from_midline_um"] > args.max_from_midline:
                continue
            rel = Path("crops") / str(s["specimen_id"]) / f"{gene}_{s['id']}" / f"s{si['section_number']:03d}_{si['id']}.jpg"
            jobs.append(dict(gene=gene, treatment=aa.treatment(s), expected=MARKERS.get(gene, ""),
                             dataset_id=s["id"], specimen_id=s["specimen_id"], section_number=si["section_number"],
                             section_image_id=si["id"], resolution_um=si["resolution"] * 2 ** args.downsample,
                             downsample=args.downsample, quality=args.quality,
                             slide_x=si["x"], slide_y=si["y"], **box, file=str(rel), _si=si))
    print(f"{len(jobs)} cerebellum crops to fetch", flush=True)

    done = [0]

    def run(j):
        p = out / j["file"]
        if not p.exists():
            p.parent.mkdir(parents=True, exist_ok=True)
            data = aa.download_crop(j["_si"], j, args.downsample, args.quality)
            tmp = p.with_suffix(".part")
            tmp.write_bytes(data)
            tmp.rename(p)
        j["bytes"] = p.stat().st_size
        done[0] += 1
        if done[0] % 25 == 0:
            print(f"  {done[0]}/{len(jobs)}", flush=True)

    failed = []
    with ThreadPoolExecutor(args.threads) as ex:
        for j, f in zip(jobs, [ex.submit(run, j) for j in jobs]):
            try:
                f.result()
            except Exception as e:  # noqa: BLE001 - report and carry on; a rerun resumes
                failed.append((j["file"], repr(e)[:200]))

    keep = [{k: v for k, v in j.items() if not k.startswith("_")} for j in jobs if "bytes" in j]
    (out / "manifest.json").write_text(json.dumps(keep, indent=1))
    cols = list(keep[0]) if keep else []
    with open(out / "manifest.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in keep:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    by_series: dict[tuple, list] = {}
    for r in keep:
        by_series.setdefault((r["gene"], r["dataset_id"]), []).append(r)
    for (gene, ds), rs in by_series.items():
        qc_sheet(rs, out, out / "qc" / f"{gene}_{ds}.jpg")

    print(f"done: {len(keep)} crops, {sum(r['bytes'] for r in keep) / 1e9:.2f} GB; "
          f"{len(failed)} failed", flush=True)
    for f in failed:
        print("  FAILED", *f)


if __name__ == "__main__":
    main()
