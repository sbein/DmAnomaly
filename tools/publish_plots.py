#!/usr/bin/env python3
"""
Publish rendered analysis plots to the DESY web area.

The plot configs already know their local output and target web directories;
this tool turns that metadata into a reproducible publication step.
"""

import argparse
import datetime as dt
import glob
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


DEFAULT_WHIPHTML = "/data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py"
DEFAULT_DIR_INDEXER = "/afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py"
DEFAULT_INDEX_TEMPLATE = "/afs/desy.de/user/b/beinsam/www/templates/default.html"
PLOTTER_BY_CONFIG_STEM = {
    "control_region": "tools/plot_control_regions.py",
    "lost_lepton_closure": "tools/plot_lost_lepton_closure.py",
    "zll_cleaning_closure": "tools/plot_zll_cleaning_closure.py",
    "stitching_validation": "tools/plot_stitching_validation.py",
}


def expand_env(obj):
    if isinstance(obj, dict):
        return {key: expand_env(value) for key, value in obj.items()}
    if isinstance(obj, list):
        return [expand_env(value) for value in obj]
    if isinstance(obj, str):
        return os.path.expandvars(obj)
    return obj


def load_config(path):
    with open(path) as fp:
        return expand_env(json.load(fp))


def require_resolved(path, label):
    if not path or "$" in str(path):
        raise RuntimeError(f"{label} is unset or still contains an unresolved environment variable: {path}")
    return Path(path)


def source_pngs(output_dir):
    return sorted(output_dir.glob("*.png"))


def clean_existing_outputs(web_dir):
    removed = []
    for pattern in ("*.png", "index.html", "publish_manifest.json"):
        for path in sorted(web_dir.glob(pattern)):
            if path.is_file():
                path.unlink()
                removed.append(path)
    script_dir = web_dir / "toolsLLM"
    if script_dir.exists():
        shutil.rmtree(script_dir)
        removed.append(script_dir)
    return removed


def copy_pngs(paths, web_dir):
    copied = []
    web_dir.mkdir(parents=True, exist_ok=True)
    for path in paths:
        target = web_dir / path.name
        shutil.copy2(path, target)
        copied.append(target)
    return copied


def apply_tag(web_dir, tag):
    if not tag:
        return web_dir
    clean_tag = tag.strip().lstrip("_")
    if not clean_tag:
        return web_dir
    if any(char in clean_tag for char in "/\\: "):
        raise RuntimeError(f"Invalid publish tag '{tag}': avoid paths, colons, and spaces")
    return web_dir.with_name(f"{web_dir.name}_{clean_tag}")


def plotter_scripts_for_config(config_path, config):
    configured = config.get("publish_scripts", [])
    if isinstance(configured, str):
        configured = [configured]
    scripts = [Path(path) for path in configured]
    if not scripts:
        stem = Path(config_path).stem
        for marker, script in PLOTTER_BY_CONFIG_STEM.items():
            if marker in stem:
                scripts.append(Path(script))
                break
    return scripts


def copy_script_snapshots(web_dir, config_path, config):
    snapshot_dir = web_dir / "toolsLLM"
    snapshot_dir.mkdir(parents=True, exist_ok=True)
    copied = []
    for path in plotter_scripts_for_config(config_path, config):
        if not path.is_file():
            print(f"[WARN] Plotter script snapshot not found: {path}")
            continue
        target = snapshot_dir / path.name
        shutil.copy2(path, target)
        copied.append(target)
    if Path(config_path).is_file():
        target = snapshot_dir / Path(config_path).name
        shutil.copy2(config_path, target)
        copied.append(target)
    return copied


def run_whiphtml(whiphtml, web_dir):
    subprocess.run([sys.executable, str(whiphtml), str(web_dir / "*.png")], check=True)


def write_gallery_page(web_dir, copied, width_px, title):
    script_link = '<p><a href="toolsLLM/">Script snapshot</a></p>' if (web_dir / "toolsLLM").exists() else ""
    cards = []
    for path in copied:
        cards.append(
            f'<figure class="plot"><figcaption>{path.name}</figcaption>'
            f'<a href="{path.name}"><img src="{path.name}" alt="{path.name}"></a></figure>'
        )
    html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>{title}</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 18px; }}
    .grid {{ display: flex; flex-wrap: wrap; align-items: flex-start; gap: 14px; }}
    .plot {{ width: {width_px}px; margin: 0; }}
    .plot figcaption {{ font-size: 13px; margin: 0 0 5px 0; word-break: break-word; }}
    .plot img {{ width: {width_px}px; height: auto; display: block; }}
  </style>
</head>
<body>
<p>{title}</p>
{script_link}
<div class="grid">
{''.join(cards)}
</div>
</body>
</html>
"""
    with open(web_dir / "index.html", "w") as fp:
        fp.write(html)


def write_manifest(web_dir, base_web_dir, config_path, copied, script_snapshots, tag):
    manifest = {
        "published_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "config": str(config_path),
        "base_web_dir": str(base_web_dir),
        "web_dir": str(web_dir),
        "tag": tag or "",
        "files": [path.name for path in copied],
        "script_snapshots": [str(path.relative_to(web_dir)) for path in script_snapshots],
    }
    with open(web_dir / "publish_manifest.json", "w") as fp:
        json.dump(manifest, fp, indent=2, sort_keys=True)
        fp.write("\n")


def refresh_directory_index(root, dir_indexer, index_template):
    subprocess.run(
        [sys.executable, str(dir_indexer), str(root), "-r", "-t", str(index_template)],
        check=True,
    )


def publish_from_config(config_path, clean=False, tag=""):
    config = load_config(config_path)
    output_dir = require_resolved(config.get("output_dir"), "output_dir")
    base_web_dir = require_resolved(config.get("web_dir"), "web_dir")
    effective_tag = tag or str(config.get("publish_tag", "")).strip()
    web_dir = apply_tag(base_web_dir, effective_tag)

    pngs = source_pngs(output_dir)
    if not pngs:
        raise RuntimeError(f"No PNGs found in {output_dir}")

    removed = clean_existing_outputs(web_dir) if clean else []
    copied = copy_pngs(pngs, web_dir)
    script_snapshots = copy_script_snapshots(web_dir, config_path, config)
    write_manifest(web_dir, base_web_dir, config_path, copied, script_snapshots, effective_tag)

    print(
        f"[DONE] Published {len(copied)} PNG(s) from {output_dir} to {web_dir}"
        + (f" after removing {len(removed)} old output(s)" if clean and removed else "")
        + (f"; snapshotted {len(script_snapshots)} script/config file(s)" if script_snapshots else "")
    )
    return web_dir, config, copied, str(config_path)


def existing_web_dir_payload(web_dir, width_px=250, title=None):
    web_dir = require_resolved(web_dir, "webDir")
    pngs = sorted(web_dir.glob("*.png"))
    if not pngs:
        raise RuntimeError(f"No PNGs found in existing web dir {web_dir}")
    return web_dir, pngs, int(width_px), title or web_dir.name


def discover_web_dir_tree(root, width_px=250):
    root = require_resolved(root, "webDirTree")
    if not root.is_dir():
        raise RuntimeError(f"webDirTree is not a directory: {root}")
    payloads = []
    for path in sorted(root.rglob("*")):
        if not path.is_dir():
            continue
        if path.name == "toolsLLM":
            continue
        pngs = sorted(path.glob("*.png"))
        if pngs:
            payloads.append((path, pngs, int(width_px), path.name))
    return payloads


def main():
    ap = argparse.ArgumentParser(description="Publish plot PNGs defined by one or more JSON configs.")
    ap.add_argument("--config", action="append", default=[], help="Plot config JSON; repeat for multiple plot sets.")
    ap.add_argument("--clean", action="store_true", help="Remove existing PNGs in each target web directory first.")
    ap.add_argument(
        "--tag",
        default="",
        help="Optional short suffix appended to each config web_dir basename, e.g. --tag s12li publishes LLClosure_2024_s12li.",
    )
    ap.add_argument("--skipHtml", action="store_true", help="Copy plots without regenerating per-directory index.html.")
    ap.add_argument("--webDir", action="append", default=[], help="Existing published directory whose PNG gallery should be refreshed in place.")
    ap.add_argument("--webDirTree", action="append", default=[], help="Refresh tiled galleries for every subdirectory below this root that contains PNGs.")
    ap.add_argument("--galleryWidth", type=int, default=250, help="Tile width for --webDir gallery refreshes.")
    ap.add_argument(
        "--whiphtml",
        default=os.environ.get("DM_ANOMALY_WHIPHTML", DEFAULT_WHIPHTML),
        help="Path to whiphtml.py.",
    )
    ap.add_argument(
        "--refreshIndexRoot",
        help="Optionally refresh directory indexes recursively below this web root after publishing.",
    )
    ap.add_argument(
        "--dirIndexer",
        default=os.environ.get("DM_ANOMALY_DIR_INDEXER", DEFAULT_DIR_INDEXER),
        help="Path to dir_indexer_pre2024.py.",
    )
    ap.add_argument(
        "--indexTemplate",
        default=os.environ.get("DM_ANOMALY_INDEX_TEMPLATE", DEFAULT_INDEX_TEMPLATE),
        help="HTML template passed to the recursive directory indexer.",
    )
    args = ap.parse_args()

    if not args.config and not args.refreshIndexRoot and not args.webDir and not args.webDirTree:
        ap.error("provide at least one --config, --webDir, --webDirTree, or --refreshIndexRoot")

    whiphtml = Path(args.whiphtml)
    if (args.config or args.webDir or args.webDirTree) and not args.skipHtml and not whiphtml.is_file():
        raise RuntimeError(f"whiphtml helper not found: {whiphtml}")

    published = []
    for config_path in args.config:
        published.append(
            publish_from_config(
                Path(config_path),
                clean=args.clean,
                tag=args.tag,
            )
        )

    refreshed_existing = []
    if args.webDir:
        for web_dir in args.webDir:
            payload = existing_web_dir_payload(Path(web_dir), args.galleryWidth)
            refreshed_existing.append(payload)
            if not args.skipHtml:
                run_whiphtml(whiphtml, payload[0])

    if args.webDirTree:
        for root in args.webDirTree:
            payloads = discover_web_dir_tree(Path(root), args.galleryWidth)
            print(f"[INFO] Found {len(payloads)} PNG-containing directorie(s) below {root}")
            refreshed_existing.extend(payloads)
            if not args.skipHtml:
                for payload in payloads:
                    run_whiphtml(whiphtml, payload[0])

    if args.refreshIndexRoot:
        root = require_resolved(args.refreshIndexRoot, "refreshIndexRoot")
        dir_indexer = require_resolved(args.dirIndexer, "dirIndexer")
        index_template = require_resolved(args.indexTemplate, "indexTemplate")
        if not dir_indexer.is_file():
            raise RuntimeError(f"directory indexer not found: {dir_indexer}")
        if not index_template.is_file():
            raise RuntimeError(f"directory index template not found: {index_template}")
        refresh_directory_index(root, dir_indexer, index_template)
        print(f"[DONE] Refreshed recursive directory index below {root}")

    if not args.skipHtml:
        for web_dir, config, copied, config_path in published:
            run_whiphtml(whiphtml, web_dir)
            write_gallery_page(
                web_dir,
                copied,
                int(config.get("gallery_image_width_px", 250)),
                str(config.get("gallery_title", Path(config_path).stem)),
            )
            print(f"[DONE] Refreshed gallery page in {web_dir}")
        for web_dir, pngs, width_px, title in refreshed_existing:
            write_gallery_page(web_dir, pngs, width_px, title)
            print(f"[DONE] Refreshed existing gallery page in {web_dir}")


if __name__ == "__main__":
    main()
