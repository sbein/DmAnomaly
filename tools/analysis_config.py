#!/usr/bin/env python3
"""Small JSON-backed configuration helpers for the Run-3 workflow."""

import json
import os
from pathlib import Path


DEFAULT_CONFIG_DIR = Path("configs")


def _expand_env(obj):
    if isinstance(obj, dict):
        return {k: _expand_env(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_expand_env(v) for v in obj]
    if isinstance(obj, str):
        return os.path.expandvars(obj)
    return obj


def load_json(path):
    with open(path) as fp:
        return _expand_env(json.load(fp))


def config_path(config_dir, filename):
    return Path(config_dir or DEFAULT_CONFIG_DIR) / filename


def load_regions(config_dir=None):
    return load_json(config_path(config_dir, "regions_run3.json"))


def load_triggers(config_dir=None):
    return load_json(config_path(config_dir, "triggers_run3.json"))


def load_eras(config_dir=None):
    return load_json(config_path(config_dir, "eras_2024.json"))


def load_dataset_manifest(config_dir=None):
    return load_json(config_path(config_dir, "datasets_2024.json"))


def get_region(region_name, config_dir=None):
    regions = load_regions(config_dir)
    try:
        return regions["regions"][region_name]
    except KeyError as exc:
        raise KeyError(f"Unknown region '{region_name}'") from exc


def get_trigger_family(family_name, config_dir=None):
    triggers = load_triggers(config_dir)
    try:
        return triggers["families"][family_name]
    except KeyError as exc:
        raise KeyError(f"Unknown trigger family '{family_name}'") from exc


def all_trigger_families(config_dir=None):
    return load_triggers(config_dir)["families"]

