"""Loss in dB taken off every received signal; same setting as building_loss_db.m.

The setting is in building_loss.json. The environment variable GA_BUILDING_LOSS
("on" or "off") overrides it for one run.
"""
import json
import os

_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "building_loss.json")


def loss_db():
    with open(_FILE) as f:
        cfg = json.load(f)
    enabled = bool(cfg["enabled"])
    override = os.environ.get("GA_BUILDING_LOSS", "").strip().lower()
    if override:
        if override not in ("on", "off"):
            raise ValueError(f'GA_BUILDING_LOSS must be "on" or "off", got "{override}"')
        enabled = override == "on"
    return float(cfg["loss_db"]) if enabled else 0.0


def suffix():
    """Ending of result folders, so that the two cases never overwrite each other."""
    loss = loss_db()
    return f"_loss{loss:g}db" if loss > 0 else ""
