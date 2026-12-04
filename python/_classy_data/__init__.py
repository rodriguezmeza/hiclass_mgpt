"""Locate the relocatable runtime resources shipped with hi_class/MGPT."""
from pathlib import Path

def default_parameters():
    return {"base_path": str(Path(__file__).resolve().parent)}
