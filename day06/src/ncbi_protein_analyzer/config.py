
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import yaml


@dataclass
class AppConfig:
    email: str
    api_key: str = ""
    batch_size: int = 25
    request_delay: float = 0.4
    clustalo_path: str = ""
    muscle_path: str = ""


def load_config(config_path: str | Path = "config.yaml") -> AppConfig:
    path = Path(config_path)
    if not path.exists():
        raise FileNotFoundError(
            f"Configuration file not found at '{path}'. "
            "Copy 'config.yaml.example' to 'config.yaml' and set your email."
        )

    with path.open("r", encoding="utf-8") as f:
        raw = yaml.safe_load(f) or {}

    ncbi_cfg = raw.get("ncbi") or {}
    align_cfg = raw.get("alignment") or {}

    email = str(ncbi_cfg.get("email") or "").strip()
    if not email or email == "your.email@example.com":
        raise ValueError(
            "Please set a valid 'ncbi.email' address in config.yaml (required by NCBI E-utilities)."
        )

    api_key = str(ncbi_cfg.get("api_key") or "").strip()
    batch_size = int(ncbi_cfg.get("batch_size", 25))
    request_delay = float(ncbi_cfg.get("request_delay", 0.4))

    if batch_size < 1:
        raise ValueError("ncbi.batch_size must be at least 1.")
    if request_delay < 0:
        raise ValueError("ncbi.request_delay cannot be negative.")

    return AppConfig(
        email=email,
        api_key=api_key,
        batch_size=batch_size,
        request_delay=request_delay,
        clustalo_path=str(align_cfg.get("clustalo_path") or "").strip(),
        muscle_path=str(align_cfg.get("muscle_path") or "").strip(),
    )