from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional

PROTOCOLS = {
    "2.5Hz_40s": {"frequency": 2.5, "duration": 40.0, "pulses": 100, "family": "EqualPulse100"},
    "5Hz_20s": {"frequency": 5.0, "duration": 20.0, "pulses": 100, "family": "EqualPulse100"},
    "10Hz_10s": {"frequency": 10.0, "duration": 10.0, "pulses": 100, "family": "EqualPulse100"},
    "10Hz_30s": {"frequency": 10.0, "duration": 30.0, "pulses": 300, "family": "Primary300Pulse"},
    "100Hz_1s": {"frequency": 100.0, "duration": 1.0, "pulses": 100, "family": "EqualPulse100"},
}

@dataclass(frozen=True)
class WaveKey:
    domain: str  # VoltagePXP or ExactHistoricalK
    region: str
    protocol_id: str
    repeat: int


def _protocol_from_middle(middle: str) -> Optional[str]:
    x = middle.lower().replace(".", "_").replace(",", "_").replace("-", "_").replace(" ", "_")
    x = re.sub(r"_+", "_", x).strip("_")
    compact = x.replace("_", "")
    if compact.startswith("25hz40") or compact.startswith("2p5hz40"):
        return "2.5Hz_40s"
    if compact.startswith("5hz20"):
        return "5Hz_20s"
    if compact.startswith("10hz10"):
        return "10Hz_10s"
    if compact.startswith("10hz30"):
        return "10Hz_30s"
    if compact.startswith("100hz"):
        return "100Hz_1s"
    return None


def parse_standard_wave_name(name: str) -> Optional[WaveKey]:
    """Recognize author raw-voltage and calibrated-K standard waves.

    Examples supported: DH_2_5Hz40_1_K, DH_10Hz30s_2_K,
    K_VH_2_5Hz40s_1, K_DH_100Hz_2. Fit/average waves are excluded.
    """
    if name.lower().startswith("fit_") or name.lower().endswith("_av"):
        return None
    raw = re.match(r"^(DH|VH)_(.+)_([12])_K$", name, flags=re.I)
    if raw:
        region, middle, rep = raw.groups()
        pid = _protocol_from_middle(middle)
        return WaveKey("VoltagePXP", region.upper(), pid, int(rep)) if pid else None
    cal = re.match(r"^K_(DH|VH)_(.+)_([12])$", name, flags=re.I)
    if cal:
        region, middle, rep = cal.groups()
        pid = _protocol_from_middle(middle)
        return WaveKey("ExactHistoricalK", region.upper(), pid, int(rep)) if pid else None
    return None


def protocol_metadata(protocol_id: str) -> dict:
    return dict(PROTOCOLS[protocol_id])
