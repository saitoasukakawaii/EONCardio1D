"""Audit conventions used by the independent Mynard 396 experiment."""
import csv
import math

# Right then left. The 2016 erratum supersedes the printed table.
CONVENTIONS = {
    "erratum": (.050, .033, "ejection"),
    "net": (.050, .033, "net"),
    "table": (.033, .050, "ejection"),
}


def settings(folder, beats, *, allow_historical=False):
    path = folder/"settings.csv"
    if not path.exists() and allow_historical:
        return {"mode": "unknown", "documented": False}
    with path.open() as f:
        records = list(csv.DictReader(f))
    if len(records) != 1:
        raise ValueError("expected one run settings record")
    data = records[0]
    mode = data["mode"]
    if mode not in CONVENTIONS:
        raise ValueError("unrecognized heart convention")
    values = float(data["mu_RA_cgs"]), float(data["mu_LA_cgs"]), data["ventricular_flow"]
    if values != CONVENTIONS[mode]:
        raise ValueError("inconsistent atrial parameters")
    steps = int(data["steps"])
    pzf, scale = float(data["pzf_mmHg"]), float(data["compression_scale"])
    if (int(data["beats"]) != beats or not 1 <= beats <= 200 or steps % 800
            or not 800 <= steps <= 32000 or not math.isfinite(scale)
            or not 0 <= scale <= 2 or not abs(pzf) < 20):
        raise ValueError("invalid simulation controls")
    return dict(mode=mode, documented=True, mu_RA_cgs=values[0], mu_LA_cgs=values[1],
                ventricular_flow=values[2], steps=steps, pzf_mmHg=pzf, compression_scale=scale)
