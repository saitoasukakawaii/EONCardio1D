"""Cross-check full-step branch, point-loss and global work ledgers."""
import csv
import math

from fossan_replay import valid
from fossan_source import RHO, require


def rows(folder, name, keys, count):
    with (folder/(name+".csv")).open() as stream:
        raw = csv.DictReader(stream)
        require(raw.fieldnames == keys.split(), f"wrong {name} columns")
        data = []
        for r in raw:
            require(None not in r and None not in r.values(), f"malformed {name} row")
            record = {k: float(v) for k, v in r.items()}
            require(all(map(math.isfinite, record.values())), f"non-finite {name} value")
            data.append(record)
        require(len(data) == count, f"unexpected {name} row count")
        return data


def same(x, y, tol=1e-12):
    require(math.isclose(x, y, abs_tol=tol, rel_tol=5e-12), f"inconsistent balance {x}, {y}")


def audit_lesion(s, r, previous, lesion):
    require(r["cycle"] == s["cycle"] and r["node"] == lesion["tn"], "wrong lesion")
    require(r["Q_start_m3_s"] == (previous["Q_end_m3_s"] if previous else 0.), "missing Q history")
    require(0. <= r["max_error_Pa"] < 1e-5 and all(r[k] > 0. for k in (
            "max_drop_Pa", "viscous_J", "separation_J")), "invalid pressure or losses")
    if lesion["stenosis_inertia"]:
        require(r["backward_euler_J"] > 0., "missing inertial work")
        k = 1.2*RHO*lesion["Ls"]/(math.pi*lesion["Rd"]**2)
        same(r["storage_J"], .5*k*(r["Q_end_m3_s"]**2-r["Q_start_m3_s"]**2), 1e-16)
    else:
        require(r["backward_euler_J"] == r["storage_J"] == 0., "spurious inertial work")
    for key in ("viscous_J", "separation_J", "backward_euler_J"):
        same(r[key], s[key])
    same(r["storage_J"], s["inertial_storage_J"])
    same(r["work_J"], s["stenoses_J"], 1e-10)
    same(r["residual_J"], r["work_J"]-r["viscous_J"]-r["separation_J"]
         -r["storage_J"]-r["backward_euler_J"])
    same(r["residual_J"], 0., 1e-10)


def audit(folder, key, cfg, source):
    path = folder/key
    evidence = valid(path, source)
    net = cfg["network"]
    solver = cfg["solver"]
    t, count, size = solver["Period"], solver["cycles"], len(net)
    lesion = next((v for v in net if v.get("stenosis")), None)
    system = rows(path, "network", "cycle steps T_s inlet_J outlet_J vessel_storage_J friction_J "
                  "junctions_J stenoses_J viscous_J separation_J inertial_storage_J backward_euler_J "
                  "vessel_residual_J energy_residual_J max_flow_jump_m3_s max_head_spread_Pa", count)
    losses = rows(path, "stenoses", "cycle node Q_start_m3_s Q_end_m3_s max_drop_Pa max_error_Pa "
                  "work_J viscous_J separation_J storage_J backward_euler_J residual_J", count if lesion else 0)
    vessels = rows(path, "vessels", "cycle vessel head_drop_Pa acceleration_Pa drag_Pa momentum_residual_Pa "
                   "momentum_L1_Pa work_J E_start_J E_end_J friction_J energy_residual_J", count*size)
    for c, s in enumerate(system):
        require(s["cycle"] == c+1 and s["steps"] == round(t/solver["dt"]) and
                0 <= s["max_flow_jump_m3_s"] < 1e-13 and 0 <= s["max_head_spread_Pa"] < 1e-5,
                f"cycle or interface defect in {key}")
        same(t, s["T_s"], 2e-11)
        if lesion:
            audit_lesion(s, losses[c], losses[c-1] if c else None, lesion)
        else:
            require(all(s[k] == 0. for k in ("viscous_J", "separation_J", "inertial_storage_J",
                                              "backward_euler_J", "stenoses_J")), "phantom stenosis")
        block = vessels[c*size:(c+1)*size]
        for i, v in enumerate(block):
            require(v["cycle"] == c+1 and v["vessel"] == i and v["friction_J"] >= 0.
                    and abs(v["momentum_residual_Pa"]) <= v["momentum_L1_Pa"]+1e-9,
                    "vessel order, drag or L1 inconsistency")
            if c:
                require(v["E_start_J"] == vessels[(c-1)*size+i]["E_end_J"], "discontinuous stored energy")
            same(v["head_drop_Pa"]-v["acceleration_Pa"]-v["drag_Pa"], v["momentum_residual_Pa"], 2e-10)
            same(v["work_J"]-v["friction_J"]-v["E_end_J"]+v["E_start_J"], v["energy_residual_J"])
        same(math.fsum(x["E_end_J"]-x["E_start_J"] for x in block), s["vessel_storage_J"])
        same(math.fsum(x["friction_J"] for x in block), s["friction_J"])
        same(math.fsum(x["energy_residual_J"] for x in block), s["vessel_residual_J"])
        boundary = s["inlet_J"]-s["outlet_J"]
        same(math.fsum(x["work_J"] for x in block)+s["junctions_J"]+s["stenoses_J"], boundary, 2e-10)
        same(boundary-s["vessel_storage_J"]-s["friction_J"]-s["viscous_J"]-s["separation_J"]
             -s["inertial_storage_J"]-s["backward_euler_J"], s["energy_residual_J"])
    # Store all cycle-level checks and final individual vessel integrals.
    final = [dict(run=key, label=net[i]["label"], **v) for i, v in enumerate(vessels[-size:])]
    return (evidence, [dict(run=key, **s) for s in system], final,
            [dict(run=key, **r) for r in losses])
