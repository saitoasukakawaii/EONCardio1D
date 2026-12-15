"""PMR independent replay using pinned libCellML 0.7.2 and SciPy BDF (Linux).
Use only the known PMR sources, never arbitrary model inputs.
"""

import ctypes as ct
import json
import re
import subprocess
import sys
from pathlib import Path

import libcellml as lib
import numpy as np
from cases import check
from lxml import etree as et
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix

HASHES = {
    "Units.cellml": "1247e35883955b94d543f656e9c6901df37b9b00b121833fd04b8a4a7567acb2",
    "main_ADAN-86.cellml": "f0f8ac96833b75609c63bbbbbb8550a0ba3d1a78271c799197f390aac48ffd91",
    "Parameters86.cellml": "8546b5bcbdd68579951275dd5a3e4d766478d48a7ca391340bc4158c9a39cf8b",
    "main_ADAN-218.cellml": "5826cd18152aa78fd41b00a1b9a5f717a29c00bd6b77c20b722bc4728b63965f",
    "BG_Modules_v2.cellml": "4c1e6fd38efffd5e05a56c5550edbfabf0d58f2737d7fdb5c3c6691e9129b4ec",
    "Parameters218.cellml": "89a96cc8bf2a690c200aabda907ba2fede8485bd441ba86ba54eceff3483ffab",
}


ADV = "86-Tapered-ADV"
ADV_HASHES = {
    "main_ADAN-86-Tapered-ADV.cellml": "022abb0963f985a4e31e37f87006fd14054a1339467a963b23ccabdd09867396",
    "BG_Modules_v2-ADV.cellml": "21b4eda3c4c5fae62d7893a91d8482174b8cc10cd2ea7d39e1609610e14f03a9",
}


def code(src, case, d, repair=False):
    if case not in ("86", "218", ADV) or (repair and case != "86"):
        raise ValueError("unknown source or unsupported LV change")
    files = (
        "Units",
        "BG_Modules_v2-ADV" if case == ADV else "BG_Modules_v2",
        "Parameters" + case.split("-")[0],
        "main_ADAN-" + case,
    )
    for f in files:
        filename = f + ".cellml"
        digest = (HASHES | ADV_HASHES)[filename]
        check(src / filename, digest)
    # Original imported components use custom units defined only by the parent.
    # Add identical definitions to the temporary leaf documents. CellML 2
    # also requires one encapsulation and consistent variable interfaces.
    for f in files:
        path = src / (f + ".cellml")
        root = et.parse(str(path)).getroot()
        if f.startswith(("Parameters", "BG_")):
            for k in et.parse(str(src / "Units.cellml")).getroot().findall("{*}units"):
                root.append(k)
        groups = root.findall("{*}group")
        for g in groups[1:]:
            for k in g.findall("{*}component_ref"):
                groups[0].append(k)
            root.remove(g)
        if repair and f == "main_ADAN-86":
            # Explicit sensitivity only. The original has u_lv=0, with
            # the relation commented out in main_ADAN-86.cellml:1661.
            heart = root.find("{*}component[@name='Heart']")
            del heart.find("{*}variable[@name='u_lv']").attrib["initial_value"]
            math = heart.find("{*}math")
            math.append(
                et.fromstring("""
            <apply xmlns="http://www.w3.org/1998/Math/MathML">
              <eq/><ci>u_lv</ci><apply><times/><ci>E_lv</ci>
                <apply><minus/><ci>q_lv</ci><ci>q_lv_0</ci></apply>
              </apply>
            </apply>""")
            )
            (d / "modified.txt").write_text(
                "Exploratory only: enabled the commented LV equation.\n"
            )
        (d / path.name).write_bytes(et.tostring(root))
    parser = lib.Parser(False)
    model = parser.parseModel((d / ("main_ADAN-" + case + ".cellml")).read_text())
    imp = lib.Importer(False)
    imp.resolveImports(model, str(d.resolve()) + "/")
    model = imp.flattenModel(model)
    if model is None:
        raise ValueError("CellML import failed")
    model.fixVariableInterfaces()
    analyser = lib.Analyser()
    analyser.analyseModel(model)
    a = analyser.analyserModel()
    warnings = [analyser.issue(i).description() for i in range(analyser.issueCount())]
    (d / "issues.json").write_text(json.dumps(warnings, indent=2))
    if not a.isValid():
        raise ValueError("invalid CellML")
    gen = lib.Generator()
    (d / "model.h").write_text(gen.interfaceCode(a))
    (d / "model.c").write_text(gen.implementationCode(a))
    subprocess.run(
        ["cc", "-O2", "-shared", "-fPIC", "model.c", "-lm", "-o", "model.so"],
        cwd=d,
        check=True,
    )


def replay(d):
    from sksundae.cvode import CVODE

    code = (d / "model.c").read_text()
    dll = ct.CDLL(str((d / "model.so").resolve()))

    def size(name):
        return ct.c_size_t.in_dll(dll, name + "_COUNT").value

    n = size("STATE")
    arrays = [
        np.zeros(n),
        np.zeros(n),
        np.zeros(size("CONSTANT")),
        np.zeros(size("COMPUTED_CONSTANT")),
        np.zeros(size("ALGEBRAIC_VARIABLE")),
    ]
    vec = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    for fn in [
        "initialiseArrays",
        "computeComputedConstants",
        "computeRates",
        "computeVariables",
    ]:
        func = getattr(dll, fn)
        func.restype = None
        func.argtypes = ([] if fn == "initialiseArrays" else [ct.c_double]) + [vec] * 5
    dll.initialiseArrays(*arrays)
    dll.computeComputedConstants(0.0, *arrays)

    def rhs(t, y):
        arrays[0][:] = y
        dll.computeRates(t, *arrays)
        return arrays[1].copy()

    # Union of all symbolic dependencies, including both branches of valve laws.
    deps = {}
    pat = r"(?:rates|states|algebraicVariables)\[\d+\]"
    for line in (
        code.split("void computeRates(")[1]
        .split("void computeVariables(")[0]
        .splitlines()
    ):
        tokens = re.findall(pat, line)
        if tokens:
            ds = set()
            for x in tokens[1:]:
                if x.startswith("states"):
                    ds.add(int(x[7:-1]))
                else:
                    ds.update(deps[x])
            deps[tokens[0]] = ds
    mask = np.eye(n, dtype=bool)
    for j in range(n):
        mask[j, list(deps["rates[%d]" % j])] = True
    info = lambda key: re.findall(
        r'\{"([^"]+)", "([^"]+)", "([^"]+)"\}',
        code.split("VariableInfo " + key + "_INFO[] = {")[1].split("};")[0],
    )
    states = info("STATE")
    root = states.index(("u_C", "J_per_m3", "ascending_aorta_C0_module"))

    def channel(name):
        for key, arr in [("STATE", 0), ("ALGEBRAIC_VARIABLE", 4), ("CONSTANT", 2)]:
            for idx, (s, unit, part) in enumerate(info(key)):
                if s == name and part == "Heart":
                    return lambda: arrays[arr][idx]
        raise KeyError(name)

    valve = channel("v_aov")
    vent = channel("u_lv")
    y0 = arrays[0].copy()
    atol = np.array([1e-11 if u in ("m3", "m3_per_s") else 1e-7 for _, u, _ in states])
    end, rate = (10, 100) if n == 319 else (20, 1000)
    times = np.linspace(0.0, end, end * rate + 1)

    def rhs_cv(t, y, dy):
        dy[:] = rhs(t, y)

    solver = CVODE(
        rhs_cv,
        method="BDF",
        linsolver="sparse",
        nthreads=1,
        sparsity=csr_matrix(mask),
        rtol=1e-6,
        atol=atol,
        max_num_steps=50000,
    )
    # Sample the last second of the ideal-valve model more densely.
    # Keep the common state output and the independent BDF comparison at 1 kHz.
    sample_times = times
    if n == 422:
        sample_times = np.r_[times[:-1001], np.linspace(19.0, 20.0, 10001)]
    cv = solver.solve(sample_times, y0.copy())
    if not cv.success or len(cv.t) != len(sample_times) or not np.isfinite(cv.y).all():
        raise RuntimeError(cv.message)

    def extract(tgrid, values, file):
        result = []
        for t, y in zip(tgrid, values):
            rhs(t, y)
            dll.computeVariables(t, *arrays)
            result.append([t, y[root], valve(), vent()])
        z = np.array(result)
        np.savetxt(
            d / file,
            z,
            delimiter=",",
            header="time,root_P_Pa,AV_Q_m3_s,LV_P_Pa",
            comments="",
        )
        return z

    if n == 422:
        extract(cv.t[-10001:], cv.y[-10001:], "dense.csv")
        ycv = np.vstack((cv.y[:-10001], cv.y[-10001::10]))
    else:
        ycv = cv.y
    z = extract(times, ycv, "cvode.csv")
    if n in (422, 714):
        # Store actual last two cycles including venous driving pressures,
        # vessel flows and terminal inflows. Preserve original SI state names.
        names = [part + "." + name for name, unit, part in states]
        if len(set(names)) != n:
            raise ValueError("duplicate state")
        np.savez_compressed(
            d / "states.npz",
            names=names,
            time=times[-2001:],
            y=ycv[-2001:],
            av=z[-2001:, 2],
        )

    res = solve_ivp(
        rhs,
        (0, end),
        y0,
        method="BDF",
        jac_sparsity=csr_matrix(mask),
        rtol=1e-6,
        atol=atol,
        t_eval=times,
    )
    if not res.success or not np.isfinite(res.y).all():
        raise RuntimeError(res.message)
    bdf = extract(res.t, res.y.T, "pmr.csv")
    tail = z[-(rate + 1) :]
    err = tail - bdf[-(rate + 1) :]
    stats = dict(
        states=n,
        seconds=end,
        restored_lv=(d / "modified.txt").exists(),
        root_range_mmHg=[tail[:, 1].min() / 133.322368, tail[:, 1].max() / 133.322368],
        mean_aortic_ml_s=np.trapezoid(tail[:, 2], tail[:, 0]) * 1e6,
        lv_peak_Pa=tail[:, 3].max(),
        pressure_solver_rmse_mmHg=np.sqrt(np.mean(err[:, 1] ** 2)) / 133.322368,
        flow_solver_rmse_ml_s=np.sqrt(np.mean(err[:, 2] ** 2)) * 1e6,
    )
    (d / "stats.json").write_text(json.dumps(stats, indent=2, allow_nan=False) + "\n")
    print(stats)


if __name__ == "__main__":
    src, case, d = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    if case not in ("86", "218", ADV):
        raise ValueError(case)
    d.mkdir(parents=True, exist_ok=False)
    if sys.argv[4:] not in ([], ["--restore-lv"]) or (
        len(sys.argv) > 4 and case != "86"
    ):
        raise ValueError("invalid PMR option")
    code(src, case, d, len(sys.argv) > 4)
    replay(d)
