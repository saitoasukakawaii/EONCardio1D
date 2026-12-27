"""Chinese peripheral-load control panel for the two EONCardio1D executables."""
from copy import deepcopy
import csv
from datetime import datetime
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import yaml

ROOT = (Path(sys.executable).resolve().parent if getattr(sys, "frozen", False)
        else Path(__file__).resolve().parents[1])
PRESETS = {
    "四元件 Windkessel": ROOT / "examples/regulatedWK.yaml",
    "单端小血管树": ROOT / "examples/regulatedTree.yaml",
    "分叉网络 · WK 与小血管树": ROOT / "input/regulation/mixed.yaml",
    "Windkessel · 1 至 4 元件及多支路": ROOT / "examples/regulatedOrders.yaml",
    "动静脉双端 · WK 与小血管树": ROOT / "examples/regulatedPaired.yaml",
    "长程对照 · 2250 拍": ROOT / "examples/regulatedLong.yaml",
}
INK, MUTED, BG, TEAL = "#16324a", "#51697e", "#eef3f6", "#087e75"
FONT = "Microsoft YaHei UI" if os.name == "nt" else "TkDefaultFont"


def schedule(tau, period, cycles):
    if not (math.isfinite(tau) and math.isfinite(period) and tau > 0 and period > 0):
        raise ValueError("时间常数和心动周期必须是正数。")
    if not 0 <= cycles <= 4294967295:
        raise ValueError("更新间隔应为非负整数，0 表示自动。")
    beats = tau / period / 10
    if not cycles and beats > 4294967295:
        raise ValueError("自动间隔过长，请指定更新拍数。")
    return cycles or max(1, math.floor(beats + 8 * sys.float_info.epsilon * beats))


def outlets(cfg):
    if "microcirculation" in cfg:
        for bed in cfg["microcirculation"]["beds"]:
            name = bed["type"]
            if name == "multiWK" and "vein" in bed:
                name = "双端 multiWK"
            yield bed["artery"], name, bed
    else:
        for vessel in cfg["network"]:
            kind = vessel.get("outletType", "")
            if kind == "micro":
                kind = vessel["load"]["type"]
            elif kind.lower() not in {"wk3", "wk3_sdirk2", "wk3_implicit", "resistance", "st"}:
                continue
            yield vessel["tn"], kind, vessel


def duration(cfg):
    micro = cfg.get("microcirculation")
    if micro:
        return float(micro["dt"]) * int(micro["steps"])
    return float(cfg["solver"].get("Period", 1)) * int(cfg["solver"].get("cycles", 4))


def simulation(cfg, source, destination, run=False):
    """Rebase inlet profiles for Save As, use isolated ASCII filenames for a run."""
    result = deepcopy(cfg)
    if run and "microcirculation" not in result:
        result["outputDir"] = "results"
    for index, vessel in enumerate(result["network"]):
        if "inlet file" not in vessel:
            continue
        path = (source.parent / vessel["inlet file"]).resolve()
        if run:
            name = f"inlet_{index}.txt"
            shutil.copyfile(path, destination.parent / name)
        else:
            try:
                name = os.path.relpath(path, destination.parent)
            except ValueError:  # different Windows drives
                name = str(path)
        vessel["inlet file"] = name
    destination.write_text(yaml.safe_dump(result, sort_keys=False, allow_unicode=True), encoding="utf-8")


def binary(folder, micro):
    name = ("eon-micro" if micro else "HREATS-TFBLAB") + (".exe" if os.name == "nt" else "")
    if folder:
        return folder / name
    for path in (ROOT, ROOT / "bin", ROOT / "build/Release", ROOT / "build", ROOT / "build/reg-msvc"):
        if (path / name).is_file():
            return path / name
    raise FileNotFoundError(f"找不到 {name}。请先构建程序，再选择包含求解器的目录。")


def read_ledger(path):
    result = {}
    if path.is_file():
        with path.open(encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row["node"] not in result and "initial_resistance_Pa_s_m3" in row:
                    result[row["node"]] = [(0., float(row["initial_resistance_Pa_s_m3"]), 0)]
                result.setdefault(row["node"], []).append(
                    (float(row["time_s"]), float(row["resistance_Pa_s_m3"]), int(row["updates"])))
    return result


class OutletSettings:
    """Write only explicit overrides, so future changes to the master still apply."""
    FIELDS = (
        ("tau", "时间常数 (s)", 1.),
        ("updateCycles", "更新间隔 (拍)", 1.),
        ("gain", "半径调节幅度 (%)", 100.),
        ("referenceFlow", "参考流量 (mL/s)", 1.e6),
        ("radiusTolerance", "半径比变化阈值", 1.),
    )

    def __init__(self, parent, title, target, master, period, done):
        self.target, self.master, self.period, self.done = target, master, period, done
        local = target.get("regulation", {})
        win = self.window = tk.Toplevel(parent)
        win.withdraw()
        win.title(title)
        win.transient(parent)
        win.resizable(False, False)
        pane = tk.Frame(win, bg="white", padx=22, pady=18)
        pane.pack(fill="both", expand=True)
        self.active = tk.BooleanVar(win, value=local.get("enabled", True))
        ttk.Checkbutton(pane, text="此出口参与调节", variable=self.active).grid(row=0, columnspan=3, sticky="w")
        for i, label in enumerate(("调节参数", "本节点", "全局值")):
            ttk.Label(pane, text=label, foreground=MUTED).grid(row=1, column=i, sticky="w" if not i else "e", pady=(16, 4))
        self.values = {}
        for i, (key, label, scale) in enumerate(self.FIELDS, 2):
            value = f"{float(local[key])*scale:.15g}" if key in local else ""
            self.values[key] = tk.StringVar(win, value=value)
            ttk.Label(pane, text=label).grid(row=i, column=0, sticky="w", pady=7)
            ttk.Entry(pane, textvariable=self.values[key], justify="right", width=14).grid(
                row=i, column=1, padx=(20, 0), ipady=3)
            inherited = float(master.get(key, 1.e-6))*scale
            ttk.Label(pane, text=f"{inherited:.7g}", width=12, anchor="e", foreground=MUTED).grid(row=i, column=2)
        self.pulse = tk.StringVar(win, value=("计入" if local["pulsatility"] else "忽略")
                                  if "pulsatility" in local else "沿用全局")
        ttk.Label(pane, text="压力脉动").grid(row=7, column=0, sticky="w", pady=7)
        ttk.Combobox(pane, textvariable=self.pulse, values=("沿用全局", "计入", "忽略"), width=12,
                     state="readonly").grid(row=7, column=1, sticky="e")
        ttk.Label(pane, text="计入" if master["pulsatility"] else "忽略",
                  foreground=MUTED).grid(row=7, column=2, sticky="e")
        ttk.Label(pane, text="留空沿用全局值。间隔填 0 时按本节点的 τ 自动计算。", foreground=MUTED).grid(
            row=8, columnspan=3, sticky="w", pady=(12, 18))
        ttk.Button(pane, text="恢复全局设置", command=self.reset).grid(row=9, column=0, sticky="w")
        ttk.Button(pane, text="取消", command=win.destroy).grid(row=9, column=1, sticky="e")
        ttk.Button(pane, text="应用", style="Run.TButton", command=self.apply).grid(row=9, column=2, sticky="e")
        win.bind("<Escape>", lambda _: win.destroy())
        win.bind("<Return>", lambda _: self.apply())
        win.update_idletasks()
        x = parent.winfo_rootx() + (parent.winfo_width()-win.winfo_reqwidth())//2
        y = parent.winfo_rooty() + (parent.winfo_height()-win.winfo_reqheight())//2
        win.geometry(f"+{max(0, x)}+{max(0, y)}")
        win.deiconify()
        win.grab_set()

    def reset(self):
        self.active.set(True)
        for value in self.values.values():
            value.set("")
        self.pulse.set("沿用全局")

    def apply(self):
        try:
            local = {} if self.active.get() else {"enabled": False}
            for key, _, scale in self.FIELDS:
                value = self.values[key].get().strip()
                if value:
                    local[key] = int(value) if key == "updateCycles" else float(value)/scale
            if self.pulse.get() != "沿用全局":
                local["pulsatility"] = self.pulse.get() == "计入"
            p = {**self.master, **local}
            schedule(float(p["tau"]), self.period, int(p["updateCycles"]))
            if not 0 <= p["gain"] <= .5 or not 0 <= p["referenceFlow"] < math.inf:
                raise ValueError("幅度应在 0 至 50% 之间，参考流量不可为负。")
            if not 0 <= float(p.get("radiusTolerance", 1.e-6)) < 1:
                raise ValueError("半径比变化阈值应大于等于 0 且小于 1。")
        except (TypeError, ValueError, OverflowError) as e:
            messagebox.showerror("参数有误", str(e), parent=self.window)
            return
        if local:
            self.target["regulation"] = local
        else:
            self.target.pop("regulation", None)
        self.window.destroy()
        self.done()


class Panel:
    def __init__(self, app, source=None, solver_dir=None, output=None):
        self.app = app
        self.solver_dir = solver_dir
        self.output = output or ROOT / "runs/regulation"
        self.child = self.work = self.cfg = None
        self.stopping = False
        self.series = {}
        self.editing = False
        app.title("EONCardio1D   ·   末梢血管网调节")
        app.configure(bg=BG)
        app.option_add("*Font", (FONT, 10))
        app.minsize(905, 630)
        app.geometry("966x644")
        app.protocol("WM_DELETE_WINDOW", self.close)
        style = ttk.Style()
        style.theme_use("clam")
        style.configure(".", font=(FONT, 10), foreground=INK, background="white")
        style.configure("TButton", borderwidth=0, padding=(12, 7), background="#e3edf1")
        style.map("TButton", background=[("active", "#cbdde6")])
        style.configure("Run.TButton", foreground="white", background=TEAL, font=(FONT, 11, "bold"))
        style.map("Run.TButton", background=[("active", "#05605a")])
        style.configure("Treeview", rowheight=28, borderwidth=0)
        style.configure("Treeview.Heading", background="#edf4f7", relief="flat", padding=4)
        style.map("Treeview", background=[("selected", "#d4f1ec")], foreground=[("selected", INK)])
        self.enabled = tk.BooleanVar()
        self.pulse = tk.BooleanVar()
        self.values = {k: tk.StringVar() for k in ("tau", "interval", "gain", "reference", "cycles")}
        self.status = tk.StringVar(value="准备就绪")
        self.choice, self.filename = tk.StringVar(), tk.StringVar()
        self.clock, self.hint = tk.StringVar(), tk.StringVar()
        self.widgets = []
        top = tk.Frame(app, bg=INK, padx=24, pady=14)
        top.pack(fill="x")
        tk.Label(top, text="末梢血管网调节", font=(FONT, 17, "bold"), fg="white", bg=INK).pack(side="left")
        tk.Label(top, text="EONCardio1D", fg="#a8c9da", bg=INK, font=(FONT, 12)).pack(side="left", padx=15)
        self.toggle = tk.Checkbutton(top, indicatoron=False, variable=self.enabled, bd=0, padx=16, pady=7,
                                     selectcolor=TEAL, activebackground="#135970", activeforeground="white",
                                     fg="white", bg="#435c71", font=(FONT, 11, "bold"), cursor="hand2",
                                     command=self.preview)
        self.toggle.pack(side="right")
        row = tk.Frame(app, bg=BG)
        row.pack(fill="x", padx=20, pady=12)
        self.presets = ttk.Combobox(row, textvariable=self.choice, state="readonly",
                                    values=list(PRESETS), width=30)
        self.presets.pack(side="left", ipady=3)
        self.presets.bind("<<ComboboxSelected>>", lambda _: self.load(PRESETS[self.choice.get()]))
        self.open_button = ttk.Button(row, text="打开 YAML", command=self.open)
        self.open_button.pack(side="left", padx=8)
        self.bin_button = ttk.Button(row, text="求解器目录", command=self.choose_bin)
        self.bin_button.pack(side="right")
        tk.Label(row, textvariable=self.filename, bg=BG, fg=MUTED, anchor="w").pack(side="left", fill="x", expand=True)
        foot = tk.Frame(app, bg=BG)
        foot.pack(side="bottom", fill="x", padx=20, pady=14)
        self.start = ttk.Button(foot, text="运行算例", style="Run.TButton", command=self.run)
        self.start.pack(side="right")
        self.save_button = ttk.Button(foot, text="另存配置", command=self.save)
        self.save_button.pack(side="right", padx=9)
        self.results = ttk.Button(foot, text="打开结果", state="disabled", command=self.show_results)
        self.results.pack(side="right")
        tk.Label(foot, textvariable=self.status, anchor="w", fg=MUTED, bg=BG,
                 wraplength=540, justify="left").pack(side="left", fill="x", expand=True)
        body = tk.Frame(app, bg=BG)
        body.pack(fill="both", expand=True, padx=20)
        left = tk.Frame(body, bg="white", padx=20, pady=14)
        left.pack(side="left", fill="y")
        left.grid_columnconfigure(0, minsize=146)
        right = tk.Frame(body, bg="white", padx=20, pady=14)
        right.pack(side="right", fill="both", expand=True, padx=(14, 0))
        ttk.Label(left, text="调节参数", font=(FONT, 12, "bold")).grid(row=0, columnspan=2, sticky="w", pady=(0, 10))
        labels = ("时间常数 τ  (s)", "更新间隔  (拍)", "半径调节幅度  (%)", "参考流量  (mL/s)", "仿真时长  (拍)")
        for i, ((key, var), label) in enumerate(zip(self.values.items(), labels), 1):
            ttk.Label(left, text=label).grid(row=i, column=0, sticky="w", pady=7)
            entry = ttk.Entry(left, width=11, textvariable=var, justify="right")
            entry.grid(row=i, column=1, padx=(14, 0), ipady=3)
            var.trace_add("write", self.preview)
            self.widgets.append(entry)
        self.pulse_check = ttk.Checkbutton(left, text="计入压力脉动的影响", variable=self.pulse, command=self.preview)
        self.pulse_check.grid(row=6, columnspan=2, pady=10, sticky="w")
        ttk.Separator(left).grid(row=7, columnspan=2, sticky="ew", pady=8)
        ttk.Label(left, text="间隔填 0 时自动换算。\n参考流量填 0 时由各床确定。\n时长留空时沿用原算例。",
                  foreground=MUTED, justify="left").grid(row=8, columnspan=2, sticky="w", pady=7)
        self.note = tk.Label(left, textvariable=self.hint, wraplength=250, anchor="w", justify="left", bg="white")
        self.note.grid(row=9, columnspan=2, sticky="w", pady=(8, 0))
        heading = tk.Frame(right, bg="white")
        heading.pack(fill="x", pady=(0, 8))
        self.settings_button = ttk.Button(heading, text="节点设置", command=self.edit_outlet)
        self.settings_button.pack(side="right")
        ttk.Label(heading, textvariable=self.clock, font=(FONT, 10, "bold")).pack(side="left")
        table = tk.Frame(right, bg="white")
        table.pack(fill="x")
        self.beds = ttk.Treeview(table, columns=("node", "model", "tau", "beats", "time"), show="headings",
                                 selectmode="browse", height=4)
        for key, label, width in zip(self.beds["columns"], ("节点", "负载类型", "τ / T", "更新间隔", "首次检查"),
                                     (55, 135, 70, 86, 88)):
            self.beds.heading(key, text=label)
            self.beds.column(key, width=width, anchor="center")
        scroll = ttk.Scrollbar(table, orient="vertical", command=self.beds.yview)
        self.beds.configure(yscrollcommand=scroll.set)
        self.beds.pack(side="left", fill="x", expand=True)
        scroll.pack(side="right", fill="y")
        self.beds.bind("<<TreeviewSelect>>", self.plot)
        self.beds.bind("<Double-1>", lambda event: self.edit_outlet() if self.beds.identify_row(event.y) else None)
        self.beds.bind("<Return>", lambda _: self.edit_outlet())
        self.caption = ttk.Label(right, text="", font=(FONT, 11, "bold"))
        self.caption.pack(fill="x", pady=(16, 4))
        self.canvas = tk.Canvas(right, bg="white", highlightthickness=0, height=160)
        self.canvas.pack(fill="both", expand=True)
        self.canvas.bind("<Configure>", self.plot)
        self.load(source or PRESETS["四元件 Windkessel"], initial=not source)

    def load(self, path, initial=False):
        try:
            cfg = yaml.safe_load(path.read_text(encoding="utf-8-sig"))
            if not isinstance(cfg, dict) or not list(outlets(cfg)):
                raise ValueError("请选择含 Windkessel、电阻或小血管树的 1D 算例。")
            opts = cfg.get("regulation", {})
            values = (str(opts.get("tau", 300)), str(opts.get("updateCycles", 0)),
                      f"{100*float(opts.get('gain', .2)):.15g}", f"{1e6*float(opts.get('referenceFlow', 0)):.15g}", "")
            if not math.isfinite(duration(cfg)) or duration(cfg) <= 0:
                raise ValueError("算例仿真时长必须是有限正数。")
            self.source, self.cfg = path, cfg
            self.editing = True
            self.enabled.set(False if initial else opts.get("enabled", False))
            self.pulse.set(opts.get("pulsatility", True))
            for var, value in zip(self.values.values(), values):
                var.set(value)
            self.choice.set(next((k for k, v in PRESETS.items() if v == path), "自定义算例"))
            self.filename.set(path.name)
            self.editing = False
            self.preview()
        except (OSError, ValueError, KeyError, TypeError, OverflowError, AttributeError, tk.TclError, yaml.YAMLError) as e:
            self.editing = False
            messagebox.showerror("无法打开算例", str(e))

    def config(self):
        cfg = deepcopy(self.cfg)
        opt = cfg.setdefault("regulation", {})
        opt["enabled"] = self.enabled.get()
        values = {k: v.get().strip() for k, v in self.values.items()}
        period = float(cfg["solver"].get("Period", 1))
        # Keep valid edits across on/off comparisons, while an unfinished
        # disabled field must not prevent a fixed-load run.
        try:
            gain, ref = float(values["gain"]) / 100, float(values["reference"]) * 1.e-6
            if not (0 <= gain <= .5 and math.isfinite(ref) and ref >= 0):
                raise ValueError("幅度应在 0 至 50% 之间，参考流量不可为负。")
            tau, interval = float(values["tau"]), int(values["interval"])
            schedule(tau, period, interval)
            opt.update(tau=tau, updateCycles=interval, gain=gain, referenceFlow=ref, pulsatility=self.pulse.get())
        except (ValueError, OverflowError):
            if opt["enabled"]:
                raise
        if values["cycles"]:
            cycles = int(values["cycles"])
            if cycles <= 0:
                raise ValueError("仿真时长必须是正整数拍。")
            if "microcirculation" in cfg:
                m = cfg["microcirculation"]
                steps = cycles * period / float(m["dt"])
                m["steps"] = max(1, math.ceil(steps - 8 * sys.float_info.epsilon * steps))
            else:
                cfg["solver"]["cycles"] = cycles
                if "outputCycles" in cfg["solver"]:
                    cfg["solver"]["outputCycles"] = min(cfg["solver"]["outputCycles"], cycles-1)
        return cfg

    def preview(self, *_):
        if self.editing or self.child:
            return
        on = self.enabled.get()
        self.toggle.configure(text="✓  已启用调节" if on else "○  启用末梢调节")
        for widget in self.widgets[:-1] + [self.pulse_check]:
            widget.configure(state="normal" if on else "disabled")
        self.series = {}
        self.settings_button.configure(state="disabled")
        self.beds.delete(*self.beds.get_children())
        self.start.configure(state="disabled")
        self.status.set("每次运行创建独立目录，原始算例保持不变。")
        self.note.configure(fg=MUTED)
        try:
            cfg = self.config()
            period = float(cfg["solver"].get("Period", 1))
            seconds = duration(cfg)
            self.clock.set(f"心动周期  {period:g} s      心率  {60/period:.1f} 次/分      总时长  {seconds:g} s")
            warnings = []
            active = 0
            for node, model, spec in outlets(cfg):
                local = spec.get("regulation", {})
                params = {**cfg["regulation"], **local}
                if on and params.get("enabled", True):
                    active += 1
                    tau = float(params["tau"])
                    interval = schedule(tau, period, int(params["updateCycles"]))
                    spacing = period * interval
                    fields = (f"{tau/period:.4g}", f"{interval} 拍", f"{spacing:.6g} s")
                    if seconds <= spacing * (1 + 8 * sys.float_info.epsilon):
                        warnings.append(f"节点 {node} 首次检查在 {spacing:.6g} s。\n请延长到至少 {interval+1} 拍。")
                    elif spacing > tau:
                        warnings.append(f"节点 {node} 的间隔长于 τ。\n可能漏掉较快的变化。")
                else:
                    fields = ("—", "关闭", "—")
                self.beds.insert("", "end", iid=str(node), values=(node, model, *fields))
            self.beds.selection_set(self.beds.get_children()[0])
            if on:
                self.settings_button.configure(state="normal")
            if on and not active:
                warnings.append("所有末梢均已在算例中单独关闭。")
            if warnings:
                self.note.configure(fg="#ac530e")
            self.hint.set(warnings[0] if warnings else "表格已计入各出口的独立设置。" if on else "关闭时使用原始阻抗，\n仍逐步计算脉动血流。")
            self.start.configure(state="normal")
        except (ValueError, TypeError, KeyError, OverflowError, ZeroDivisionError, tk.TclError) as e:
            self.note.configure(fg="#ac530e")
            self.hint.set("请填写有效的数值。" if "literal" in str(e) or "convert" in str(e) else str(e))
        self.plot()

    def edit_outlet(self):
        if self.child or self.settings_button.instate(["disabled"]) or not self.beds.selection():
            return
        key = self.beds.selection()[0]
        def refresh():
            self.preview()
            self.beds.selection_set(key)
            self.beds.see(key)
        for node, model, target in outlets(self.cfg):
            if str(node) == key:
                return OutletSettings(self.app, f"节点 {node} · {model}", target, self.config()["regulation"],
                                      float(self.cfg["solver"].get("Period", 1)), refresh)

    def plot(self, *_):
        canvas = self.canvas
        canvas.delete("all")
        w, h = canvas.winfo_width(), canvas.winfo_height()
        selected = self.beds.selection()
        data = self.series.get(selected[0]) if selected else None
        self.caption.configure(text="末梢直流阻力   ·   Pa·s/m³")
        if not data:
            canvas.create_text(w/2, h/2, text="启用调节并运行后，选择上方节点查看阻力曲线。" if self.enabled.get()
                               else "当前使用固定负载。", fill=MUTED, font=(FONT, 10))
            return
        self.caption.configure(text=f"节点 {selected[0]}   ·   直流阻力 (Pa·s/m³)   ·   已更新 {data[-1][2]} 次")
        y = [r for _, r, _ in data]
        margin = max((max(y)-min(y))*.16, max(y)*.002)
        lo, hi = min(y)-margin, max(y)+margin
        for j in range(4):
            py = 12 + (h-46)*j/3
            canvas.create_line(100, py, w-20, py, fill="#e2eaed")
            canvas.create_text(94, py, text=f"{hi-(hi-lo)*j/3:.4g}", anchor="e", fill=MUTED)
        points = []
        for t, r, _ in data:
            x, py = 100 + (w-120)*t/data[-1][0], 12 + (h-46)*(hi-r)/(hi-lo)
            if points:
                points.extend([x, points[-1]])
            points.extend([x, py])
        if len(points) >= 4:
            canvas.create_line(*points, fill=TEAL, width=2)
        canvas.create_oval(x-3, py-3, x+3, py+3, fill=TEAL, outline="")
        for j in range(5):
            canvas.create_text(100+(w-120)*j/4, h-16, text=f"{j*data[-1][0]/4:.3g} s", fill=MUTED)

    def open(self):
        path = filedialog.askopenfilename(filetypes=[("YAML", "*.yaml *.yml")])
        if path:
            self.load(Path(path))

    def choose_bin(self):
        path = filedialog.askdirectory(title="选择包含 eon-micro 和 HREATS-TFBLAB 的目录")
        if path:
            self.solver_dir = Path(path)
            self.status.set(path)

    def save(self):
        try:
            cfg = self.config()
            dest = filedialog.asksaveasfilename(defaultextension=".yaml", initialfile=self.source.stem+"-edit.yaml")
            if dest:
                if Path(dest).resolve() == self.source.resolve():
                    raise ValueError("请使用新的文件名，以保留原始算例。")
                simulation(cfg, self.source, Path(dest))
                self.status.set("已另存配置  " + Path(dest).name)
        except (OSError, ValueError, KeyError, OverflowError, ZeroDivisionError) as e:
            messagebox.showerror("无法另存配置", str(e))

    def run(self):
        if self.child:
            if self.child.poll() is None:
                self.stopping = True
                self.child.terminate()
                self.start.configure(state="disabled")
                self.status.set("正在停止计算…")
            return
        try:
            cfg = self.config()
            micro = "microcirculation" in cfg
            exe = binary(self.solver_dir, micro)
            if not exe.is_file():
                raise FileNotFoundError(exe)
            self.output.mkdir(exist_ok=True, parents=True)
            folder = Path(tempfile.mkdtemp(prefix=datetime.now().strftime("%Y%m%d-%H%M%S-"), dir=self.output))
            simulation(cfg, self.source, folder/"case.yaml", run=True)
            args = ["case.yaml", "trace.csv"] if micro else ["-i", "case.yaml"]
            with (folder/"run.log").open("wb") as log:
                self.child = subprocess.Popen([str(exe), *args], cwd=folder, stdout=log,
                                              stderr=subprocess.STDOUT, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            self.work = folder
            self.ledger = folder/("trace.regulation.csv" if micro else "results/regulation.csv")
            self.busy(True)
            self.status.set("正在计算   ·   " + exe.name)
            self.app.after(150, self.poll)
        except (OSError, ValueError, KeyError, OverflowError, ZeroDivisionError) as e:
            messagebox.showerror("无法运行", str(e))

    def busy(self, running):
        for w in [self.open_button, self.toggle, self.save_button, self.bin_button, self.widgets[-1]]:
            w.configure(state="disabled" if running else "normal")
        for w in self.widgets[:-1] + [self.pulse_check, self.settings_button]:
            w.configure(state="disabled" if running or not self.enabled.get() else "normal")
        self.presets.configure(state="disabled" if running else "readonly")
        self.start.configure(text="停止计算" if running else "运行算例", state="normal")
        self.results.configure(state="normal")
        self.series = {}
        self.plot()

    def poll(self):
        if self.child.poll() is None:
            self.app.after(150, self.poll)
            return
        code, self.child = self.child.returncode, None
        self.busy(False)
        if self.stopping:
            self.stopping = False
            self.status.set("已停止计算。结果目录中只保留中断前的数据。")
            return
        if code:
            text = (self.work/"run.log").read_text(encoding="utf-8", errors="replace")
            self.status.set("计算未完成。请查看结果目录中的 run.log。")
            if text.strip():
                messagebox.showerror("计算未完成", text.strip().splitlines()[-1])
            return
        try:
            self.series = read_ledger(self.ledger)
        except (OSError, KeyError, ValueError, TypeError, csv.Error) as e:
            self.status.set("无法读取逐拍记录。请核对求解器版本。")
            messagebox.showerror("无法读取调节记录", str(e))
            return
        if self.enabled.get() and not self.series:
            self.status.set("计算完成，未获得完整调节记录。请核对时长、开关和求解器版本。")
        else:
            self.status.set("计算完成   ·   " + self.work.name)
        self.plot()

    def show_results(self):
        if os.name == "nt":
            os.startfile(self.work)
        else:
            subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", str(self.work)])

    def close(self):
        if self.child and self.child.poll() is None:
            if not messagebox.askyesno("退出", "计算仍在进行，确定停止并退出吗？"):
                return
            self.child.terminate()
            self.child.wait()
        self.app.destroy()


if __name__ == "__main__":
    window = tk.Tk()
    Panel(window, Path(sys.argv[1]).resolve() if len(sys.argv)>1 else None)
    window.mainloop()
