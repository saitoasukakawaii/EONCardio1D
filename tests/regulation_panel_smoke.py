"""Optional Tk integration check. Run with a display and both built executables."""
from pathlib import Path
import sys
import tempfile
import time
import tkinter as tk
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import regulation_panel as ui


def run(app, panel):
    panel.start.invoke()
    assert panel.child is not None
    limit = time.monotonic() + 90
    while panel.child is not None:
        app.update()
        if time.monotonic() > limit:
            panel.child.kill()
            panel.child.wait()
            raise TimeoutError("Solver did not exit")
        time.sleep(.02)
    app.update()
    assert "计算完成" in panel.status.get(), panel.status.get()


def main():
    app = tk.Tk()
    app.withdraw()
    folder = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else None
    try:
        with tempfile.TemporaryDirectory() as tmp, patch.object(
                ui.messagebox, "showerror", side_effect=lambda *a: sys.exit(str(a))):
            output = Path(tmp)
            panel = ui.Panel(app, solver_dir=folder, output=output)
            app.update()
            assert not panel.enabled.get()
            assert "disabled" in panel.widgets[0].state()
            run(app, panel)
            assert not panel.ledger.exists()
            off = panel.work
            panel.toggle.invoke()
            assert panel.enabled.get()
            assert "disabled" not in panel.widgets[0].state()
            assert panel.beds.set("2", "beats") == "3 拍"
            panel.values["tau"].set("0")
            assert panel.start.instate(["disabled"])
            panel.values["tau"].set("300")
            assert "延长" in panel.hint.get()
            panel.values["tau"].set("24")
            run(app, panel)
            assert panel.work != off and panel.series["2"][-1][-1] == 3
            for path in list(ui.PRESETS.values())[1:3]:
                panel.load(path)
                run(app, panel)
            assert set(panel.series) == {"3", "4"}
            assert panel.series["3"][-1][-1] == 3 and panel.series["4"][-1][-1] == 2
            panel.beds.selection_set("4")
            app.update()
            assert "节点 4" in panel.caption.cget("text")
            panel.values["interval"].set("5")
            panel.values["cycles"].set("12")
            panel.pulse_check.invoke()
            saved = output / "saved.yaml"
            with patch.object(ui.filedialog, "asksaveasfilename", return_value=str(saved)):
                panel.save()
            cfg = ui.yaml.safe_load(saved.read_text(encoding="utf-8"))
            assert cfg["solver"]["cycles"] == 12
            assert cfg["regulation"]["updateCycles"] == 5
            assert not cfg["regulation"]["pulsatility"]
            assert (saved.parent / cfg["network"][0]["inlet file"]).is_file()
            panel.load(saved)
            assert panel.beds.set("3", "beats") == "5 拍" and panel.beds.set("4", "beats") == "4 拍"
            panel.beds.selection_set("4")
            settings = panel.edit_outlet()
            assert settings.values["updateCycles"].get() == "4"
            settings.active.set(False)
            settings.apply()
            assert panel.beds.set("4", "beats") == "关闭"
            run(app, panel)
            assert set(panel.series) == {"3"}
            settings = panel.edit_outlet()
            settings.reset()
            settings.values["tau"].set("48")
            settings.values["updateCycles"].set("0")
            settings.apply()
            assert panel.beds.set("4", "beats") == "6 拍"
            settings = panel.edit_outlet()
            settings.reset()
            settings.apply()
            assert panel.beds.set("4", "beats") == "5 拍"
            panel.values["tau"].set("123.45")
            panel.toggle.invoke()
            assert not panel.config()["regulation"]["enabled"]
            assert panel.config()["regulation"]["tau"] == 123.45
            panel.load(ui.PRESETS["长程对照 · 2250 拍"])
            assert panel.beds.set("2", "beats") == "37 拍"
            panel.start.invoke()
            assert panel.child is not None
            panel.start.invoke()
            limit = time.monotonic() + 30
            while panel.child is not None and time.monotonic() < limit:
                app.update()
                time.sleep(.01)
            assert panel.child is None and "已停止" in panel.status.get()
            assert not panel.start.instate(["disabled"])
            print("regulation panel checks passed")
    finally:
        app.destroy()


if __name__ == "__main__":
    main()
