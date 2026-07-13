from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Import Matplotlib before PySide6.  On some Python 3.12/pyenv installations,
# importing PySide6 first installs Shiboken's feature-import hook before
# python-dateutil imports `six`, which can raise:
# AttributeError: '_SixMetaPathImporter' object has no attribute '_path'
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog,
    QFormLayout, QHBoxLayout, QHeaderView, QLabel, QMainWindow, QMessageBox,
    QPushButton, QSpinBox, QSplitter, QStatusBar, QTableWidget,
    QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget, QInputDialog
)

from fitter import (
    FitResult, automatic_guesses, distribution_from_number, fit_modes,
    mode_dndln, multimode_dndln
)


HEADERS = [
    "N guess", "N lower", "N upper",
    "Dg guess (µm)", "Dg lower", "Dg upper",
    "σg guess", "σg lower", "σg upper",
    "Lock", "Show",
]


class FitWorker(QThread):
    completed = Signal(object)
    failed = Signal(str)

    def __init__(self, kwargs):
        super().__init__()
        self.kwargs = kwargs

    def run(self):
        try:
            self.completed.emit(fit_modes(**self.kwargs))
        except Exception as exc:
            self.failed.emit(f"{type(exc).__name__}: {exc}")


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Aerosol multi-lognormal mode fitter")
        self.resize(1500, 900)

        self.d_um = np.array([])
        self.y_ln = np.array([])
        self.filename = ""
        self.fit_result: FitResult | None = None
        self.worker = None
        self.selected_mode = None
        self.drag_start = None
        self.preserve_limits = True

        self._build_ui()
        self.set_mode_count(3)
        self.statusBar().showMessage("Load a two-column particle-size distribution.")

    def _build_ui(self):
        self.setStatusBar(QStatusBar())

        file_menu = self.menuBar().addMenu("&File")
        open_action = QAction("&Open…", self)
        open_action.triggered.connect(self.load_file)
        file_menu.addAction(open_action)
        export_action = QAction("Export fit &CSV…", self)
        export_action.triggered.connect(self.export_csv)
        file_menu.addAction(export_action)
        fig_action = QAction("Export &figure…", self)
        fig_action.triggered.connect(self.export_figure)
        file_menu.addAction(fig_action)
        file_menu.addSeparator()
        file_menu.addAction("Exit", self.close)

        splitter = QSplitter(Qt.Horizontal)
        splitter.setChildrenCollapsible(False)
        self.setCentralWidget(splitter)

        controls = QWidget()
        left = QVBoxLayout(controls)

        load_btn = QPushButton("Load CSV / text / Excel file")
        load_btn.clicked.connect(self.load_file)
        left.addWidget(load_btn)

        form = QFormLayout()
        self.d_unit = QComboBox()
        self.d_unit.addItems(["µm", "nm", "mm", "m"])
        form.addRow("Diameter unit", self.d_unit)

        self.c_unit = QComboBox()
        self.c_unit.addItems(["cm⁻³", "m⁻³"])
        form.addRow("Concentration unit", self.c_unit)

        self.input_kind = QComboBox()
        self.input_kind.addItems(["dN/dlog10D", "dN/dlnD", "dN/dD"])
        form.addRow("Input distribution", self.input_kind)

        self.mode_count = QSpinBox()
        self.mode_count.setRange(1, 12)
        self.mode_count.setValue(3)
        self.mode_count.valueChanged.connect(self.set_mode_count)
        form.addRow("Number of modes", self.mode_count)

        self.starts = QSpinBox()
        self.starts.setRange(1, 500)
        self.starts.setValue(40)
        form.addRow("Random starts", self.starts)

        self.objective = QComboBox()
        self.objective.addItems(["Log", "Linear"])
        form.addRow("Objective", self.objective)

        self.floor = QDoubleSpinBox()
        self.floor.setDecimals(9)
        self.floor.setRange(1e-12, 0.5)
        self.floor.setValue(1e-6)
        self.floor.setSingleStep(1e-6)
        form.addRow("Log-fit floor", self.floor)

        self.plot_kind = QComboBox()
        self.plot_kind.addItems(["Number", "Surface area", "Volume", "Mass"])
        self.plot_kind.currentTextChanged.connect(lambda _: self.replot())
        form.addRow("Plot distribution", self.plot_kind)

        self.density = QDoubleSpinBox()
        self.density.setRange(0.01, 30.0)
        self.density.setValue(1.0)
        self.density.setSuffix(" g cm⁻³")
        self.density.valueChanged.connect(lambda _: self.replot())
        form.addRow("Particle density", self.density)
        left.addLayout(form)

        opts = QHBoxLayout()
        self.spacing_weight = QCheckBox("Bin-spacing weights")
        self.spacing_weight.setChecked(True)
        opts.addWidget(self.spacing_weight)
        self.show_modes = QCheckBox("Individual modes")
        self.show_modes.setChecked(True)
        self.show_modes.toggled.connect(lambda _: self.replot())
        opts.addWidget(self.show_modes)
        left.addLayout(opts)

        self.keep_limits = QCheckBox("Preserve plot limits after fitting")
        self.keep_limits.setChecked(True)
        self.keep_limits.toggled.connect(lambda v: setattr(self, "preserve_limits", v))
        left.addWidget(self.keep_limits)

        guess_btn = QPushButton("Automatic initial guesses")
        guess_btn.clicked.connect(self.auto_guess)
        left.addWidget(guess_btn)

        self.table = QTableWidget()
        self.table.setColumnCount(len(HEADERS))
        self.table.setHorizontalHeaderLabels(HEADERS)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.verticalHeader().setVisible(True)
        self.table.itemChanged.connect(self.table_changed)
        left.addWidget(self.table, 1)

        buttons = QHBoxLayout()
        self.fit_btn = QPushButton("FIT")
        self.fit_btn.setStyleSheet("font-weight: bold; padding: 8px")
        self.fit_btn.clicked.connect(self.run_fit)
        buttons.addWidget(self.fit_btn)
        refine = QPushButton("Refine fit")
        refine.clicked.connect(self.refine_fit)
        buttons.addWidget(refine)
        left.addLayout(buttons)

        compare = QPushButton("Compare mode counts (BIC)")
        compare.clicked.connect(self.compare_modes)
        left.addWidget(compare)

        export = QPushButton("Export fitted parameters and curves")
        export.clicked.connect(self.export_csv)
        left.addWidget(export)

        self.metrics = QLabel("No fit")
        self.metrics.setWordWrap(True)
        left.addWidget(self.metrics)

        splitter.addWidget(controls)

        plot_widget = QWidget()
        pv = QVBoxLayout(plot_widget)
        self.figure = Figure(constrained_layout=True)
        self.ax = self.figure.add_subplot(211)
        self.resid_ax = self.figure.add_subplot(212, sharex=self.ax)
        self.canvas = FigureCanvasQTAgg(self.figure)
        pv.addWidget(NavigationToolbar2QT(self.canvas, self))
        pv.addWidget(self.canvas, 1)
        splitter.addWidget(plot_widget)
        splitter.setSizes([500, 1000])

        self.canvas.mpl_connect("button_press_event", self.on_press)
        self.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.canvas.mpl_connect("button_release_event", self.on_release)
        self.canvas.mpl_connect("scroll_event", self.on_scroll)

    def set_mode_count(self, count):
        old = self.table.rowCount()
        self.table.blockSignals(True)
        self.table.setRowCount(count)
        dgs = np.geomspace(0.03, 1.0, count)
        defaults = []
        for i in range(count):
            defaults.append([1e3, 1e-3, 1e10, dgs[i], max(dgs[i] / 20, 1e-5),
                             dgs[i] * 20, 1.6, 1.02, 4.0])
        for r in range(count):
            for c in range(9):
                if r >= old or self.table.item(r, c) is None:
                    self.table.setItem(r, c, QTableWidgetItem(f"{defaults[r][c]:.7g}"))
            for c in (9, 10):
                if r >= old or self.table.item(r, c) is None:
                    item = QTableWidgetItem()
                    item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
                    item.setCheckState(Qt.Unchecked if c == 9 else Qt.Checked)
                    self.table.setItem(r, c, item)
        self.table.blockSignals(False)
        self.fit_result = None
        self.replot()

    def load_file(self):
        fn, _ = QFileDialog.getOpenFileName(
            self, "Load particle-size distribution", "",
            "Data files (*.csv *.txt *.dat *.xlsx *.xls);;All files (*)"
        )
        if not fn:
            return
        try:
            if Path(fn).suffix.lower() in {".xlsx", ".xls"}:
                raw = pd.read_excel(fn, header=None)
            else:
                try:
                    raw = pd.read_csv(fn, sep=None, engine="python", comment="#", header=None)
                except Exception:
                    raw = pd.read_csv(fn, delim_whitespace=True, comment="#", header=None)
            numeric = raw.apply(pd.to_numeric, errors="coerce").dropna(how="all")
            numeric = numeric.dropna(subset=[numeric.columns[0], numeric.columns[1]])
            d = numeric.iloc[:, 0].to_numpy(float)
            y = numeric.iloc[:, 1].to_numpy(float)
            self._set_data(d, y)
            self.filename = fn
            self.statusBar().showMessage(f"Loaded {len(self.d_um)} points from {Path(fn).name}")
            self.auto_guess()
            self.replot(autoscale=True)
        except Exception as exc:
            QMessageBox.critical(self, "Could not load file", str(exc))

    def _set_data(self, d, y):
        du = self.d_unit.currentText()
        factor = {"nm": 1e-3, "µm": 1.0, "mm": 1e3, "m": 1e6}[du]
        d_um = np.asarray(d) * factor

        cu = self.c_unit.currentText()
        cfactor = 1.0 if cu == "cm⁻³" else 1e-6
        y = np.asarray(y) * cfactor

        kind = self.input_kind.currentText()
        if kind == "dN/dlog10D":
            y_ln = y / np.log(10.0)
        elif kind == "dN/dlnD":
            y_ln = y
        else:
            y_ln = y * d_um

        good = np.isfinite(d_um) & np.isfinite(y_ln) & (d_um > 0) & (y_ln >= 0)
        order = np.argsort(d_um[good])
        self.d_um = d_um[good][order]
        self.y_ln = y_ln[good][order]
        self.fit_result = None

    def read_table(self):
        n = self.table.rowCount()
        vals = np.zeros((n, 9))
        for r in range(n):
            for c in range(9):
                item = self.table.item(r, c)
                vals[r, c] = float(item.text())
        initial = vals[:, [0, 3, 6]]
        lower = vals[:, [1, 4, 7]]
        upper = vals[:, [2, 5, 8]]
        if np.any(initial <= lower) or np.any(initial >= upper):
            raise ValueError("Every initial value must lie strictly between its lower and upper bound.")
        if np.any(lower[:, 2] <= 1.0):
            raise ValueError("All lower σg bounds must be greater than 1.")
        return initial, lower, upper

    def write_guesses(self, params):
        self.table.blockSignals(True)
        for r, (N, dg, sg) in enumerate(params):
            for c, value in zip((0, 3, 6), (N, dg, sg)):
                self.table.item(r, c).setText(f"{value:.8g}")
        self.table.blockSignals(False)

    def auto_guess(self):
        if self.d_um.size == 0:
            return
        try:
            guesses = automatic_guesses(self.d_um, self.y_ln, self.mode_count.value())
            self.table.blockSignals(True)
            dmin, dmax = self.d_um.min(), self.d_um.max()
            for r, (N, dg, sg) in enumerate(guesses):
                values = [
                    N, max(N * 1e-4, 1e-8), max(N * 1e4, N * 1.01),
                    dg, max(dmin / 5, 1e-7), dmax * 5,
                    sg, 1.01, 5.0,
                ]
                for c, v in enumerate(values):
                    self.table.item(r, c).setText(f"{v:.8g}")
            self.table.blockSignals(False)
            self.replot()
        except Exception as exc:
            QMessageBox.warning(self, "Automatic guesses", str(exc))

    def run_fit(self):
        if self.d_um.size == 0:
            QMessageBox.information(self, "No data", "Load a data file first.")
            return
        try:
            initial, lower, upper = self.read_table()
        except Exception as exc:
            QMessageBox.warning(self, "Invalid parameters", str(exc))
            return

        kwargs = dict(
            d_um=self.d_um, y_ln=self.y_ln,
            initial=initial, lower=lower, upper=upper,
            objective=self.objective.currentText(),
            starts=self.starts.value(),
            floor_fraction=self.floor.value(),
            weight_by_spacing=self.spacing_weight.isChecked(),
        )
        self.fit_btn.setEnabled(False)
        self.statusBar().showMessage("Fitting…")
        self.worker = FitWorker(kwargs)
        self.worker.completed.connect(self.fit_finished)
        self.worker.failed.connect(self.fit_failed)
        self.worker.start()

    def refine_fit(self):
        if self.fit_result is not None:
            self.write_guesses(self.fit_result.params)
        self.run_fit()

    def fit_finished(self, result):
        self.fit_btn.setEnabled(True)
        self.fit_result = result
        self.write_guesses(result.params)
        self.metrics.setText(
            f"RMSE: {result.rmse:.5g}    RSS: {result.rss:.5g}\n"
            f"AIC: {result.aic:.3f}    BIC: {result.bic:.3f}\n"
            f"Success: {result.success}; evaluations: {result.nfev}"
        )
        self.statusBar().showMessage("Fit complete.")
        self.replot()

    def fit_failed(self, message):
        self.fit_btn.setEnabled(True)
        self.statusBar().showMessage("Fit failed.")
        QMessageBox.critical(self, "Fit failed", message)

    def table_changed(self, _item):
        if self.d_um.size:
            self.fit_result = None
            self.replot()

    def _current_params(self):
        if self.fit_result is not None:
            return self.fit_result.params
        try:
            return self.read_table()[0]
        except Exception:
            return None

    def replot(self, autoscale=False):
        old_xlim = self.ax.get_xlim()
        old_ylim = self.ax.get_ylim()
        old_rylim = self.resid_ax.get_ylim()

        self.ax.clear()
        self.resid_ax.clear()
        if self.d_um.size == 0:
            self.ax.set_xscale("log")
            self.ax.set_yscale("log")
            self.ax.set_title("Load a particle-size distribution")
            self.canvas.draw_idle()
            return

        kind = self.plot_kind.currentText()
        density = self.density.value()
        obs = distribution_from_number(self.d_um, self.y_ln, kind, density)
        self.ax.plot(self.d_um, obs, "o", markersize=4, label="Observed")

        params = self._current_params()
        model_ln = None
        if params is not None:
            model_ln = multimode_dndln(self.d_um, params)
            total = distribution_from_number(self.d_um, model_ln, kind, density)
            self.ax.plot(self.d_um, total, "-", linewidth=2, label="Total model")
            if self.show_modes.isChecked():
                for i, row in enumerate(params):
                    show_item = self.table.item(i, 10)
                    if show_item is not None and show_item.checkState() == Qt.Checked:
                        component = distribution_from_number(
                            self.d_um, mode_dndln(self.d_um, *row), kind, density
                        )
                        self.ax.plot(self.d_um, component, "--", linewidth=1.2, label=f"Mode {i+1}")

        self.ax.set_xscale("log")
        positive = obs[obs > 0]
        if positive.size and positive.max() / positive.min() > 30:
            self.ax.set_yscale("log")
        self.ax.grid(True, which="both", alpha=0.25)
        self.ax.set_ylabel(self.y_label(kind))
        self.ax.legend(loc="best")

        if model_ln is not None:
            threshold = max(self.y_ln.max() * self.floor.value(), np.finfo(float).tiny)
            if self.objective.currentText() == "Log":
                resid = np.log10(np.maximum(model_ln, threshold)) - np.log10(np.maximum(self.y_ln, threshold))
                self.resid_ax.set_ylabel("log₁₀ residual")
            else:
                resid = model_ln - self.y_ln
                self.resid_ax.set_ylabel("Residual")
            self.resid_ax.axhline(0.0, linewidth=1)
            self.resid_ax.plot(self.d_um, resid, ".-")
        self.resid_ax.set_xscale("log")
        self.resid_ax.set_xlabel("Particle diameter (µm)")
        self.resid_ax.grid(True, which="both", alpha=0.25)

        # Preserve the exact user's zoom/view after fitting or table changes.
        if self.preserve_limits and not autoscale and old_xlim[0] > 0:
            self.ax.set_xlim(old_xlim)
            self.ax.set_ylim(old_ylim)
            self.resid_ax.set_ylim(old_rylim)
        else:
            self.ax.relim(); self.ax.autoscale_view()
            self.resid_ax.relim(); self.resid_ax.autoscale_view()

        self.canvas.draw_idle()

    @staticmethod
    def y_label(kind):
        return {
            "Number": "dN/dlnD (cm⁻³)",
            "Surface area": "dS/dlnD (µm² cm⁻³)",
            "Volume": "dV/dlnD (µm³ cm⁻³)",
            "Mass": "dM/dlnD (g cm⁻³)",
        }[kind]

    def export_csv(self):
        if self.d_um.size == 0:
            return
        fn, _ = QFileDialog.getSaveFileName(self, "Export fit", "aerosol_fit.csv", "CSV (*.csv)")
        if not fn:
            return
        params = self._current_params()
        model = multimode_dndln(self.d_um, params) if params is not None else np.full_like(self.d_um, np.nan)
        curves = pd.DataFrame({
            "diameter_um": self.d_um,
            "observed_dN_dlnD_cm-3": self.y_ln,
            "model_dN_dlnD_cm-3": model,
        })
        for i, row in enumerate(params if params is not None else []):
            curves[f"mode_{i+1}_dN_dlnD_cm-3"] = mode_dndln(self.d_um, *row)
        param_df = pd.DataFrame(params, columns=["N_cm-3", "Dg_um", "sigma_g"]) if params is not None else pd.DataFrame()
        base = Path(fn)
        curves.to_csv(base, index=False)
        param_df.to_csv(base.with_name(base.stem + "_parameters.csv"), index=False)
        self.statusBar().showMessage(f"Exported {base.name} and parameter table.")

    def export_figure(self):
        fn, _ = QFileDialog.getSaveFileName(
            self, "Export figure", "aerosol_fit.png",
            "PNG (*.png);;SVG (*.svg);;PDF (*.pdf)"
        )
        if fn:
            self.figure.savefig(fn, dpi=300)

    def compare_modes(self):
        if self.d_um.size == 0:
            return
        max_modes, ok = QInputDialog.getInt(
            self, "Compare mode counts", "Maximum number of modes:",
            min(6, self.mode_count.maximum()), 1, self.mode_count.maximum()
        )
        if not ok:
            return
        rows = []
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for nm in range(1, max_modes + 1):
                initial = automatic_guesses(self.d_um, self.y_ln, nm)
                dmin, dmax = self.d_um.min(), self.d_um.max()
                lower = np.column_stack([
                    np.maximum(initial[:, 0] * 1e-5, 1e-10),
                    np.full(nm, max(dmin / 10, 1e-8)),
                    np.full(nm, 1.01),
                ])
                upper = np.column_stack([
                    np.maximum(initial[:, 0] * 1e5, 1e3),
                    np.full(nm, dmax * 10),
                    np.full(nm, 5.0),
                ])
                r = fit_modes(
                    self.d_um, self.y_ln, initial, lower, upper,
                    objective=self.objective.currentText(),
                    starts=max(8, min(self.starts.value(), 25)),
                    floor_fraction=self.floor.value(),
                    weight_by_spacing=self.spacing_weight.isChecked(),
                    seed=1000 + nm,
                )
                rows.append((nm, r.bic, r.aic, r.rmse))
        except Exception as exc:
            QMessageBox.critical(self, "Model comparison failed", str(exc))
            return
        finally:
            QApplication.restoreOverrideCursor()

        best = min(rows, key=lambda x: x[1])[0]
        text = "Modes       BIC          AIC          RMSE\n"
        for nm, bic, aic, rmse in rows:
            mark = "  ← lowest BIC" if nm == best else ""
            text += f"{nm:5d}  {bic:11.3f}  {aic:11.3f}  {rmse:11.5g}{mark}\n"
        QMessageBox.information(self, "Mode-count comparison", text)

    # Interactive mode editing -------------------------------------------------
    def nearest_mode(self, event):
        params = self._current_params()
        if params is None or event.xdata is None or event.ydata is None:
            return None
        kind = self.plot_kind.currentText()
        values = []
        for i, row in enumerate(params):
            peak_y = distribution_from_number(
                np.array([row[1]]), mode_dndln(np.array([row[1]]), *row),
                kind, self.density.value()
            )[0]
            dx = abs(np.log(event.xdata / row[1]))
            if event.ydata > 0 and peak_y > 0:
                dy = abs(np.log(event.ydata / peak_y))
            else:
                dy = abs(event.ydata - peak_y) / max(abs(peak_y), 1e-30)
            values.append(dx + 0.35 * dy)
        idx = int(np.argmin(values))
        return idx if values[idx] < 1.2 else None

    def on_press(self, event):
        if event.inaxes != self.ax or event.button != 1:
            return
        idx = self.nearest_mode(event)
        if idx is None:
            return
        self.selected_mode = idx
        params = self._current_params()
        self.drag_start = (event.xdata, event.ydata, params.copy())

    def on_motion(self, event):
        if self.drag_start is None or event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        x0, y0, params = self.drag_start
        i = self.selected_mode
        if x0 > 0 and event.xdata > 0:
            params[i, 1] *= event.xdata / x0
        if y0 is not None and y0 > 0 and event.ydata > 0:
            params[i, 0] *= event.ydata / y0
        self.write_guesses(params)
        self.fit_result = None
        self.replot()

    def on_release(self, _event):
        self.drag_start = None

    def on_scroll(self, event):
        if event.inaxes != self.ax:
            return
        idx = self.nearest_mode(event)
        if idx is None:
            idx = self.selected_mode
        if idx is None:
            return
        params = self._current_params()
        factor = 1.06 if event.step > 0 else 1 / 1.06
        params[idx, 2] = np.clip(1.0 + (params[idx, 2] - 1.0) * factor, 1.011, 8.0)
        self.selected_mode = idx
        self.write_guesses(params)
        self.fit_result = None
        self.replot()


def main():
    app = QApplication(sys.argv)
    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
