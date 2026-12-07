"""End-to-end CLI tests (run through the real argument parser)."""

import os

import numpy as np
import pytest

from lcs2d.cli import main
from lcs2d.result import LCSResult


@pytest.fixture()
def gyre_file(tmp_path):
    path = str(tmp_path / "gyre.npz")
    main(["gyre", "--nx", "101", "--ny", "51", "-o", path, "--quiet"])
    return path


class TestGyre:
    def test_creates_field(self, gyre_file):
        assert os.path.exists(gyre_file)
        with np.load(gyre_file) as data:
            assert data["u"].shape == (51, 101)


class TestCoast:
    def test_creates_field(self, tmp_path):
        path = str(tmp_path / "coast.npz")
        main(["coast", "--res", "0.25", "-o", path, "--quiet"])
        with np.load(path) as data:
            assert data["u"].shape == (33, 185)
            assert np.all(data["u"][0] == 0.0)  # land: no flow


class TestFTLE:
    def test_full_run(self, tmp_path, gyre_file):
        out = str(tmp_path / "out" / "ftle")
        main(["ftle", gyre_file, "--t", "5", "--res", "0.05",
              "-o", out, "--quiet"])
        for ext in (".npz", ".csv", ".png"):
            assert os.path.exists(out + ext), f"missing {ext}"
        res = LCSResult.load_npz(out + ".npz")
        assert res.kind == "ftle"
        assert np.isfinite(res.values).all()
        assert res.values.max() > 0

    def test_backward_flag(self, tmp_path, gyre_file):
        out = str(tmp_path / "ftle_bwd")
        main(["ftle", gyre_file, "--t", "5", "--backward", "--res", "0.1",
              "-o", out, "--no-plot", "--no-csv", "--quiet"])
        res = LCSResult.load_npz(out + ".npz")
        assert res.params["t"] == -5.0

    def test_missing_file_polite_error(self, tmp_path, capsys):
        with pytest.raises(SystemExit):
            main(["ftle", str(tmp_path / "nope.npz"), "--t", "5"])


class TestFSLE:
    def test_full_run(self, tmp_path, gyre_file):
        out = str(tmp_path / "fsle")
        main(["fsle", gyre_file, "--t-max", "20", "--res", "0.1",
              "-o", out, "--no-plot", "--quiet"])
        res = LCSResult.load_npz(out + ".npz")
        assert res.kind == "fsle"
        assert (res.values >= 0).all()
        assert "tau" in res.extra


class TestAdvect:
    def test_full_run(self, tmp_path, gyre_file):
        out = str(tmp_path / "traj")
        main(["advect", gyre_file, "--t", "2", "--res", "0.1",
              "--save-every", "10", "-o", out, "--no-plot", "--quiet"])
        with np.load(out + ".npz") as data:
            assert data["x"].shape[0] == data["t"].shape[0]
            assert data["x"].shape[0] > 2


class TestInfo:
    def test_prints_summary(self, gyre_file, capsys):
        main(["info", gyre_file])
        out = capsys.readouterr().out
        assert "double gyre" in out
        assert "suggested dt" in out


class TestErrors:
    def test_gyre_adds_npz_extension(self, tmp_path, capsys):
        out = str(tmp_path / "plain")
        main(["gyre", "--nx", "21", "--ny", "11", "-o", out])
        assert os.path.exists(out + ".npz")
        assert out + ".npz" in capsys.readouterr().out

    def test_zero_field_is_a_polite_error(self, tmp_path):
        from lcs2d import VelocityField
        path = str(tmp_path / "still.npz")
        x = np.arange(3.0)
        VelocityField(x, x, np.zeros((3, 3)), np.zeros((3, 3))).save(path)
        main(["info", path, "--quiet"])  # warns, does not crash
        with pytest.raises(SystemExit, match="zero velocity"):
            main(["ftle", path, "--t", "1", "--quiet"])

    def test_bad_parameter_is_a_polite_error(self, gyre_file):
        with pytest.raises(SystemExit, match="res must be positive"):
            main(["ftle", gyre_file, "--t", "1", "--res", "0", "--quiet"])


class TestPlots:
    def test_plots_leave_backend_alone(self):
        import matplotlib
        before = matplotlib.get_backend()
        import lcs2d.plots  # noqa: F401
        assert matplotlib.get_backend() == before

    def test_degenerate_results_plot_and_summarize(self, tmp_path):
        from lcs2d.plots import plot_result
        for values in (np.full((2, 3), np.nan), np.full((2, 3), 3.0)):
            res = LCSResult("fsle", np.arange(3.0), np.arange(2.0), values)
            plot_result(res, str(tmp_path / "r.png"))
            assert "FSLE" in res.summary()


class TestNewDiagnostics:
    def test_s2_with_robust_set(self, tmp_path, gyre_file):
        out = str(tmp_path / "s2")
        main(["s2", gyre_file, "--t", "4", "--res", "0.1", "--h", "0.02",
              "--v-r", "0.01", "--robust-length", "0.05", "-o", out,
              "--quiet"])
        res = LCSResult.load_npz(out + ".npz")
        assert res.kind == "s2"
        assert res.extra["robust"].dtype == bool
        assert os.path.exists(out + ".png")

    def test_s2_robust_needs_scales(self, tmp_path, gyre_file):
        with pytest.raises(SystemExit):
            main(["s2", gyre_file, "--t", "4", "--res", "0.1",
                  "--robust-length", "0.05", "-o", str(tmp_path / "x"),
                  "--quiet"])

    def test_ld(self, tmp_path, gyre_file):
        out = str(tmp_path / "ld")
        main(["ld", gyre_file, "--tau", "3", "--res", "0.1", "--p", "0.5",
              "-o", out, "--quiet", "--no-plot"])
        assert LCSResult.load_npz(out + ".npz").kind == "ld"

    def test_traj(self, tmp_path, gyre_file):
        out = str(tmp_path / "tr")
        main(["traj", gyre_file, "--t", "3", "--res", "0.1", "-o", out,
              "--quiet", "--no-plot", "--no-csv"])
        for kind in ("tse", "tse_bar", "tra_bar"):
            assert LCSResult.load_npz(f"{out}_{kind}.npz").kind == kind

    def test_tracks(self, tmp_path):
        t = np.linspace(0.0, 6.0, 61)
        path = tmp_path / "tracks.csv"
        rows = ["id,t,x,y"] + [f"a,{s},{np.cos(s)},{np.sin(s)}" for s in t]
        path.write_text("\n".join(rows) + "\n", encoding="utf-8")
        out = str(tmp_path / "diag")
        main(["tracks", str(path), "-o", out, "--quiet"])
        table = np.genfromtxt(out + ".csv", delimiter=",", names=True,
                              dtype=None, encoding="utf-8")
        assert abs(float(table["tra_bar"]) - 1.0) < 1e-3

    def test_ftle_on_exit_nan(self, tmp_path, gyre_file):
        out = str(tmp_path / "f")
        main(["ftle", gyre_file, "--t", "3", "--res", "0.1", "--on-exit",
              "nan", "-o", out, "--quiet", "--no-plot"])
        res = LCSResult.load_npz(out + ".npz")
        assert res.params["on_exit"] == "nan"
