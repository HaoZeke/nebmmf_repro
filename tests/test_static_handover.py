"""
Tests of the static handover: run_static_handover.py, parse_static_total.py and
the workflows that call them, and of the tables of the benchmark.

The runs use the eOn settings of the repository with the Lennard-Jones potential
in place of the machine learned one, so they need no model and take seconds. The
cluster of seven atoms has a saddle point that is known independently.
"""

import csv
import shutil
import subprocess
import sys
from pathlib import Path

import click
import numpy as np
import pytest
from ase import Atoms
from ase.io import read, write
from eon_schema.config import read_ini
from eon_schema.jobs import results_dat_to_dict
from rgpycrumbs.eon.helpers import write_eon_config

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
CASE_STUDY = ROOT / "case_studies" / "static_switchover"
sys.path.insert(0, str(SCRIPTS))

import parse_static_total as parser  # noqa: E402
import run_static_handover as handover  # noqa: E402

needs_eonclient = pytest.mark.skipif(
    shutil.which("eonclient") is None, reason="needs eonclient"
)

# Pentagonal bipyramid and capped octahedron, the two lowest minima of the
# cluster of seven Lennard-Jones atoms, in units of sigma. (Wales and Doye 1997,
# doi:10.1021/jp970984n; Tsai and Jordan 1993, doi:10.1021/j100145a019)
BIPYRAMID = [
    [0.938015, -0.139965, -0.121935],
    [0.411339, 0.853053, -0.132029],
    [-0.683793, 0.667181, 0.040336],
    [-0.833947, -0.440712, 0.156959],
    [0.168386, -0.939556, 0.056669],
    [0.080840, 0.048630, 0.566063],
    [-0.080840, -0.048630, -0.566063],
]
OCTAHEDRON = [
    [0.891733, -0.112143, -0.175832],
    [0.153674, 0.667399, 0.126865],
    [-0.839055, 0.721728, -0.384503],
    [-0.612876, -0.128993, 0.304755],
    [0.126669, -0.906991, 0.001713],
    [0.378014, -0.182018, 0.814037],
    [-0.098159, -0.058982, -0.687035],
]
# Energies from an eigenvector-following search on the bare potential, in units
# of epsilon, and the smallest curvature at the saddle point.
REACTANT, SADDLE = -16.505384, -15.444734
CURVATURE = 10.0


def run_command(*command, cwd=None):
    run = subprocess.run(
        [str(part) for part in command],
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    assert run.returncode == 0, run.stdout


def run_script(name, *args):
    run_command(sys.executable, SCRIPTS / name, *args)


def lennard_jones(directory, ini, **neb):
    """Settings of the case study with the Lennard-Jones potential.

    It is the one without a cutoff. The energies of `lj` are undefined in eOn
    2.12: it subtracts a shift at the cutoff that it never sets.
    """
    settings = read_ini(CASE_STUDY / "resources" / ini)
    settings["Potential"]["potential"] = "ljcluster"
    del settings["Metatomic"]
    settings.get("Nudged Elastic Band", {}).update(neb)
    if neb:
        # The full bands of the benchmark converge to this force
        settings["Optimizer"]["converged_force"] = 0.05
    directory.mkdir(parents=True)
    write_eon_config(directory, settings)
    return directory / "config.ini"


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """Static handover, CI-NEB and OCI-NEB of the same rearrangement."""
    root = tmp_path_factory.mktemp("lj7")
    for name, positions in (("reactant", BIPYRAMID), ("product", OCTAHEDRON)):
        atoms = Atoms("Ar7", positions=positions, cell=[20, 20, 20], pbc=True)
        atoms.center()
        write(root / f"{name}.con", atoms)
    ends = ("--reactant", root / "reactant.con", "--product", root / "product.con")

    static = root / "static" / "00_lj7"
    config = lennard_jones(root / "band", "config_static_nebci.ini")
    run_script(
        "run_static_handover.py", "neb", *ends,
        "--config", config, "--output-dir", static / "neb",
    )  # fmt: skip
    config = lennard_jones(root / "dimer", "config_static_dimer.ini")
    run_script(
        "run_static_handover.py", "dimer", "--neb-dir", static / "neb",
        "--config", config, "--output-dir", static / "dimer",
    )  # fmt: skip

    for method, ci_mmf in (("cineb", "false"), ("mmf", "true")):
        band = root / "reference" / "00_lj7" / method
        lennard_jones(band, "config_static_nebci.ini", ci_mmf=ci_mmf)
        for name in ("reactant", "product"):
            shutil.copy(root / f"{name}.con", band)
        run_command("eonclient", cwd=band)
    return root


def results(run):
    return results_dat_to_dict((run / "results.dat").read_text())


def summary(root, search_path, *args):
    output = root / "summary.csv"
    run_script("parse_static_total.py", search_path, "-o", output, *args)
    with output.open() as file:
        return list(csv.DictReader(file))


@needs_eonclient
def test_dimer_finds_the_saddle_point(runs):
    static = runs / "static" / "00_lj7"
    band, dimer = results(static / "neb"), results(static / "dimer")
    assert (band["termination_reason"], dimer["termination_reason"]) == (0, 0)

    # The search ends when the norm of all forces F is below 0.05. Its energy is
    # then within F^2 / 2k of the saddle point, to second order.
    assert dimer["potential_energy_saddle"] == pytest.approx(
        SADDLE, abs=0.05**2 / (2 * CURVATURE)
    )
    assert band["energy_reference"] == pytest.approx(REACTANT, abs=1e-5)

    # It starts at the peak of the band, moved by displace_magnitude along the
    # tangent
    start = read(static / "dimer" / "pos.con")
    peak = read(static / "neb" / "peak00_pos.con")
    mode = np.loadtxt(static / "neb" / "peak00_mode.dat")
    moved = read(static / "dimer" / "displacement.con")
    assert np.array_equal(start.positions, peak.positions)
    assert np.loadtxt(static / "dimer" / "direction.dat") == pytest.approx(mode)
    assert moved.positions - start.positions == pytest.approx(0.01 * mode, abs=1e-12)


@needs_eonclient
def test_summary_adds_both_stages_and_compares(runs):
    static, reference = runs / "static" / "00_lj7", runs / "reference" / "00_lj7"
    (row,) = summary(runs, runs / "static", "--reference", runs / "reference")
    band, dimer = results(static / "neb"), results(static / "dimer")
    calls = {
        "NEB_Calls": band["total_force_calls"],
        "MMF_Calls": dimer["total_force_calls"],
        "Total_Calls": band["total_force_calls"] + dimer["total_force_calls"],
        "Calls_CINEB": results(reference / "cineb")["total_force_calls"],
        "Calls_OCINEB": results(reference / "mmf")["total_force_calls"],
    }
    assert {key: int(row[key]) for key in calls} == calls
    assert min(calls.values()) > 0
    assert (row["System"], row["Method"]) == ("00_lj7", "static")
    assert (row["NEB_Status"], row["MMF_Status"]) == ("GOOD", "GOOD")

    # All three find the same saddle point, each within F^2 / 2k in energy and
    # F / k in distance for F = 0.05
    energy, distance = 0.05**2 / (2 * CURVATURE), 0.05 / CURVATURE
    for barrier in ("Barrier", "Barrier_CINEB", "Barrier_OCINEB"):
        assert float(row[barrier]) == pytest.approx(SADDLE - REACTANT, abs=energy)
    for rmsd in ("RMSD_CINEB", "RMSD_OCINEB"):
        assert 0 <= float(row[rmsd]) < 2 * distance


@needs_eonclient
def test_summary_reads_the_archived_layout(runs, tmp_path):
    """Stages first, and calls of the band in the log, as in the archive."""
    static = runs / "static" / "00_lj7"
    archive = tmp_path / "results"
    band = archive / "03_neb" / "00_lj7" / "static"
    shutil.copytree(static / "neb", band)
    shutil.copytree(static / "dimer", archive / "04_mmf" / "00_lj7" / "static")
    lines = (band / "results.dat").read_text().splitlines(keepends=True)
    calls = results(band)["total_force_calls"]
    (band / "results.dat").write_text(
        "".join(line for line in lines if "force_calls" not in line)
    )
    (band / "_potcalls.log").write_text(f"[LJCLUSTER] destroyed after {calls} calls\n")

    assert summary(tmp_path, archive) == summary(tmp_path, runs / "static")


@needs_eonclient
@pytest.mark.parametrize("script", ["parse_results.py", "parse_optbench.py"])
def test_benchmark_table_has_both_methods_in_a_row(runs, tmp_path, script):
    output = tmp_path / "table.csv"
    run_script(script, runs / "reference", "-o", output)
    with output.open() as file:
        (row,) = csv.DictReader(file)
    assert row["System"] == "00_lj7"
    for column, method in (("Time_CINEB", "cineb"), ("Time_MMF", "mmf")):
        text = (runs / "reference" / "00_lj7" / method / "results.dat").read_text()
        (line,) = (line for line in text.splitlines() if "time_seconds" in line)
        assert float(row[column]) == float(line.split()[1])
    # Both bands end at the same saddle point, each within F / k of it
    assert 0 <= float(row["RMSD_Saddle"]) < 2 * 0.05 / CURVATURE


@pytest.mark.parametrize(
    "code, name", [(0, "GOOD"), (19, "OPTIMIZER_ERROR"), (21, "CODE_21")]
)
def test_status_of_a_dimer(tmp_path, code, name):
    file = tmp_path / "results.dat"
    file.write_text(f"{code} termination_reason\nsaddle_search job_type\n")
    assert parser.parse_stage_metrics(file).status == name


def test_barrier_of_a_band_is_not_the_energy_of_an_end(tmp_path):
    """The separated fragments lie above the saddle point of this band."""
    file = tmp_path / "results.dat"
    energies = [0.0, 0.1, 0.286, 0.2, 0.322]
    lines = [f"{energy} image{i}_energy" for i, energy in enumerate(energies)]
    file.write_text("\n".join(["0 termination_reason", "3 number_of_images", *lines]))
    assert parser.parse_stage_metrics(file).barrier == 0.286


def write_band(directory, energies, mode="1.0 0.0 0.0\n0.0 0.0 0.0\n"):
    """A band of five images with maxima at 1.25 and 3.5, as eOn writes it."""
    # The first atom leaves the cell between the images 3 and 4
    x = np.array([9.0, 9.3, 9.6, 9.9, 10.2])
    images = [
        Atoms("HC", positions=[[at % 10, 1, 1], [5, 5, 5]], cell=[10, 10, 10], pbc=True)
        for at in x
    ]
    write(directory / "neb.con", images, format="eon")
    lines = ["0 termination_reason", f"{2 + len(energies)} number_of_extrema"]
    extrema = [(0.0, 0.0), (1.25, energies[0]), (3.5, energies[1]), (4.0, 0.0)]
    for i, (position, energy) in enumerate(extrema):
        lines += [
            f"{position:.6f} extremum{i}_position",
            f"{energy:.6f} extremum{i}_energy",
        ]
    (directory / "results.dat").write_text("\n".join(lines) + "\n")
    for number, position in enumerate((1.25, 3.5)):
        peak = images[0].copy()
        peak.positions[0, 0] = 9 + 0.3 * position
        write(directory / f"peak{number:02d}_pos.con", peak)
        (directory / f"peak{number:02d}_mode.dat").write_text(mode)


@pytest.mark.parametrize("energies, number", [((0.1, 0.9), 1), ((0.9, 0.1), 0)])
def test_highest_peak(tmp_path, energies, number):
    write_band(tmp_path, energies)
    assert handover.peak_numbers(tmp_path) == [0, 1]
    assert handover.highest_peak(tmp_path) == number


def test_highest_peak_needs_the_file_of_that_peak(tmp_path):
    write_band(tmp_path, (0.1, 0.9))
    (tmp_path / "peak01_mode.dat").unlink()
    with pytest.raises(click.ClickException, match="highest maximum"):
        handover.highest_peak(tmp_path)


def test_mode_has_to_fit_the_peak(tmp_path):
    write_band(tmp_path, (0.1, 0.9), mode="1.0 0.0 0.0\n")
    with pytest.raises(click.ClickException, match="1 rows for 2 atoms"):
        handover.seed_dimer(tmp_path, 1, 0.01, tmp_path)


def test_peak_has_to_list_the_atoms_by_element(tmp_path):
    """ASE would write H, C, H as H, H, C and assign the mode to other atoms."""
    write_band(tmp_path, (0.1, 0.9), mode="1 0 0\n0 1 0\n0 0 1\n")
    atoms = "".join(
        f"{element}\nCoordinates of Component {i}\n{i}.0 1.0 1.0 0 {i - 1}\n"
        for i, element in enumerate("HCH", start=1)
    )
    (tmp_path / "peak01_pos.con").write_text(
        "\n\n10.0 10.0 10.0\n90.0 90.0 90.0\n\n\n3\n1 1 1\n1.008 12.011 1.008\n" + atoms
    )
    with pytest.raises(click.ClickException, match="element by element"):
        handover.seed_dimer(tmp_path, 1, 0.01, tmp_path)


def test_model_needs_the_metatomic_potential(tmp_path):
    config = lennard_jones(tmp_path / "band", "config_static_nebci.ini")
    with pytest.raises(click.UsageError, match="has ljcluster"):
        handover.start_run(tmp_path / "run", config, None, "cpu")


def test_other_files_are_not_deleted(tmp_path):
    config = lennard_jones(tmp_path / "band", "config_static_nebci.ini")
    (tmp_path / "run").mkdir()
    (tmp_path / "run" / "notes.txt").write_text("keep me")
    with pytest.raises(click.ClickException, match="not deleting"):
        handover.start_run(tmp_path / "run", config, None, None)
    assert (tmp_path / "run" / "notes.txt").exists()


@pytest.mark.parametrize(
    "workflow", [ROOT / "eonRuns", CASE_STUDY], ids=lambda p: p.name
)
def test_every_file_of_the_workflow_has_a_rule(workflow):
    run_command("snakemake", "--dry-run", "--quiet", "all", cwd=workflow)
